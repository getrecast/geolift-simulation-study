#!/usr/bin/env python3
"""
Main analysis runner — runs CausalPy, GeoLift, and Google MM on all panels.

Usage: python src/python/run_tools.py [--tools geolift_boot,...] [--workers N]
                                       [--panels-dir panels]

  --tools       comma-separated subset of: causalpy, google_mm, geolift,
                geolift_boot, geolift_jackknife, geolift_iid,
                causalimpact, synthdid (default: all)
  --workers     panels processed in parallel (default 1). Useful when only
                the R-subprocess tools run.
  --panels-dir  where generate_panels.R wrote the panels (default panels/)
  --results-file  JSONL to append to (default results/raw/results.jsonl)
  --scenarios   comma-separated subset of scenarios (default: all found)

Expects:
  panels/{scenario}/metadata.json       (from generate_panels.R)
  panels/{scenario}/{effect}/panel_*.parquet
  config/tools.yaml                     (tool configurations)
  src/R/run_geolift.R                   (GeoLift CLI wrapper)

Output: results/raw/results.jsonl       (append-mode, one JSON object per line)
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import threading
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from src.python.compute_att import check_coverage, compute_true_att
from src.python.data_converters import (
    to_causalpy_format,
    to_geolift_format,
    to_google_mm_format,
)

# CausalPy / Google MM are imported lazily so that a run limited to the R tools
# (e.g. --tools geolift_boot) works without the PyMC / matched_markets stack.

# GeoLift variants: same model as `geolift`, different CI method. Each has its
# own section in config/tools.yaml (ci_method, alpha). All run on the stock
# GeoLift release; the boot interval is computed in src/R/run_geolift.R.
GEOLIFT_VARIANTS = ["geolift_boot", "geolift_jackknife", "geolift_iid"]

# Other R synthetic-control tools, each with a wrapper script and a section in
# config/tools.yaml (script, alpha, r_lib, extra_args).
R_SC_TOOLS = ["synthdid"]

ALL_TOOLS = [
    "causalpy", "google_mm", "geolift", *GEOLIFT_VARIANTS, "causalimpact",
    *R_SC_TOOLS,
]

_append_lock = threading.Lock()


# ── Helpers ────────────────────────────────────────────────────


def load_completed_keys(jsonl_path: Path) -> set[tuple]:
    """Scan existing JSONL for crash recovery.

    Returns set of (scenario, effect_label, iteration, tool_label) tuples
    already present in the results file.
    """
    keys = set()
    if not jsonl_path.exists():
        return keys
    with open(jsonl_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                r = json.loads(line)
                pt = r.get("posterior_type", "")
                tool_label = f"{r['tool']}_{pt}" if pt else r["tool"]
                keys.add((r["scenario"], r["effect_label"], r["iteration"], tool_label))
            except (json.JSONDecodeError, KeyError):
                continue
    return keys


def discover_scenarios(panels_dir: Path) -> list[dict]:
    """Find all scenario metadata.json files, sorted by scenario ID."""
    scenarios = []
    for meta_path in sorted(panels_dir.glob("*/metadata.json")):
        with open(meta_path) as f:
            scenarios.append(json.load(f))
    return scenarios


def serialize_for_json(obj: dict) -> dict:
    """Convert numpy types to JSON-safe Python natives. NaN → null."""
    cleaned = {}
    for k, v in obj.items():
        if isinstance(v, np.integer):
            cleaned[k] = int(v)
        elif isinstance(v, np.floating):
            cleaned[k] = None if np.isnan(v) else float(v)
        elif isinstance(v, np.bool_):
            cleaned[k] = bool(v)
        elif isinstance(v, float) and np.isnan(v):
            cleaned[k] = None
        else:
            cleaned[k] = v
    return cleaned


def append_result(result: dict, jsonl_path: Path):
    """Append one result as a JSONL line. Flushes immediately for crash safety."""
    cleaned = serialize_for_json(result)
    with _append_lock:
        with open(jsonl_path, "a") as f:
            f.write(json.dumps(cleaned) + "\n")
            f.flush()


def run_geolift_subprocess(
    geolift_df: pd.DataFrame,
    treated_units: list[str],
    treatment_start: int,
    treatment_end: int,
    alpha: float = 0.05,
    method: str = "conformal",
    lib: str | None = None,
    seed: int | None = None,
    conformal_type: str | None = None,
    ns: int | None = None,
) -> dict:
    """Run GeoLift as an R subprocess via src/R/run_geolift.R.

    method="conformal" (default) is the original study setting. "jackknife+"
    and "boot" are the CI variants (stock GeoLift; boot is built in the R
    script, with `ns` bootstrap paths).
    """
    with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as tmp_in:
        geolift_df.to_csv(tmp_in.name, index=False)
        input_path = tmp_in.name

    output_path = input_path.replace(".csv", "_result.json")

    try:
        cmd = [
            "Rscript", "src/R/run_geolift.R",
            "--input", input_path,
            "--output", output_path,
            "--locations", ",".join(treated_units),
            "--treatment_start", str(treatment_start),
            "--treatment_end", str(treatment_end),
            "--alpha", str(alpha),
        ]
        if method != "conformal":
            cmd.extend(["--method", method])
        if lib:
            cmd.extend(["--lib", lib])
        if seed is not None:
            cmd.extend(["--seed", str(seed)])
        if conformal_type:
            cmd.extend(["--conformal_type", conformal_type])
        if ns is not None:
            cmd.extend(["--ns", str(ns)])
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)

        if result.returncode != 0:
            return {
                "status": "error",
                "att_level": None, "att_pct": None,
                "ci_lower": None, "ci_upper": None,
                "significant": False, "runtime_seconds": 0,
            }

        with open(output_path) as f:
            return json.load(f)
    finally:
        for p in [input_path, output_path]:
            if os.path.exists(p):
                os.unlink(p)


def run_r_sc_subprocess(
    long_df: pd.DataFrame,
    treated_units: list[str],
    treatment_start: int,
    treatment_end: int,
    cfg: dict,
    seed: int | None = None,
) -> dict:
    """Run an R synthetic-control wrapper (e.g. synthdid) on the long panel."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as tmp_in:
        long_df.to_csv(tmp_in.name, index=False)
        input_path = tmp_in.name
    output_path = input_path.replace(".csv", "_result.json")
    try:
        cmd = [
            "Rscript", cfg["script"],
            "--input", input_path,
            "--output", output_path,
            "--locations", ",".join(treated_units),
            "--treatment_start", str(treatment_start),
            "--treatment_end", str(treatment_end),
            "--alpha", str(cfg["alpha"]),
        ]
        if cfg.get("r_lib"):
            cmd.extend(["--lib", cfg["r_lib"]])
        if seed is not None:
            cmd.extend(["--seed", str(seed)])
        for k, v in (cfg.get("extra_args") or {}).items():
            cmd.extend([f"--{k}", str(v)])
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        if result.returncode != 0 or not os.path.exists(output_path):
            return {
                "status": "error",
                "att_level": None, "att_pct": None,
                "ci_lower": None, "ci_upper": None,
                "significant": False, "runtime_seconds": 0,
            }
        with open(output_path) as f:
            return json.load(f)
    finally:
        for p in [input_path, output_path]:
            if os.path.exists(p):
                os.unlink(p)


def run_causalimpact_subprocess(
    ci_df: pd.DataFrame,
    treated_units: list[str],
    treatment_start: int,
    treatment_end: int,
    ci_config: dict,
    iteration: int = None,
) -> dict:
    """Run CausalImpact as an R subprocess via src/R/run_causalimpact.R."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as tmp_in:
        ci_df.to_csv(tmp_in.name, index=False)
        input_path = tmp_in.name

    output_path = input_path.replace(".csv", "_result.json")

    try:
        alpha = ci_config["alpha"]
        nseasons = ci_config["model_args"]["nseasons"]
        niter = ci_config["model_args"].get("niter", 1000)

        cmd = [
            "Rscript", "src/R/run_causalimpact.R",
            "--input", input_path,
            "--output", output_path,
            "--locations", ",".join(treated_units),
            "--treatment_start", str(treatment_start),
            "--treatment_end", str(treatment_end),
            "--alpha", str(alpha),
            "--nseasons", str(nseasons),
            "--niter", str(niter),
        ]
        if iteration is not None:
            cmd.extend(["--seed", str(iteration)])
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)

        if result.returncode != 0:
            return {
                "status": "error",
                "att_level": None, "att_pct": None,
                "ci_lower": None, "ci_upper": None,
                "significant": False, "runtime_seconds": 0,
            }

        with open(output_path) as f:
            return json.load(f)
    finally:
        for p in [input_path, output_path]:
            if os.path.exists(p):
                os.unlink(p)


# ── Per-panel runner ───────────────────────────────────────────


def run_panel(
    panel_path: Path,
    scenario: str,
    effect_label: str,
    effect_pct: float,
    iteration: int,
    treatment_start: int,
    treatment_end: int,
    completed: set[tuple],
    jsonl_path: Path,
    cp_config: dict,
    mm_config: dict,
    gl_alpha: float,
    ci_config: dict,
    variant_configs: dict[str, dict] | None = None,
    sc_configs: dict[str, dict] | None = None,
    tools: set[str] | None = None,
):
    """Run all tools on one panel. Skips tools already in completed set."""
    tools = set(ALL_TOOLS) if tools is None else tools
    df = pd.read_parquet(panel_path)
    treated_units = df[df["treated"]]["geo"].unique().tolist()
    true_att_level, true_att_pct, true_cf_mean = compute_true_att(
        df, treated_units, treatment_start
    )

    # Prepare tool-specific data formats
    wide_df = to_causalpy_format(df)
    mm_df = to_google_mm_format(df, treated_units, treatment_start)
    geolift_df = to_geolift_format(df)
    ci_df = df[["geo", "date", "Y"]].copy()

    # Check which tools still need to run (derive CausalPy keys from config)
    cp_keys = [
        (scenario, effect_label, iteration, f"causalpy_{pt}")
        for pt in cp_config["posteriors"]
    ]
    gl_key = (scenario, effect_label, iteration, "geolift")
    mm_key = (scenario, effect_label, iteration, "google_mm")
    ci_key = (scenario, effect_label, iteration, "causalimpact")

    need_cp = "causalpy" in tools and any(k not in completed for k in cp_keys)
    need_gl = "geolift" in tools and gl_key not in completed
    need_variants = [
        v for v in GEOLIFT_VARIANTS
        if v in tools and (scenario, effect_label, iteration, v) not in completed
    ]
    need_sc = [
        t for t in R_SC_TOOLS
        if t in tools and (scenario, effect_label, iteration, t) not in completed
    ]
    need_mm = "google_mm" in tools and mm_key not in completed
    need_ci = "causalimpact" in tools and ci_key not in completed

    if not (need_cp or need_gl or need_variants or need_sc or need_mm or need_ci):
        return 0  # nothing to do

    # Run CausalPy and GeoLift concurrently (different resource pools:
    # CausalPy uses 4 MCMC chains on CPU, GeoLift is an R subprocess)
    cp_results = None
    gl_result = None

    variant_results = {}
    sc_results = {}

    def _run_cp():
        from src.python.run_causalpy import run_causalpy
        return run_causalpy(
            wide_df=wide_df, treated_units=treated_units,
            treatment_time=treatment_start,
            config=cp_config, iteration=iteration,
        )

    def _run_gl():
        return run_geolift_subprocess(
            geolift_df=geolift_df, treated_units=treated_units,
            treatment_start=treatment_start, treatment_end=treatment_end,
            alpha=gl_alpha,
        )

    def _run_variant(cfg):
        # Same settings as geolift apart from the CI method; seeded per
        # iteration (matters for the stochastic ARIMA bootstrap).
        return run_geolift_subprocess(
            geolift_df=geolift_df, treated_units=treated_units,
            treatment_start=treatment_start, treatment_end=treatment_end,
            alpha=cfg["alpha"], method=cfg["ci_method"],
            lib=cfg.get("r_lib"), seed=iteration,
            conformal_type=cfg.get("conformal_type"), ns=cfg.get("ns"),
        )

    def _run_sc(tool):
        return run_r_sc_subprocess(
            long_df=ci_df, treated_units=treated_units,
            treatment_start=treatment_start, treatment_end=treatment_end,
            cfg=sc_configs[tool], seed=iteration,
        )

    def _run_ci():
        return run_causalimpact_subprocess(
            ci_df=ci_df, treated_units=treated_units,
            treatment_start=treatment_start, treatment_end=treatment_end,
            ci_config=ci_config,
            iteration=iteration,
        )

    with ThreadPoolExecutor(
        max_workers=3 + len(GEOLIFT_VARIANTS) + len(R_SC_TOOLS)
    ) as pool:
        cp_future = pool.submit(_run_cp) if need_cp else None
        gl_future = pool.submit(_run_gl) if need_gl else None
        variant_futures = {
            v: pool.submit(_run_variant, variant_configs[v]) for v in need_variants
        }
        ci_future = pool.submit(_run_ci) if need_ci else None

        if cp_future:
            cp_results = cp_future.result()
        if gl_future:
            gl_result = gl_future.result()
        sc_futures = {t: pool.submit(_run_sc, t) for t in need_sc}
        for v, fut in variant_futures.items():
            variant_results[v] = fut.result()
        for t, fut in sc_futures.items():
            sc_results[t] = fut.result()
        ci_result_raw = None
        if ci_future:
            ci_result_raw = ci_future.result()

    # Google MM is instant — run synchronously
    mm_result = None
    if need_mm:
        from src.python.run_google_mm import run_google_mm
        mm_result = run_google_mm(mm_df=mm_df, config=mm_config)

    # ── Write results (flush per tool for crash safety) ────────

    if cp_results:
        for cp_res in cp_results:
            tool_label = f"causalpy_{cp_res.posterior_type}"
            coverage = check_coverage(
                cp_res.ci_lower_level, cp_res.ci_upper_level, true_att_level
            )
            att_pct_unified = (
                cp_res.att_level / true_cf_mean
                if true_cf_mean != 0 else np.nan
            )
            append_result({
                "scenario": scenario, "effect_label": effect_label,
                "effect_pct": effect_pct, "iteration": iteration,
                "tool": "causalpy", "posterior_type": cp_res.posterior_type,
                "att_level": cp_res.att_level, "att_pct": att_pct_unified,
                "ci_lower": cp_res.ci_lower, "ci_upper": cp_res.ci_upper,
                "ci_lower_level": cp_res.ci_lower_level,
                "ci_upper_level": cp_res.ci_upper_level,
                "true_att_pct": true_att_pct, "true_att_level": true_att_level,
                "coverage": coverage,
                "significant": cp_res.significant,
                "converged": cp_res.converged,
                "rhat_max": cp_res.rhat_max,
                "ess_bulk_min": cp_res.ess_bulk_min,
                "ess_tail_min": cp_res.ess_tail_min,
                "n_divergences": cp_res.n_divergences,
                "runtime_seconds": cp_res.runtime_seconds,
            }, jsonl_path)
            completed.add((scenario, effect_label, iteration, tool_label))

    if mm_result:
        coverage = check_coverage(
            mm_result.ci_lower_level, mm_result.ci_upper_level, true_att_level
        )
        att_pct_unified = (
            mm_result.att_level / true_cf_mean
            if true_cf_mean != 0 else np.nan
        )
        append_result({
            "scenario": scenario, "effect_label": effect_label,
            "effect_pct": effect_pct, "iteration": iteration,
            "tool": "google_mm", "posterior_type": "",
            "att_level": mm_result.att_level, "att_pct": att_pct_unified,
            "ci_lower": mm_result.ci_lower, "ci_upper": mm_result.ci_upper,
            "ci_lower_level": mm_result.ci_lower_level,
            "ci_upper_level": mm_result.ci_upper_level,
            "true_att_pct": true_att_pct, "true_att_level": true_att_level,
            "coverage": coverage,
            "significant": mm_result.significant,
            "r_squared": mm_result.r_squared,
            "durbin_watson": mm_result.durbin_watson,
            "runtime_seconds": mm_result.runtime_seconds,
        }, jsonl_path)
        completed.add(mm_key)

    if gl_result:
        gl_att_level = gl_result.get("att_level")
        gl_ci_lower_level = gl_result.get("ci_lower_level")
        gl_ci_upper_level = gl_result.get("ci_upper_level")
        coverage = (
            check_coverage(gl_ci_lower_level, gl_ci_upper_level, true_att_level)
            if gl_att_level is not None else False
        )
        att_pct_unified = (
            gl_att_level / true_cf_mean
            if gl_att_level is not None and true_cf_mean != 0 else np.nan
        )
        append_result({
            "scenario": scenario, "effect_label": effect_label,
            "effect_pct": effect_pct, "iteration": iteration,
            "tool": "geolift", "posterior_type": "",
            "att_level": gl_att_level, "att_pct": att_pct_unified,
            "ci_lower": gl_result.get("ci_lower"),
            "ci_upper": gl_result.get("ci_upper"),
            "ci_lower_level": gl_ci_lower_level,
            "ci_upper_level": gl_ci_upper_level,
            "true_att_pct": true_att_pct, "true_att_level": true_att_level,
            "coverage": coverage,
            "significant": gl_result.get("significant", False),
            "p_value": gl_result.get("p_value"),
            "runtime_seconds": gl_result.get("runtime_seconds", 0),
        }, jsonl_path)
        completed.add(gl_key)

    for variant, glb_result in {**variant_results, **sc_results}.items():
        glb_att_level = glb_result.get("att_level")
        glb_lo = glb_result.get("ci_lower_level")
        glb_hi = glb_result.get("ci_upper_level")
        coverage = (
            check_coverage(glb_lo, glb_hi, true_att_level)
            if glb_att_level is not None and glb_lo is not None
            and glb_hi is not None else False
        )
        att_pct_unified = (
            glb_att_level / true_cf_mean
            if glb_att_level is not None and true_cf_mean != 0 else np.nan
        )
        diag = glb_result.get("diagnostics") or {}
        append_result({
            "scenario": scenario, "effect_label": effect_label,
            "effect_pct": effect_pct, "iteration": iteration,
            "tool": variant, "posterior_type": "",
            "att_level": glb_att_level, "att_pct": att_pct_unified,
            "ci_lower": glb_result.get("ci_lower"),
            "ci_upper": glb_result.get("ci_upper"),
            "ci_lower_level": glb_lo,
            "ci_upper_level": glb_hi,
            "true_att_pct": true_att_pct, "true_att_level": true_att_level,
            "coverage": coverage,
            "significant": glb_result.get("significant", False),
            "p_value": glb_result.get("p_value"),
            "ci_method": diag.get("ci_method"),
            "conformal_type": diag.get("conformal_type"),
            "ci_fallback_jackknife": diag.get("ci_fallback_jackknife"),
            "status": glb_result.get("status"),
            "error_message": glb_result.get("error_message"),
            "runtime_seconds": glb_result.get("runtime_seconds", 0),
        }, jsonl_path)
        completed.add((scenario, effect_label, iteration, variant))

    if ci_result_raw:
        ci_att_level = ci_result_raw.get("att_level")
        ci_ci_lower_level = ci_result_raw.get("ci_lower_level")
        ci_ci_upper_level = ci_result_raw.get("ci_upper_level")
        coverage = (
            check_coverage(ci_ci_lower_level, ci_ci_upper_level, true_att_level)
            if ci_att_level is not None else False
        )
        att_pct_unified = (
            ci_att_level / true_cf_mean
            if ci_att_level is not None and true_cf_mean != 0 else np.nan
        )
        append_result({
            "scenario": scenario, "effect_label": effect_label,
            "effect_pct": effect_pct, "iteration": iteration,
            "tool": "causalimpact", "posterior_type": "",
            "att_level": ci_att_level, "att_pct": att_pct_unified,
            "ci_lower": ci_result_raw.get("ci_lower"),
            "ci_upper": ci_result_raw.get("ci_upper"),
            "ci_lower_level": ci_ci_lower_level,
            "ci_upper_level": ci_ci_upper_level,
            "true_att_pct": true_att_pct, "true_att_level": true_att_level,
            "coverage": coverage,
            "significant": ci_result_raw.get("significant", False),
            "runtime_seconds": ci_result_raw.get("runtime_seconds", 0),
        }, jsonl_path)
        completed.add(ci_key)

    return 1  # work was done


# ── Main ───────────────────────────────────────────────────────


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tools", default=",".join(ALL_TOOLS))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--panels-dir", default="panels")
    parser.add_argument("--results-file", default="results/raw/results.jsonl")
    parser.add_argument("--scenarios", default="",
                        help="comma-separated subset, e.g. A1,A5 (default: all found)")
    cli = parser.parse_args()
    tools = {t.strip() for t in cli.tools.split(",") if t.strip()}
    unknown = tools - set(ALL_TOOLS)
    if unknown:
        sys.exit(f"Unknown tools: {sorted(unknown)} (choose from {ALL_TOOLS})")

    panels_dir = Path(cli.panels_dir)
    jsonl_path = Path(cli.results_file)
    jsonl_path.parent.mkdir(parents=True, exist_ok=True)

    # Load tool configs once (avoids re-reading YAML per iteration)
    with open("config/tools.yaml") as f:
        tools_cfg = yaml.safe_load(f)
    cp_config = tools_cfg["causalpy"]
    mm_config = tools_cfg["google_mm"]
    gl_alpha = tools_cfg["geolift"]["alpha"]
    ci_config = tools_cfg["causalimpact"]
    variant_configs = {}
    for v in GEOLIFT_VARIANTS:
        if v not in tools:
            continue
        cfg = tools_cfg.get(v)
        if cfg is None:
            sys.exit(f"config/tools.yaml has no {v} section")
        if cfg.get("r_lib"):
            cfg = {**cfg, "r_lib": str(Path(cfg["r_lib"]).resolve())}
        variant_configs[v] = cfg
    sc_configs = {}
    for t in R_SC_TOOLS:
        if t not in tools:
            continue
        cfg = tools_cfg.get(t)
        if cfg is None:
            sys.exit(f"config/tools.yaml has no {t} section")
        if cfg.get("r_lib"):
            cfg = {**cfg, "r_lib": str(Path(cfg["r_lib"]).resolve())}
        sc_configs[t] = cfg

    # Crash recovery: scan existing JSONL for completed keys
    completed = load_completed_keys(jsonl_path)
    if completed:
        print(f"Crash recovery: {len(completed)} results already done, skipping")

    # Discover scenarios from metadata.json files
    scenarios = discover_scenarios(panels_dir)
    if cli.scenarios:
        keep = {s.strip() for s in cli.scenarios.split(",") if s.strip()}
        scenarios = [s for s in scenarios if s["scenario"] in keep]
    if not scenarios:
        print("No scenarios found in panels/. Run `make panels` first.")
        sys.exit(1)

    print(f"Scenarios: {[s['scenario'] for s in scenarios]}")
    print(f"Tools: {sorted(tools)}  workers: {cli.workers}")

    total_start = time.time()
    n_processed = 0

    for meta in scenarios:
        sc = meta["scenario"]
        t_start = meta["treatment_start"]
        t_end = meta["treatment_end"]

        print(f"\n=== {sc} (treatment: days {t_start}\u2013{t_end}) ===")

        for effect_label, effect_pct in meta["effect_sizes"].items():
            effect_dir = panels_dir / sc / effect_label
            panel_files = sorted(effect_dir.glob("panel_*.parquet"))

            if not panel_files:
                print(f"  {effect_label}: no panels found")
                continue

            print(f"  {effect_label} ({effect_pct}): {len(panel_files)} panels")

            def _one(pf):
                iteration = int(pf.stem.split("_")[1])
                return run_panel(
                    panel_path=pf, scenario=sc,
                    effect_label=effect_label, effect_pct=float(effect_pct),
                    iteration=iteration,
                    treatment_start=t_start, treatment_end=t_end,
                    completed=completed, jsonl_path=jsonl_path,
                    cp_config=cp_config, mm_config=mm_config,
                    gl_alpha=gl_alpha, ci_config=ci_config,
                    variant_configs=variant_configs, sc_configs=sc_configs,
                    tools=tools,
                )

            with ThreadPoolExecutor(max_workers=max(1, cli.workers)) as panel_pool:
                for did_work in panel_pool.map(_one, panel_files):
                    if did_work:
                        n_processed += 1
                        if n_processed % 10 == 0:
                            elapsed = time.time() - total_start
                            print(f"    {n_processed} panels ({elapsed:.0f}s)",
                                  flush=True)

    elapsed = time.time() - total_start
    print(f"\nDone: {n_processed} panels in {elapsed:.0f}s")


if __name__ == "__main__":
    main()
