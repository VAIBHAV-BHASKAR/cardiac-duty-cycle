#!/usr/bin/env python3
"""
reproduce_paper.py
==================
Independent Python reproduction of the baseline analyses in:

    Froese, T., Bhaskar, V., & Fossion, R. (2026). The cardiac duty cycle
    remains near an optimal ratio (1/e) in healthy aging. Manuscript under review.

One command reproduces the 7 baseline statistical analyses and 9 figures
(Figures 1-2 and ESM Figures S1-S4, S6-S8) from the eight baseline beat-level
CSVs in the Zenodo dataset (concept DOI 10.5281/zenodo.19246122).  The
extended corrected-interval, repeat-ECG and profile-likelihood analyses live in
https://github.com/tom-froese/cdc-ecg-analysis.

Usage
-----
    pip install -r requirements.txt
    python reproduce_paper.py

Outputs
-------
    results/reproduction_log.txt   — full analysis log
    results/figures/*.png, *.pdf   — all main + supplementary figures
    results/hierarchical_subject_data.csv — pooled subject-level data
"""

import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)

# Ensure the project root is on sys.path
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from code.config import DATA_DIR, RESULTS_DIR, FIGURES_DIR, ONE_OVER_E
from code.data_loader import verify_data_integrity, download_missing_csvs

# Analysis modules
from code.analyses import gold_standard, large_scale, hierarchical, cdc_vs_hr, code15, mortality, survival

# Figure modules — names follow the ESM figure numbering
from code.figures import (
    fig1_aging, fig2_mortality,
    si_fig1_sex,     # Figure S1: CDC and electrical diastole by sex
    si_fig2_hr,      # Figure S2: CDC vs heart rate; mortality within HR strata
    si_fig3_systole, # Figure S3: RT and RR across age
    si_fig4_km,      # Figure S4: Kaplan-Meier survival by |CDC - 1/e| tertile
    si_fig6_gold,    # Figure S6: Tier-1 manual databases (LUDB, QTDB)
    si_fig7_large,   # Figure S7: Fantasia, Autonomic Aging, PTB, PTB-XL
    si_fig8_code15,  # Figure S8: CODE-15% distribution cohort
)

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
LOG_FILE = RESULTS_DIR / "reproduction_log.txt"
_log_fh = None


def log(msg):
    print(msg, flush=True)
    if _log_fh:
        _log_fh.write(msg + "\n")
        _log_fh.flush()


# ---------------------------------------------------------------------------
# Pooled dataset builder (used by multiple figures)
# ---------------------------------------------------------------------------

def _build_pooled_for_figures(pooled):
    """Tag pooled subjects with 'hgroup' for figure plotting.

    Uses the same five-database pool as analysis 3.
    Mapping: clinical_group -> hgroup (identical names, just renamed
    column for backward compat with figure scripts).
    """
    pooled_fig = pooled.copy()
    pooled_fig["hgroup"] = pooled_fig["clinical_group"]
    pooled_fig = pooled_fig.dropna(subset=["age"])
    pooled_fig = pooled_fig[pooled_fig["age"] < 120]
    return pooled_fig


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    global _log_fh

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    _log_fh = open(LOG_FILE, "w", encoding="utf-8")

    t0 = time.time()

    log("=" * 60)
    log("CARDIAC DUTY CYCLE — INDEPENDENT PYTHON REPRODUCTION")
    log(f"Date: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    log(f"1/e = {ONE_OVER_E:.10f}")
    log("=" * 60)

    # ------------------------------------------------------------------
    # Step 0: Ensure data is available
    # ------------------------------------------------------------------
    log("\n" + "=" * 60)
    log("STEP 0: DATA INTEGRITY")
    log("=" * 60 + "\n")

    download_missing_csvs(log=log)
    data_ok = verify_data_integrity(log=log)
    if not data_ok:
        # Stop before any fitting: a damaged or missing input would give
        # numbers that silently differ from the paper.
        log("\nSTOPPED: the files marked MISSING or FAIL above did not pass the MD5 check,")
        log("so no analysis was run. Delete any FAIL file and re-run to download it again,")
        log("or get it from https://doi.org/10.5281/zenodo.19246122  (latest version).")
        _log_fh.close()
        sys.exit(1)

    # ------------------------------------------------------------------
    # Step 1: Statistical analyses (1–7)
    # ------------------------------------------------------------------
    log("\n" + "=" * 60)
    log("STEP 1: STATISTICAL ANALYSES")
    log("=" * 60)

    log("\n[1/7] Gold-standard analysis (LUDB, QTDB)...")
    gold_standard.run(log=log)

    log("\n[2/7] Large-scale analysis (Fantasia, AA, PTB, PTB-XL)...")
    large_scale.run(log=log)

    log("\n[3/7] Five-database pool: group-specific OLS age slopes and within-group Age x Sex tests...")
    pooled = hierarchical.run(log=log)

    log("\n[4/7] CDC vs heart rate independence...")
    cdc_vs_hr.run(pooled, log=log)

    log("\n[5/7] CODE-15% standalone...")
    code15_subj = code15.run(log=log)

    log("\n[6/7] Age-stratified mortality...")
    merged, band_results = mortality.run(log=log)

    log("\n[7/7] Survival curves + sex-stratified...")
    survival.run(merged, log=log)

    # ------------------------------------------------------------------
    # Step 2: Generate all figures
    # ------------------------------------------------------------------
    log("\n" + "=" * 60)
    log("STEP 2: FIGURES")
    log("=" * 60 + "\n")

    log("  Building pooled dataset for figures...")
    pooled_fig = _build_pooled_for_figures(pooled)
    # Figures reuse the analysis cohorts: the CODE-15% mortality cohort
    # (N = 214,176) for Figure 2, S2b and S4, and the distribution cohort
    # (N = 227,243) for Figure S8.
    code15_subj_fig = code15_subj[code15_subj["age"] < 120]

    fig1_aging.plot(pooled_fig, log=log)
    fig2_mortality.plot(merged, band_results, log=log)
    si_fig1_sex.plot(pooled_fig, log=log)
    si_fig2_hr.plot(pooled_fig, merged, log=log)
    si_fig3_systole.plot(pooled_fig, log=log)
    si_fig4_km.plot(merged, log=log)
    si_fig6_gold.plot(log=log)
    si_fig7_large.plot(log=log)
    si_fig8_code15.plot(code15_subj_fig, log=log)

    # ------------------------------------------------------------------
    # Done
    # ------------------------------------------------------------------
    elapsed = time.time() - t0
    log(f"\n{'=' * 60}")
    log(f"REPRODUCTION COMPLETE in {elapsed:.0f} seconds")
    log(f"Results:  {RESULTS_DIR}")
    log(f"Figures:  {FIGURES_DIR}")
    log(f"Log:      {LOG_FILE}")
    log(f"{'=' * 60}")

    _log_fh.close()


if __name__ == "__main__":
    main()
