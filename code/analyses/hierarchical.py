"""Analysis 3: Five-database pool — group-specific OLS age slopes.

Pools LUDB, Fantasia, Autonomic Aging, PTB, and PTB-XL.
Excludes QTDB (no age/sex metadata) and CODE-15% (separate mortality
analysis). Fits ordinary least-squares age slopes separately in each clinical
group, and tests Age x Sex within each group. This is a simpler cross-check:
the primary analysis (tom-froese/cdc-ecg-analysis) fits a linear mixed model,
CDC ~ Age x Group x Sex with a random intercept for database.

Manuscript group taxonomy:
  HC  = Healthy Controls       (LUDB healthy + Fantasia + PTB healthy + Autonomic Aging)
  NPE = Patients, non-pathological ECG  (PTB-XL NORM + CODE-15% normal_ecg [mortality only])
  PE  = Patients, pathological ECG findings
        (LUDB pathological + PTB pathological + PTB-XL non-NORM + CODE-15% non-normal)
"""

import numpy as np
import pandas as pd
from scipy import stats

from ..data_loader import (
    load_beats, apply_quality_filters, subject_level_aggregate,
    bootstrap_mode, stars,
)
from ..config import ONE_OVER_E, RESULTS_DIR, TIER1_MANUAL, N_BOOT_HC, N_BOOT_PATIENTS


# CSV `source_database` values: LUDB, PTBDB, PTBXL, Fantasia, Autonomic_Aging, QTDB, CODE15
def _map_clinical_group(row):
    """Assign hierarchical clinical group based on source database + CSV `group` column."""
    db = row["source_database"]
    g = row.get("group", "")
    if db in ("Fantasia", "Autonomic_Aging"):
        return "HC"
    if db == "LUDB":
        return "HC" if g == "healthy" else "PE"
    if db == "PTBDB":
        return "HC" if g == "healthy" else "PE"
    if db == "PTBXL":
        return "NPE" if g == "healthy" else "PE"
    return "PE"


def run(log=print):
    # 5 databases — manuscript Figure 1 / ESM Figure S1
    datasets = [
        ("ludb_beats.csv", "LUDB"),
        ("ptb_beats.csv", "PTB"),
        ("ptbxl_beats.csv", "PTB-XL"),
        ("fantasia_beats.csv", "Fantasia"),
        ("autonomic_aging_beats.csv", "AA"),
    ]

    all_subjects = []
    for fname, label in datasets:
        log(f"  Loading {label}...")
        # LUDB (Tier-1 manual) undergoes no post-hoc beat rejection (Table 1)
        df = apply_quality_filters(load_beats(fname), reject_beats=(label not in TIER1_MANUAL), log=log)
        subj = subject_level_aggregate(df)
        subj["dataset"] = label
        all_subjects.append(subj)

    pooled = pd.concat(all_subjects, ignore_index=True)
    pooled = pooled.dropna(subset=["age"])
    pooled["clinical_group"] = pooled.apply(_map_clinical_group, axis=1)

    log(f"\n  Pooled dataset: {len(pooled)} subjects")
    for cg in ("HC", "NPE", "PE"):
        subset = pooled[pooled["clinical_group"] == cg]
        if len(subset) == 0:
            continue
        mode, ci = bootstrap_mode(subset["CDC_median"].values,
                                  n_boot=N_BOOT_HC if cg == "HC" else N_BOOT_PATIENTS)
        t_stat, p_val = stats.ttest_1samp(subset["CDC_median"], ONE_OVER_E)
        log(f"  {cg}: n={len(subset)}, mode={mode:.4f} [{ci[0]:.4f}, {ci[1]:.4f}], "
            f"vs 1/e: p={p_val:.2e} {stars(p_val)}")

    log("\n  OLS CDC ~ Age by clinical group (group-specific fits; the primary repository's")
    log("  mixed model adds a random intercept for database):")
    for cg in ("HC", "NPE", "PE"):
        subset = pooled[pooled["clinical_group"] == cg]
        if len(subset) > 20:
            res = stats.linregress(subset["age"], subset["CDC_median"])
            tq = stats.t.ppf(0.975, len(subset) - 2)
            log(f"    {cg}: slope={res.slope:+.6f}/yr "
                f"(95% CI {res.slope - tq * res.stderr:+.6f} to {res.slope + tq * res.stderr:+.6f}), "
                f"r={res.rvalue:.4f}, p={res.pvalue:.2e}")

    log("\n  Constituent intervals ~ Age (slope per year; section 2(b), Figure 1b-c, Figure S3):")
    _interval_slopes(pooled, log)
    log("\n  Healthy controls by sex (section 2(b), Figure S1):")
    hc = pooled[pooled["clinical_group"] == "HC"]
    for sex in ("F", "M"):
        _interval_slopes(hc[hc["sex"] == sex], log, label=f"HC {sex}", groups=None)
    log("\n  Sex x Age interaction on CDC (OLS within group):")
    for cg in ("HC", "NPE", "PE"):
        log(f"    {cg}: p = {_sex_age_interaction_p(pooled[pooled['clinical_group'] == cg]):.2g}")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    pooled.to_csv(RESULTS_DIR / "hierarchical_subject_data.csv", index=False)
    return pooled


_INTERVALS = [("CDC", "CDC_median", 1.0, "/yr"), ("RT", "RT_ms", 1.0, " ms/yr"),
              ("RR", "RR_ms", 1.0, " ms/yr"), ("HR", "HR_median", 1.0, " bpm/yr"),
              ("Electrical diastole", "diastole_ms", 1.0, " ms/yr")]


def _interval_slopes(df, log, label=None, groups=("HC", "NPE", "PE")):
    """Log OLS age slopes of CDC, RT, RR, HR and RR(1 - CDC)."""
    parts = [(g, df[df["clinical_group"] == g]) for g in groups] if groups else [(label, df)]
    for name, d in parts:
        cells = []
        for short, col, _, unit in _INTERVALS:
            res = stats.linregress(d["age"], d[col])
            cells.append(f"{short} {res.slope:+.5f}{unit} (p={res.pvalue:.2g})" if short == "CDC"
                         else f"{short} {res.slope:+.3f}{unit} (p={res.pvalue:.2g})")
        log(f"    {name} (n={len(d):,}): " + "; ".join(cells))


def _sex_age_interaction_p(df):
    """p value of the Age x Sex term in OLS CDC ~ Age * Sex."""
    d = df[df["sex"].isin(["F", "M"])]
    male = (d["sex"] == "M").to_numpy(float)
    age = d["age"].to_numpy(float)
    X = np.column_stack([np.ones(len(d)), age, male, age * male])
    y = d["CDC_median"].to_numpy(float)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = len(y) - X.shape[1]
    cov = (resid @ resid / dof) * np.linalg.inv(X.T @ X)
    t = beta[3] / np.sqrt(cov[3, 3])
    return float(2 * stats.t.sf(abs(t), dof))
