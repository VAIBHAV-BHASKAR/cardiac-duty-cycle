"""Analysis 6: Age-stratified mortality (CODE-15%).

Mortality cohort as in Table 1 and Methods 4(a)-(b):
  - one exam per patient, the lowest exam_id (the exam exported in code15_beats.csv)
  - beat bounds 0.3 < RR < 3.0 s, 0.15 < RT < 0.60 s, RT < RR and the relaxed
    ratio bounds 0 < CDC < 1, so extreme duty cycles are not truncated
  - >= 1 valid beat (229,734 patients) and positive follow-up, timey > 0
    -> N = 214,176 patients, 7,158 deaths (91,672 NPE, 122,504 PE)

Figure 2a groups the 210,719 adults (>= 18 y; 7,142 deaths) into age bands
18-39, 40-49, ..., 70-79, 80+ and splits each band into thirds of |CDC - 1/e|.
"""

import numpy as np
import pandas as pd
from scipy import stats

from ..data_loader import load_beats, apply_quality_filters, subject_level_aggregate
from ..config import DATA_DIR, ONE_OVER_E, CDC_MIN_MORTALITY, CDC_MAX_MORTALITY

FLAGS = ["1dAVb", "RBBB", "LBBB", "SB", "ST", "AF"]
AGE_BANDS = [("18-39", 18, 39), ("40-49", 40, 49), ("50-59", 50, 59),
             ("60-69", 60, 69), ("70-79", 70, 79), ("80+", 80, 200)]


def build_mortality_cohort(log=print):
    """Return one row per patient with median RR/RT/CDC merged with outcome data."""
    log("  Loading CODE-15% beats with the mortality bounds (0 < CDC < 1, >= 1 beat)...")
    beats = apply_quality_filters(load_beats("code15_beats.csv"),
                                  cdc_min=CDC_MIN_MORTALITY, cdc_max=CDC_MAX_MORTALITY,
                                  min_beats=1, log=log)
    subj = subject_level_aggregate(beats)
    exam_of = beats.groupby("unique_subject_id")["recording_id"].first()
    subj["exam_id"] = subj["unique_subject_id"].map(exam_of).astype("int64")
    subj["patient_id"] = pd.to_numeric(subj["record_id"], errors="coerce").astype("int64")
    log(f"    Patients with >= 1 valid beat: {len(subj):,}")

    exams = pd.read_csv(DATA_DIR / "code15_exams.csv", low_memory=False)
    first = exams.sort_values(["patient_id", "exam_id"]).drop_duplicates("patient_id", keep="first")
    cols = ["patient_id", "exam_id", "death", "timey", "is_male", "normal_ecg"] + FLAGS
    merged = subj.merge(first[cols], on="patient_id", how="inner", suffixes=("_exported", ""))
    same = (merged["exam_id_exported"] == merged["exam_id"]).mean()
    log(f"    Exported exam is the patient's lowest exam_id for {100 * same:.2f}% of patients")
    merged = merged.drop(columns=["exam_id_exported"])

    merged = merged[merged["timey"] > 0].copy()
    merged["death"] = merged["death"].astype(bool).astype(int)
    merged["is_male"] = merged["is_male"].astype(bool).astype(int)
    merged["normal_ecg"] = merged["normal_ecg"].astype(bool)
    merged["CDC_dev"] = np.abs(merged["CDC_median"] - ONE_OVER_E)
    log(f"    Mortality cohort (timey > 0): N = {len(merged):,}, deaths = {int(merged['death'].sum()):,}, "
        f"NPE = {int(merged['normal_ecg'].sum()):,}, PE = {int((~merged['normal_ecg']).sum()):,}")
    log(f"    Median follow-up {merged['timey'].median():.2f} y "
        f"(IQR {merged['timey'].quantile(.75) - merged['timey'].quantile(.25):.2f} y)")
    return merged


def assign_age_band(age):
    """Label each age with its band; bands are half-open [lo, next lo)."""
    out = pd.Series(pd.NA, index=age.index, dtype="object")
    for label, lo, hi in AGE_BANDS:
        out[(age >= lo) & (age < hi + 1)] = label
    return out


def hazen_tertiles(dev):
    """0, 1, 2 = nearest, middle, farthest third of |CDC - 1/e|.

    Cut-offs are Hazen quantiles, np.quantile(dev, [1/3, 2/3], method="hazen"),
    and a value equal to a cut-off goes to the higher group, as in the primary
    analysis (Figure 2a within age bands, ESM Figure S4 globally).
    """
    d = np.asarray(dev, dtype=float)
    if not np.isfinite(d).all():
        raise ValueError("hazen_tertiles: |CDC - 1/e| has missing values")
    q1, q2 = np.quantile(d, [1 / 3, 2 / 3], method="hazen")
    t = (d >= q1).astype(int) + (d >= q2).astype(int)
    return pd.Series(t, index=dev.index) if isinstance(dev, pd.Series) else t


def cmh_test(tables):
    """Cochran-Mantel-Haenszel chi-square (1 df, no continuity correction) for 2x2xK tables."""
    num, var = 0.0, 0.0
    for t in tables:
        a, b, c, d = t[0, 0], t[0, 1], t[1, 0], t[1, 1]
        n = a + b + c + d
        num += a - (a + b) * (a + c) / n
        var += (a + b) * (c + d) * (a + c) * (b + d) / (n ** 2 * (n - 1))
    chi2 = num ** 2 / var
    return chi2, float(stats.chi2.sf(chi2, 1))


def run(code15_subj=None, log=print):
    # code15_subj is accepted for backward compatibility but not used: the
    # mortality analysis has its own cohort definition (see module docstring).
    merged = build_mortality_cohort(log=log)

    adults = merged[merged["age"] >= 18].copy()
    adults["age_band"] = assign_age_band(adults["age"])
    adults["tertile"] = adults.groupby("age_band")["CDC_dev"].transform(hazen_tertiles)
    log(f"\n  Adults (>= 18 y): N = {len(adults):,}, deaths = {int(adults['death'].sum()):,}")

    log(f"\n  {'Age band':<9} {'N':>7} {'Near %':>8} {'Mid %':>8} {'Far %':>8} {'Far/Near':>9}")
    log(f"  {'-' * 54}")
    band_results, tables = {}, []
    for label, _, _ in AGE_BANDS:
        s = adults[adults["age_band"] == label]
        m = [100 * s.loc[s["tertile"] == k, "death"].mean() for k in (0, 1, 2)]
        n = [int((s["tertile"] == k).sum()) for k in (0, 1, 2)]
        fold = m[2] / m[0] if m[0] > 0 else np.nan
        log(f"  {label:<9} {len(s):>7,} {m[0]:>8.2f} {m[1]:>8.2f} {m[2]:>8.2f} {fold:>8.1f}x")
        band_results[label] = dict(n=len(s), mort_t1=m[0], mort_t2=m[1], mort_t3=m[2],
                                   n_t1=n[0], n_t2=n[1], n_t3=n[2], fold=fold)
        far = s[s["tertile"] == 2]["death"]
        near = s[s["tertile"] == 0]["death"]
        tables.append(np.array([[far.sum(), len(far) - far.sum()],
                                [near.sum(), len(near) - near.sum()]], dtype=float))

    near_all = 100 * adults.loc[adults["tertile"] == 0, "death"].mean()
    far_all = 100 * adults.loc[adults["tertile"] == 2, "death"].mean()
    chi2, p = cmh_test(tables)
    log(f"\n  Pooled mortality: nearest third {near_all:.2f}%, farthest third {far_all:.2f}% "
        f"(CMH chi2 = {chi2:.1f}, p = {p:.1e})")

    return merged, band_results
