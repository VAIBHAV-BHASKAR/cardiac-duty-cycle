"""Analysis 5: CODE-15% standalone.

Note on naming: CODE-15% subjects classified as 'normal_ecg' map to NPE
(non-pathological ECG) at the manuscript level, NOT to HC, because they
are tele-ECG referrals rather than screened-healthy volunteers.
"""

from scipy import stats

from ..data_loader import load_beats, apply_quality_filters, subject_level_aggregate, bootstrap_mode, stars
from ..config import ONE_OVER_E


def run(log=print):
    log("  Loading CODE-15% beats...")
    # Distribution cohort (Table 1, Figure S8): lowest exam_id per patient (the
    # exported exam), 0.2 < CDC < 0.6 and >= 1 valid beat -> N = 227,243.
    beats = apply_quality_filters(load_beats("code15_beats.csv"), min_beats=1, log=log)
    subj = subject_level_aggregate(beats)

    npe = subj[subj["group"] == "healthy"]            # CODE-15% normal_ecg => NPE
    pe  = subj[subj["group"] == "pathological"]
    log(f"  NPE (non-pathological ECG): n={len(npe)}")
    log(f"  PE  (pathological ECG findings): n={len(pe)}")

    npe_mode, npe_ci = bootstrap_mode(npe["CDC_median"].values, log=log)
    pe_mode,  pe_ci  = bootstrap_mode(pe["CDC_median"].values, log=log)
    log(f"  NPE mode = {npe_mode:.4f} [{npe_ci[0]:.4f}, {npe_ci[1]:.4f}]")
    log(f"  PE  mode = {pe_mode:.4f} [{pe_ci[0]:.4f}, {pe_ci[1]:.4f}]")
    log(f"  1/e = {ONE_OVER_E:.4f}")
    log("  (ESM Figure S8a's intervals come from MATLAB ksdensity, whose smoothing differs,\n"
        "   so they differ from these.)")

    u, p = stats.mannwhitneyu(npe["CDC_median"], pe["CDC_median"], alternative="two-sided")
    log(f"  Wilcoxon: U={u:.0f}, p={p:.2e}")

    for label, data in [("NPE", npe), ("PE", pe)]:
        valid = data.dropna(subset=["age"])
        if len(valid) > 20:
            slope, _, r, p_age, _ = stats.linregress(valid["age"], valid["CDC_median"])
            log(f"  {label} CDC~Age: slope={slope:.6f}/yr, r={r:.4f}, p={p_age:.2e}")

    return subj
