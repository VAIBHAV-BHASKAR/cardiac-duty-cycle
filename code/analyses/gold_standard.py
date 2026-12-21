"""Analysis 1: Gold-standard databases (LUDB + QTDB) — full manual annotation.

Tier-1 manual R-peak and T-end annotations undergo no post-hoc beat
rejection (Table 1): LUDB keeps all 1,442 beats and QTDB all 3,371 beats in
101 records.  (The standard bounds would remove 28 LUDB beats, all from
patients, so the 31 healthy-control medians are the same either way.  The
healthy mode printed here, 0.354, differs from the MATLAB 0.352 in ESM
Figure S6 only through the KDE bandwidth; see data_loader.bootstrap_mode.)
"""

from scipy import stats

from ..data_loader import load_beats, apply_quality_filters, subject_level_aggregate, bootstrap_mode, stars
from ..config import ONE_OVER_E, N_BOOT_HC


QTDB_LABELS = {
    "healthy": "non-pathological ECG (normal sinus rhythm)",
    "pathological": "pathological ECG",
    "sudden_death": "sudden death",
}


def qtdb_tests(qtdb_subj):
    """Three-group Kruskal-Wallis p and the sudden death vs pathological ECG
    Wilcoxon rank-sum p (normal approximation with tie and continuity
    correction, as MATLAB ranksum uses for these sample sizes)."""
    by = {g: d["CDC_median"].values for g, d in qtdb_subj.groupby("group")}
    kw_p = stats.kruskal(*by.values()).pvalue
    sd_p = stats.mannwhitneyu(by["sudden_death"], by["pathological"], alternative="two-sided",
                              method="asymptotic", use_continuity=True).pvalue
    return float(kw_p), float(sd_p)


def run(log=print):
    results = {}

    # --- LUDB ---
    log("  Loading LUDB...")
    ludb = apply_quality_filters(load_beats("ludb_beats.csv"), reject_beats=False, log=log)
    ludb_subj = subject_level_aggregate(ludb)

    hc = ludb_subj[ludb_subj["group"] == "healthy"]
    pa = ludb_subj[ludb_subj["group"] == "pathological"]
    log(f"\n  LUDB: {len(hc)} healthy, {len(pa)} pathological subjects")

    hc_mode, hc_ci = bootstrap_mode(hc["CDC_median"].values, n_boot=N_BOOT_HC)
    pa_mode, pa_ci = bootstrap_mode(pa["CDC_median"].values)
    log(f"  Healthy mode = {hc_mode:.4f} [{hc_ci[0]:.4f}, {hc_ci[1]:.4f}]")
    log(f"  PE mode = {pa_mode:.4f} [{pa_ci[0]:.4f}, {pa_ci[1]:.4f}]")
    log(f"  1/e = {ONE_OVER_E:.4f}, delta(healthy) = {hc_mode - ONE_OVER_E:+.4f}")

    u_stat, p_val = stats.mannwhitneyu(hc["CDC_median"], pa["CDC_median"], alternative="two-sided")
    log(f"  Wilcoxon rank-sum: U={u_stat:.0f}, p={p_val:.4e} {stars(p_val)}")

    t_hc, p_hc = stats.ttest_1samp(hc["CDC_median"], ONE_OVER_E)
    t_pa, p_pa = stats.ttest_1samp(pa["CDC_median"], ONE_OVER_E)
    log(f"  Healthy vs 1/e: t={t_hc:.2f}, p={p_hc:.4e} {stars(p_hc)}")
    log(f"  PE vs 1/e: t={t_pa:.2f}, p={p_pa:.4e} {stars(p_pa)}")

    results["ludb"] = dict(
        subjects=ludb_subj, n_healthy=len(hc), n_path=len(pa),
        mode_hc=hc_mode, ci_hc=hc_ci, mode_pa=pa_mode, ci_pa=pa_ci,
    )

    # --- QTDB ---
    log("\n  Loading QTDB...")
    qtdb = apply_quality_filters(load_beats("qtdb_beats.csv"), reject_beats=False, log=log)
    qtdb_subj = subject_level_aggregate(qtdb)

    # QTDB has no screened healthy controls: its 10 normal-sinus-rhythm records
    # ('healthy' in the CSV) are patients with a non-pathological ECG (NPE).
    groups = {}
    for g in qtdb_subj["group"].unique():
        gdf = qtdb_subj[qtdb_subj["group"] == g]
        mode, ci = bootstrap_mode(gdf["CDC_median"].values)
        log(f"  QTDB {QTDB_LABELS.get(g, g)}: n={len(gdf)}, mode={mode:.4f} [{ci[0]:.4f}, {ci[1]:.4f}]")
        groups[g] = gdf

    kw_p, sd_p = qtdb_tests(qtdb_subj)
    log(f"  Kruskal-Wallis across the three QTDB groups: p={kw_p:.3f} {stars(kw_p)}")
    log(f"  Sudden death vs pathological ECG (Wilcoxon rank-sum): p={sd_p:.3f} {stars(sd_p)}")

    results["qtdb"] = dict(subjects=qtdb_subj, groups={g: len(groups[g]) for g in groups})
    return results
