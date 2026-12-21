"""ESM Figure S6: CDC distributions in the Tier-1 manual databases (LUDB, QTDB).
"""

import numpy as np
from scipy.stats import gaussian_kde

from ..config import C_HC, C_NPE, C_PE, C_SD, ONE_OVER_E, N_BOOT_HC, N_BOOT_PATIENTS
from ..data_loader import load_beats, apply_quality_filters, subject_level_aggregate, bootstrap_mode
from ..analyses.gold_standard import qtdb_tests
from ._helpers import save_fig, new_figure


def plot(log=print):
    log("  Plotting SI Fig 6 — Gold-standard distributions...")
    fig, axes = new_figure(2, 1, figsize=(4.7, 6))

    for ax_idx, (fname, title) in enumerate([
        ("ludb_beats.csv", "LUDB — Full manual annotation"),
        ("qtdb_beats.csv", "QTDB — Full manual annotation"),
    ]):
        ax = axes[ax_idx]
        # Tier-1 manual annotations: no post-hoc beat rejection (Table 1)
        df = apply_quality_filters(load_beats(fname), reject_beats=False, verbose=False)
        subj = subject_level_aggregate(df)

        # Healthy controls exist only in LUDB. QTDB's 'healthy' records are
        # normal-sinus-rhythm patients: non-pathological ECG (NPE).
        is_ludb = fname.startswith("ludb")
        color_map = {"healthy": C_HC if is_ludb else C_NPE,
                     "pathological": C_PE, "sudden_death": C_SD}
        label_map = {
            "healthy": "Healthy controls" if is_ludb else "Patients (non-pathological ECG)",
            "pathological": "Patients (pathological ECG findings)",
            "sudden_death": "Patients (sudden death)",
        }

        for grp in ["healthy", "pathological", "sudden_death"]:
            g = subj[subj["group"] == grp]
            if len(g) == 0:
                continue
            hc_group = is_ludb and grp == "healthy"
            mode, ci = bootstrap_mode(g["CDC_median"].values,
                                      n_boot=N_BOOT_HC if hc_group else N_BOOT_PATIENTS)
            ax.hist(g["DCDC"].values, bins=25, alpha=0.45, color=color_map[grp], density=True,
                    label=f"{label_map[grp]} (N={len(g)}, mode={mode:.3f})")
            if len(g) > 5:
                kde = gaussian_kde(g["DCDC"].values)
                x = np.linspace(g["DCDC"].min(), g["DCDC"].max(), 200)
                ax.plot(x, kde(x), color=color_map[grp], linewidth=1.5)

        ax.axvline(0, color="#888888", linestyle="--", linewidth=0.8, label="1/$e$")
        ax.set_xlabel("$\\Delta$CDC", fontsize=9)
        ax.set_ylabel("Density", fontsize=9)
        ax.set_title(title, fontsize=9, fontweight="bold")
        ax.legend(fontsize=6, loc="upper right")
        ax.tick_params(labelsize=8)
        if ax_idx == 1:
            kw_p, sd_p = qtdb_tests(subj)
            ax.text(0.97, 0.5,
                    f"Kruskal–Wallis, 3 groups: $p$ = {kw_p:.3f}\n"
                    f"Sudden death vs pathological ECG\n"
                    f"(Wilcoxon rank-sum): $p$ = {sd_p:.3f}",
                    transform=ax.transAxes, fontsize=6, ha="right",
                    va="center", color="#555")

    save_fig(fig, "SI_Fig6_gold_standard", log=log)
