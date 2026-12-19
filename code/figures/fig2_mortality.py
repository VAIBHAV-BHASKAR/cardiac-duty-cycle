"""Figure 2a: All-cause mortality by third of |CDC - 1/e| within adult age bands.

Uses the CODE-15% mortality cohort (N = 214,176) restricted to adults
(>= 18 y; N = 210,719, 7,142 deaths) and the age bands 18-39, 40-49, ...,
70-79, 80+.  Bars show percentages with 95% Wald confidence intervals; labels
give the farthest/nearest mortality ratio.  (Figure 2b, the adjusted spline,
is part of the extended analyses in tom-froese/cdc-ecg-analysis.)
"""

import numpy as np

from ..config import C_T1, C_T2, C_T3
from ._helpers import save_fig, new_figure


def plot(merged, band_results, log=print):
    log("  Plotting Fig 2 — Age-stratified mortality...")

    bands = list(band_results)
    fig, ax = new_figure(figsize=(4.7, 3.5))
    ax = ax[0]

    x = np.arange(len(bands))
    width = 0.25
    tertiles = [("Nearest third to 1/$e$", "t1", C_T1),
                ("Middle third", "t2", C_T2),
                ("Farthest third from 1/$e$", "t3", C_T3)]

    for i, (label, key, color) in enumerate(tertiles):
        vals, errs = [], []
        for b in bands:
            r = band_results[b]
            p = r[f"mort_{key}"] / 100
            n = r[f"n_{key}"]
            vals.append(100 * p)
            errs.append(100 * 1.96 * np.sqrt(p * (1 - p) / n) if n > 0 else 0)
        ax.bar(x + i * width, vals, width, yerr=errs, label=label, color=color,
               capsize=2, edgecolor="white", linewidth=0.5, error_kw={"linewidth": 0.8})

    for j, b in enumerate(bands):
        r = band_results[b]
        p3 = r["mort_t3"] / 100
        top = 100 * (p3 + 1.96 * np.sqrt(p3 * (1 - p3) / r["n_t3"]))
        ax.text(j + width, top + 0.3, f"{r['fold']:.1f}×\nn={r['n']:,}", ha="center",
                va="bottom", fontsize=5.5, color="#555")

    n_total = sum(band_results[b]["n"] for b in bands)
    ax.set_xlabel(f"Age (years), {n_total:,} adults", fontsize=9)
    ax.set_ylabel("All-cause mortality (%)", fontsize=9)
    ax.set_xticks(x + width)
    ax.set_xticklabels(bands, fontsize=8)
    ax.legend(fontsize=7, loc="upper left")
    ax.tick_params(labelsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    save_fig(fig, "Fig2_mortality", log=log)
