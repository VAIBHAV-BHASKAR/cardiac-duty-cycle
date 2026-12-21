"""ESM Figure S2: CDC versus resting heart rate, and mortality within heart-rate strata.

(a) Healthy controls (n = 1,177, four databases).  OLS regression of CDC on
    heart rate (CDC ~ HR); the fitted line crosses CDC = 1/e at the empirical
    operating heart rate (manuscript: 66.3 bpm, 95% bootstrap CI 65.8-66.7).
    Blue circles are mean CDC in 5-bpm bins (45-100 bpm, >= 10 participants).
(b) CODE-15% patients whose ECG was read as non-pathological (mortality
    cohort, n = 91,672): mortality by third of |CDC - 1/e| within 5-bpm
    heart-rate strata between 60 and 80 bpm with >= 20 deaths per third.
"""

import numpy as np
import pandas as pd
from scipy import stats

from ..analyses.cdc_vs_hr import bootstrap_crossing
from ..analyses.mortality import cmh_test
from ..config import C_HC, C_T1, C_T2, C_T3, ONE_OVER_E
from ._helpers import save_fig, new_figure, data_limits


def plot(pooled, merged, log=print):
    log("  Plotting SI Fig 2 — CDC vs HR...")
    fig, axes = new_figure(1, 2, figsize=(7.6, 3.6))

    # Panel a: CDC ~ HR in healthy controls
    ax = axes[0]
    hc = pooled[pooled["hgroup"] == "HC"].dropna(subset=["HR_median", "CDC_median"])
    hr, cdc = hc["HR_median"].values, hc["CDC_median"].values
    ax.scatter(hr, cdc, s=2, alpha=0.25, color="#999999", rasterized=True)

    edges = np.arange(45, 101, 5)
    bins = pd.cut(hc["HR_median"], edges)
    g = hc.groupby(bins, observed=True)["CDC_median"]
    stat = pd.DataFrame({"mean": g.mean(), "sd": g.std(), "n": g.size()})
    stat = stat[stat["n"] >= 10]
    mids = np.array([iv.mid for iv in stat.index])
    ci = 1.96 * stat["sd"] / np.sqrt(stat["n"])
    ax.errorbar(mids, stat["mean"], yerr=ci, fmt="o", color=C_HC, markersize=3.5,
                capsize=2, linewidth=0.8, label="5-bpm bin mean (95% CI)")

    slope, intercept, r, p, se = stats.linregress(hr, cdc)
    # Full heart-rate range: no participant is hidden
    xlim = data_limits(hr, 10)
    x_line = np.linspace(*xlim, 100)
    ax.plot(x_line, intercept + slope * x_line, color="#9ecae1", linewidth=2,
            label=f"OLS, $R^2$ = {r ** 2:.3f}")
    hr_star = (ONE_OVER_E - intercept) / slope
    lo, hi = bootstrap_crossing(hr, cdc)
    ax.axhline(ONE_OVER_E, color="black", linestyle="--", linewidth=0.8, label="1/$e$")
    ax.plot(hr_star, ONE_OVER_E, marker="*", color="red", markersize=11, zorder=5,
            label=f"{hr_star:.1f} bpm [{lo:.1f}, {hi:.1f}]")
    log(f"    CDC = 1/e at {hr_star:.1f} bpm (95% bootstrap CI {lo:.1f}–{hi:.1f})")

    ax.set_xlabel("Resting heart rate (bpm)", fontsize=9)
    ax.set_ylabel("CDC (RT/RR)", fontsize=9)
    ax.set_title(f"(a) Healthy controls from 4 databases (n = {len(hc):,})",
                 fontsize=9, fontweight="bold", loc="left")
    ax.set_xlim(*xlim)
    ax.legend(fontsize=6, loc="upper left")
    ax.tick_params(labelsize=8)

    # Panel b: mortality by third of |CDC - 1/e| within 5-bpm HR strata (NPE)
    ax = axes[1]
    npe = merged[merged["normal_ecg"]].copy()
    npe["HR_median"] = 60.0 / npe["RR_median"]
    npe["HR_bin"] = np.floor(npe["HR_median"] / 5) * 5
    # Thirds of |CDC - 1/e| use cut-offs from the whole NPE cohort, so the same
    # deviation thresholds apply in every heart-rate stratum.
    q1, q2 = np.quantile(npe["CDC_dev"], [1 / 3, 2 / 3], method="hazen")
    npe["third"] = np.where(npe["CDC_dev"] <= q1, 0, np.where(npe["CDC_dev"] <= q2, 1, 2))
    thirds = [("Nearest third to 1/$e$", C_T1), ("Middle third", C_T2), ("Farthest third", C_T3)]

    shown, tables = [], []
    for lo_bpm in range(60, 80, 5):
        d = npe[npe["HR_bin"] == lo_bpm]
        if len(d) == 0:
            continue
        deaths = d.groupby("third")["death"].sum().reindex([0, 1, 2], fill_value=0)
        if (deaths < 20).any():
            continue
        shown.append((lo_bpm, d))
        far, near = d[d["third"] == 2]["death"], d[d["third"] == 0]["death"]
        tables.append(np.array([[far.sum(), len(far) - far.sum()],
                                [near.sum(), len(near) - near.sum()]], dtype=float))

    width = 0.25
    for i, (label, color) in enumerate(thirds):
        vals, errs = [], []
        for _, d in shown:
            t = d[d["third"] == i]["death"]
            pr = t.mean()
            vals.append(100 * pr)
            errs.append(100 * 1.96 * np.sqrt(pr * (1 - pr) / len(t)))
        ax.bar(np.arange(len(shown)) + i * width, vals, width, yerr=errs, label=label,
               color=color, capsize=2, edgecolor="white", linewidth=0.5,
               error_kw={"linewidth": 0.8})
    for j, (lo_bpm, d) in enumerate(shown):
        m = d.groupby("third")["death"].mean()
        ax.text(j + width, 100 * m[2] * 1.12 + 0.2, f"{m[2] / m[0]:.1f}×", ha="center",
                fontsize=6.5, color=C_T3)
    if tables:
        _, p_cmh = cmh_test(tables)
        ax.text(0.98, 0.95, "CMH p < 0.001" if p_cmh < 1e-3 else f"CMH p = {p_cmh:.3f}",
                transform=ax.transAxes, ha="right", va="top", fontsize=7)

    ax.set_xticks(np.arange(len(shown)) + width)
    ax.set_xticklabels([f"{lo}–{lo + 5}" for lo, _ in shown], fontsize=7)
    ax.set_xlabel("Resting heart rate stratum (bpm)", fontsize=9)
    ax.set_ylabel("All-cause mortality (%)", fontsize=9)
    ax.set_title(f"(b) Non-pathological ECG, CODE-15% (n = {len(npe):,})", fontsize=9,
                 fontweight="bold", loc="left")
    ax.legend(fontsize=6, loc="upper left")
    ax.tick_params(labelsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    save_fig(fig, "SI_Fig2_CDC_vs_HR", log=log)
