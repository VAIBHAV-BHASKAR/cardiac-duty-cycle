"""Analysis 4: CDC vs resting heart rate in healthy controls.

Regresses CDC on heart rate (CDC ~ HR, as in the manuscript section 2(b) and
Figure S2a) and solves for the empirical operating heart rate at which the
fitted line crosses CDC = 1/e: HR* = (1/e - intercept) / slope.  The 95 % CI
is a percentile bootstrap over subjects (B = 5,000).
"""

import numpy as np
from scipy import stats

from ..data_loader import stars
from ..config import ONE_OVER_E


def crossing_hr(hr, cdc):
    """HR at which the OLS line CDC = a + b*HR equals 1/e."""
    slope, intercept = np.polyfit(hr, cdc, 1)
    return (ONE_OVER_E - intercept) / slope


def bootstrap_crossing(hr, cdc, n_boot=5000, seed=42):
    rng = np.random.default_rng(seed)
    hr = np.asarray(hr, float)
    cdc = np.asarray(cdc, float)
    boots = np.empty(n_boot)
    for b in range(n_boot):
        i = rng.integers(0, len(hr), len(hr))
        boots[b] = crossing_hr(hr[i], cdc[i])
    return float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


def run(pooled, log=print):
    hc = pooled[pooled["clinical_group"] == "HC"].copy()
    log(f"  Healthy controls: n={len(hc)}")

    valid = hc.dropna(subset=["HR_median", "CDC_median"])
    slope, intercept, r, p, se = stats.linregress(valid["HR_median"], valid["CDC_median"])
    log(f"  CDC ~ HR regression: slope={slope:.6f}/bpm, intercept={intercept:.4f}, "
        f"R²={r**2:.3f}, p={p:.2e} {stars(p)}")

    hr_star = (ONE_OVER_E - intercept) / slope
    ci = bootstrap_crossing(valid["HR_median"], valid["CDC_median"])
    log(f"  Fitted line crosses CDC = 1/e at HR = {hr_star:.1f} bpm "
        f"(95% bootstrap CI {ci[0]:.1f}–{ci[1]:.1f}, B = 5,000)")

    return dict(slope=slope, intercept=intercept, r=r, r2=r ** 2,
                crossing_hr=hr_star, crossing_ci=ci, healthy=valid)
