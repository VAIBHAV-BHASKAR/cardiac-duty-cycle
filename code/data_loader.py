"""Data loading, quality filtering, and subject-level aggregation.

Replicates the MATLAB utilities:
  - apply_quality_filters.m
  - build_beats_table.m / subject-level median aggregation
"""

import hashlib
import os
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

from .config import (
    DATA_DIR, EXPECTED_MD5, ONE_OVER_E,
    RR_MIN, RR_MAX, RT_MIN, RT_MAX, CDC_MIN, CDC_MAX,
    MIN_BEATS_PER_SUBJECT, N_BOOT_PATIENTS,
    ZENODO_API_URL, ZENODO_CSVS,
)


# ------------------------------------------------------------------
# Data integrity
# ------------------------------------------------------------------

def md5_file(path):
    """Compute MD5 hex digest of a file."""
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_data_integrity(log=print):
    """Check MD5 checksums of all preprocessed CSVs. Returns True if all pass."""
    all_ok = True
    for fname, expected in EXPECTED_MD5.items():
        path = DATA_DIR / fname
        if not path.exists():
            log(f"  MISSING: {fname}")
            all_ok = False
            continue
        actual = md5_file(path)
        ok = actual == expected
        log(f"  [{'PASS' if ok else 'FAIL'}] {fname}")
        if not ok:
            log(f"    expected {expected}, got {actual}")
            all_ok = False
    return all_ok


def _latest_zenodo_files(log=print):
    """Resolve the concept record to the latest version and map file name -> download URL."""
    import json
    import urllib.request

    req = urllib.request.Request(ZENODO_API_URL, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as resp:   # follows the redirect to the latest version
        record = json.load(resp)
    version = record.get("metadata", {}).get("version", "?")
    log(f"  Zenodo record {record.get('id')} (version {version})")
    links = {}
    for f in record.get("files", []):
        url = f.get("links", {}).get("self") or f.get("links", {}).get("content")
        if url:
            links[f["key"]] = url
    return links


DOWNLOAD_ATTEMPTS = 3


def download_missing_csvs(log=print):
    """Download missing baseline CSVs from the latest Zenodo version, then check MD5."""
    import shutil
    import urllib.request

    missing = sorted(f for f in ZENODO_CSVS if not (DATA_DIR / f).exists())
    if not missing:
        log("  All Zenodo CSVs already present.")
        return True

    log(f"  {len(missing)} file(s) missing — downloading from Zenodo...")
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    try:
        links = _latest_zenodo_files(log=log)
    except Exception as e:
        log(f"    FAILED to query {ZENODO_API_URL}: {e}")
        return False

    ok = True
    for fname in missing:
        url = links.get(fname)
        if url is None:
            log(f"    FAILED: {fname} is not listed in the latest Zenodo record")
            ok = False
            continue
        dest = DATA_DIR / fname
        tmp = dest.with_name(dest.name + ".part")
        # urllib does not raise when a server closes the connection early, so a
        # short transfer is only caught by the MD5. Check it before the file is
        # put in place, and retry: a damaged file must never look "present".
        for attempt in range(1, DOWNLOAD_ATTEMPTS + 1):
            log(f"    Downloading {fname}..." if attempt == 1 else
                f"    Retrying {fname} (attempt {attempt}/{DOWNLOAD_ATTEMPTS})...")
            try:
                with urllib.request.urlopen(url, timeout=120) as resp, open(tmp, "wb") as out:
                    shutil.copyfileobj(resp, out, length=1 << 20)
                if md5_file(tmp) == EXPECTED_MD5[fname]:
                    tmp.replace(dest)
                    log(f"    OK ({dest.stat().st_size / 1e6:.1f} MB, MD5 verified)")
                    break
                log(f"    MD5 mismatch after {tmp.stat().st_size:,} bytes (incomplete transfer)")
            except Exception as e:
                log(f"    Download error: {e}")
            if tmp.exists():
                tmp.unlink()
        else:
            log(f"    FAILED: {fname} did not arrive intact in {DOWNLOAD_ATTEMPTS} attempts")
            ok = False
    return ok


# ------------------------------------------------------------------
# Loading
# ------------------------------------------------------------------

def load_beats(filename):
    """Load a beats CSV and coerce numeric columns."""
    path = DATA_DIR / filename
    df = pd.read_csv(path, low_memory=False)
    for col in ("r_sample", "t_end_sample", "next_r_sample", "fs", "age", "beat_idx"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    # PTB-XL encodes ages >= 90 as 300; recode to 90 (matches manuscript Methods)
    if "age" in df.columns:
        df.loc[df["age"] >= 300, "age"] = 90
    return df


# ------------------------------------------------------------------
# Quality filtering (replicates apply_quality_filters.m)
# ------------------------------------------------------------------

def apply_quality_filters(df, *, cdc_min=CDC_MIN, cdc_max=CDC_MAX,
                          min_beats=MIN_BEATS_PER_SUBJECT, reject_beats=True,
                          verbose=True, log=print):
    """Apply beat-level and subject-level quality filters.

    Defaults reproduce the cross-sectional bounds of Table 1
    (0.3 < RR < 3.0 s, 0.15 < RT < 0.60 s, RT < RR, 0.2 < CDC < 0.6, >= 2 beats).

    cdc_min, cdc_max : ratio bounds (0, 1 in the mortality pipeline).
    min_beats        : minimum valid beats per subject (1 for the CODE-15%
                       distribution and mortality cohorts).
    reject_beats     : False for Tier-1 manual annotations (LUDB, QTDB), which
                       undergo no post-hoc beat rejection; RR, RT and CDC are
                       still computed for every exported beat.

    Returns a filtered DataFrame with added RR, RT, CDC, HR columns.
    """
    fs = df["fs"].values
    rr = (df["next_r_sample"].values - df["r_sample"].values) / fs
    rt = (df["t_end_sample"].values - df["r_sample"].values) / fs
    cdc = rt / rr

    if reject_beats:
        mask = (
            (rr > 0) & (rt > 0) & (rt < rr)
            & (rr > RR_MIN) & (rr < RR_MAX)
            & (rt > RT_MIN) & (rt < RT_MAX)
            & (cdc > cdc_min) & (cdc < cdc_max)
        )
    else:
        mask = np.isfinite(cdc)

    n_total = len(df)
    n_valid = int(mask.sum())

    if verbose:
        rule = "no post-hoc rejection (Tier-1 manual)" if not reject_beats else \
            f"{cdc_min:g} < CDC < {cdc_max:g}"
        log(f"  Quality filter [{rule}]: {n_valid}/{n_total} beats pass "
            f"({100 * n_valid / n_total:.1f}%)")

    out = df[mask].copy()
    out["RR"] = rr[mask]
    out["RT"] = rt[mask]
    out["CDC"] = cdc[mask]
    out["HR"] = 60.0 / rr[mask]

    # Subject-level filter
    if min_beats > 0 and "unique_subject_id" in out.columns:
        counts = out.groupby("unique_subject_id").size()
        valid_subj = counts[counts >= min_beats].index
        n_excl = len(counts) - len(valid_subj)
        if verbose and n_excl > 0:
            log(f"    Subjects with <{min_beats} valid beats: "
                f"{n_excl}/{len(counts)} excluded")
        out = out[out["unique_subject_id"].isin(valid_subj)]

    return out


# ------------------------------------------------------------------
# Subject-level aggregation
# ------------------------------------------------------------------

def subject_level_aggregate(df):
    """Aggregate beat-level data to one row per subject (median CDC, etc.)."""
    agg = df.groupby("unique_subject_id").agg(
        CDC_median=("CDC", "median"),
        HR_median=("RR", lambda x: 60.0 / np.median(x)),
        RR_median=("RR", "median"),
        RT_median=("RT", "median"),
        n_beats=("CDC", "count"),
        age=("age", "first"),
        sex=("sex", "first"),
        group=("group", "first"),
        source_database=("source_database", "first"),
        record_id=("record_id", "first"),
    ).reset_index()
    agg["DCDC"] = agg["CDC_median"] - ONE_OVER_E
    agg["CDC_dev"] = np.abs(agg["DCDC"])
    agg["RT_ms"] = agg["RT_median"] * 1000
    agg["RR_ms"] = agg["RR_median"] * 1000
    # Estimated electrical diastole = RR(1 - CDC) from the subject medians
    # (Methods 4(b)); not RR_median - RT_median, since the median of the
    # ratio is taken separately from the medians of RT and RR.
    agg["diastole_ms"] = agg["RR_median"] * (1 - agg["CDC_median"]) * 1000
    return agg


# ------------------------------------------------------------------
# Mode estimation (same estimator as the primary Python analysis)
# ------------------------------------------------------------------

_MODE_CACHE = {}
# Groups larger than this use binned density evaluation for the bootstrap draws.
# Set the environment variable CDC_EXACT_KDE=1 to evaluate every draw exactly
# (adds about 2.5 hours for the two CODE-15% groups).
BINNED_ABOVE = float("inf") if os.environ.get("CDC_EXACT_KDE") == "1" else 20_000
N_BINS = 8192
N_CHECK = 5             # draws re-evaluated exactly to confirm the binned modes


def _scott_kde_on_grid(x, grid):
    """scipy gaussian_kde (Scott bandwidth) evaluated on grid."""
    return gaussian_kde(x)(grid)


def _binned_kde_on_grid(counts, x, k, frac, centres, grid):
    """Gaussian KDE of a resample given as counts over the original values,
    with Scott bandwidth as in gaussian_kde, evaluated by linear binning of the
    resample onto `centres` (Wand & Jones 1995).  Scale factors are dropped:
    only the argmax over `grid` is used."""
    n = counts.sum()
    mean = (counts * x).sum() / n
    sd = np.sqrt((counts * (x - mean) ** 2).sum() / (n - 1))
    h = sd * n ** (-0.2)
    w = (np.bincount(k, weights=counts * (1 - frac), minlength=len(centres))
         + np.bincount(np.minimum(k + 1, len(centres) - 1), weights=counts * frac,
                       minlength=len(centres)))
    keep = w > 0
    z = (grid[:, None] - centres[keep][None, :]) / h
    return np.exp(-0.5 * z * z) @ w[keep]


def bootstrap_mode(data, n_boot=N_BOOT_PATIENTS, seed=42, log=None):
    """KDE mode with a percentile-bootstrap 95 % CI.

    Same estimator as kde_mode_bootstrap() in the primary Python analysis
    (tom-froese/cdc-ecg-analysis, code/analysis/run_r1_revisions.py):
      - mode: scipy gaussian_kde (Scott bandwidth) on 300 points over [min, max];
      - each bootstrap draw takes n participants with replacement from all n,
        with numpy default_rng(seed) reset for every group;
      - each draw's mode is read on one fixed 200-point grid over the original
        [min, max]; CI = 2.5th and 97.5th percentiles of the draws.
    Use n_boot = N_BOOT_HC (5,000) for healthy controls and N_BOOT_PATIENTS
    (2,000) for clinical groups.  MATLAB bootstrap_mode.m uses ksdensity,
    whose bandwidth is based on the median absolute deviation, so the ESM
    figures drawn in MATLAB can differ in the third decimal (e.g. LUDB healthy
    controls 0.3537 here vs 0.352 in ESM Figure S6, same subject medians).

    Groups above BINNED_ABOVE participants (only the CODE-15% distribution
    groups, ~100,000 each) still resample all participants with the same
    draws, but evaluate each draw's density by linear binning on N_BINS bins;
    exact evaluation would take over an hour per group.  N_CHECK draws are
    re-evaluated exactly and the agreement is logged.  The point mode is
    always exact.  Results are cached, so a figure re-using an analysis group
    costs nothing.
    """
    x = np.asarray(data, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < 5:
        return np.nan, (np.nan, np.nan)
    key = (hashlib.sha1(x.tobytes()).hexdigest(), int(n_boot), int(seed))
    if key in _MODE_CACHE:
        return _MODE_CACHE[key]

    grid = np.linspace(x.min(), x.max(), 300)
    mode_est = float(grid[int(np.argmax(_scott_kde_on_grid(x, grid)))])

    rng = np.random.default_rng(seed)
    n = len(x)
    grid_b = np.linspace(x.min(), x.max(), 200)
    binned = n > BINNED_ABOVE
    if binned:
        centres = np.linspace(x.min(), x.max(), N_BINS)
        pos = (x - centres[0]) / (centres[1] - centres[0])
        k = np.minimum(np.floor(pos).astype(int), N_BINS - 2)
        frac = pos - k
        agree = 0
    boot_modes = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        if binned:
            counts = np.bincount(idx, minlength=n).astype(float)
            j = int(np.argmax(_binned_kde_on_grid(counts, x, k, frac, centres, grid_b)))
            if b < N_CHECK:
                agree += j == int(np.argmax(_scott_kde_on_grid(x[idx], grid_b)))
            boot_modes[b] = float(grid_b[j])
            continue
        samp = x[idx]
        if np.std(samp) < 1e-12:
            boot_modes[b] = float(samp[0])
        else:
            boot_modes[b] = float(grid_b[int(np.argmax(_scott_kde_on_grid(samp, grid_b)))])
    lo, hi = np.percentile(boot_modes, [2.5, 97.5])
    if binned and log is not None:
        log(f"    (n = {n:,}: {n_boot:,} draws resampling all participants; draw densities "
            f"approximated by linear binning on {N_BINS:,} bins; exact KDE gave the same "
            f"mode in {agree}/{N_CHECK} checked draws)")
    _MODE_CACHE[key] = (mode_est, (float(lo), float(hi)))
    return _MODE_CACHE[key]


# ------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------

def stars(p):
    """Significance stars."""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"
