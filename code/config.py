"""Central configuration for the cardiac-duty-cycle reproduction."""

from pathlib import Path
import numpy as np

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data" / "preprocessed"
RESULTS_DIR = ROOT / "results"
FIGURES_DIR = RESULTS_DIR / "figures"

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------
ONE_OVER_E = 1.0 / np.e  # 0.36787944...

# ---------------------------------------------------------------------------
# Quality-filter defaults (match MATLAB apply_quality_filters.m exactly)
# ---------------------------------------------------------------------------
RR_MIN = 0.3    # seconds  (200 bpm)
RR_MAX = 3.0    # seconds  (20 bpm)
RT_MIN = 0.15   # seconds
RT_MAX = 0.6    # seconds
CDC_MIN = 0.2
CDC_MAX = 0.6
MIN_BEATS_PER_SUBJECT = 2

# Mortality pipeline: relaxed ratio bounds so extreme duty cycles are not
# truncated (Table 1; Methods 4(b)).  RR/RT bounds are unchanged.
CDC_MIN_MORTALITY = 0.0
CDC_MAX_MORTALITY = 1.0

# Tier-1 databases with manual expert R-peak and T-end annotations undergo no
# post-hoc beat rejection (Table 1 footnote; Methods 4(b)).
TIER1_MANUAL = {"LUDB", "QTDB"}

# Bootstrap draws for KDE-mode confidence intervals, as in the primary Python
# analysis (kde_mode_bootstrap in tom-froese/cdc-ecg-analysis): 5,000 for
# healthy-control groups and 2,000 for each clinical (patient) group.
N_BOOT_HC = 5000
N_BOOT_PATIENTS = 2000

# ---------------------------------------------------------------------------
# MD5 checksums of the eight baseline CSVs (concept DOI 10.5281/zenodo.19246122).
# These eight files are byte-identical in every version up to v3; v3 adds three
# extension files that this baseline reproduction does not use.
# ---------------------------------------------------------------------------
EXPECTED_MD5 = {
    "ludb_beats.csv":              "d50dae990e5a0ff311c124db15658f88",
    "qtdb_beats.csv":              "86e02d7eaaea5e102da056b7502a77cd",
    "ptb_beats.csv":               "079763962f299196ac478d853b9cdf4b",
    "ptbxl_beats.csv":             "6966af4646266d7c1951c925a23f2823",
    "fantasia_beats.csv":          "c3096c7fc4524bb322ee3b330b4cb304",
    "autonomic_aging_beats.csv":   "b80795d3adbb329f36a6773a5b316290",
    "code15_beats.csv":            "20b17df8d87b5512c0257d37a202fc97",
    "code15_exams.csv":            "0107516d3f63864498fb77d15799cc95",
}

# Files small enough to commit to git (< 1 MB each)
COMMITTED_CSVS = {"ludb_beats.csv", "qtdb_beats.csv", "ptb_beats.csv"}

# Files that must be downloaded from Zenodo
ZENODO_CSVS = set(EXPECTED_MD5) - COMMITTED_CSVS

# Concept DOI/record always resolves to the latest published version.
# File downloads go through the REST API: /api/records/<concept id> redirects
# to the latest version's JSON record, which lists each file's download link.
# (/records/<concept id>/files/<name> is not resolved for a concept ID and
# returns HTTP 404.)
ZENODO_CONCEPT_DOI = "10.5281/zenodo.19246122"
ZENODO_CONCEPT_ID  = "19246122"
ZENODO_API_URL     = f"https://zenodo.org/api/records/{ZENODO_CONCEPT_ID}"
# Back-compat aliases (old names kept so external scripts don't break)
ZENODO_DOI       = ZENODO_CONCEPT_DOI
ZENODO_RECORD_ID = ZENODO_CONCEPT_ID

# ---------------------------------------------------------------------------
# Colour palette — matches the MATLAB publication figures
# Group naming used in the manuscript:
#   HC  = Healthy Controls (verified volunteers)
#   NPE = Patients (non-pathological ECG)         [renamed from "Clinically Normal"]
#   PE  = Patients (pathological ECG findings)    [renamed from "Pathological"]
# ---------------------------------------------------------------------------
C_HC   = "#2166ac"   # blue    — Healthy Controls (HC)
C_NPE  = "#4dac26"   # green   — Patients (non-pathological ECG) (NPE)
C_PE   = "#d6604d"   # red     — Patients (pathological ECG findings) (PE)
C_SD   = "#b2182b"   # crimson — Patients (sudden death) (QTDB only)
C_T1   = "#4dac26"   # green   — Near 1/e
C_T2   = "#f4a582"   # amber   — Moderate deviation
C_T3   = "#d6604d"   # red     — Far from 1/e

# Back-compat aliases (kept so any external script using the old names works)
C_CN   = C_NPE
C_PATH = C_PE

# Human-readable group labels for figure legends
GROUP_LABEL_FULL = {
    "HC":  "Healthy controls",
    "NPE": "Patients (non-pathological ECG)",
    "PE":  "Patients (pathological ECG findings)",
    "SD":  "Patients (sudden death)",
}
GROUP_LABEL_SHORT = {"HC": "HC", "NPE": "NPE", "PE": "PE"}
