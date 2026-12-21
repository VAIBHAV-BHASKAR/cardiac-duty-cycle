# Cardiac Duty Cycle — Independent Python Reproduction

**Independent Python reproduction** of the baseline subject-level analyses and figures from:

> Froese, T., Bhaskar, V., & Fossion, R. (2026). The cardiac duty cycle remains near an optimal ratio (1/*e*) in healthy aging. Manuscript under review.

This repository verifies the seven core subject-level statistical analyses and baseline figures in Python (NumPy, SciPy, pandas, Matplotlib), independent of the primary MATLAB and extended Python comparator/longitudinal repository ([tom-froese/cdc-ecg-analysis](https://github.com/tom-froese/cdc-ecg-analysis)).

[![Python](https://img.shields.io/badge/Python-3.10+-blue)](https://python.org)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Zenodo Data](https://img.shields.io/badge/Data-Zenodo-blue)](https://doi.org/10.5281/zenodo.19246122)

---

## How to reproduce

1. Clone this repository:

   ```bash
   git clone https://github.com/VAIBHAV-BHASKAR/cardiac-duty-cycle.git
   cd cardiac-duty-cycle
   ```

2. Install dependencies:

   ```bash
   pip install -r requirements.txt
   ```

3. Run the reproduction:

   ```bash
   python reproduce_paper.py
   ```

   On first run, the script automatically downloads the large CSV files (~460 MB) from Zenodo (`10.5281/zenodo.19246122`). Three small CSVs (LUDB, QTDB, PTB) are included in the repository.

All results appear in `results/` and figures in `results/figures/` (PNG + PDF).

---

## What this reproduces

### Core subject-level statistical analyses (7)

| # | Analysis | Key result |
|---|----------|------------|
| 1 | Gold standard (LUDB + QTDB) | Healthy CDC mode near 1/*e*; pathological shifted upward |
| 2 | Large-scale (Fantasia, AA, PTB, PTB-XL) | CDC stable with age in healthy controls |
| 3 | Five-database pool: group-specific OLS age slopes, within-group Age × Sex tests | Healthy slope flat; non-pathological and pathological ECG slopes rising |
| 4 | CDC vs heart rate | Healthy CDC–heart-rate regression crosses 1/*e* near 66 bpm |
| 5 | CODE-15% standalone | Non-pathological vs pathological ECG CDC distributions diverge |
| 6 | Age-stratified mortality | T3/T1 mortality fold ~2× across adult age decades |
| 7 | Survival curves | Kaplan–Meier separation by CDC-deviation tertile |

### Baseline figures (9)

| Figure | Description |
|--------|-------------|
| Fig 1 | CDC aging trajectories (healthy vs pathological) |
| Fig 2 | Age-stratified mortality by CDC-deviation tertile |
| SI Fig 1 | Sex-stratified CDC aging |
| SI Fig 2 | CDC vs heart rate + mortality within heart-rate strata |
| SI Fig 3 | RT and RR intervals across age |
| SI Fig 4 | Kaplan–Meier survival curves (overall, F, M) |
| SI Fig 6 | Manually annotated distributions (LUDB + QTDB) |
| SI Fig 7 | Large-scale distributions (4 databases) |
| SI Fig 8 | CODE-15% distributions + age trends |

*(Extended rate-corrected comparator analyses [QTc, JTc, QT/RR, JT/RR], profile-likelihood calibration, and 345,779-exam longitudinal within-individual analyses are provided in [tom-froese/cdc-ecg-analysis](https://github.com/tom-froese/cdc-ecg-analysis).)*

---

## Folder structure

```text
cardiac-duty-cycle/
├── reproduce_paper.py          ← one-command reproduction
├── code/
│   ├── config.py               ← paths, constants, colour palette
│   ├── data_loader.py          ← quality filters, aggregation, bootstrap mode
│   ├── analyses/               ← 7 analysis modules
│   │   ├── gold_standard.py
│   │   ├── large_scale.py
│   │   ├── hierarchical.py
│   │   ├── cdc_vs_hr.py
│   │   ├── code15.py
│   │   ├── mortality.py
│   │   └── survival.py
│   └── figures/                ← 9 figure modules
│       ├── fig1_aging.py
│       ├── fig2_mortality.py
│       ├── si_fig1_sex.py
│       ├── si_fig2_hr.py
│       ├── si_fig3_systole.py
│       ├── si_fig4_km.py
│       ├── si_fig6_gold.py
│       ├── si_fig7_large.py
│       └── si_fig8_code15.py
├── data/
│   └── preprocessed/           ← beat-level CSVs (small ones committed, large from Zenodo)
├── results/                    ← generated outputs (gitignored)
├── requirements.txt
└── LICENSE
```

---

## Data

All analyses use the preprocessed beat-level CSVs from:

> Froese, T. (2026). CDC Analysis — Preprocessed Beat & Fiducial ECG Data (Version v3) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.19246122

Seven databases, ~250,000 subjects, unified 14-column format (one row per beat). Quality filters are applied at analysis time, not at export — matching the MATLAB pipeline exactly.

---

## Relationship to the primary repository

This is an **independent Python reimplementation** of the core subject-level pipeline, developed separately from [tom-froese/cdc-ecg-analysis](https://github.com/tom-froese/cdc-ecg-analysis) to provide cross-language verification of the baseline results from the same preprocessed data and quality filters.

---

## Citation

If you use this code, please cite both the paper and the data:

> Froese, T., Bhaskar, V., & Fossion, R. (2026). The cardiac duty cycle remains near an optimal ratio (1/*e*) in healthy aging. Manuscript under review.

> Froese, T. (2026). CDC Analysis — Preprocessed Beat & Fiducial ECG Data (Version v3) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.19246122

---

## License

[MIT](LICENSE) — Vaibhav Bhaskar, 2026

---

## Author

Vaibhav Bhaskar — KIIT University / OIST
