# MH370 Zero Western Australia Debris Negative-Evidence Audit (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25166355.svg)](https://doi.org/10.5281/zenodo.25166355)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

> **AI-Assistance & Peer-Review Disclosure:** Directed by Ricardo Pinho (`ORCID: 0009-0006-2744-2599`); analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1 & R2) were performed by AI agents; all headline numbers were reproduced bit-for-bit from an isolated fresh clone (`8/8` pytest passing with raw data; `7 passed / 1 skipped` without raw data). **Not externally peer-reviewed.**

## Overview

A common argument in MH370 drift discussions is that **zero confirmed MH370 debris has been found on Western Australian (WA) beaches** ($k_{\rm WA} = 0$), despite $k_{\rm WIO} = 18$ confirmed, almost-certain, or highly-likely recoveries in the Western Indian Ocean (WIO). This repository provides a strictly pre-registered (`FREEZE.md`), blinded, reproducible test of whether $k_{\rm WA} = 0$ is statistically strong negative evidence ($BF < 0.10$) against specific 7th-arc crash latitudes $\phi \in [20^\circ\text{S}, 40^\circ\text{S}]$, once WA-vs-WIO beach-search effort uncertainty ($R_{\rm eff} = \eta_{\rm WA}/\eta_{\rm WIO}$) and unknown floating debris count ($N_{\rm float}$) are properly marginalized.

Three independent models were frozen and calibrated across **4,000 blind pre-unblinding null, injection, permutation, and overdispersion stress trials** (`results/null_suite.json`) before any real MH370 Bayes factor was computed:

1. **Model A (Empirical NOAA GDP Drifters, 2005–2024 — Winning Primary Model):** `1,894` real 7th-arc crossings from `526` unique NOAA Global Drifter Program (GDP) drifters (`434` unique drifters in strictly disjoint `1.0°` bins), tracked forward up to 3 years for first coastal arrival in WA vs WIO, with zero ocean-model discretization artifacts.
2. **Model B (Physical SODA 2014–2015 + ASCAT 2014–2016 + GDP Eddy Ensemble — Sensitivity Bound):** RK2 forward Lagrangian ensemble (`22,000` particles across 11 latitudes, 3-year integration). Demoted to a sensitivity bound during model selection because an absorbing `0.5°` coastal buffer without Leeuwin Current alongshore escape and isotropic AR(1) eddy diffusion over-predicts WA beaching by $3\times\text{–}5\times$ in `28°S–36°S`.
3. **Model C (Hierarchical Bayesian Zero-WA-Finds Evidence Model):** Exact conditional Binomial and Beta-Binomial ($\kappa = 10$) likelihood for $k_{\rm WA} = 0$ given $K = k_{\rm WA} + k_{\rm WIO}$, marginalizing Dirichlet uncertainty in $(p_{\rm WA}, p_{\rm WIO})$ and relative beach-search efficiency $R_{\rm eff} \sim \text{LogNormal}(0, 0.97)$ (95% CI `[0.15, 6.7]`).

---

## Key Verified Findings (R2 `VERDICT: ACCEPT`, Commit `720b6cb5`)

- **Core Corridor (`20°S–36°S`): NOT Strong Negative Evidence (`BF = 0.44–1.00`).** Real NOAA GDP drifter WA beaching probabilities are only **`2.7%–5.3%`** ($\rho = p_{\rm WA}/p_{\rm WIO} = 0.084\text{–}0.181$). Zero WA debris does **not** exclude any latitude from `20°S` to `36°S` (including the core ATSB/CSIRO search corridor), both in the frozen `±2.0°` boxes (`BF = 0.44–1.00`) and in strictly disjoint `1.0°` boxes (`BF = 0.43–1.00`).
- **Far-Southern Flank (`40°S`): Strong Negative Evidence (`BF = 0.0493 ± 0.0005` converged / `0.0510` frozen).** South of `36°S`, real GDP drifters enter the eastward-flowing South Indian Ocean Current and WA beaching jumps to **`12.0%`** (`32/270`, $\rho = 0.730$). Frozen `-log10(BF) = 1.2927` exceeds both the 11-bin crossing-level permutation null `p95 = 1.0089` and the drifter-level permutation null `p95 = 1.0158`. Strong exclusion at `-40°S` survives:
  - Strictly disjoint `1.0°` latitude bins (`434` unique drifters): **`BF = 0.0799 < 0.10`** (`-log10(BF) = 1.0973 > p95 = 1.0161`)
  - Terminal-fix-only beaching: **`BF = 0.0275`**
  - Undrogued-only drifters (~1% windage): **`BF = 0.0582`**
  - Coastal buffer widths `0.25°` (`0.0354`) and `1.0°` (`0.0486`), `±1.0°` longitude shifts (`0.0391–0.0544`), and any fixed $R_{\rm eff} \ge 0.25$.
- **Disclosed Caveats (see `GRIEF.md` & `REFEREE_R2.md`):**
  - **Overdispersion ($\kappa = 10$ Beta-Binomial):** High-precision CRN (`n_mc = 200,000` × 5 seeds) yields **`BF(-40°S) = 0.1031 ± 0.0007`** (borderline moderate, strictly `> 0.10`).
  - **`-38°S` is overlap-dependent:** Overlapping `±2.0°` boxes give `BF(-38°S) = 0.1853` (`14/15` WA-hitting drifters shared with `-40°S`); strictly disjoint `1.0°` boxes drop `-38°S` to **inconclusive (`BF = 0.3888`)**.
  - **Debris-count threshold:** Strong exclusion of `-40°S` requires $k_{\rm WIO} = 18$; using only the `3` strictly serial-number-confirmed pieces yields `BF(-40°S) = 0.340` (inconclusive).

| 7th-Arc Lat | Lon (°E) | Model A $N_{\rm pass}$ | Model A $n_{\rm WA}/n_{\rm WIO}$ | Model A $\rho$ | **Model C on A $BF$ (Frozen)** | Model C on A $BF$ (Disjoint `1°`) | Model B $\rho$ (Physical) | Model C on B $BF$ (Frozen) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-20.0°` | `105.40` | 115 | `5 / 35` | `0.155` | `0.5901` | `0.9357` | `0.082` | `0.9269` |
| `-22.0°` | `104.41` | 122 | `4 / 35` | `0.127` | `0.7347` | `0.7259` | `0.074` | `1.0000` |
| `-24.0°` | `103.28` | 167 | `4 / 53` | `0.084` | `1.0000` | `0.8816` | `0.129` | `0.5941` |
| `-26.0°` | `102.00` | 177 | `7 / 50` | `0.149` | `0.5898` | `0.5225` | `0.179` | `0.4228` |
| `-28.0°` | `100.54` | 178 | `9 / 52` | `0.181` | `0.4443` | `0.6228` | `0.321` | `0.1942` |
| `-30.0°` | `98.87` | 178 | `7 / 50` | `0.149` | `0.5768` | `0.4348` | `0.379` | `0.1479` |
| `-32.0°` | `96.95` | 167 | `4 / 50` | `0.089` | `0.9631` | `0.8644` | `0.371` | `0.1532` |
| `-34.0°` | `94.70` | 159 | `4 / 41` | `0.108` | `0.7994` | `1.0000` | `0.395` | `0.1412` |
| `-36.0°` | `92.04` | 169 | `7 / 42` | `0.177` | `0.5024` | `0.7260` | `0.495` | `0.0913` |
| `-38.0°` | `88.81` | 192 | `15 / 43` | `0.356` | `0.1853` (overlap-dep.) | `0.3888` (Inconcl.) | `0.446` | `0.1236` |
| `-40.0°` | `84.70` | 270 | `32 / 44` | `0.730` | **`0.0510`** (**Strong**; conv. `0.0493`) | **`0.0799`** (**Strong**) | `0.411` | `0.1216` |

---

## Repository Structure

- `FREEZE.md` — Pre-registration frozen strictly prior to unblinding (`5d12432c`, verified unaltered).
- `ASSUMPTIONS.md` — Explicit physical, statistical, and observational assumptions.
- `GRIEF.md` — Adversarial self-critique covering Model A vs B divergence, 2005–2024 vs 2014–2016 forcing, $k_{\rm WIO}$ threshold sensitivity, $R_{\rm eff}$ floor, drogued vs undrogued drifters, multi-bin overlap, Beta-Binomial MC convergence, and coastal-buffer sensitivity.
- `REFEREE_R1.md` & `REFEREE_R2.md` — Independent blind `CLEAN_ROOM` referee reports (R2 `VERDICT: ACCEPT`, bit-for-bit fresh-clone reproducibility verified).
- `STATUS.md` — Summary of pre-unblinding null calibration, unblinded results, and post-R1 checks.
- `LAUNCH_FACTS.md` — Canonical verified numbers, SHA-256 checksums, and social embargo notice.
- `src/` — Geometry (`geometry.py`), beach-effort prior (`effort_model.py`), Model A (`model_a_gdp.py`), Model B (`model_b_physical.py`), Model C (`model_c_bayes.py`), 4,000-trial null suite (`run_nulls.py`), unblinding runner (`run_unblind.py`), and post-R1 sensitivity checks (`run_r1_checks.py`).
- `tests/test_pipeline.py` — 8 permanent pytest regression tests (7 run without raw data; 1 raw-data landmark test skips cleanly when `data/` is absent and passes when the public NOAA GDP / SODA / ASCAT files are present).
- `results/` — Committed JSON outputs (`null_suite.json`, `unblind_results.json`, `r1_checks.json`).

---

## Quick Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy netCDF4 pytest
pytest -v
```

Raw oceanographic files (> 5 MB: NOAA GDP `gdp_tracks_io_2005_2024.npz`, `gdp_monthlymeans.nc`, `gdp_variance.nc`, SODA `soda_surface_2014_2015.nc`, ASCAT `ascat_wind_2014_2016.nc`) are omitted from git; place them in `data/` to re-execute `python -m src.run_nulls`, `python -m src.run_unblind`, and `python -m src.run_r1_checks` bit-for-bit.

---

## Citation

See `CITATION.cff` or cite as:

> Pinho, R. (2026). *Pre-Registered Hierarchical Bayesian Audit of Zero MH370 Debris in Western Australia Using Real NOAA GDP Drifters (2005–2024)* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25166355 (Concept DOI: `10.5281/zenodo.25166354`)

## License

Licensed under [CC-BY-4.0](LICENSE).
