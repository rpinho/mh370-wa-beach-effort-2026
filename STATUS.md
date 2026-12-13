# Status & Headline Results (`STATUS.md`)

**Lane:** `mh370_wa_beach_effort` (Lead #22)
**Updated (UTC):** 2026-12-13T20:41:00Z (Post-R1 Revision)
**Social Embargo:** STRICT PRIVATE (MH370 — no posts, no external outreach).
**Pre-Unblinding Freeze Commit:** `5d12432c0e4fa03a3d2e50a2797993a747578508` (`FREEZE.md` untouched)

---

## Executive Answer

**Is "Zero MH370 Debris in Western Australia" ($k_{\rm WA}=0$, given $k_{\rm WIO}=18$ confirmed/almost-certain/highly-likely WIO finds) real negative evidence against 7th-arc latitudes `20°S–40°S`?**

- **NO for `20°S–36°S` (including the core ATSB/CSIRO search corridor):** Real NOAA GDP drifter WA beaching probabilities are too low (`2.7%–5.3%`, $\rho = p_{\rm WA}/p_{\rm WIO} = 0.084\text{–}0.181$) for $k_{\rm WA}=0$ to exclude any latitude from `20°S` to `36°S` once WA-vs-WIO beach-search effort uncertainty ($R_{\rm eff} \sim \text{LogNormal}(0, 0.97)$, 95% CI $[0.15, 6.7]$) and unknown $N_{\rm float}$ are marginalized ($BF = 0.44\text{–}1.00$, **inconclusive**).
- **YES for the far-southern flank (`40°S`), with `-38°S` qualified as overlap-dependent:** South of `36°S`, real NOAA GDP drifters enter the eastward-flowing South Indian Ocean Current and WA beaching jumps to `12.0%` at `40°S` (`32/270`, $\rho=0.730$).
  - **`40°S` is strongly excluded**: frozen primary **$BF(-40^\circ\text{S}) = 0.0510$** (`-log10(BF) = 1.2927`, high-precision `n_mc=200,000` CRN converged **`0.0493 ± 0.0005`**), exceeding both the 11-bin crossing-level permutation null `p95 = 1.0089` and the drifter-level permutation null `p95 = 1.0158`. Survives strictly disjoint `dlat_box = 1.0°` bins (`BF = 0.0799 < 0.10`, `-log10(BF) = 1.0973 > p95 = 1.0161`), terminal-fix-only beaching (`BF = 0.0275`), undrogued-only drifters (`BF = 0.0582`), buffer widths `0.25°` (`0.0354`) and `1.0°` (`0.0486`), `±1.0°` longitude shifts (`0.0391–0.0544`), and any fixed $R_{\rm eff} \ge 0.25$.
  - **Overdispersion caveat (R1 Fix):** Under Beta-Binomial ($\kappa=10$) overdispersion, the frozen `n_mc=4,000` draw (`0.0992`) had a finite-MC threshold fluctuation; the high-precision converged value (`n_mc=200,000`, 5 seeds, CRN) is **`BF(-40°S) = 0.1031 ± 0.0007`** (borderline moderate, strictly `> 0.10`).
  - **`-38°S` qualification (R2 Fix):** Under the overlapping `dlat_box = ±2.0°` bins (`1,894` crossings from **`526` unique drifters**), `-38°S` shows moderate negative evidence (`BF = 0.1853`, converged `0.1812 ± 0.0010`), **but `14` of its `15` WA-hitting drifters are shared with `-40°S`**. Under strictly disjoint `dlat_box = 1.0°` bins (`434` unique drifters), `-38°S` drops to **inconclusive (`BF = 0.3888`)**. Thus `-38°S` cannot be claimed as independently excluded without assuming $R_{\rm eff} \ge 1.0$ or overlapping boxes.
  - **Debris-count caveat:** Strong exclusion of `40°S` requires $k_{\rm WIO}=18$ (confirmed + almost certain + highly likely); using only the `3` strictly serial-number-confirmed pieces yields $BF(-40^\circ\text{S}) = 0.340$ (inconclusive).

---

## Pre-Unblinding Null & Injection Suite (`results/null_suite.json`, 4,000 Trials)

| Suite | Trials | Key Metric | Gate | Result |
|---|---:|---|---|---|
| Null Calibration ($\rho=0 / 0.01$) | 1,000 | FER = `0.000` ($\rho=0$), `0.017` ($\rho=0.01$) | $\le 0.02 / 0.05$ | **PASS** |
| Planted Injection ($\rho=0.50, K=18$) | 1,000 | $BF(\rho=0.50 \mid k_{\rm WA}=0) = 0.0314$; retention `99.4%` | $BF<0.10$, ret $\ge 85\%$ | **PASS** |
| Real GDP Latitude Permutation | 1,000 (11,000 bin-trials) | Per-bin FER = `0.0055`; 11-bin p95 $-\log_{10} BF = 1.0089$ | Per-bin FER $\le 0.02$ | **PASS** |
| Overdispersion ($\kappa=5$) + $3\times R_{\rm eff}$ Stress | 1,000 | FER = `0.032` (Binom), `0.022` (Beta-Binom Model C) | $\le 0.05$ | **PASS** |

---

## Unblinded Headline Table (Model A Surviving Primary vs Model B Sensitivity)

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

## Model Selection Summary (Swarm-It Rule 1)
- **Winner:** **Model A (empirical NOAA GDP drifters, 2005–2024) + Model C (hierarchical Bayesian Dirichlet + LogNormal-$R_{\rm eff}$ marginalization)**. Directly grounded in 1,894 crossings (`526` unique drifters; `434` unique drifters in strictly disjoint `1.0°` bins) along the 7th arc, zero ocean-model discretization artifacts.
- **Why Model B (SODA+ASCAT+GDP eddy ensemble) lost:** Over-predicts WA beaching by $3\times\text{–}5\times$ in `28°S–36°S` due to an absorbing $0.5^\circ$ coastal buffer without Leeuwin Current alongshore escape, isotropic AR(1) eddy diffusion, and zero particle attrition; also misses the real drifter transition at `40°S`. Retained as a physical sensitivity bound.

## Verification Artifacts
- Frozen pre-unblinding null suite: `results/null_suite.json`
- Frozen unblinded results: `results/unblind_results.json`
- Post-freeze R1 referee verification & sensitivity checks: `results/r1_checks.json` (`src/run_r1_checks.py`)
- Permanent pytest suite: `8 passed` (`tests/test_pipeline.py`, including R1 MC-convergence CRN regression test)
