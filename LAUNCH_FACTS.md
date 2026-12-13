# LAUNCH_FACTS.md — MH370 Zero Western Australia Debris Negative-Evidence Audit (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-wa-beach-effort-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25166355 (Concept DOI: `10.5281/zenodo.25166354`; Record: https://zenodo.org/records/25166355)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1 & R2) were performed by AI agents; all headline numbers were reproduced bit-for-bit from an isolated fresh clone (`8/8` pytest passed with raw data; `7 passed / 1 skipped` without raw data). Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R2 **`VERDICT: ACCEPT`** (`8/8` pytest passed with raw data; fresh-clone bit-for-bit reproducibility verified for `null_suite.json`, `unblind_results.json`, and `r1_checks.json` — see `REFEREE_R1.md` and `REFEREE_R2.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration Commit:** `FREEZE.md` committed strictly prior to unblinding (`5d12432c0e4fa03a3d2e50a2797993a747578508`, verified unaltered); R2 audited commit `720b6cb5d0979944570777dd4a68a122ca35275e` (Lead #22).
- **Canonical Determinism SHA-256:**
  - `results/null_suite.json`: `f1d0f3cfa5b009f1490d22c579f5a1a61a20c44d9205258fae3b542168f4d5c4`
  - `results/unblind_results.json`: `560659302c172793fbf9b771f7fbd6eceb30255e392e8fa57c906244e77656bd`
  - `results/r1_checks.json`: `ae3df039ea686eb3dad71f3fa9fbb8412e6fa08b37202d2035d2e43c53693e6e`

## Verified R2 Headline Numbers

### Executive Verdict
**Is "Zero MH370 Debris in Western Australia" ($k_{\rm WA} = 0$, given $k_{\rm WIO} = 18$ confirmed / almost-certain / highly-likely Western Indian Ocean finds) real negative evidence against 7th-arc latitudes `20°S–40°S`?**

1. **NO for the core corridor (`20°S–36°S`):**
   - Across `1,894` real NOAA Global Drifter Program (GDP) 7th-arc crossings from **`526` unique drifters** (`2005–2024`), WA beaching probability is only **`2.7%–5.3%`** ($\rho = p_{\rm WA}/p_{\rm WIO} = 0.084\text{–}0.181$).
   - After marginalizing unknown floating debris count $N_{\rm float}$ and WA-vs-WIO beach-search effort uncertainty ($R_{\rm eff} \sim \text{LogNormal}(0, 0.97)$, 95% CI `[0.15, 6.7]`) via hierarchical Bayesian Dirichlet + LogNormal-$R_{\rm eff}$ integration (Model C on Model A), `20°S–36°S` is **inconclusive (`BF = 0.44–1.00`; disjoint `1.0°` bins `0.43–1.00`)**.
2. **YES for the far-southern flank (`40°S`):**
   - South of `36°S`, real NOAA GDP drifters enter the eastward-flowing South Indian Ocean Current and WA beaching jumps to **`12.0%`** (`32/270`, $\rho = 0.730$).
   - **`40°S` is strongly excluded:** converged high-precision CRN (`n_mc = 200,000` × 5 seeds) **`BF(-40°S) = 0.0493 ± 0.0005`** (frozen primary **`0.0510`**, **`-log10(BF) = 1.2927`**), cleanly exceeding both the 11-bin crossing-level permutation null `p95 = 1.0089` and the drifter-level permutation null `p95 = 1.0158`.
   - Survives strictly disjoint `dlat_box = 1.0°` bins (`434` unique drifters: **`BF(-40°S) = 0.0799 < 0.10`**, `-log10(BF) = 1.0973 > p95 = 1.0161`), terminal-fix-only beaching (**`0.0275`**), undrogued-only drifters (**`0.0582`**), coastal buffer widths `0.25°` (`0.0354`) and `1.0°` (`0.0486`), `±1.0°` longitude shifts (`0.0391–0.0544`), and any fixed $R_{\rm eff} \ge 0.25$.
3. **Pre-Unblinding Null & Injection Suite (`results/null_suite.json`, 4,000 trials):**
   - Null calibration ($\rho = 0 / 0.01$): FER `0.000` / `0.017` (`<= 0.02 / 0.05`, PASS).
   - Planted injection ($\rho = 0.50, K = 18$): `BF = 0.0314 < 0.10`, retention `99.4% >= 85%` (PASS).
   - Real GDP latitude permutation (`1,000` trials × 11 bins): per-bin FER `0.0055 <= 0.02`, 11-bin `p95(-log10 BF) = 1.0089` (PASS).
   - Overdispersion ($\kappa = 5$) + $3\times R_{\rm eff}$ stress: FER `0.032` (Binomial), `0.022` (Beta-Binomial Model C) (`<= 0.05`, PASS).
4. **Honest Qualifications & Caveats (Disclosed in `GRIEF.md`, `STATUS.md`, `REFEREE_R2.md`):**
   - **Beta-Binomial ($\kappa = 10$) overdispersion:** Under strong trajectory clustering, converged `BF(-40°S) = 0.1031 ± 0.0007` (**borderline moderate**, strictly `> 0.10`).
   - **`-38°S` is overlap-dependent:** Overlapping `±2.0°` bins give `BF(-38°S) = 0.1853` (converged `0.1812 ± 0.0010`), but `14/15` of its WA-hitting drifters are shared with `-40°S`; under strictly disjoint `1.0°` bins, `-38°S` drops to **inconclusive (`BF = 0.3888`)**.
   - **Debris-count threshold:** Strong exclusion of `-40°S` requires $k_{\rm WIO} = 18$ (confirmed + almost certain + highly likely); restricting to only the `3` strictly serial-number-confirmed pieces yields `BF(-40°S) = 0.340` (inconclusive).
   - **Model B (SODA + ASCAT + GDP eddy ensemble) demoted to sensitivity bound:** Over-predicts WA beaching by $3\times\text{–}5\times$ in `28°S–36°S` due to absorbing coastal buffer without Leeuwin Current alongshore escape, isotropic AR(1) eddy diffusion, and zero attrition.
