# Adversarial Referee Attack (`GRIEF.md`)

**Lane:** `mh370_wa_beach_effort` (Lead #22)
**Role:** Harshest possible referee attacking our own unblinded result (updated post-R1 with reproducible M4 checks in `src/run_r1_checks.py` -> `results/r1_checks.json`).

---

## Attack 1: "Your Model A and Model B disagree wildly at 28°S–36°S — how can you trust either?"
- **The wound:** At `32°S–36°S`, Model A (real NOAA GDP drifters) gives $p_{\rm WA} = 2.7\%\text{–}4.4\%$ ($\rho = 0.089\text{–}0.177$, inconclusive $BF = 0.50\text{–}0.96$), whereas Model B (SODA 2014–2015 + ASCAT + GDP eddy variance) gives $p_{\rm WA} = 17.2\%\text{–}19.9\%$ ($\rho = 0.371\text{–}0.495$, moderate-to-strong $BF = 0.091\text{–}0.153$).
- **Diagnosis & Resolution:** Model B is demonstrably biased upward in WA beaching because (a) its absorbing $0.5^\circ$ coastal buffer immediately captures particles that real Leeuwin Current shelf flows carry alongshore without stranding, (b) isotropic AR(1) eddy diffusion lets particles random-walk eastward into WA over 3 full years with zero battery/sinking attrition, and (c) monthly 0.5° SODA fields smooth out the sharp coastal current jet. Real NOAA GDP drifters (Model A) are direct physical observations of floating objects in the actual Indian Ocean; they show that `20°S–36°S` rarely reaches WA, while `40°S` frequently does (`32/270 = 12.0%`). **Model B loses the model-selection contest and is demoted to a physical sensitivity bound.**

## Attack 2: "Wait — in Model A, real GDP drifters are from 2005–2024, NOT specifically 2014–2017! What if 2014–2015 Indian Ocean Dipole / El Niño anomalies shifted WA beaching?"
- **The wound:** Model A pools 20 years of drifters (2005–2024) to obtain $N \approx 115\text{–}270$ crossings per latitude bin. Subsetting strictly to March 2014–March 2017 leaves too few drifters per bin for statistical power.
- **Mitigation & Disclosure:** Model B explicitly used the actual **2014–2015 SODA currents and 2014–2016 ASCAT winds**, and confirmed that eastward transport toward WA was at least as strong (if not stronger) in 2014–2016 as in the 20-year climatology. Nevertheless, interannual variability in the 2014–2016 Leeuwin Current / IOD remains an irreducible systematic uncertainty that widens the true error bar beyond Model A's Dirichlet sampling variance.

## Attack 3: "Your strong exclusion of 40°S ($BF = 0.0510$) collapses if you only use the 3 strictly 'confirmed' MH370 items!"
- **The wound:** From our `k_wio_sweep_model_a`:
  - `k_WIO = 3` (strictly confirmed only): $BF(-40^\circ\text{S}) = 0.3403$ (**no exclusion**).
  - `k_WIO = 10` (confirmed + almost certain): $BF(-40^\circ\text{S}) = 0.1096$ (**borderline moderate, fails `< 0.10`**).
  - `k_WIO = 18` (primary: confirmed + almost certain + highly likely): $BF(-40^\circ\text{S}) = 0.0510$ (converged `0.0493 ± 0.0005`, **strong exclusion**).
  - `k_WIO = 19` (including "likely"): $BF(-40^\circ\text{S}) = 0.0490$ (**strong exclusion**).
- **Disclosure:** This is a genuine, irreducible dependence on the debris classification threshold. Anyone restricting to only the 3 serial-number-confirmed pieces cannot strongly exclude `40°S` from zero WA finds alone.

## Attack 4: "What if Western Australia's effective detection efficiency is actually MUCH lower than WIO ($R_{\rm eff} < 0.25$) because WA's south/north coast is huge and mostly empty?"
- **The wound:** In Model A, WA arrivals from `40°S` land predominantly on the **South Coast / Esperance / Nullarbor** (`subregion 4`) and **Perth / South-West** (`subregion 3`). If `R_eff = 0.10` (WA 10× *less* likely to detect a beached piece than WIO), then `BF(-40°S) = 0.330` and **strong exclusion vanishes completely!**
- **Mitigation:** Look at the `R_eff` sweep on Model A: `40°S` remains strongly excluded (`BF < 0.10`) for **all** $R_{\rm eff} \ge 0.25$ (`BF = 0.0832` at `0.25`, `0.0120` at `0.50`, `0.0006` at `1.00`). Given Tangaroa Blue AMDI's active WA network (106,836 items / 6 tonnes in 2017 WABCU alone), intense 2014–2017 WA public/media awareness, and the fact that Model B's region-weighted WA effort at `40°S` is `R_eff = 1.26` (because ~40% of WA landings still hit populated Perth/SW beaches), $R_{\rm eff} < 0.25$ is physically implausible — **but we disclose the exact threshold $R_{\rm eff} \ge 0.25$ transparently.**

## Attack 5: "Your GDP drifters have almost zero drogued crossings reaching either coast (`drog=(0/0)` at 36°S–40°S) — why?"
- **The wound:** In `unblind_results.json`, `drogued_n_wa` and `drogued_n_wio` are `0/0` at `36°S–40°S` because GDP drifters typically lose their drogues within ~6–12 months (well before the ~1–2 year transit to WIO or WA!). Thus, when we filter strictly to fixes where `undrogued == False`, tracks truncate before reaching any coast!
- **Resolution:** Conversely, `undrogued_only=True` (surface floats with ~1% windage, which are actually *better* physical analogs for floating aircraft debris like the flaperon and composite honeycomb panels!) yields `n_wa / n_wio = 26 / 41` at `40°S` and `14 / 41` at `38°S`, giving $BF(-40^\circ\text{S}) = 0.0582 < 0.10$ and $BF(-38^\circ\text{S}) = 0.1594$ — virtually identical to the all-drifter result!

## Attack 6: "Overlapping crossing boxes (`dlat_box = ±2.0°` on `2.0°`-spaced bins) double-count drifters — is `-38°S` just leakage from `-40°S`?" (R1 Finding 2)
- **The wound:** YES for `-38°S`! In our post-freeze overlap audit (`results/r1_checks.json`), the `1,894` crossings come from **`526` unique drifters**, and **`14` of the `15` WA-hitting drifters at `-38°S` are also counted in the `32` WA-hitting drifters at `-40°S`** (with `7` shared between `-36°S` and `-38°S`).
- **Resolution:** Re-running Model A with **strictly disjoint latitude boxes (`dlat_box = 1.0°`, `434` unique drifters)**:
  - **`-40°S` SURVIVES as strongly excluded**: `18/161` WA vs `34/161` WIO -> **`BF(-40°S) = 0.0799 < 0.10`** (`-log10(BF) = 1.0973`, exceeding the disjoint drifter-level permutation null `p95 = 1.0161`).
  - **`-38°S` DROPS to inconclusive**: `6/135` WA vs `33/135` WIO -> **`BF(-38°S) = 0.3888`**.
  - **`-20°S` to `-36°S`**: remain inconclusive (`BF = 0.4348–1.0000`).
  - **Drifter-level permutation null (`1,000` trials preserving multi-bin correlations across `526` unique drifters)**: `p95_max_neg_log10_bf = 1.0158` (`per_bin_FER = 0.00873`, `FWER = 0.053`). Our frozen primary `-log10(BF(-40°S)) = 1.2927` cleanly exceeds both the crossing-level (`1.0089`) and drifter-level (`1.0158`) 95th-percentile thresholds.

## Attack 7: "What if all MH370 debris pieces drifted as a tightly correlated cluster (Beta-Binomial $\kappa=10$ overdispersion)?" (R1 Finding 1)
- **The wound:** Our frozen `n_mc = 4,000` draw (`seed = 5002`) landed at `BF(-40°S) = 0.0992 < 0.10`, which was a finite-MC threshold fluctuation!
- **Resolution:** High-precision Common Random Numbers (CRN) verification (`n_mc = 200,000` × 5 seeds `101..105` in `results/r1_checks.json`, plus permanent regression test `test_regression_r1_betabinom_mc_convergence_crn`) yields:
  - Primary Binomial Model C on Model A: **`BF(-40°S) = 0.049302 ± 0.000537`** (unambiguously strong `< 0.10`), `BF(-38°S) = 0.181199 ± 0.000990`.
  - Overdispersed Beta-Binomial ($\kappa=10$) Model C on Model A: **`BF(-40°S) = 0.103102 ± 0.000664`** (**borderline moderate, strictly `> 0.10`**), `BF(-38°S) = 0.280744 ± 0.000933`.
  - Thus under strong trajectory clustering ($\kappa=10$), `-40°S` sits right on the `0.10` strong/moderate boundary (`0.103`), while `20°S–36°S` remain completely inconclusive (`BF = 0.58–1.00`).

## Attack 8: "`ASSUMPTIONS.md` A3 Coastal-Buffer & Boundary Sensitivity Checks" (R1 Finding 3)
- **Terminal-fix-only beaching** (drifter's final recorded fix lies inside the WA/WIO coastal mask within 3 years): at `-40°S`, `23/32` (`72%`) WA hits terminate in WA (`23` WA vs `38` WIO) -> **`BF(-40°S) = 0.0275`** (`BF(-38°S) = 0.1028`, `best_lat = -24.0°S`), **strengthening** exclusion of `-40°S`.
- **Coastal buffer width & 7th-arc longitude shift on Model A** (`results/r1_checks.json`):
  - `buf=1 (0.25°)` -> **`BF(-40°S) = 0.0354`**
  - `buf=4 (1.00°)` -> **`BF(-40°S) = 0.0486`**
  - `lon_shift = +1.0°` -> **`BF(-40°S) = 0.0391`**
  - `lon_shift = -1.0°` -> **`BF(-40°S) = 0.0544`**
- **Minor spec-vs-code boundary note:** `FREEZE.md:29` wrote `lat in [-35.5, -14.0]` for the WA coastal box whereas `src/geometry.py:94` implements `lat2d >= -36.0` (physically appropriate so the `0.5°` coastal buffer south of Albany at `-35.1°S` is not clipped). `FREEZE.md` is left unaltered to preserve pre-registration history.

---

## Net Verdict After Griefing (Post-R1)
1. **Core corridor (`20°S–36°S`):** Zero WA finds is **genuinely uninformative / inconclusive** (`BF = 0.44–1.00` in empirical GDP Model A, and `0.43–1.00` in strictly disjoint `1.0°` bins).
2. **`-38°S`:** Moderate only under overlapping `±2.0°` boxes (`BF = 0.1853`, where `14/15` WA hits overlap `-40°S`); drops to **inconclusive (`BF = 0.3888`)** under strictly disjoint `1.0°` bins.
3. **Far-southern flank (`-40°S`):** Zero WA finds **IS statistically strong negative evidence against `-40°S`** (frozen `BF = 0.0510`, `-log10(BF) = 1.2927`; converged `0.0493 ± 0.0005`), surviving disjoint `1.0°` bins (`0.0799`), terminal-fix-only beaching (`0.0275`), crossing- & drifter-level permutation nulls, undrogued-only drifters (`0.0582`), buffer widths `0.25°–1.0°`, `±1.0°` longitude shifts, and any $R_{\rm eff} \ge 0.25$ — with two disclosed caveats: (a) requires $k_{\rm WIO}=18$ rather than only the 3 confirmed items, and (b) under $\kappa=10$ Beta-Binomial overdispersion it softens to borderline moderate (`0.1031 ± 0.0007`).
