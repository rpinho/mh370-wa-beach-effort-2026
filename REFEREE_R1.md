# Blind Clean-Room Referee Report — Round 1 (`REFEREE_R1.md`)

**Target Repository:** `rpinho/mh370-wa-beach-effort-2026` (`mh370_wa_beach_effort`, Lead #22)
**Audited Commit:** `HEAD = 544ee87ffdb8593b2d1181523d15acc4392743d6` (Pre-unblinding freeze: `5d12432c0e4fa03a3d2e50a2797993a747578508`)
**Audit Date (UTC):** 2026-12-13
**Compute Host:** Isolated clean fresh clone (`CLEAN_ROOM` compute node)
**Social Embargo:** STRICT PRIVATE (MH370 — GitHub/Zenodo only after `VERDICT: ACCEPT`; NO X/social)

---

## **VERDICT: MINOR REVISION**

The core scientific conclusion — that zero confirmed MH370 debris in Western Australia ($k_{\rm WA}=0$, given $k_{\rm WIO}=18$) is **inconclusive across `20°S–36°S`** (`BF = 0.44–1.00`) but provides **statistically strong negative evidence against `40°S`** (`BF = 0.0510`, converged `0.0491 ± 0.0005`, surviving 11-bin permutation nulls, terminal-fix beaching, disjoint latitude bins, buffer-width/longitude perturbations, and undrogued-only drifters) — is **scientifically sound, pre-registered, and bit-for-bit reproducible**.

However, two substantive referee findings require revision of claims and diagnostics before `VERDICT: ACCEPT`:
1. **Monte Carlo threshold flip on Beta-Binomial ($\kappa=10$) overdispersion at `-40°S`:** The claimed `BF = 0.0992 < 0.10` ("Strong") is a finite-`n_mc` (`4,000`) fluctuation; the converged value (`n_mc = 200,000`, 5 seeds) is **`0.1027 ± 0.0007 > 0.10`** (borderline moderate).
2. **Undisclosed multi-bin drifter overlap (`526` unique drifters across `1,894` crossings) drives the `-38°S` moderate classification:** `14` of the `15` WA-hitting drifters at `-38°S` are shared with `-40°S` due to `dlat_box = ±2.0°` overlapping `2.0°`-spaced bins. Under strictly disjoint `dlat_box = ±1.0°` bins, `-40°S` remains strongly excluded (`BF = 0.0817`), but `-38°S` becomes inconclusive (`BF = 0.3902`).

---

## 1. Pre-Registration Ordering & Reproducibility Audit (PASS)

| Check | Evidence & Exact Citations | Status |
|---|---|---|
| **Git Pre-Registration Ordering** | Commit `5d12432c` (`2026-12-13 15:32:01 -0500`) committed `FREEZE.md`, `ASSUMPTIONS.md`, all `src/*.py`, `tests/test_pipeline.py`, and `results/null_suite.json` (4,000 trials, `all_passed: true`). Commit `544ee87f` (`15:33:43 -0500`) added ONLY `GRIEF.md`, `STATUS.md`, and `results/unblind_results.json` with zero post-freeze code edits. | **PASS** |
| **Raw Data Integrity** | `data/gdp_tracks_io_2005_2024.npz` SHA256 verified on M4: `a1448fd6306db1e9eb65aef889d2a1259f297cee8dfd89c6390f0e9c449e79d2`, matching `FREEZE.md:26`. | **PASS** |
| **Unit & Regression Tests** | Fresh clone on M4: `pytest -v` -> **`7 passed in 0.77s`** (`tests/test_pipeline.py:20-145`). | **PASS** |
| **Fresh-Clone Bit-for-Bit Rerun** | Fresh clone on M4 reran `src/run_nulls.py` and `src/run_unblind.py`; `diff -u` against committed `results/null_suite.json` and `results/unblind_results.json` returned **zero byte differences** (`NULL_SUITE_IDENTICAL`, `UNBLIND_RESULTS_IDENTICAL`). | **PASS** |

---

## 2. Substantive Referee Findings Requiring Revision

### Finding 1 (Required): Beta-Binomial ($\kappa=10$) Overdispersion at `-40°S` is `0.1027` (> `0.10`), Not `< 0.10`
- **Citations:** `src/model_c_bayes.py:68-83`, `src/run_unblind.py:75-78`, `results/unblind_results.json:656`, `STATUS.md:16,47`, `GRIEF.md:38`.
- **Issue:** `evaluate_hierarchical_bayes` draws independent `R_eff` samples per latitude bin (`src/model_c_bayes.py:83`) without common random numbers (CRN), and `src/run_unblind.py:77` uses `n_mc = 4000` (`seed = 5002`). On that single draw, `overdispersed_on_model_a` at `-40°S` landed at `0.099249` (`0.00075` below `0.10`), prompting `STATUS.md:16,47` and `GRIEF.md:38` to claim that `-40°S` *"still meets strong exclusion ($BF = 0.0992 < 0.10$)"* under Beta-Binomial ($\kappa=10$) overdispersion.
- **Independent M4 Verification (`n_mc = 200,000`, 5 seeds `101..105`):**
  - Primary Binomial Model C on Model A:
    - `BF(-40°S) = 0.049133 ± 0.000500` (range `0.048537–0.049767`) — **even stronger than `0.0510`, unambiguously `< 0.10`**.
    - `BF(-38°S) = 0.182028 ± 0.000768`.
  - Overdispersed Beta-Binomial ($\kappa=10$) Model C on Model A:
    - **`BF(-40°S) = 0.102736 ± 0.000713` (range `0.101935–0.103619`) — strictly ABOVE `0.10`!**
    - `BF(-38°S) = 0.281402 ± 0.000808`.
- **Required Fix:** Update `STATUS.md` and `GRIEF.md` to report the high-precision converged overdispersed value (`BF ≈ 0.103`, borderline on the `0.10` strong/moderate boundary) instead of claiming `< 0.10` strong from a noisy `n_mc = 4000` draw. (Optionally add a post-freeze sensitivity / convergence check with `n_mc >= 50,000` or CRN, while keeping the frozen `5d12432c` primary code clearly distinguished or adding a regression test for MC convergence.)

### Finding 2 (Required): Overlapping Crossing Boxes (`dlat_box = ±2.0°`) & Shared Drifters Between `-38°S` and `-40°S`
- **Citations:** `src/model_a_gdp.py:53,108-140`, `STATUS.md:15,17,50`.
- **Issue:** The 11 latitude bins are spaced by `2.0°` (`-20°` to `-40°`), while `dlat_box = 2.0°` (`src/model_a_gdp.py:53`), causing adjacent boxes to overlap by `2.0°` in latitude; additionally, drifters drifting along the 7th arc are counted in every box they intersect.
- **Independent M4 Verification:**
  - The `1,894` crossings come from **`526` unique drifters** (`3.60` bins/drifter on average).
  - **`14` of the `15` WA-hitting drifters at `-38°S` are also counted in the `32` WA-hitting drifters at `-40°S`** (and `7` are shared between `-36°S` and `-38°S`).
  - Under **strictly disjoint latitude boxes** (`dlat_box = 1.0°`, `434` unique drifters):
    - **`-40.0°S`**: `n_pass = 161`, `n_wa = 18`, `n_wio = 34`, `rho = 0.536`, **`BF(-40°S) = 0.0817 < 0.10`** (`-log10(BF) = 1.0878`, still exceeding the disjoint drifter-level permutation null `p95 = 1.0601`).
    - **`-38.0°S`**: `n_pass = 135`, `n_wa = 6`, `n_wio = 33`, `rho = 0.194`, **`BF(-38°S) = 0.3902`** (**drops from Moderate to Inconclusive!**).
    - **`-20.0°S` to `-36.0°S`**: `BF = 0.4356–1.0000` (all inconclusive).
  - Under **drifter-level permutation null** (permuting outcomes across the `526` unique drifters while preserving multi-bin crossing correlations, `1,000` trials): `p95 = 0.9385` (`per_bin_FER = 0.0059`, `FWER = 0.0410`), confirming that the crossing-level permutation threshold (`p95 = 1.0089` in `results/null_suite.json:23`) is actually conservative and observed `-log10(BF(-40°S)) = 1.2927` exceeds both.
- **Required Fix:** Explicitly disclose in `STATUS.md` and `GRIEF.md` that the `1,894` crossings come from `526` unique drifters (`14/15` WA hits at `-38°S` overlap `-40°S`), report the disjoint `dlat_box = 1.0°` sensitivity (`-40°S` survives at `BF = 0.0817`, `-38°S` softens to inconclusive `BF = 0.3902`), and qualify the `-38°S` moderate-evidence claim accordingly.

### Finding 3 (Minor / Recommended): Unfulfilled `ASSUMPTIONS.md` A3 Checks & Minor Prose/Rounding Discrepancies
- **Citations:** `ASSUMPTIONS.md:10`, `FREEZE.md:29`, `src/geometry.py:94`, `STATUS.md:16`, `GRIEF.md:34`, `results/unblind_results.json:597`.
- **Details:**
  1. `ASSUMPTIONS.md:10` promised sensitivity checks for `1.0°` coastal buffer and **terminal-fix-only beaching**, which were not executed in `src/run_unblind.py`. Our independent M4 check confirms BOTH strongly support the headline result:
     - **Terminal-fix-only beaching** (drifter's final fix lies inside the WA/WIO coastal mask): at `-40°S`, `23/32` (`72%`) of WA hits terminate in WA (`0` flybys past `126°E` or `37.5°S`) vs `37/44` in WIO, yielding **`BF(-40°S) = 0.0261`** and `BF(-38°S) = 0.1039` (`best_lat = -24.0°S`).
     - **Buffer width & longitude shift on Model A**: `buf=1 (0.25°)` -> `BF(-40°S) = 0.0354`; `buf=4 (1.0°)` -> `BF(-40°S) = 0.0493`; `lon_shift=+1.0°` -> `0.0396`; `lon_shift=-1.0°` -> `0.0547`.
     Adding these to `GRIEF.md` (and/or a post-freeze sensitivity script) closes `ASSUMPTIONS.md:10` cleanly.
  2. `FREEZE.md:29` states `lat in [-35.5, -14.0]` for the WA box whereas `src/geometry.py:94` implements `lat2d >= -36.0` (physically appropriate so the `0.5°` coastal buffer south of Albany at `-35.1°S` is not clipped); note this minor spec-vs-code detail in `GRIEF.md` (do not rewrite `FREEZE.md` history).
  3. Rounding nit: `results/unblind_results.json:597` gives `log10_bf_vs_best = -1.2927`, whereas `STATUS.md:16` writes `1.292` and `GRIEF.md:34` writes `1.2924` (computed from rounded `0.0510`). Standardize to `1.2927` (`1.293`).

---

## 3. Verification of Other Checklist Items (PASS)

- **WA-vs-WIO Beaching Ratios (`model_a_gdp`):** Verified exact match between `STATUS.md:14-15,37-47` and `results/unblind_results.json:29-106`: `p_wa_mean = 2.68%–5.31%` across `20°S–36°S` vs `8.03%` at `38°S` and `11.99%` at `40°S`. All `wa_subregion_counts` sum exactly to `n_wa` across all 11 bins.
- **Sensitivities (`k_WIO`, `R_eff`, Undrogued):** Verified exact match against `results/unblind_results.json`:
  - `k_WIO = 3` (serial-number confirmed only): `BF(-40°S) = 0.3403` (inconclusive; transparently disclosed in `STATUS.md:18` and `GRIEF.md:16-22`).
  - `k_WIO = 10`: `BF(-40°S) = 0.1096` (borderline moderate).
  - `R_eff` sweep at `-40°S`: `0.330` (`0.1`), `0.0832` (`0.25`), `0.0120` (`0.5`), `0.00057` (`1.0`).
  - Undrogued-only (`26/41` at `-40°S`): `BF(-40°S) = 0.0582`, `BF(-38°S) = 0.1594`.
- **Model B Absorbing-Buffer Failure Diagnosis:** Confirmed. `model_b_physical.py:275-290` immediately absorbs particles on first entry into the `0.5°` coastal buffer with zero alongshore escape, isotropic OU eddy diffusion, and zero attrition, inflating WA beaching to `17.2%–19.9%` in `28°S–36°S` (`3×–5×` above real GDP drifters) and `70%–76%` WIO capture in `20°S–24°S`. Demoting Model B in favor of empirical Model A (`STATUS.md:49-51`, `GRIEF.md:8-10`) is well-justified.

---

## 4. Acceptance Criteria for Round 2 (`VERDICT: ACCEPT`)

To clear `MINOR REVISION`:
1. Fix the overdispersed Beta-Binomial ($\kappa=10$) claim in `STATUS.md` and `GRIEF.md` (report converged `BF(-40°S) ≈ 0.103` as borderline moderate rather than `< 0.10` strong, and add a high-`n_mc` / CRN verification + regression test).
2. Disclose the `526` unique drifters (`14/15` shared WA drifters between `-38°S` and `-40°S`) and add the disjoint `dlat_box = 1.0°` + terminal-fix-only + `1.0°` buffer sensitivities to `GRIEF.md` / `STATUS.md`, qualifying `-38°S` accordingly.
3. Fix the `-1.2927` rounding nit and document the `-35.5` vs `-36.0` WA box note.
4. Re-verify `pytest` and clean fresh-clone reproducibility on M4.
