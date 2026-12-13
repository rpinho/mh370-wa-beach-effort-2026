# Blind Clean-Room Referee Report — Round 2 (`REFEREE_R2.md`)

**Target Repository:** `rpinho/mh370-wa-beach-effort-2026` (`mh370_wa_beach_effort`, Lead #22)
**Audited Commit:** `HEAD = 720b6cb5d0979944570777dd4a68a122ca35275e` (Pre-unblinding freeze: `5d12432c0e4fa03a3d2e50a2797993a747578508`)
**Audit Date (UTC):** 2026-12-13
**Compute Host:** Isolated clean fresh clone (`CLEAN_ROOM` compute node)
**Social Embargo:** STRICT PRIVATE (MH370 — GitHub + Zenodo only; NO X/social)

---

## **VERDICT: ACCEPT**

All three Round 1 findings have been completely, accurately, and reproducibly resolved in commit `720b6cb5` without altering `FREEZE.md` or any frozen pre-unblinding code or outputs.

---

## 1. Round 1 Finding Resolution Audit

| R1 Finding | Author Resolution (`720b6cb5`) | Referee R2 Verification | Status |
|---|---|---|---|
| **R1.1: Beta-Binomial ($\kappa=10$) MC convergence at `-40°S`** | Added `src/run_r1_checks.py:26-53,215-234` (`n_mc=200,000` × 5-seed CRN), `tests/test_pipeline.py:148-170` (`test_regression_r1_betabinom_mc_convergence_crn`), and updated `STATUS.md:17` & `GRIEF.md:40-45` to report converged Primary `BF(-40°S) = 0.049302 ± 0.000537` and Overdispersed $\kappa=10$ **`0.103102 ± 0.000664`** (borderline moderate, strictly `> 0.10`). | Verified code, numbers in `results/r1_checks.json:2-19`, and exact agreement with `STATUS.md` & `GRIEF.md`. | **PASS** |
| **R1.2: Multi-bin drifter overlap (`526` unique drifters) & `-38°S` qualification** | Added overlap audit, disjoint `dlat_box=1.0°` check, and drifter-level permutation null (`1,000` trials) in `src/run_r1_checks.py:56-202,235-246`; disclosed `526` unique drifters (`14/15` shared at `-38°S`), disjoint `1.0°` results (`434` unique drifters: `-40°S` stays Strong `BF = 0.0799`, `-log10(BF) = 1.0973 > p95 = 1.0161`; `-38°S` drops to Inconclusive `BF = 0.3888`), and drifter-level perm `p95 = 1.0158` in `STATUS.md:16,18,47-48` & `GRIEF.md:32-38,60-61`. | Verified exact match across `results/r1_checks.json:20-32,78-136`, `STATUS.md`, and `GRIEF.md`. | **PASS** |
| **R1.3: `ASSUMPTIONS.md` A3 checks & prose/rounding nits** | Added terminal-fix-only beaching (`23/32` WA hits at `-40°S` terminate in WA; `BF(-40°S) = 0.0275`), buffer width `0.25°`/`1.0°` (`0.0354`/`0.0486`), and `±1.0°` lon shift (`0.0391`/`0.0544`) in `src/run_r1_checks.py:131-137,248-265` and `GRIEF.md:47-54`; standardized `-log10(BF) = 1.2927`; documented `-35.5°` vs `-36.0°` WA box boundary (`FREEZE.md` untouched). | Verified exact match across `results/r1_checks.json:33-76,137-142`, `STATUS.md`, and `GRIEF.md`. | **PASS** |

---

## 2. Clean-Room Integrity & Bit-for-Bit Fresh-Clone Verification (M4)

- **Git integrity:** `git diff --stat 544ee87f..720b6cb5` touches ONLY `GRIEF.md`, `STATUS.md`, `results/r1_checks.json`, `src/run_r1_checks.py`, and `tests/test_pipeline.py`. Pre-unblinding freeze commit `5d12432c` (`FREEZE.md`, `ASSUMPTIONS.md`, `src/model_*.py`, `src/run_nulls.py`, `src/run_unblind.py`, `results/null_suite.json`) and unblind commit `544ee87f` (`results/unblind_results.json`) remain completely untouched.
- **Test suite (`M4` fresh clone):** `pytest -v` -> **`8 passed in 1.82s`**.
- **Bit-for-bit fresh-clone reproducibility (`M4`):**
  - `src/run_nulls.py` vs committed `results/null_suite.json`: **EXACT MATCH (`R2_NULL_IDENTICAL`)**
  - `src/run_unblind.py` vs committed `results/unblind_results.json`: **EXACT MATCH (`R2_UNBLIND_IDENTICAL`)**
  - `src/run_r1_checks.py` vs committed `results/r1_checks.json`: **EXACT MATCH (`R2_R1_CHECKS_IDENTICAL`)**

---

## 3. Final Referee Decision

**`VERDICT: ACCEPT`** — Approved for private/archival GitHub + Zenodo release under the MH370 **SOCIAL EMBARGO** (NO X/social posts).
