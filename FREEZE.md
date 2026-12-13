# Pre-Unblinding Analysis Freeze (`FREEZE.md`)

**Lane:** `mh370_wa_beach_effort` (Lead #22)
**Date (UTC):** 2026-12-13
**Blinding Status:** FROZEN PRIOR TO UNBLINDING (no real MH370 target Bayes factors have been computed).

---

## 1. Frozen Scientific Hypothesis

We test whether the observed absence of confirmed MH370 debris in Western Australia ($k_{\rm WA} = 0$), conditioned on the confirmed/almost-certain/highly-likely debris recovered in the Western Indian Ocean ($k_{\rm WIO} = 18$, July 2018 Malaysian Safety Investigation Report), provides **statistically strong negative evidence** ($BF_{10}(\phi) < 1/10$ relative to the best-supported 7th-arc latitude $\phi_{\rm ref}$) against specific 7th-arc latitudes $\phi \in \{20^\circ, 22^\circ, \dots, 40^\circ\text{S}\}$, or whether WA beaching probability $p_{\rm WA}(\phi)$ is too low to exclude southern latitudes.

## 2. Frozen Target Data (Locked — Not Evaluated Until Post-Commit)

- $k_{\rm WA} = 0$ (confirmed/almost-certain/highly-likely MH370 pieces found on Western Australian beaches, 2014–2018).
- $k_{\rm WIO} = 18$ (primary: 3 confirmed + 7 almost certain + 8 highly likely from the July 2018 Malaysian ICAO Annex 13 Safety Investigation Report; sensitivity values $k_{\rm WIO} \in \{3, 10, 19\}$ pre-registered for `GRIEF.md`).

## 3. Frozen 7th-Arc Grid

- 11 release latitudes: $\phi \in \{-20^\circ, -22^\circ, -24^\circ, -26^\circ, -28^\circ, -30^\circ, -32^\circ, -34^\circ, -36^\circ, -38^\circ, -40^\circ\}$.
- Spherical 7th-arc longitude $\lambda(\phi)$ from Inmarsat-3F1 sub-satellite point $(\phi_s = +1.64^\circ\text{N}, \lambda_s = 64.51^\circ\text{E})$ with central angle $\theta_7 = 45.55^\circ$ (anchored to CSIRO `35.6°S, 92.8°E`).

## 4. Frozen Three Independent Models

1. **Model A (Empirical NOAA GDP Drifters, 2005–2024):**
   - Raw data: `data/gdp_tracks_io_2005_2024.npz` (`sha256: a1448fd6306db1e9eb65aef889d2a1259f297cee8dfd89c6390f0e9c449e79d2`).
   - Passage box around each 7th-arc waypoint: $\pm 2.0^\circ$ lat $\times \pm 3.0^\circ$ lon.
   - Forward tracking window: 1,095 days (3.0 years) after first passage through the box.
   - Coastal arrival classification: WA coastal ocean buffer (`lon >= 112.5, lat in [-35.5, -14.0]`, within $0.5^\circ$ of SODA/GDP land mask) vs WIO coastal ocean buffer (`lon <= 65.0, lat in [-36.0, 5.0]`, within $0.5^\circ$ of land mask or Réunion/Mauritius/Rodrigues island boxes).
   - First-coastal-arrival mutually exclusive assignment (WA vs WIO vs open-ocean/other).
   - Jeffreys Beta(0.5, 0.5) posterior on $(p_{\rm WA}, p_{\rm WIO})$.

2. **Model B (Physical SODA 2014–2015 + ASCAT 2014–2016 + GDP Eddy Forward Ensemble):**
   - Raw data: `soda_surface_2014_2015.nc`, `ascat_wind_2014_2016.nc`, `gdp_monthlymeans.nc`, `gdp_variance.nc`.
   - Release date: 2014-03-08 UTC; $M = 2,000$ particles per latitude (22,000 total); $\Delta t = 1\text{ day}$ RK2 integration for 1,095 days.
   - Velocity: SODA 5m current (months 1–22) + GDP monthly climatology (months 23–36) + ASCAT 10m windage $\alpha_{\rm wind} \sim \text{Uniform}(0.005, 0.020)$ + Ornstein-Uhlenbeck AR(1) eddy velocity ($T_L = 5\text{ days}$, variance from `gdp_variance.nc`).
   - Land mask directly from SODA/GDP grid + explicit island capture boxes for Réunion, Mauritius, Rodrigues.
   - Records both total WA beaching probability $p_{\rm WA}(\phi)$ and WA-latitude-resolved beaching profile (Kimberley/Pilbara, Gascoyne/Mid-West, Perth/South-West, South Coast/Esperance).

3. **Model C (Hierarchical Bayesian Zero-WA-Finds Likelihood & Evidence Model):**
   - Exact conditional Binomial / Beta-Binomial likelihood for $k_{\rm WA} = 0$ given $K = k_{\rm WA} + k_{\rm WIO}$:
     $$q(\phi; R_{\rm eff}, \rho) = \frac{R_{\rm eff}\,\rho(\phi)}{1 + R_{\rm eff}\,\rho(\phi)}, \quad \rho(\phi) = \frac{p_{\rm WA}(\phi)}{p_{\rm WIO}(\phi)}$$
   - Primary hierarchical prior on relative WA-vs-WIO detection efficiency $R_{\rm eff} = \eta_{\rm WA} / \eta_{\rm WIO}$:
     $$\log R_{\rm eff} \sim \mathcal{N}(\mu = 0.0, \sigma = 0.97) \quad (\text{median } 1.0, \text{ 95\% CI } [0.15, 6.7])$$
     grounded in WA vs WIO coastline accessibility, population density, and Tangaroa Blue AMDI 2014–2017 monitoring (with region-weighted WA effort sensitivity variant and fixed-$R_{\rm eff}$ sweep across $[0.1, 10.0]$).
   - Overdispersion variant: Beta-Binomial with concentration $\kappa = 10$ (modeling correlated debris trajectories).
   - Marginalizes over posterior uncertainty in $(p_{\rm WA}(\phi), p_{\rm WIO}(\phi))$ via $S = 2,000$ Monte Carlo draws per latitude.

## 5. Frozen Decision Thresholds (Jeffreys Scale)

For each latitude $\phi$, define the Bayes Factor relative to the best-supported latitude $\phi_{\rm ref} = \arg\max_{\phi'} L(\phi')$:
$$BF(\phi) = \frac{P(k_{\rm WA}=0 \mid K, \phi)}{P(k_{\rm WA}=0 \mid K, \phi_{\rm ref})} \in (0, 1]$$
- **$BF(\phi) < 0.10$ ($1/10$)**: **Strong negative evidence** excluding latitude $\phi$.
- **$0.10 \le BF(\phi) < 0.33$ ($1/3$)**: **Moderate negative evidence** against latitude $\phi$.
- **$BF(\phi) \ge 0.33$**: **Weak / Inconclusive** (zero WA finds does NOT statistically exclude latitude $\phi$).

## 6. Frozen Pre-Unblinding Gate

Unblinding (`src/run_unblind.py`) is strictly prohibited until:
1. All 3 models (`model_a_gdp.py`, `model_b_physical.py`, `model_c_bayes.py`) are implemented and committed.
2. `src/run_nulls.py` executes $\ge 4,000$ synthetic injection, null calibration, permutation, and stress trials with:
   - Null False Exclusion Rate (at $BF < 0.10$) $\le 0.02$.
   - Strong-WA-injection ($\rho = 0.50, K = 18$) exclusion power $\ge 0.80$ when $k_{\rm WA} = 0$ and recovery accuracy $\ge 0.80$ when $k_{\rm WA} \sim \text{Binomial}(K, q)$.
   - Scrambled-latitude null (1,000 permutations × 11 bins = 11,000 bin-trials) shows per-bin False Strong-Exclusion Rate ($BF < 0.10$) $\le 0.02$ and quantifies the exact 11-bin family-wise 95th-percentile threshold (`p95_max_neg_log10_bf`) for look-elsewhere-adjusted reporting.
3. `FREEZE.md` and all pre-unblinding code are committed to git.
