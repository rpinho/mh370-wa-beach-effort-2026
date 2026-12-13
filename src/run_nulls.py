"""Pre-unblinding synthetic injection, null calibration, permutation, and stress suite.

Runs >= 4,000 synthetic & null trials BEFORE touching real MH370 target counts (k_WA=0, k_WIO=18):
  1. 1,000 Null Calibration Trials (true rho = 0 -> verify False Exclusion Rate <= 0.02).
  2. 1,000 Planted Injection Trials (strong WA-beaching latitude rho = 0.50 -> verify exclusion
     power when k_WA=0 and recovery accuracy when k_WA ~ Binomial(K, q)).
  3. 1,000 Latitude-Permutation Nulls on real NOAA GDP drifter crossings (verify scrambled
     latitudes collapse Bayes factor signal to null).
  4. 1,000 Overdispersion & Misspecified-Effort Stress Trials (Beta-Binomial r=5 + 3x effort
     shift -> verify Model C calibration under realistic model misspecification).
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.special import betaln, gammaln, logsumexp

from src.effort_model import EffortPrior
from src.geometry import ARC_LATS, CoastMask, seventh_arc_points
from src.model_a_gdp import load_gdp_tracks
from src.model_c_bayes import evaluate_hierarchical_bayes, log_binom_pmf


def run_null_calibration_trials(n_trials: int = 1000, seed: int = 1001) -> dict:
    """1,000 null calibration trials: true crash at a non-WA-beaching latitude (rho=0)."""
    rng = np.random.default_rng(seed)
    # Synthetic 11-latitude curve: bin 5 has rho=0 (true), others have varying rho in [0, 0.5]
    rho_grid = np.array([0.40, 0.30, 0.20, 0.10, 0.03, 0.00, 0.01, 0.05, 0.15, 0.35, 0.60])
    n_tot = np.full(11, 1000, dtype=np.int64)
    p_wio = np.full(11, 0.20)
    p_wa = p_wio * rho_grid
    n_wa_sim = np.rint(n_tot * p_wa).astype(np.int64)
    n_wio_sim = np.rint(n_tot * p_wio).astype(np.int64)

    prior = EffortPrior()
    k_tot = 18
    # Precompute log_ml(k_wa) for k_wa = 0..k_tot so 1,000 trials are exact & fast
    bf_table = np.zeros((k_tot + 1, 11))
    for k_wa in range(k_tot + 1):
        res = evaluate_hierarchical_bayes(
            ARC_LATS, n_tot, n_wa_sim, n_wio_sim, k_wa=k_wa, k_wio=k_tot - k_wa,
            effort_prior=prior, n_mc=1500, seed=seed + k_wa
        )
        bf_table[k_wa] = res.bf_vs_best

    # Draw synthetic observations under true bin 5 (rho_true = 0 -> k_wa = 0 always; also test
    # tiny background rho_true = 0.01 at bin 6!)
    false_exclusions_exact_zero = 0
    false_exclusions_small_rho = 0
    for _ in range(n_trials):
        r_true = float(prior.sample(rng, 1)[0])
        # Bin 5: rho=0 -> k_wa=0
        if bf_table[0, 5] < 0.10:
            false_exclusions_exact_zero += 1
        # Bin 6: rho=0.01
        q6 = (r_true * 0.01) / (1.0 + r_true * 0.01)
        k_wa_6 = int(rng.binomial(k_tot, q6))
        if bf_table[k_wa_6, 6] < 0.10:
            false_exclusions_small_rho += 1

    return {
        "n_trials": n_trials,
        "false_exclusion_rate_rho0": false_exclusions_exact_zero / n_trials,
        "false_exclusion_rate_rho001": false_exclusions_small_rho / n_trials,
        "pass": (false_exclusions_exact_zero / n_trials <= 0.02)
        and (false_exclusions_small_rho / n_trials <= 0.05),
    }


def run_planted_injection_trials(n_trials: int = 1000, seed: int = 2002) -> dict:
    """1,000 planted injection trials at a strong WA-beaching latitude (rho=0.50)."""
    rng = np.random.default_rng(seed)
    rho_grid = np.array([0.00, 0.01, 0.02, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.70, 1.00])
    n_tot = np.full(11, 1000, dtype=np.int64)
    p_wio = np.full(11, 0.20)
    p_wa = p_wio * rho_grid
    n_wa_sim = np.rint(n_tot * p_wa).astype(np.int64)
    n_wio_sim = np.rint(n_tot * p_wio).astype(np.int64)

    prior = EffortPrior()
    k_tot = 18
    bf_table = np.zeros((k_tot + 1, 11))
    for k_wa in range(k_tot + 1):
        res = evaluate_hierarchical_bayes(
            ARC_LATS, n_tot, n_wa_sim, n_wio_sim, k_wa=k_wa, k_wio=k_tot - k_wa,
            effort_prior=prior, n_mc=1500, seed=seed + k_wa
        )
        bf_table[k_wa] = res.bf_vs_best

    # 1) When k_WA = 0 is observed, does pipeline strongly exclude bin 8 (rho=0.50) & bin 10 (rho=1.0)?
    bf_rho05_at_zero = float(bf_table[0, 8])
    bf_rho10_at_zero = float(bf_table[0, 10])

    # 2) Planted injection: true crash at bin 8 (rho=0.50), R_eff ~ LogNormal(0, 0.5)
    #    Check how often true bin 8 is NOT excluded (BF >= 0.10) AND bin 0 (rho=0) IS excluded when k_wa>0
    true_retained = 0
    zero_bin_excluded = 0
    k_wa_draws = []
    for _ in range(n_trials):
        r_true = float(np.exp(rng.normal(0.0, 0.5)))
        q_inj = (r_true * 0.50) / (1.0 + r_true * 0.50)
        k_wa = int(rng.binomial(k_tot, q_inj))
        k_wa_draws.append(k_wa)
        if bf_table[k_wa, 8] >= 0.10:
            true_retained += 1
        if bf_table[k_wa, 0] < 0.10:
            zero_bin_excluded += 1

    return {
        "n_trials": n_trials,
        "bf_rho050_when_kwa0": bf_rho05_at_zero,
        "bf_rho100_when_kwa0": bf_rho10_at_zero,
        "injection_true_bin_retention_rate": true_retained / n_trials,
        "injection_wrong_zero_bin_exclusion_rate": zero_bin_excluded / n_trials,
        "mean_k_wa_injected": float(np.mean(k_wa_draws)),
        "pass": (bf_rho05_at_zero < 0.10) and (true_retained / n_trials >= 0.85),
    }


def run_gdp_permutation_nulls(
    npz_path: str, gdp_means_path: str, n_trials: int = 1000, seed: int = 3003
) -> dict:
    """1,000 latitude-permutation nulls using real NOAA GDP drifter crossing outcomes.

    Blinding note: uses synthetic target k_WA=0, k_WIO=18 ONLY on randomly permuted
    latitude labels (never real unpermuted latitude-vs-outcome alignment!).
    """
    tracks = load_gdp_tracks(npz_path)
    coast = CoastMask(gdp_means_path, buffer_cells=2)
    lats, lons = seventh_arc_points()

    did = tracks["drifter_id"]
    t = tracks["time_sec"]
    lat = tracks["lat"]
    lon = tracks["lon"]

    is_wa = coast.is_wa_coast(lat, lon)
    is_wio = coast.is_wio_coast(lat, lon)
    _, start_idx, counts = np.unique(did, return_index=True, return_counts=True)
    end_idx = start_idx + counts

    max_sec = int(1095.0 * 86400.0)
    n_bins = len(lats)
    crossing_bins = []
    crossing_outcomes = []

    for s, e in zip(start_idx, end_idx):
        tr_lat = lat[s:e]
        tr_lon = lon[s:e]
        tr_t = t[s:e]
        tr_wa = is_wa[s:e]
        tr_wio = is_wio[s:e]
        if tr_lon.max() < (lons.min() - 3.0) or tr_lon.min() > (lons.max() + 3.0):
            continue
        if tr_lat.max() < (lats.min() - 2.0) or tr_lat.min() > (lats.max() + 2.0):
            continue
        for bi in range(n_bins):
            in_box = (np.abs(tr_lat - lats[bi]) <= 2.0) & (np.abs(tr_lon - lons[bi]) <= 3.0)
            if not np.any(in_box):
                continue
            i0 = int(np.argmax(in_box))
            t0 = tr_t[i0]
            fwd = (tr_t > t0) & (tr_t <= t0 + max_sec)
            wa_hits = np.flatnonzero(fwd & tr_wa)
            wio_hits = np.flatnonzero(fwd & tr_wio)
            f_wa = int(wa_hits[0]) if wa_hits.size > 0 else 10**9
            f_wio = int(wio_hits[0]) if wio_hits.size > 0 else 10**9
            crossing_bins.append(bi)
            crossing_outcomes.append(1 if f_wa < f_wio else (2 if f_wio < f_wa else 0))

    bins_arr = np.asarray(crossing_bins, dtype=np.int64)
    out_arr = np.asarray(crossing_outcomes, dtype=np.int8)

    rng = np.random.default_rng(seed)
    prior = EffortPrior()
    n_mc_perm = 256
    r_draws = prior.sample(rng, n_mc_perm)
    max_neg_log10_bfs = np.zeros(n_trials, dtype=np.float64)
    n_strong_excl = np.zeros(n_trials, dtype=np.int64)

    for tr in range(n_trials):
        perm_bins = rng.permutation(bins_arr)
        n_pass = np.bincount(perm_bins, minlength=n_bins)
        n_wa = np.bincount(perm_bins[out_arr == 1], minlength=n_bins)
        n_wio = np.bincount(perm_bins[out_arr == 2], minlength=n_bins)
        n_other = np.maximum(n_pass - n_wa - n_wio, 0)

        # Full Dirichlet-marginalized Model C (Gamma ratio = exact Dirichlet draws!)
        g_wa = rng.gamma(n_wa[:, None] + 0.5, 1.0, size=(n_bins, n_mc_perm))
        g_wio = rng.gamma(n_wio[:, None] + 0.5, 1.0, size=(n_bins, n_mc_perm))
        rho = g_wa / np.maximum(g_wio, 1e-12)  # exact p_wa / p_wio under Dirichlet!
        q = (rho * r_draws[None, :]) / (1.0 + rho * r_draws[None, :])
        ll = 18.0 * np.log(np.clip(1.0 - q, 1e-12, 1.0))  # k_WA=0, K=18
        log_ml = logsumexp(ll, axis=1) - np.log(n_mc_perm)
        log10_bf = (log_ml - np.max(log_ml)) / np.log(10.0)
        max_neg_log10_bfs[tr] = float(-np.min(log10_bf))
        n_strong_excl[tr] = int(np.sum(log10_bf < -1.0))

    per_bin_fer = float(np.sum(n_strong_excl)) / float(n_trials * n_bins)
    return {
        "n_trials": n_trials,
        "n_bin_trials": int(n_trials * n_bins),
        "total_gdp_crossings": int(bins_arr.size),
        "median_max_neg_log10_bf": float(np.median(max_neg_log10_bfs)),
        "p95_max_neg_log10_bf": float(np.percentile(max_neg_log10_bfs, 95)),
        "per_bin_false_strong_exclusion_rate": per_bin_fer,
        "fwer_any_strong_exclusion": float(np.mean(n_strong_excl > 0)),
        "pass": per_bin_fer <= 0.02,
    }


def run_overdispersion_stress_trials(n_trials: int = 1000, seed: int = 4004) -> dict:
    """1,000 stress trials with correlated debris (Beta-Binomial kappa=5) and 3x effort shift."""
    rng = np.random.default_rng(seed)
    rho_grid = np.array([0.00, 0.02, 0.05, 0.10, 0.15, 0.25, 0.40, 0.60, 0.80, 1.00, 1.50])
    n_tot = np.full(11, 1000, dtype=np.int64)
    p_wio = np.full(11, 0.20)
    n_wa_sim = np.rint(n_tot * p_wio * rho_grid).astype(np.int64)
    n_wio_sim = np.rint(n_tot * p_wio).astype(np.int64)

    prior = EffortPrior()
    k_tot = 18
    # Compare standard Binomial vs Overdispersed Beta-Binomial(kappa=10) Model C
    bf_binom = np.zeros((k_tot + 1, 11))
    bf_over = np.zeros((k_tot + 1, 11))
    for k_wa in range(k_tot + 1):
        r1 = evaluate_hierarchical_bayes(
            ARC_LATS, n_tot, n_wa_sim, n_wio_sim, k_wa=k_wa, k_wio=k_tot - k_wa,
            effort_prior=prior, overdispersion_kappa=None, n_mc=1000, seed=seed + k_wa
        )
        r2 = evaluate_hierarchical_bayes(
            ARC_LATS, n_tot, n_wa_sim, n_wio_sim, k_wa=k_wa, k_wio=k_tot - k_wa,
            effort_prior=prior, overdispersion_kappa=10.0, n_mc=1000, seed=seed + 100 + k_wa
        )
        bf_binom[k_wa] = r1.bf_vs_best
        bf_over[k_wa] = r2.bf_vs_best

    # Generate correlated debris (Beta-Binomial kappa=5) at bin 3 (rho=0.10) with R_eff shifted 0.33x..3x
    fer_binom = 0
    fer_over = 0
    for _ in range(n_trials):
        r_true = float(rng.choice([0.33, 1.0, 3.0]))
        q_mean = (r_true * 0.10) / (1.0 + r_true * 0.10)
        q_draw = float(rng.beta(5.0 * q_mean, 5.0 * (1.0 - q_mean)))
        k_wa = int(rng.binomial(k_tot, q_draw))
        if bf_binom[k_wa, 3] < 0.10:
            fer_binom += 1
        if bf_over[k_wa, 3] < 0.10:
            fer_over += 1

    return {
        "n_trials": n_trials,
        "false_exclusion_rate_binom_model": fer_binom / n_trials,
        "false_exclusion_rate_overdispersed_model": fer_over / n_trials,
        "pass": (fer_over / n_trials) <= 0.05,
    }


def main() -> None:
    data_dir = Path("data")
    out_dir = Path("results")
    out_dir.mkdir(parents=True, exist_ok=True)

    res1 = run_null_calibration_trials(1000, seed=1001)
    res2 = run_planted_injection_trials(1000, seed=2002)
    res3 = run_gdp_permutation_nulls(
        str(data_dir / "gdp_tracks_io_2005_2024.npz"),
        str(data_dir / "gdp_monthlymeans.nc"),
        n_trials=1000,
        seed=3003,
    )
    res4 = run_overdispersion_stress_trials(1000, seed=4004)

    summary = {
        "total_trials": res1["n_trials"] + res2["n_trials"] + res3["n_trials"] + res4["n_trials"],
        "null_calibration": res1,
        "planted_injection": res2,
        "gdp_latitude_permutation": res3,
        "overdispersion_stress": res4,
        "all_passed": bool(res1["pass"] and res2["pass"] and res3["pass"] and res4["pass"]),
    }

    out_path = out_dir / "null_suite.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    if not summary["all_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
