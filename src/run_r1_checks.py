"""Post-freeze R1 referee verification & sensitivity script (results/r1_checks.json).

Reproducibly computes on M4:
  1. High-n_mc (200,000 x 5 seeds) + Common Random Numbers (CRN) MC convergence for
     Model C (Primary Binomial and Overdispersed Beta-Binomial kappa=10) on Model A.
  2. Unique-drifter overlap audit (526 unique drifters across 1,894 crossings; shared WA
     drifters between -38S and -40S), strictly disjoint dlat_box=1.0 sensitivity, and
     drifter-level permutation null (1,000 trials).
  3. ASSUMPTIONS.md A3 checks: terminal-fix-only beaching, buffer width (0.25 deg, 1.0 deg),
     and +/-1.0 deg 7th-arc longitude shift on Model A.
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.special import logsumexp

from src.effort_model import EffortPrior
from src.geometry import CoastMask, seventh_arc_points
from src.model_a_gdp import load_gdp_tracks, run_model_a
from src.model_c_bayes import evaluate_hierarchical_bayes, log_betabinom_pmf, log_binom_pmf


def evaluate_bayes_crn(
    lats: np.ndarray,
    n_total: np.ndarray,
    n_wa: np.ndarray,
    n_wio: np.ndarray,
    k_wa: int = 0,
    k_wio: int = 18,
    overdispersion_kappa: float | None = None,
    n_mc: int = 200_000,
    seed: int = 101,
) -> np.ndarray:
    """High-precision CRN (shared R_eff draws across all bins) Bayes factors vs best lat."""
    rng = np.random.default_rng(seed)
    prior = EffortPrior(log_mean=0.0, log_sigma=0.97)
    r_shared = prior.sample(rng, n_mc)  # Common Random Numbers across all 11 bins
    k_tot = k_wa + k_wio
    log_ml = np.zeros(len(lats), dtype=np.float64)
    for bi in range(len(lats)):
        g_wa = rng.gamma(n_wa[bi] + 0.5, 1.0, size=n_mc)
        g_wio = rng.gamma(n_wio[bi] + 0.5, 1.0, size=n_mc)
        rho_s = g_wa / np.maximum(g_wio, 1e-12)
        q_s = (r_shared * rho_s) / (1.0 + r_shared * rho_s)
        if overdispersion_kappa is None:
            ll = log_binom_pmf(k_wa, k_tot, q_s)
        else:
            ll = log_betabinom_pmf(k_wa, k_tot, q_s, kappa=overdispersion_kappa)
        log_ml[bi] = float(logsumexp(ll) - np.log(n_mc))
    return np.exp(log_ml - np.max(log_ml))


def run_drifter_overlap_and_terminal_checks(
    npz_path: str, gdp_means_path: str, dlat_box: float = 2.0, dlon_box: float = 3.0
) -> dict:
    """Audit unique drifter counts, cross-bin WA overlap, drifter-level permutation null,
    and terminal-fix-only beaching."""
    tracks = load_gdp_tracks(npz_path)
    coast = CoastMask(gdp_means_path, buffer_cells=2)
    lats, lons = seventh_arc_points()

    did = tracks["drifter_id"]
    t = tracks["time_sec"]
    lat = tracks["lat"]
    lon = tracks["lon"]

    is_wa = coast.is_wa_coast(lat, lon)
    is_wio = coast.is_wio_coast(lat, lon)

    uniq_ids, start_idx, counts = np.unique(did, return_index=True, return_counts=True)
    end_idx = start_idx + counts

    max_sec = int(1095.0 * 86400.0)
    n_bins = len(lats)

    wa_ids_by_bin: list[set[int]] = [set() for _ in range(n_bins)]
    all_crossing_ids: set[int] = set()
    drifter_bin_map: dict[int, list[int]] = {}
    drifter_outcome_map: dict[int, int] = {}  # terminal/first outcome for drifter-level perm

    # Terminal-fix-only counts
    term_n_pass = np.zeros(n_bins, dtype=np.int64)
    term_n_wa = np.zeros(n_bins, dtype=np.int64)
    term_n_wio = np.zeros(n_bins, dtype=np.int64)

    for d_id, s, e in zip(uniq_ids, start_idx, end_idx):
        tr_lat = lat[s:e]
        tr_lon = lon[s:e]
        tr_t = t[s:e]
        tr_wa = is_wa[s:e]
        tr_wio = is_wio[s:e]

        if tr_lon.max() < (lons.min() - dlon_box) or tr_lon.min() > (lons.max() + dlon_box):
            continue
        if tr_lat.max() < (lats.min() - dlat_box) or tr_lat.min() > (lats.max() + dlat_box):
            continue

        # Terminal fix outcome (final recorded fix of drifter)
        final_wa = bool(tr_wa[-1])
        final_wio = bool(tr_wio[-1]) and not final_wa

        d_int = int(d_id)
        for bi in range(n_bins):
            in_box = (np.abs(tr_lat - lats[bi]) <= dlat_box) & (
                np.abs(tr_lon - lons[bi]) <= dlon_box
            )
            if not np.any(in_box):
                continue
            i0 = int(np.argmax(in_box))
            t0 = tr_t[i0]
            fwd = (tr_t > t0) & (tr_t <= t0 + max_sec)
            wa_hits = np.flatnonzero(fwd & tr_wa)
            wio_hits = np.flatnonzero(fwd & tr_wio)
            f_wa = int(wa_hits[0]) if wa_hits.size > 0 else 10**9
            f_wio = int(wio_hits[0]) if wio_hits.size > 0 else 10**9

            all_crossing_ids.add(d_int)
            drifter_bin_map.setdefault(d_int, []).append(bi)

            if f_wa < f_wio:
                wa_ids_by_bin[bi].add(d_int)
                drifter_outcome_map[d_int] = 1
            elif f_wio < f_wa:
                drifter_outcome_map.setdefault(d_int, 2)
            else:
                drifter_outcome_map.setdefault(d_int, 0)

            # Terminal-fix-only within 3-year forward window
            term_n_pass[bi] += 1
            if tr_t[-1] > t0 and tr_t[-1] <= t0 + max_sec:
                if final_wa:
                    term_n_wa[bi] += 1
                elif final_wio:
                    term_n_wio[bi] += 1

    # Overlap between -38S (idx 9) and -40S (idx 10), and -36S (idx 8) and -38S (idx 9)
    shared_38_40 = len(wa_ids_by_bin[9].intersection(wa_ids_by_bin[10]))
    shared_36_38 = len(wa_ids_by_bin[8].intersection(wa_ids_by_bin[9]))

    # Drifter-level permutation null (1,000 trials permuting outcomes across unique drifters)
    d_list = sorted(drifter_bin_map.keys())
    n_drifters = len(d_list)
    outcomes_vec = np.array([drifter_outcome_map[d] for d in d_list], dtype=np.int8)
    # Build incidence matrix (n_drifters, n_bins)
    inc = np.zeros((n_drifters, n_bins), dtype=np.int64)
    for row, d in enumerate(d_list):
        for bi in drifter_bin_map[d]:
            inc[row, bi] = 1
    n_pass_fixed = inc.sum(axis=0)

    rng = np.random.default_rng(7707)
    prior = EffortPrior()
    n_mc_perm = 256
    r_draws = prior.sample(rng, n_mc_perm)
    n_perm = 1000
    max_neg_log10 = np.zeros(n_perm, dtype=np.float64)
    n_strong = np.zeros(n_perm, dtype=np.int64)
    for tr in range(n_perm):
        perm_out = rng.permutation(outcomes_vec)
        n_wa_p = inc[perm_out == 1].sum(axis=0)
        n_wio_p = inc[perm_out == 2].sum(axis=0)
        g_wa = rng.gamma(n_wa_p[:, None] + 0.5, 1.0, size=(n_bins, n_mc_perm))
        g_wio = rng.gamma(n_wio_p[:, None] + 0.5, 1.0, size=(n_bins, n_mc_perm))
        rho = g_wa / np.maximum(g_wio, 1e-12)
        q = (rho * r_draws[None, :]) / (1.0 + rho * r_draws[None, :])
        ll = 18.0 * np.log(np.clip(1.0 - q, 1e-12, 1.0))
        log_ml = logsumexp(ll, axis=1) - np.log(n_mc_perm)
        log10_bf = (log_ml - np.max(log_ml)) / np.log(10.0)
        max_neg_log10[tr] = float(-np.min(log10_bf))
        n_strong[tr] = int(np.sum(log10_bf < -1.0))

    # Terminal-fix-only Bayes factors (high precision CRN)
    term_bf = evaluate_bayes_crn(
        lats, term_n_pass, term_n_wa, term_n_wio, k_wa=0, k_wio=18,
        overdispersion_kappa=None, n_mc=100_000, seed=8801
    )

    return {
        "n_unique_drifters": n_drifters,
        "total_crossings": int(n_pass_fixed.sum()),
        "shared_wa_drifters_38S_40S": shared_38_40,
        "wa_drifters_38S": len(wa_ids_by_bin[9]),
        "wa_drifters_40S": len(wa_ids_by_bin[10]),
        "shared_wa_drifters_36S_38S": shared_36_38,
        "drifter_level_perm_null": {
            "n_trials": n_perm,
            "p95_max_neg_log10_bf": round(float(np.percentile(max_neg_log10, 95)), 4),
            "per_bin_fer": round(float(np.sum(n_strong) / (n_perm * n_bins)), 5),
            "fwer": round(float(np.mean(n_strong > 0)), 4),
        },
        "terminal_fix_only": {
            "n_pass": [int(x) for x in term_n_pass],
            "n_wa": [int(x) for x in term_n_wa],
            "n_wio": [int(x) for x in term_n_wio],
            "bf_38S": round(float(term_bf[9]), 5),
            "bf_40S": round(float(term_bf[10]), 5),
            "best_lat": float(lats[int(np.argmax(term_bf))]),
        },
    }


def main() -> None:
    data_dir = Path("data")
    out_dir = Path("results")
    out_dir.mkdir(parents=True, exist_ok=True)
    npz_path = str(data_dir / "gdp_tracks_io_2005_2024.npz")
    gdp_means_path = str(data_dir / "gdp_monthlymeans.nc")

    # 1. Primary Model A counts
    res_a = run_model_a(npz_path, gdp_means_path, dlat_box=2.0, buffer_cells=2)

    # High-n_mc (200,000 x 5 seeds) convergence check (both standard & CRN)
    seeds = [101, 102, 103, 104, 105]
    prim_40 = []
    prim_38 = []
    over_40 = []
    over_38 = []
    for sd in seeds:
        bf_p = evaluate_bayes_crn(
            res_a.lats, res_a.n_pass, res_a.n_wa, res_a.n_wio,
            k_wa=0, k_wio=18, overdispersion_kappa=None, n_mc=200_000, seed=sd
        )
        bf_o = evaluate_bayes_crn(
            res_a.lats, res_a.n_pass, res_a.n_wa, res_a.n_wio,
            k_wa=0, k_wio=18, overdispersion_kappa=10.0, n_mc=200_000, seed=sd
        )
        prim_38.append(float(bf_p[9]))
        prim_40.append(float(bf_p[10]))
        over_38.append(float(bf_o[9]))
        over_40.append(float(bf_o[10]))

    # 2. Unique drifter overlap, drifter-level permutation null, and terminal-fix-only
    overlap_term = run_drifter_overlap_and_terminal_checks(npz_path, gdp_means_path, dlat_box=2.0)

    # Strictly disjoint latitude bins (dlat_box = 1.0 deg)
    res_disjoint = run_model_a(npz_path, gdp_means_path, dlat_box=1.0, buffer_cells=2)
    bf_disjoint = evaluate_bayes_crn(
        res_disjoint.lats, res_disjoint.n_pass, res_disjoint.n_wa, res_disjoint.n_wio,
        k_wa=0, k_wio=18, overdispersion_kappa=None, n_mc=100_000, seed=9001
    )
    disjoint_overlap = run_drifter_overlap_and_terminal_checks(
        npz_path, gdp_means_path, dlat_box=1.0
    )

    # 3. Buffer width (buf=1: 0.25 deg, buf=4: 1.0 deg) & +/-1 deg lon shift on Model A
    res_buf1 = run_model_a(npz_path, gdp_means_path, dlat_box=2.0, buffer_cells=1)
    res_buf4 = run_model_a(npz_path, gdp_means_path, dlat_box=2.0, buffer_cells=4)
    res_lon_p1 = run_model_a(npz_path, gdp_means_path, dlat_box=2.0, buffer_cells=2, lon_shift_deg=1.0)
    res_lon_m1 = run_model_a(npz_path, gdp_means_path, dlat_box=2.0, buffer_cells=2, lon_shift_deg=-1.0)

    bf_buf1 = evaluate_bayes_crn(
        res_buf1.lats, res_buf1.n_pass, res_buf1.n_wa, res_buf1.n_wio, n_mc=100_000, seed=9101
    )
    bf_buf4 = evaluate_bayes_crn(
        res_buf4.lats, res_buf4.n_pass, res_buf4.n_wa, res_buf4.n_wio, n_mc=100_000, seed=9102
    )
    bf_lon_p1 = evaluate_bayes_crn(
        res_lon_p1.lats, res_lon_p1.n_pass, res_lon_p1.n_wa, res_lon_p1.n_wio, n_mc=100_000, seed=9103
    )
    bf_lon_m1 = evaluate_bayes_crn(
        res_lon_m1.lats, res_lon_m1.n_pass, res_lon_m1.n_wa, res_lon_m1.n_wio, n_mc=100_000, seed=9104
    )

    summary = {
        "mc_convergence_200k_crn": {
            "n_mc_per_seed": 200_000,
            "seeds": seeds,
            "primary_bf_40S_mean": round(float(np.mean(prim_40)), 6),
            "primary_bf_40S_std": round(float(np.std(prim_40, ddof=1)), 6),
            "primary_bf_38S_mean": round(float(np.mean(prim_38)), 6),
            "primary_bf_38S_std": round(float(np.std(prim_38, ddof=1)), 6),
            "overdispersed_k10_bf_40S_mean": round(float(np.mean(over_40)), 6),
            "overdispersed_k10_bf_40S_std": round(float(np.std(over_40, ddof=1)), 6),
            "overdispersed_k10_bf_38S_mean": round(float(np.mean(over_38)), 6),
            "overdispersed_k10_bf_38S_std": round(float(np.std(over_38, ddof=1)), 6),
        },
        "overlap_and_terminal": overlap_term,
        "disjoint_dlat_1deg": {
            "n_unique_drifters": disjoint_overlap["n_unique_drifters"],
            "n_pass": [int(x) for x in res_disjoint.n_pass],
            "n_wa": [int(x) for x in res_disjoint.n_wa],
            "n_wio": [int(x) for x in res_disjoint.n_wio],
            "bf_vs_best": [round(float(x), 5) for x in bf_disjoint],
            "bf_38S": round(float(bf_disjoint[9]), 5),
            "bf_40S": round(float(bf_disjoint[10]), 5),
            "neg_log10_bf_40S": round(float(-np.log10(bf_disjoint[10])), 4),
            "drifter_level_perm_p95": disjoint_overlap["drifter_level_perm_null"]["p95_max_neg_log10_bf"],
        },
        "model_a_a3_sensitivities": {
            "buf1_025deg_bf_40S": round(float(bf_buf1[10]), 5),
            "buf4_100deg_bf_40S": round(float(bf_buf4[10]), 5),
            "lon_shift_plus1_bf_40S": round(float(bf_lon_p1[10]), 5),
            "lon_shift_minus1_bf_40S": round(float(bf_lon_m1[10]), 5),
        },
    }

    out_path = out_dir / "r1_checks.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
