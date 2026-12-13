"""Unblinding runner: evaluates frozen Models A, B, and C on (k_WA=0, k_WIO=18) plus GRIEF sensitivities.

MUST ONLY BE EXECUTED AFTER FREEZE.md IS COMMITTED TO GIT AND null_suite.json PASSES ALL GATES!
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from src.effort_model import EffortPrior, compute_region_weighted_r_eff
from src.model_a_gdp import run_model_a
from src.model_b_physical import run_model_b
from src.model_c_bayes import evaluate_hierarchical_bayes


def _serialize_bayes(res) -> dict:
    return {
        "lats": [float(x) for x in res.lats],
        "bf_vs_best": [round(float(x), 6) for x in res.bf_vs_best],
        "log10_bf_vs_best": [round(float(x), 4) for x in res.log10_bf_vs_best],
        "posterior_weights": [round(float(x), 6) for x in res.posterior_weights],
        "best_lat": float(res.best_lat),
        "excluded_strong_lats": res.excluded_strong_lats,
        "excluded_moderate_lats": res.excluded_moderate_lats,
        "inconclusive_lats": res.inconclusive_lats,
    }


def main() -> None:
    data_dir = Path("data")
    out_dir = Path("results")
    out_dir.mkdir(parents=True, exist_ok=True)

    npz_path = str(data_dir / "gdp_tracks_io_2005_2024.npz")
    gdp_means_path = str(data_dir / "gdp_monthlymeans.nc")
    gdp_var_path = str(data_dir / "gdp_variance.nc")
    soda_path = str(data_dir / "soda_surface_2014_2015.nc")
    ascat_path = str(data_dir / "ascat_wind_2014_2016.nc")

    # 1. Model A: Empirical NOAA GDP Drifters (primary: all drifters, buffer=2)
    res_a = run_model_a(npz_path, gdp_means_path, buffer_cells=2, undrogued_only=None)
    res_a_undrog = run_model_a(npz_path, gdp_means_path, buffer_cells=2, undrogued_only=True)
    res_a_drog = run_model_a(npz_path, gdp_means_path, buffer_cells=2, undrogued_only=False)
    res_a_buf1 = run_model_a(npz_path, gdp_means_path, buffer_cells=1, undrogued_only=None)

    # 2. Model B: Physical SODA+ASCAT+GDP Forward Ensemble (primary: windage 0.5-2.0%)
    res_b = run_model_b(
        soda_path, ascat_path, gdp_means_path, gdp_var_path,
        n_per_lat=2000, n_days=1095, windage_range=(0.005, 0.020), buffer_cells=2, seed=20261213
    )
    # Model B sensitivities (for GRIEF.md): zero windage, high windage (2-3%), lon_shift +1 deg
    res_b_w0 = run_model_b(
        soda_path, ascat_path, gdp_means_path, gdp_var_path,
        n_per_lat=1000, n_days=1095, windage_range=(0.0, 0.0001), buffer_cells=2, seed=20261214
    )
    res_b_whigh = run_model_b(
        soda_path, ascat_path, gdp_means_path, gdp_var_path,
        n_per_lat=1000, n_days=1095, windage_range=(0.020, 0.030), buffer_cells=2, seed=20261215
    )
    res_b_lonshift = run_model_b(
        soda_path, ascat_path, gdp_means_path, gdp_var_path,
        n_per_lat=1000, n_days=1095, windage_range=(0.005, 0.020), buffer_cells=2,
        lon_shift_deg=1.0, seed=20261216
    )

    # 3. Model C: Hierarchical Bayesian Zero-WA-Finds Likelihood (primary: k_WA=0, k_WIO=18)
    prior = EffortPrior(log_mean=0.0, log_sigma=0.97)

    c_on_a = evaluate_hierarchical_bayes(
        res_a.lats, res_a.n_pass, res_a.n_wa, res_a.n_wio,
        k_wa=0, k_wio=18, effort_prior=prior, overdispersion_kappa=None, n_mc=4000, seed=5001
    )
    c_on_a_over = evaluate_hierarchical_bayes(
        res_a.lats, res_a.n_pass, res_a.n_wa, res_a.n_wio,
        k_wa=0, k_wio=18, effort_prior=prior, overdispersion_kappa=10.0, n_mc=4000, seed=5002
    )
    c_on_b = evaluate_hierarchical_bayes(
        res_b.lats, res_b.n_particles, res_b.n_wa, res_b.n_wio,
        k_wa=0, k_wio=18, effort_prior=prior, overdispersion_kappa=None, n_mc=4000, seed=5003
    )
    c_on_b_over = evaluate_hierarchical_bayes(
        res_b.lats, res_b.n_particles, res_b.n_wa, res_b.n_wio,
        k_wa=0, k_wio=18, effort_prior=prior, overdispersion_kappa=10.0, n_mc=4000, seed=5004
    )

    # Region-weighted WA effort sensitivity on Model B
    r_eff_reg_b = np.array([
        compute_region_weighted_r_eff(res_b.wa_subregion_counts[float(la)])
        for la in res_b.lats
    ])
    c_on_b_region_weighted = evaluate_hierarchical_bayes(
        res_b.lats, res_b.n_particles, res_b.n_wa, res_b.n_wio,
        k_wa=0, k_wio=18, fixed_r_eff=r_eff_reg_b, overdispersion_kappa=None, n_mc=4000, seed=5005
    )

    # Fixed R_eff sensitivity sweep across [0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0]
    r_sweep_a = {}
    r_sweep_b = {}
    for r_val in [0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0]:
        ra = evaluate_hierarchical_bayes(
            res_a.lats, res_a.n_pass, res_a.n_wa, res_a.n_wio,
            k_wa=0, k_wio=18, fixed_r_eff=r_val, n_mc=2000, seed=6000 + int(r_val * 100)
        )
        rb = evaluate_hierarchical_bayes(
            res_b.lats, res_b.n_particles, res_b.n_wa, res_b.n_wio,
            k_wa=0, k_wio=18, fixed_r_eff=r_val, n_mc=2000, seed=7000 + int(r_val * 100)
        )
        r_sweep_a[str(r_val)] = _serialize_bayes(ra)
        r_sweep_b[str(r_val)] = _serialize_bayes(rb)

    # k_WIO sensitivity sweep (3 confirmed, 10 confirmed+almost-certain, 18 primary, 19+likely)
    k_sweep_a = {}
    k_sweep_b = {}
    for kw in [3, 10, 18, 19]:
        ka = evaluate_hierarchical_bayes(
            res_a.lats, res_a.n_pass, res_a.n_wa, res_a.n_wio,
            k_wa=0, k_wio=kw, effort_prior=prior, n_mc=2000, seed=8000 + kw
        )
        kb = evaluate_hierarchical_bayes(
            res_b.lats, res_b.n_particles, res_b.n_wa, res_b.n_wio,
            k_wa=0, k_wio=kw, effort_prior=prior, n_mc=2000, seed=9000 + kw
        )
        k_sweep_a[str(kw)] = _serialize_bayes(ka)
        k_sweep_b[str(kw)] = _serialize_bayes(kb)

    # Sensitivity on Model A undrogued-only & Model B windage variants
    c_on_a_undrog = evaluate_hierarchical_bayes(
        res_a_undrog.lats, res_a_undrog.n_pass, res_a_undrog.n_wa, res_a_undrog.n_wio,
        k_wa=0, k_wio=18, effort_prior=prior, n_mc=2000, seed=5010
    )
    c_on_b_w0 = evaluate_hierarchical_bayes(
        res_b_w0.lats, res_b_w0.n_particles, res_b_w0.n_wa, res_b_w0.n_wio,
        k_wa=0, k_wio=18, effort_prior=prior, n_mc=2000, seed=5011
    )
    c_on_b_whigh = evaluate_hierarchical_bayes(
        res_b_whigh.lats, res_b_whigh.n_particles, res_b_whigh.n_wa, res_b_whigh.n_wio,
        k_wa=0, k_wio=18, effort_prior=prior, n_mc=2000, seed=5012
    )
    c_on_b_lonshift = evaluate_hierarchical_bayes(
        res_b_lonshift.lats, res_b_lonshift.n_particles, res_b_lonshift.n_wa, res_b_lonshift.n_wio,
        k_wa=0, k_wio=18, effort_prior=prior, n_mc=2000, seed=5013
    )

    output = {
        "model_a_gdp": {
            "lats": [float(x) for x in res_a.lats],
            "lons": [round(float(x), 3) for x in res_a.lons],
            "n_pass": [int(x) for x in res_a.n_pass],
            "n_wa": [int(x) for x in res_a.n_wa],
            "n_wio": [int(x) for x in res_a.n_wio],
            "p_wa_mean": [round(float(x), 5) for x in res_a.p_wa_mean],
            "p_wio_mean": [round(float(x), 5) for x in res_a.p_wio_mean],
            "rho_mean": [round(float(x), 5) for x in res_a.rho_mean],
            "wa_subregion_counts": {str(k): v for k, v in res_a.wa_subregion_counts.items()},
            "undrogued_n_wa": [int(x) for x in res_a_undrog.n_wa],
            "undrogued_n_wio": [int(x) for x in res_a_undrog.n_wio],
            "undrogued_n_pass": [int(x) for x in res_a_undrog.n_pass],
            "drogued_n_wa": [int(x) for x in res_a_drog.n_wa],
            "drogued_n_wio": [int(x) for x in res_a_drog.n_wio],
            "buf1_n_wa": [int(x) for x in res_a_buf1.n_wa],
            "buf1_n_wio": [int(x) for x in res_a_buf1.n_wio],
        },
        "model_b_physical": {
            "lats": [float(x) for x in res_b.lats],
            "lons": [round(float(x), 3) for x in res_b.lons],
            "n_particles": [int(x) for x in res_b.n_particles],
            "n_wa": [int(x) for x in res_b.n_wa],
            "n_wio": [int(x) for x in res_b.n_wio],
            "p_wa_mean": [round(float(x), 5) for x in res_b.p_wa_mean],
            "p_wio_mean": [round(float(x), 5) for x in res_b.p_wio_mean],
            "rho_mean": [round(float(x), 5) for x in res_b.rho_mean],
            "median_wa_days": [
                None if np.isnan(x) else round(float(x), 1) for x in res_b.median_wa_days
            ],
            "median_wio_days": [
                None if np.isnan(x) else round(float(x), 1) for x in res_b.median_wio_days
            ],
            "wa_subregion_counts": {str(k): v for k, v in res_b.wa_subregion_counts.items()},
            "region_weighted_r_eff": [round(float(x), 4) for x in r_eff_reg_b],
            "wind0_n_wa": [int(x) for x in res_b_w0.n_wa],
            "wind0_n_wio": [int(x) for x in res_b_w0.n_wio],
            "windhigh_n_wa": [int(x) for x in res_b_whigh.n_wa],
            "windhigh_n_wio": [int(x) for x in res_b_whigh.n_wio],
            "lonshift_n_wa": [int(x) for x in res_b_lonshift.n_wa],
            "lonshift_n_wio": [int(x) for x in res_b_lonshift.n_wio],
        },
        "model_c_bayes": {
            "primary_on_model_a": _serialize_bayes(c_on_a),
            "overdispersed_on_model_a": _serialize_bayes(c_on_a_over),
            "primary_on_model_b": _serialize_bayes(c_on_b),
            "overdispersed_on_model_b": _serialize_bayes(c_on_b_over),
            "region_weighted_on_model_b": _serialize_bayes(c_on_b_region_weighted),
            "undrogued_on_model_a": _serialize_bayes(c_on_a_undrog),
            "wind0_on_model_b": _serialize_bayes(c_on_b_w0),
            "windhigh_on_model_b": _serialize_bayes(c_on_b_whigh),
            "lonshift_on_model_b": _serialize_bayes(c_on_b_lonshift),
            "r_eff_sweep_model_a": r_sweep_a,
            "r_eff_sweep_model_b": r_sweep_b,
            "k_wio_sweep_model_a": k_sweep_a,
            "k_wio_sweep_model_b": k_sweep_b,
        },
    }

    out_path = out_dir / "unblind_results.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n")
    print("Wrote", out_path)


if __name__ == "__main__":
    main()
