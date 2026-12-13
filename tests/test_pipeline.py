"""Permanent pytest regression tests for mh370_wa_beach_effort."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pytest

from src.effort_model import EffortPrior, compute_region_weighted_r_eff
from src.geometry import (
    ARC_LATS,
    CoastMask,
    classify_wa_subregion,
    seventh_arc_lon,
    seventh_arc_points,
)
from src.model_c_bayes import evaluate_hierarchical_bayes, log_betabinom_pmf, log_binom_pmf


def test_seventh_arc_geometry_matches_csiro_atsb():
    """Verify spherical 7th-arc formula matches published CSIRO/ATSB waypoints within <0.8 deg."""
    # CSIRO 2017 focal point: 35.6S, 92.8E
    lon_356 = float(seventh_arc_lon(-35.6))
    assert abs(lon_356 - 92.8) < 0.25, f"Expected ~92.8E at 35.6S, got {lon_356}"

    # ATSB southern corridor near 38.0S, ~89.2E
    lon_380 = float(seventh_arc_lon(-38.0))
    assert 88.5 < lon_380 < 90.2, f"Expected ~89.2E at 38.0S, got {lon_380}"

    # Monotonic westward curve as latitude moves south from 20S to 40S
    lats, lons = seventh_arc_points()
    assert len(lats) == 11
    assert np.all(np.diff(lons) < 0.0), "7th arc must curve monotonically west going south"


def test_wa_subregion_classifier():
    """Verify WA coastal subregion boundaries."""
    lats = np.array([-18.0, -25.0, -32.0, -35.0, -21.1])
    lons = np.array([122.0, 113.5, 115.7, 118.0, 55.5])
    codes = classify_wa_subregion(lats, lons)
    assert list(codes) == [1, 2, 3, 4, 0]


def test_region_weighted_effort_bounds():
    """Perth/SW-dominated landings must yield higher R_eff than Kimberley-dominated landings."""
    r_sw = compute_region_weighted_r_eff({1: 0, 2: 0, 3: 100, 4: 0})
    r_kimb = compute_region_weighted_r_eff({1: 100, 2: 0, 3: 0, 4: 0})
    assert r_sw > 5.0 * r_kimb
    assert compute_region_weighted_r_eff({}) == 1.0


def test_model_c_monotonicity_and_overdispersion():
    """Verify exact Bayesian identities:
    1. Higher rho yields strictly lower BF when k_WA=0.
    2. Higher fixed R_eff yields strictly stronger exclusion of rho>0 when k_WA=0.
    3. Beta-Binomial overdispersion weakens exclusion relative to Binomial.
    4. Exact reproducibility under fixed seed.
    """
    n_tot = np.full(11, 2000, dtype=np.int64)
    n_wio = np.full(11, 400, dtype=np.int64)
    n_wa = np.array([0, 2, 5, 10, 20, 40, 80, 120, 200, 300, 400], dtype=np.int64)

    r_low = evaluate_hierarchical_bayes(
        ARC_LATS, n_tot, n_wa, n_wio, k_wa=0, k_wio=18, fixed_r_eff=0.5, n_mc=1000, seed=42
    )
    r_high = evaluate_hierarchical_bayes(
        ARC_LATS, n_tot, n_wa, n_wio, k_wa=0, k_wio=18, fixed_r_eff=2.0, n_mc=1000, seed=42
    )
    # Monotonic decrease in BF with increasing n_wa
    assert np.all(np.diff(r_low.bf_vs_best) <= 1e-6)
    # Higher R_eff strictly lowers BF at high-rho bins
    assert r_high.bf_vs_best[-1] < r_low.bf_vs_best[-1]

    # Overdispersion must weaken extreme exclusion
    r_bin = evaluate_hierarchical_bayes(
        ARC_LATS, n_tot, n_wa, n_wio, k_wa=0, k_wio=18,
        effort_prior=EffortPrior(), overdispersion_kappa=None, n_mc=1500, seed=99
    )
    r_over = evaluate_hierarchical_bayes(
        ARC_LATS, n_tot, n_wa, n_wio, k_wa=0, k_wio=18,
        effort_prior=EffortPrior(), overdispersion_kappa=10.0, n_mc=1500, seed=99
    )
    assert r_over.bf_vs_best[-1] > r_bin.bf_vs_best[-1]

    # Exact determinism
    r_bin_dup = evaluate_hierarchical_bayes(
        ARC_LATS, n_tot, n_wa, n_wio, k_wa=0, k_wio=18,
        effort_prior=EffortPrior(), overdispersion_kappa=None, n_mc=1500, seed=99
    )
    assert np.allclose(r_bin.bf_vs_best, r_bin_dup.bf_vs_best, atol=0.0)


def test_pmf_normalization():
    """Verify Binomial and Beta-Binomial PMFs sum to 1.0."""
    q = np.array([0.1, 0.5, 0.85])
    n = 18
    s_bin = sum(np.exp(log_binom_pmf(k, n, q)) for k in range(n + 1))
    s_bb = sum(np.exp(log_betabinom_pmf(k, n, q, kappa=10.0)) for k in range(n + 1))
    assert np.allclose(s_bin, 1.0, atol=1e-10)
    assert np.allclose(s_bb, 1.0, atol=1e-10)


def test_coast_mask_landmarks_if_data_present():
    """Verify Perth (WA), Reunion (WIO), Madagascar (WIO), and mid-ocean (neither) on real mask."""
    p = Path("data/gdp_monthlymeans.nc")
    if not p.exists():
        pytest.skip("Raw ocean data not present in this checkout")
    mask = CoastMask(str(p), buffer_cells=2)
    # Perth offshore (-32.0, 115.4) -> WA coast
    assert bool(mask.is_wa_coast(np.array([-32.0]), np.array([115.4]))[0])
    # Reunion (-21.1, 55.5) -> WIO coast
    assert bool(mask.is_wio_coast(np.array([-21.1]), np.array([55.5]))[0])
    # Madagascar east coast (-18.0, 49.6) -> WIO coast
    assert bool(mask.is_wio_coast(np.array([-18.0]), np.array([49.6]))[0])
    # 7th arc mid-ocean (-35.6, 92.8) -> neither
    assert not bool(mask.is_wa_coast(np.array([-35.6]), np.array([92.8]))[0])
    assert not bool(mask.is_wio_coast(np.array([-35.6]), np.array([92.8]))[0])


def test_regression_dirichlet_prevents_small_sample_overexclusion():
    """Regression test: Dirichlet marginalization must soften extreme exclusion when n_pass is small.

    Caught during pre-unblinding GDP permutation nulls: plug-in point estimates of rho=n_wa/n_wio
    ignore finite-sample uncertainty and inflate false exclusions when n_pass is small.
    """
    # Small-sample noisy counts (n_pass=30, n_wa=3, n_wio=3) vs large-sample (n_pass=3000, 300, 300)
    n_small = np.array([30] * 11, dtype=np.int64)
    wa_small = np.array([0] * 10 + [3], dtype=np.int64)
    wio_small = np.array([3] * 11, dtype=np.int64)

    n_large = np.array([3000] * 11, dtype=np.int64)
    wa_large = np.array([0] * 10 + [300], dtype=np.int64)
    wio_large = np.array([300] * 11, dtype=np.int64)

    r_small = evaluate_hierarchical_bayes(
        ARC_LATS, n_small, wa_small, wio_small, k_wa=0, k_wio=18,
        effort_prior=EffortPrior(), n_mc=2000, seed=123
    )
    r_large = evaluate_hierarchical_bayes(
        ARC_LATS, n_large, wa_large, wio_large, k_wa=0, k_wio=18,
        effort_prior=EffortPrior(), n_mc=2000, seed=123
    )
    assert r_small.bf_vs_best[-1] > r_large.bf_vs_best[-1], (
        "Small-sample Dirichlet marginalization must yield weaker exclusion than large-sample"
    )


def test_regression_r1_betabinom_mc_convergence_crn():
    """Regression test (R1 Finding 1): high-n_mc CRN resolves Beta-Binomial(kappa=10) at -40S
    tightly above the 0.10 threshold (~0.1027) rather than flipping below 0.10 from low-n_mc noise.
    """
    from src.run_r1_checks import evaluate_bayes_crn

    # Exact Model A counts from data/gdp_tracks_io_2005_2024.npz
    n_pass = np.array([115, 122, 167, 177, 178, 178, 167, 159, 169, 192, 270], dtype=np.int64)
    n_wa = np.array([5, 4, 4, 7, 9, 7, 4, 4, 7, 15, 32], dtype=np.int64)
    n_wio = np.array([35, 35, 53, 50, 52, 50, 50, 41, 42, 43, 44], dtype=np.int64)

    bfs = [
        float(
            evaluate_bayes_crn(
                ARC_LATS, n_pass, n_wa, n_wio, k_wa=0, k_wio=18,
                overdispersion_kappa=10.0, n_mc=50_000, seed=sd
            )[-1]
        )
        for sd in (201, 202, 203)
    ]
    assert np.std(bfs, ddof=1) < 0.002, f"CRN MC std too large: {bfs}"
    assert np.mean(bfs) > 0.10, f"Converged Beta-Binomial(kappa=10) BF(-40S) must be >0.10, got {bfs}"


