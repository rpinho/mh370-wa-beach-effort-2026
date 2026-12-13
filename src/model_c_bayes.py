"""Model C: Hierarchical Bayesian zero-WA-finds likelihood & Bayes factor estimator."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.special import betaln, gammaln, logsumexp

from src.effort_model import EffortPrior


@dataclass
class BayesEvidenceResult:
    lats: np.ndarray
    log_marginal_lik: np.ndarray
    bf_vs_best: np.ndarray
    log10_bf_vs_best: np.ndarray
    best_lat: float
    excluded_strong_lats: list[float]     # BF < 0.10
    excluded_moderate_lats: list[float]   # 0.10 <= BF < 0.33
    inconclusive_lats: list[float]        # BF >= 0.33
    posterior_weights: np.ndarray


def log_binom_pmf(k: int, n: int, q: np.ndarray) -> np.ndarray:
    """Vectorized log Binomial(k | n, q) PMF."""
    q_clip = np.clip(q, 1e-12, 1.0 - 1e-12)
    log_c = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    return log_c + k * np.log(q_clip) + (n - k) * np.log(1.0 - q_clip)


def log_betabinom_pmf(k: int, n: int, q: np.ndarray, kappa: float) -> np.ndarray:
    """Vectorized log Beta-Binomial(k | n, alpha=kappa*q, beta=kappa*(1-q)) PMF."""
    q_clip = np.clip(q, 1e-9, 1.0 - 1e-9)
    a = kappa * q_clip
    b = kappa * (1.0 - q_clip)
    log_c = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    return log_c + betaln(k + a, n - k + b) - betaln(a, b)


def evaluate_hierarchical_bayes(
    lats: np.ndarray,
    n_total: np.ndarray,
    n_wa: np.ndarray,
    n_wio: np.ndarray,
    k_wa: int,
    k_wio: int,
    effort_prior: EffortPrior | None = None,
    fixed_r_eff: float | np.ndarray | None = None,
    overdispersion_kappa: float | None = None,
    n_mc: int = 2000,
    seed: int = 20261213,
) -> BayesEvidenceResult:
    """Compute marginal likelihood P(k_wa | K = k_wa + k_wio, lat) and Bayes factors.

    Marginalizes over:
      1. Finite-sample Dirichlet/Beta uncertainty in (p_wa, p_wio) via Jeffreys Dirichlet(0.5, 0.5, 0.5).
      2. Hierarchical LogNormal uncertainty in R_eff = eta_WA / eta_WIO (unless fixed_r_eff is given).
      3. Optional Beta-Binomial overdispersion (concentration `kappa`) for correlated debris trajectories.
    """
    rng = np.random.default_rng(seed)
    n_bins = len(lats)
    k_tot = int(k_wa + k_wio)
    prior = effort_prior if effort_prior is not None else EffortPrior()

    log_ml = np.zeros(n_bins, dtype=np.float64)

    for bi in range(n_bins):
        # Dirichlet(n_wa + 0.5, n_wio + 0.5, n_other + 0.5) posterior for (p_wa, p_wio, p_other)
        n_other = max(int(n_total[bi]) - int(n_wa[bi]) - int(n_wio[bi]), 0)
        alpha = np.array([n_wa[bi] + 0.5, n_wio[bi] + 0.5, n_other + 0.5], dtype=np.float64)
        draws = rng.dirichlet(alpha, size=n_mc)
        p_wa_s = draws[:, 0]
        p_wio_s = draws[:, 1]
        rho_s = p_wa_s / np.maximum(p_wio_s, 1e-12)

        if fixed_r_eff is not None:
            if np.ndim(fixed_r_eff) == 0:
                r_s = np.full(n_mc, float(fixed_r_eff), dtype=np.float64)
            else:
                r_s = np.full(n_mc, float(fixed_r_eff[bi]), dtype=np.float64)
        else:
            r_s = prior.sample(rng, n_mc)

        q_s = (r_s * rho_s) / (1.0 + r_s * rho_s)

        if overdispersion_kappa is None:
            ll = log_binom_pmf(k_wa, k_tot, q_s)
        else:
            ll = log_betabinom_pmf(k_wa, k_tot, q_s, kappa=overdispersion_kappa)

        log_ml[bi] = float(logsumexp(ll) - np.log(n_mc))

    best_idx = int(np.argmax(log_ml))
    log_bf = log_ml - log_ml[best_idx]
    bf = np.exp(log_bf)
    log10_bf = log_bf / np.log(10.0)

    # Uniform prior over the 11 latitudes -> normalized posterior weights
    post_w = np.exp(log_ml - logsumexp(log_ml))

    excluded_strong = [float(lats[i]) for i in range(n_bins) if bf[i] < 0.10]
    excluded_mod = [float(lats[i]) for i in range(n_bins) if 0.10 <= bf[i] < 0.33]
    inconclusive = [float(lats[i]) for i in range(n_bins) if bf[i] >= 0.33]

    return BayesEvidenceResult(
        lats=lats.copy(),
        log_marginal_lik=log_ml,
        bf_vs_best=bf,
        log10_bf_vs_best=log10_bf,
        best_lat=float(lats[best_idx]),
        excluded_strong_lats=excluded_strong,
        excluded_moderate_lats=excluded_mod,
        inconclusive_lats=inconclusive,
        posterior_weights=post_w,
    )
