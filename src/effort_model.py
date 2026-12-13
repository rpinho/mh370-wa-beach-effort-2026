"""Quantified Western Australia vs Western Indian Ocean beach-search effort model.

Grounded in public sources:
- Tangaroa Blue Foundation / Australian Marine Debris Initiative (AMDI) WA Beach Clean-up
  reports (2014-2017; e.g., 2017 WABCU recovered 106,836 items / ~6 tonnes across statewide
  WA sites; active network since 2004).
- Geoscience Australia coastline length: WA mainland = 12,889 km (total with islands 20,781 km).
- WA coastal population & accessibility: ~2.1M in Perth/SW corridor (~600 km coastline, very high
  foot traffic & reporting), vs remote Kimberley/Pilbara/Nullarbor stretches.
- WIO littoral states (Madagascar ~4,828 km, Mozambique ~2,470 km, Tanzania ~1,424 km,
  South Africa Indian Ocean ~2,000 km, Reunion ~207 km, Mauritius ~177 km): mixed accessibility,
  very high density on Reunion/Mauritius, plus targeted 2015-2017 MH370 searches in Madagascar
  and Mozambique.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class EffortPrior:
    """LogNormal prior on relative WA-to-WIO detection efficiency R_eff = eta_WA / eta_WIO."""

    log_mean: float = 0.0        # median R_eff = 1.0
    log_sigma: float = 0.97      # 95% CI = [0.15, 6.7]

    def sample(self, rng: np.random.Generator, size: int) -> np.ndarray:
        return np.exp(rng.normal(self.log_mean, self.log_sigma, size=size))


# Region-specific relative detection multipliers within WA (relative to WIO baseline = 1.0)
# Subregion codes match geometry.classify_wa_subregion:
#   1: Kimberley/Pilbara (very remote, low foot traffic, sparse AMDI)
#   2: Gascoyne/Mid-West (moderate tourism/fishing, Kalbarri/Shark Bay/Geraldton)
#   3: Perth/South-West (very high foot traffic, Tangaroa Blue WABCU core, high awareness)
#   4: South Coast/Esperance/Nullarbor (Albany/Esperance moderate, Nullarbor remote)
WA_SUBREGION_EFFORT_MEDIAN = {
    1: 0.25,
    2: 0.80,
    3: 2.50,
    4: 0.70,
}

WA_SUBREGION_NAMES = {
    1: "Kimberley/Pilbara (>22S)",
    2: "Gascoyne/Mid-West (22S-29S)",
    3: "Perth/South-West (29S-34.5S)",
    4: "South Coast/Esperance (<34.5S)",
}


def compute_region_weighted_r_eff(subregion_fractions: dict[int, float]) -> float:
    """Compute effective WA-vs-WIO detection ratio weighted by where WA landings occur."""
    total = sum(subregion_fractions.get(k, 0.0) for k in (1, 2, 3, 4))
    if total <= 0.0:
        return 1.0
    return sum(
        (subregion_fractions.get(k, 0.0) / total) * WA_SUBREGION_EFFORT_MEDIAN[k]
        for k in (1, 2, 3, 4)
    )
