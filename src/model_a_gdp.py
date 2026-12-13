"""Model A: Empirical NOAA GDP drifter WA-vs-WIO beaching probability estimator."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from src.geometry import CoastMask, classify_wa_subregion, seventh_arc_points


@dataclass
class GDPBeachingResult:
    lats: np.ndarray
    lons: np.ndarray
    n_pass: np.ndarray
    n_wa: np.ndarray
    n_wio: np.ndarray
    p_wa_mean: np.ndarray
    p_wio_mean: np.ndarray
    rho_mean: np.ndarray
    wa_subregion_counts: dict[float, dict[int, int]]


def load_gdp_tracks(npz_path: str, undrogued_only: bool | None = None) -> dict[str, np.ndarray]:
    """Load NOAA GDP drifter tracks sorted by (drifter_id, time_sec)."""
    d = np.load(npz_path, allow_pickle=False)
    did = d["drifter_id"]
    t = d["time_sec"]
    lat = d["lat"]
    lon = d["lon"]
    und = d["undrogued"]

    if undrogued_only is True:
        mask = und
        did, t, lat, lon, und = did[mask], t[mask], lat[mask], lon[mask], und[mask]
    elif undrogued_only is False:
        mask = ~und
        did, t, lat, lon, und = did[mask], t[mask], lat[mask], lon[mask], und[mask]

    order = np.lexsort((t, did))
    return {
        "drifter_id": did[order],
        "time_sec": t[order],
        "lat": lat[order].astype(np.float64),
        "lon": lon[order].astype(np.float64),
        "undrogued": und[order],
    }


def run_model_a(
    npz_path: str,
    gdp_means_path: str,
    dlat_box: float = 2.0,
    dlon_box: float = 3.0,
    max_days: float = 1095.0,
    buffer_cells: int = 2,
    undrogued_only: bool | None = None,
    lon_shift_deg: float = 0.0,
    permute_seed: int | None = None,
) -> GDPBeachingResult:
    """Compute empirical WA and WIO beaching counts from NOAA GDP drifters along the 7th arc.

    If `permute_seed` is not None, randomly permutes the latitude-bin assignments of all
    7th-arc-crossing drifters to construct a latitude-scrambled null distribution.
    """
    tracks = load_gdp_tracks(npz_path, undrogued_only=undrogued_only)
    coast = CoastMask(gdp_means_path, buffer_cells=buffer_cells)
    lats, lons = seventh_arc_points()
    lons = lons + lon_shift_deg

    did = tracks["drifter_id"]
    t = tracks["time_sec"]
    lat = tracks["lat"]
    lon = tracks["lon"]

    # Precompute coastal flags for every fix (vectorized)
    is_wa = coast.is_wa_coast(lat, lon)
    is_wio = coast.is_wio_coast(lat, lon)
    wa_sub = classify_wa_subregion(lat, lon)

    # Split track arrays by unique drifter_id
    uniq_ids, start_idx, counts = np.unique(did, return_index=True, return_counts=True)
    end_idx = start_idx + counts

    max_sec = int(max_days * 86400.0)
    n_bins = len(lats)

    # Collect per-crossing outcome tuples: (bin_idx, outcome_code, wa_subregion_code)
    # outcome_code: 0 = neither, 1 = WA first, 2 = WIO first
    crossing_bins: list[int] = []
    crossing_outcomes: list[int] = []
    crossing_wa_sub: list[int] = []

    for s, e in zip(start_idx, end_idx):
        tr_lat = lat[s:e]
        tr_lon = lon[s:e]
        tr_t = t[s:e]
        tr_wa = is_wa[s:e]
        tr_wio = is_wio[s:e]
        tr_sub = wa_sub[s:e]

        # Quick bounding-box reject against 7th arc corridor
        if tr_lon.max() < (lons.min() - dlon_box) or tr_lon.min() > (lons.max() + dlon_box):
            continue
        if tr_lat.max() < (lats.min() - dlat_box) or tr_lat.min() > (lats.max() + dlat_box):
            continue

        for bi in range(n_bins):
            in_box = (np.abs(tr_lat - lats[bi]) <= dlat_box) & (
                np.abs(tr_lon - lons[bi]) <= dlon_box
            )
            if not np.any(in_box):
                continue
            i0 = int(np.argmax(in_box))
            t0 = tr_t[i0]
            # Forward window (strictly after passage, up to max_days)
            fwd = (tr_t > t0) & (tr_t <= t0 + max_sec)
            if not np.any(fwd):
                crossing_bins.append(bi)
                crossing_outcomes.append(0)
                crossing_wa_sub.append(0)
                continue

            wa_hits = np.flatnonzero(fwd & tr_wa)
            wio_hits = np.flatnonzero(fwd & tr_wio)
            first_wa = int(wa_hits[0]) if wa_hits.size > 0 else 10**9
            first_wio = int(wio_hits[0]) if wio_hits.size > 0 else 10**9

            if first_wa < first_wio:
                crossing_bins.append(bi)
                crossing_outcomes.append(1)
                crossing_wa_sub.append(int(tr_sub[first_wa]))
            elif first_wio < first_wa:
                crossing_bins.append(bi)
                crossing_outcomes.append(2)
                crossing_wa_sub.append(0)
            else:
                crossing_bins.append(bi)
                crossing_outcomes.append(0)
                crossing_wa_sub.append(0)

    bins_arr = np.asarray(crossing_bins, dtype=np.int64)
    out_arr = np.asarray(crossing_outcomes, dtype=np.int8)
    sub_arr = np.asarray(crossing_wa_sub, dtype=np.int8)

    if permute_seed is not None and bins_arr.size > 0:
        rng = np.random.default_rng(permute_seed)
        bins_arr = rng.permutation(bins_arr)

    n_pass = np.zeros(n_bins, dtype=np.int64)
    n_wa = np.zeros(n_bins, dtype=np.int64)
    n_wio = np.zeros(n_bins, dtype=np.int64)
    wa_sub_counts: dict[float, dict[int, int]] = {
        float(la): {1: 0, 2: 0, 3: 0, 4: 0} for la in lats
    }

    for bi in range(n_bins):
        m = bins_arr == bi
        n_pass[bi] = int(np.sum(m))
        m_wa = m & (out_arr == 1)
        m_wio = m & (out_arr == 2)
        n_wa[bi] = int(np.sum(m_wa))
        n_wio[bi] = int(np.sum(m_wio))
        for code in (1, 2, 3, 4):
            wa_sub_counts[float(lats[bi])][code] = int(np.sum(m_wa & (sub_arr == code)))

    # Jeffreys Beta(0.5, 0.5) posterior mean for beaching probabilities
    p_wa_mean = (n_wa + 0.5) / (n_pass + 1.0)
    p_wio_mean = (n_wio + 0.5) / (n_pass + 1.0)
    rho_mean = p_wa_mean / p_wio_mean

    return GDPBeachingResult(
        lats=lats,
        lons=lons,
        n_pass=n_pass,
        n_wa=n_wa,
        n_wio=n_wio,
        p_wa_mean=p_wa_mean,
        p_wio_mean=p_wio_mean,
        rho_mean=rho_mean,
        wa_subregion_counts=wa_sub_counts,
    )
