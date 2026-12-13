"""7th-arc spherical geometry, coastline masks, and WA/WIO regional classifiers."""

from __future__ import annotations

import numpy as np
import netCDF4 as nc
from scipy.ndimage import binary_dilation

# Inmarsat-3F1 sub-satellite point at 00:19:29 UTC, 8 March 2014
SAT_LAT_DEG = 1.64
SAT_LON_DEG = 64.51
# Central angle anchored to CSIRO/ATSB 7th-arc point (35.6S, 92.8E)
THETA_7_DEG = 45.55

# Frozen 11-point 7th-arc latitude grid (20S to 40S in 2-degree steps)
ARC_LATS = np.arange(-20.0, -40.1, -2.0)

# Sub-grid WIO island capture boxes (lat_min, lat_max, lon_min, lon_max)
# (0.25-0.5 deg ocean grids can under-resolve small Mascarene islands)
WIO_ISLAND_BOXES = {
    "reunion": (-21.65, -20.60, 54.95, 56.10),
    "mauritius": (-20.80, -19.70, 57.00, 58.15),
    "rodrigues": (-20.20, -19.20, 62.90, 63.95),
}


def seventh_arc_lon(lat_deg: np.ndarray | float) -> np.ndarray | float:
    """Return eastern branch longitude (deg E) on the 7th arc for given latitude(s)."""
    lat_r = np.deg2rad(lat_deg)
    sat_lat_r = np.deg2rad(SAT_LAT_DEG)
    theta_r = np.deg2rad(THETA_7_DEG)
    cos_dlon = (np.cos(theta_r) - np.sin(lat_r) * np.sin(sat_lat_r)) / (
        np.cos(lat_r) * np.cos(sat_lat_r)
    )
    cos_dlon = np.clip(cos_dlon, -1.0, 1.0)
    dlon_deg = np.rad2deg(np.arccos(cos_dlon))
    return SAT_LON_DEG + dlon_deg


def seventh_arc_points() -> tuple[np.ndarray, np.ndarray]:
    """Return (lats, lons) arrays for the 11 frozen 7th-arc waypoints."""
    return ARC_LATS.copy(), seventh_arc_lon(ARC_LATS)


def classify_wa_subregion(lat: np.ndarray, lon: np.ndarray) -> np.ndarray:
    """Classify WA coastal points into 4 effort/accessibility subregions.

    Returns integer codes:
      0: Not WA
      1: Kimberley / Pilbara (lat > -22.0, remote)
      2: Gascoyne / Mid-West (-29.0 <= lat <= -22.0, moderate)
      3: Perth / South-West (-34.5 <= lat < -29.0, high population/effort)
      4: South Coast / Esperance / Nullarbor (lat < -34.5, moderate-low)
    """
    lat = np.asarray(lat)
    lon = np.asarray(lon)
    out = np.zeros(lat.shape, dtype=np.int8)
    in_wa = (lon >= 112.0) & (lon <= 125.5) & (lat >= -36.5) & (lat <= -13.5)
    out[in_wa & (lat > -22.0)] = 1
    out[in_wa & (lat <= -22.0) & (lat >= -29.0)] = 2
    out[in_wa & (lat < -29.0) & (lat >= -34.5)] = 3
    out[in_wa & (lat < -34.5)] = 4
    return out


class CoastMask:
    """0.25-deg land and coastal-buffer mask derived directly from NOAA GDP grid."""

    def __init__(self, gdp_means_path: str, buffer_cells: int = 2) -> None:
        ds = nc.Dataset(gdp_means_path)
        self.lon = np.asarray(ds.variables["longitude"][:], dtype=np.float64)
        self.lat = np.asarray(ds.variables["latitude"][:], dtype=np.float64)
        u0 = ds.variables["U"][0, :, :]  # shape (lon, lat)
        ds.close()

        # Transpose to (lat, lon)
        if np.ma.isMaskedArray(u0):
            land = np.asarray(u0.mask, dtype=bool).T
        else:
            land = (~np.isfinite(np.asarray(u0))).T

        # Also check NaN/fill
        u_arr = np.asarray(u0.filled(np.nan) if np.ma.isMaskedArray(u0) else u0).T
        land = land | (~np.isfinite(u_arr)) | (np.abs(u_arr) > 10.0)
        self.land = land  # shape (nlat, nlon)

        # Coastal ocean buffer: ocean cells within `buffer_cells` (each 0.25 deg) of land
        struct = np.ones((2 * buffer_cells + 1, 2 * buffer_cells + 1), dtype=bool)
        near_land = binary_dilation(self.land, structure=struct)
        self.coastal_zone = near_land  # includes land + coastal ocean buffer

        lon2d, lat2d = np.meshgrid(self.lon, self.lat)
        # Western Australia coastal mask (mainland WA west & south coast up to 125E)
        wa_box = (lon2d >= 112.5) & (lon2d <= 125.25) & (lat2d >= -36.0) & (lat2d <= -14.0)
        self.wa_coast = self.coastal_zone & wa_box

        # Western Indian Ocean coastal mask (East Africa, Madagascar, South Africa, islands)
        wio_box = (lon2d >= 18.0) & (lon2d <= 65.0) & (lat2d >= -36.0) & (lat2d <= 5.0)
        wio_islands = np.zeros_like(self.land, dtype=bool)
        for (la0, la1, lo0, lo1) in WIO_ISLAND_BOXES.values():
            wio_islands |= (lat2d >= la0) & (lat2d <= la1) & (lon2d >= lo0) & (lon2d <= lo1)
        self.wio_coast = (self.coastal_zone & wio_box) | wio_islands

        self.dlat = float(self.lat[1] - self.lat[0])
        self.dlon = float(self.lon[1] - self.lon[0])
        self.lat0 = float(self.lat[0])
        self.lon0 = float(self.lon[0])
        self.nlat = len(self.lat)
        self.nlon = len(self.lon)

    def _indices(self, lat: np.ndarray, lon: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        ilat = np.rint((lat - self.lat0) / self.dlat).astype(np.int64)
        ilon = np.rint((lon - self.lon0) / self.dlon).astype(np.int64)
        valid = (ilat >= 0) & (ilat < self.nlat) & (ilon >= 0) & (ilon < self.nlon)
        ilat = np.clip(ilat, 0, self.nlat - 1)
        ilon = np.clip(ilon, 0, self.nlon - 1)
        return ilat, ilon, valid

    def is_land(self, lat: np.ndarray, lon: np.ndarray) -> np.ndarray:
        ilat, ilon, valid = self._indices(lat, lon)
        return valid & self.land[ilat, ilon]

    def is_wa_coast(self, lat: np.ndarray, lon: np.ndarray) -> np.ndarray:
        ilat, ilon, valid = self._indices(lat, lon)
        return valid & self.wa_coast[ilat, ilon]

    def is_wio_coast(self, lat: np.ndarray, lon: np.ndarray) -> np.ndarray:
        ilat, ilon, valid = self._indices(lat, lon)
        return valid & self.wio_coast[ilat, ilon]
