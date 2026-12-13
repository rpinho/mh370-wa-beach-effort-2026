"""Model B: Physical SODA 2014-2015 + ASCAT 2014-2016 + GDP eddy Lagrangian ensemble."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
import netCDF4 as nc

from src.geometry import CoastMask, classify_wa_subregion, seventh_arc_points

DEG_PER_M_LAT = 1.0 / 111320.0
RELEASE_UNIX = 1394236800.0  # 2014-03-08 00:00:00 UTC


@dataclass
class PhysicalBeachingResult:
    lats: np.ndarray
    lons: np.ndarray
    n_particles: np.ndarray
    n_wa: np.ndarray
    n_wio: np.ndarray
    p_wa_mean: np.ndarray
    p_wio_mean: np.ndarray
    rho_mean: np.ndarray
    wa_subregion_counts: dict[float, dict[int, int]]
    median_wa_days: np.ndarray
    median_wio_days: np.ndarray


class VelocityFields:
    """Fast gridded bilinear/nearest lookup for SODA currents, GDP climatology, ASCAT wind, and eddy std."""

    def __init__(
        self,
        soda_path: str,
        ascat_path: str,
        gdp_means_path: str,
        gdp_var_path: str,
    ) -> None:
        # SODA 2014-2015 (22 months, 0.5 deg)
        ds = nc.Dataset(soda_path)
        self.soda_t = np.asarray(ds.variables["time"][:], dtype=np.float64)
        self.soda_lat = np.asarray(ds.variables["latitude"][:], dtype=np.float64)
        self.soda_lon = np.asarray(ds.variables["longitude"][:], dtype=np.float64)
        u_s = ds.variables["u"][:, 0, :, :]
        v_s = ds.variables["v"][:, 0, :, :]
        ds.close()
        self.soda_u = np.nan_to_num(
            np.asarray(u_s.filled(np.nan) if np.ma.isMaskedArray(u_s) else u_s, dtype=np.float32),
            nan=0.0,
        )
        self.soda_v = np.nan_to_num(
            np.asarray(v_s.filled(np.nan) if np.ma.isMaskedArray(v_s) else v_s, dtype=np.float32),
            nan=0.0,
        )
        self.soda_lat0 = float(self.soda_lat[0])
        self.soda_dlat = float(self.soda_lat[1] - self.soda_lat[0])
        self.soda_lon0 = float(self.soda_lon[0])
        self.soda_dlon = float(self.soda_lon[1] - self.soda_lon[0])
        self.soda_nlat = len(self.soda_lat)
        self.soda_nlon = len(self.soda_lon)

        # ASCAT 2014-2016 winds (34 months, 0.25 deg)
        ds = nc.Dataset(ascat_path)
        self.ascat_t = np.asarray(ds.variables["time"][:], dtype=np.float64)
        self.ascat_lat = np.asarray(ds.variables["latitude"][:], dtype=np.float64)
        self.ascat_lon = np.asarray(ds.variables["longitude"][:], dtype=np.float64)
        wx = ds.variables["x_wind"][:, 0, :, :]
        wy = ds.variables["y_wind"][:, 0, :, :]
        ds.close()
        self.ascat_u = np.nan_to_num(
            np.asarray(wx.filled(np.nan) if np.ma.isMaskedArray(wx) else wx, dtype=np.float32),
            nan=0.0,
        )
        self.ascat_v = np.nan_to_num(
            np.asarray(wy.filled(np.nan) if np.ma.isMaskedArray(wy) else wy, dtype=np.float32),
            nan=0.0,
        )
        self.ascat_lat0 = float(self.ascat_lat[0])
        self.ascat_dlat = float(self.ascat_lat[1] - self.ascat_lat[0])
        self.ascat_lon0 = float(self.ascat_lon[0])
        self.ascat_dlon = float(self.ascat_lon[1] - self.ascat_lon[0])
        self.ascat_nlat = len(self.ascat_lat)
        self.ascat_nlon = len(self.ascat_lon)

        # GDP monthly climatology (12 months, 0.25 deg, stored as (12, lon, lat))
        ds = nc.Dataset(gdp_means_path)
        self.gdp_lat = np.asarray(ds.variables["latitude"][:], dtype=np.float64)
        self.gdp_lon = np.asarray(ds.variables["longitude"][:], dtype=np.float64)
        ug = ds.variables["U"][:, :, :]
        vg = ds.variables["V"][:, :, :]
        ds.close()
        ug_arr = np.asarray(ug.filled(np.nan) if np.ma.isMaskedArray(ug) else ug, dtype=np.float32)
        vg_arr = np.asarray(vg.filled(np.nan) if np.ma.isMaskedArray(vg) else vg, dtype=np.float32)
        # Transpose to (12, lat, lon)
        self.gdp_u = np.nan_to_num(np.transpose(ug_arr, (0, 2, 1)), nan=0.0)
        self.gdp_v = np.nan_to_num(np.transpose(vg_arr, (0, 2, 1)), nan=0.0)
        self.gdp_lat0 = float(self.gdp_lat[0])
        self.gdp_dlat = float(self.gdp_lat[1] - self.gdp_lat[0])
        self.gdp_lon0 = float(self.gdp_lon[0])
        self.gdp_dlon = float(self.gdp_lon[1] - self.gdp_lon[0])
        self.gdp_nlat = len(self.gdp_lat)
        self.gdp_nlon = len(self.gdp_lon)

        # GDP eddy velocity std (sqrt of Up2bar, Vp2bar), stored as (lon, lat)
        ds = nc.Dataset(gdp_var_path)
        up2 = ds.variables["Up2bar"][:, :]
        vp2 = ds.variables["Vp2bar"][:, :]
        ds.close()
        up2_arr = np.asarray(
            up2.filled(np.nan) if np.ma.isMaskedArray(up2) else up2, dtype=np.float32
        ).T
        vp2_arr = np.asarray(
            vp2.filled(np.nan) if np.ma.isMaskedArray(vp2) else vp2, dtype=np.float32
        ).T
        self.eddy_su = np.sqrt(np.clip(np.nan_to_num(up2_arr, nan=0.01), 0.0025, 0.25))
        self.eddy_sv = np.sqrt(np.clip(np.nan_to_num(vp2_arr, nan=0.01), 0.0025, 0.25))

    def sample_current(
        self, lat: np.ndarray, lon: np.ndarray, unix_t: float
    ) -> tuple[np.ndarray, np.ndarray]:
        """Return (u, v) in m/s from SODA (2014-2015) or GDP monthly climatology (2016+)."""
        if unix_t <= self.soda_t[-1] + 15.0 * 86400.0:
            ti = int(np.argmin(np.abs(self.soda_t - unix_t)))
            ilat = np.clip(
                np.rint((lat - self.soda_lat0) / self.soda_dlat).astype(np.int64),
                0,
                self.soda_nlat - 1,
            )
            ilon = np.clip(
                np.rint((lon - self.soda_lon0) / self.soda_dlon).astype(np.int64),
                0,
                self.soda_nlon - 1,
            )
            return self.soda_u[ti, ilat, ilon], self.soda_v[ti, ilat, ilon]
        else:
            # Month index 0..11 from unix_t (2014-03-08 is month 2)
            days_since_rel = (unix_t - RELEASE_UNIX) / 86400.0
            month_idx = int((2 + days_since_rel / 30.4375) % 12)
            ilat = np.clip(
                np.rint((lat - self.gdp_lat0) / self.gdp_dlat).astype(np.int64),
                0,
                self.gdp_nlat - 1,
            )
            ilon = np.clip(
                np.rint((lon - self.gdp_lon0) / self.gdp_dlon).astype(np.int64),
                0,
                self.gdp_nlon - 1,
            )
            return self.gdp_u[month_idx, ilat, ilon], self.gdp_v[month_idx, ilat, ilon]

    def sample_wind(
        self, lat: np.ndarray, lon: np.ndarray, unix_t: float
    ) -> tuple[np.ndarray, np.ndarray]:
        """Return (wx, wy) in m/s from ASCAT (clamped to corresponding month if past Dec 2016)."""
        if unix_t <= self.ascat_t[-1] + 15.0 * 86400.0:
            ti = int(np.argmin(np.abs(self.ascat_t - unix_t)))
        else:
            # Wrap back 12 months into 2016
            ti = int(np.argmin(np.abs(self.ascat_t - (unix_t - 365.25 * 86400.0))))
        ilat = np.clip(
            np.rint((lat - self.ascat_lat0) / self.ascat_dlat).astype(np.int64),
            0,
            self.ascat_nlat - 1,
        )
        ilon = np.clip(
            np.rint((lon - self.ascat_lon0) / self.ascat_dlon).astype(np.int64),
            0,
            self.ascat_nlon - 1,
        )
        return self.ascat_u[ti, ilat, ilon], self.ascat_v[ti, ilat, ilon]

    def sample_eddy_std(
        self, lat: np.ndarray, lon: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        ilat = np.clip(
            np.rint((lat - self.gdp_lat0) / self.gdp_dlat).astype(np.int64),
            0,
            self.gdp_nlat - 1,
        )
        ilon = np.clip(
            np.rint((lon - self.gdp_lon0) / self.gdp_dlon).astype(np.int64),
            0,
            self.gdp_nlon - 1,
        )
        return self.eddy_su[ilat, ilon], self.eddy_sv[ilat, ilon]


def run_model_b(
    soda_path: str,
    ascat_path: str,
    gdp_means_path: str,
    gdp_var_path: str,
    n_per_lat: int = 2000,
    n_days: int = 1095,
    dt_days: float = 1.0,
    windage_range: tuple[float, float] = (0.005, 0.020),
    t_lagrangian_days: float = 5.0,
    buffer_cells: int = 2,
    lon_shift_deg: float = 0.0,
    seed: int = 20261213,
) -> PhysicalBeachingResult:
    """Run vectorized 3-year physical forward drift ensemble from the 11 7th-arc latitudes."""
    rng = np.random.default_rng(seed)
    fields = VelocityFields(soda_path, ascat_path, gdp_means_path, gdp_var_path)
    coast = CoastMask(gdp_means_path, buffer_cells=buffer_cells)
    arc_lats, arc_lons = seventh_arc_points()
    arc_lons = arc_lons + lon_shift_deg

    n_bins = len(arc_lats)
    total_p = n_bins * n_per_lat

    # Initialize particles with small +/-0.25 deg release spread around each 7th-arc waypoint
    bin_idx = np.repeat(np.arange(n_bins, dtype=np.int64), n_per_lat)
    lat = np.repeat(arc_lats, n_per_lat) + rng.normal(0.0, 0.25, size=total_p)
    lon = np.repeat(arc_lons, n_per_lat) + rng.normal(0.0, 0.25, size=total_p)

    # Sample windage leeway per particle
    alpha_w = rng.uniform(windage_range[0], windage_range[1], size=total_p)

    # Ornstein-Uhlenbeck AR(1) eddy velocity state
    phi_ar = float(np.exp(-dt_days / t_lagrangian_days))
    innov_scale = float(np.sqrt(max(1.0 - phi_ar * phi_ar, 1e-9)))
    su0, sv0 = fields.sample_eddy_std(lat, lon)
    ue = rng.normal(0.0, 1.0, size=total_p) * su0
    ve = rng.normal(0.0, 1.0, size=total_p) * sv0

    # Status: 0=active, 1=WA beach, 2=WIO beach, 3=exited domain
    status = np.zeros(total_p, dtype=np.int8)
    beach_day = np.full(total_p, -1.0, dtype=np.float64)
    wa_sub_hit = np.zeros(total_p, dtype=np.int8)

    dt_sec = dt_days * 86400.0
    n_steps = int(round(n_days / dt_days))

    for step in range(n_steps):
        active = status == 0
        if not np.any(active):
            break
        idx = np.flatnonzero(active)
        la = lat[idx]
        lo = lon[idx]
        t_now = RELEASE_UNIX + step * dt_sec

        # Stage 1 velocity
        u1, v1 = fields.sample_current(la, lo, t_now)
        wx1, wy1 = fields.sample_wind(la, lo, t_now)
        aw = alpha_w[idx]
        ut1 = u1 + aw * wx1 + ue[idx]
        vt1 = v1 + aw * wy1 + ve[idx]

        cos_la = np.clip(np.cos(np.deg2rad(la)), 0.15, 1.0)
        la_mid = la + 0.5 * vt1 * dt_sec * DEG_PER_M_LAT
        lo_mid = lo + 0.5 * ut1 * dt_sec * DEG_PER_M_LAT / cos_la

        # Stage 2 velocity (RK2 midpoint)
        u2, v2 = fields.sample_current(la_mid, lo_mid, t_now + 0.5 * dt_sec)
        wx2, wy2 = fields.sample_wind(la_mid, lo_mid, t_now + 0.5 * dt_sec)
        ut2 = u2 + aw * wx2 + ue[idx]
        vt2 = v2 + aw * wy2 + ve[idx]

        cos_mid = np.clip(np.cos(np.deg2rad(la_mid)), 0.15, 1.0)
        la_new = la + vt2 * dt_sec * DEG_PER_M_LAT
        lo_new = lo + ut2 * dt_sec * DEG_PER_M_LAT / cos_mid

        lat[idx] = la_new
        lon[idx] = lo_new

        # Update OU eddy velocity
        su, sv = fields.sample_eddy_std(la_new, lo_new)
        ue[idx] = phi_ar * ue[idx] + innov_scale * su * rng.normal(0.0, 1.0, size=idx.size)
        ve[idx] = phi_ar * ve[idx] + innov_scale * sv * rng.normal(0.0, 1.0, size=idx.size)

        # Check beaching / domain exit
        hit_wa = coast.is_wa_coast(la_new, lo_new)
        hit_wio = coast.is_wio_coast(la_new, lo_new)
        out_dom = (la_new < -51.5) | (la_new > 9.5) | (lo_new < 10.5) | (lo_new > 125.0)

        day_val = (step + 1) * dt_days
        if np.any(hit_wa):
            w_idx = idx[hit_wa]
            status[w_idx] = 1
            beach_day[w_idx] = day_val
            wa_sub_hit[w_idx] = classify_wa_subregion(lat[w_idx], lon[w_idx])

        only_wio = hit_wio & (~hit_wa)
        if np.any(only_wio):
            i_idx = idx[only_wio]
            status[i_idx] = 2
            beach_day[i_idx] = day_val

        only_out = out_dom & (~hit_wa) & (~hit_wio)
        if np.any(only_out):
            status[idx[only_out]] = 3

    n_particles = np.full(n_bins, n_per_lat, dtype=np.int64)
    n_wa = np.zeros(n_bins, dtype=np.int64)
    n_wio = np.zeros(n_bins, dtype=np.int64)
    median_wa_days = np.full(n_bins, np.nan, dtype=np.float64)
    median_wio_days = np.full(n_bins, np.nan, dtype=np.float64)
    wa_sub_counts: dict[float, dict[int, int]] = {
        float(la): {1: 0, 2: 0, 3: 0, 4: 0} for la in arc_lats
    }

    for bi in range(n_bins):
        m = bin_idx == bi
        m_wa = m & (status == 1)
        m_wio = m & (status == 2)
        n_wa[bi] = int(np.sum(m_wa))
        n_wio[bi] = int(np.sum(m_wio))
        if n_wa[bi] > 0:
            median_wa_days[bi] = float(np.median(beach_day[m_wa]))
        if n_wio[bi] > 0:
            median_wio_days[bi] = float(np.median(beach_day[m_wio]))
        for code in (1, 2, 3, 4):
            wa_sub_counts[float(arc_lats[bi])][code] = int(np.sum(m_wa & (wa_sub_hit == code)))

    p_wa_mean = (n_wa + 0.5) / (n_particles + 1.0)
    p_wio_mean = (n_wio + 0.5) / (n_particles + 1.0)
    rho_mean = p_wa_mean / p_wio_mean

    return PhysicalBeachingResult(
        lats=arc_lats,
        lons=arc_lons,
        n_particles=n_particles,
        n_wa=n_wa,
        n_wio=n_wio,
        p_wa_mean=p_wa_mean,
        p_wio_mean=p_wio_mean,
        rho_mean=rho_mean,
        wa_subregion_counts=wa_sub_counts,
        median_wa_days=median_wa_days,
        median_wio_days=median_wio_days,
    )
