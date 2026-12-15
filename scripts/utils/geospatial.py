#!/usr/bin/env python3
"""Geospatial utilities for TEP-GNSS-MGEX."""

import numpy as np
from datetime import datetime, timedelta, timezone


def _safe_datetime_with_leap_second(y, m, d, hr, mn, sec):
    """Build a UTC timezone-aware datetime robustly, handling leap seconds (sec >= 60).

    Leap-second epochs (sec == 60) are accepted by rolling forward into the
    next minute so that valid data are not silently lost.
    """
    sec_whole = int(sec)
    usec = int((sec % 1) * 1e6)
    dt = datetime(y, m, d, hr, mn, 0, tzinfo=timezone.utc)
    dt += timedelta(seconds=sec_whole, microseconds=usec)
    return dt


GEOMETRY_VERSION = "midpoint_chord_axial_v1"


def _sector_mask(azimuths, center, width=45):
    """Return boolean mask for directed azimuths in [0, 360) within ±width/2 of center.

    Wraps correctly around 0°/360°. Kept for legacy/directed diagnostics;
    unordered station baselines must use ``_axial_sector_mask`` on
    ``baseline_axis_deg`` in [0, 180).
    """
    half = width / 2.0
    diff = np.abs((azimuths - center + 180.0) % 360.0 - 180.0)
    return np.isfinite(azimuths) & (diff <= half)


def _axial_sector_mask(axis_deg, center, width=45):
    """Return boolean mask for unordered axial orientations in [0, 180) within ±width/2 of center.

    Wraps modulo 180° so 0° (NS) covers [0°, width/2] U [180° - width/2, 180°),
    90° (EW) covers [90° - width/2, 90° + width/2], and endpoint exchange
    leaves every sector assignment strictly invariant.
    """
    half = width / 2.0
    diff = np.abs((axis_deg - center + 90.0) % 180.0 - 90.0)
    return np.isfinite(axis_deg) & (diff <= half)


def _earth_orbital_velocity_equatorial(doy):
    """Return Earth orbital velocity vector (km/s) in equatorial J2000 coordinates.

    Model: circular orbit, speed varies sinusoidally (perihelion ~day 3).
    """
    speed = 29.78 + 0.5 * np.cos(2 * np.pi * (doy - 3) / 365.25)
    # Ecliptic coords: x toward vernal equinox, y toward summer solstice
    prog = 2 * np.pi * (doy - 80) / 365.25
    # Earth is at ecliptic longitude (prog + π), not prog (Sun's longitude).
    # Velocity for CCW orbit at angle θ: v_x = -speed*sin(θ), v_y = speed*cos(θ)
    # With θ = prog + π: v_x = speed*sin(prog), v_y = -speed*cos(prog)
    v_ecl_x = speed * np.sin(prog)
    v_ecl_y = -speed * np.cos(prog)
    v_ecl_z = 0.0
    # Ecliptic -> Equatorial (J2000 obliquity 23.4367 deg)
    eps = np.radians(23.4367)
    v_eq_x = v_ecl_x
    v_eq_y = v_ecl_y * np.cos(eps) - v_ecl_z * np.sin(eps)
    v_eq_z = v_ecl_y * np.sin(eps) + v_ecl_z * np.cos(eps)
    return np.array([v_eq_x, v_eq_y, v_eq_z])


def ecef_to_lla(x, y, z):
    """Convert ECEF coordinates to latitude/longitude (WGS84)."""
    a = 6378137.0
    f = 1 / 298.257223563
    e2 = f * (2 - f)
    lon = np.arctan2(y, x)
    p = np.sqrt(x**2 + y**2)
    lat = np.arctan2(z, p * (1 - e2))
    for _ in range(5):
        N = a / np.sqrt(1 - e2 * np.sin(lat)**2)
        lat = np.arctan2(z + e2 * N * np.sin(lat), p)
    return np.degrees(lat), np.degrees(lon)


def haversine_km(lat1, lon1, lat2, lon2):
    """Great-circle distance between two points in kilometres."""
    R = 6371.0
    lat1, lon1, lat2, lon2 = map(np.radians, [lat1, lon1, lat2, lon2])
    dlat = lat2 - lat1
    dlon = lon2 - lon1
    a = np.sin(dlat / 2)**2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon / 2)**2
    return R * 2 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def calculate_azimuth(lat1, lon1, lat2, lon2):
    """Forward azimuth from point 1 to point 2 (degrees, 0° = north).

    NOTE: Forward initial bearing is asymmetric under endpoint exchange
    (1 <-> 2) on a sphere due to meridian convergence and must NOT be used
    as the orientation of an unordered station baseline. Use
    ``baseline_axis_midpoint_chord`` instead.
    """
    lat1, lon1, lat2, lon2 = map(np.radians, [lat1, lon1, lat2, lon2])
    dlon = lon2 - lon1
    y = np.sin(dlon) * np.cos(lat2)
    x = np.cos(lat1) * np.sin(lat2) - np.sin(lat1) * np.cos(lat2) * np.cos(dlon)
    azimuth = np.degrees(np.arctan2(y, x))
    return (azimuth + 360.0) % 360.0


def baseline_axis_midpoint_chord(lat1, lon1, lat2, lon2, antipodal_tol=1e-6):
    """Symmetric unordered baseline orientation via midpoint-chord tangent projection.

    Constructs unit position vectors r1, r2 on the unit sphere from WGS84
    geodetic coordinates (lat, lon) produced by ``ecef_to_lla``, forms the
    midpoint unit vector m = (r1 + r2) / |r1 + r2|, and projects the chord
    vector d = r2 - r1 (which lies strictly in the tangent plane at m since
    d . m = 0) onto the local east/north basis (e_hat, n_hat) at m.

    Swapping endpoints (lat1, lon1) <-> (lat2, lon2) leaves m, e_hat, n_hat
    unchanged and negates d -> -d, so both the axial angle modulo 180° and
    the continuous zonal alignment q = (e^2 - n^2) / (e^2 + n^2) are strictly
    invariant to endpoint ordering.

    Parameters
    ----------
    lat1, lon1, lat2, lon2 : float or array-like
        WGS84 geodetic latitudes and longitudes in degrees.
    antipodal_tol : float
        Minimum norm |r1 + r2| below which near-antipodal pairs are flagged
        degenerate (NaN orientation).

    Returns
    -------
    axis_deg : float or np.ndarray
        Undirected axial angle in [0, 180) degrees clockwise from north
        (0° = NS, 45° = NE-SW, 90° = EW, 135° = NW-SE); NaN if degenerate.
    zonal_q : float or np.ndarray
        Continuous axial zonal fraction q = (e^2 - n^2) / (e^2 + n^2) in
        [-1, +1] (+1 pure EW, -1 pure NS, 0 diagonal); NaN if degenerate.
    degenerate : bool or np.ndarray
        True if endpoints are coincident, near-antipodal, or have an exact
        polar midpoint where local east/north is undefined.
    """
    is_scalar = (
        np.ndim(lat1) == 0 and np.ndim(lon1) == 0
        and np.ndim(lat2) == 0 and np.ndim(lon2) == 0
    )
    lat1_r = np.radians(np.asarray(lat1, dtype=np.float64))
    lon1_r = np.radians(np.asarray(lon1, dtype=np.float64))
    lat2_r = np.radians(np.asarray(lat2, dtype=np.float64))
    lon2_r = np.radians(np.asarray(lon2, dtype=np.float64))

    c1, s1 = np.cos(lat1_r), np.sin(lat1_r)
    c2, s2 = np.cos(lat2_r), np.sin(lat2_r)

    r1x, r1y, r1z = c1 * np.cos(lon1_r), c1 * np.sin(lon1_r), s1
    r2x, r2y, r2z = c2 * np.cos(lon2_r), c2 * np.sin(lon2_r), s2

    mx, my, mz = r1x + r2x, r1y + r2y, r1z + r2z
    m_norm = np.sqrt(mx * mx + my * my + mz * mz)

    dx, dy, dz = r2x - r1x, r2y - r1y, r2z - r1z
    d_norm = np.sqrt(dx * dx + dy * dy + dz * dz)

    m_xy_sq = mx * mx + my * my
    safe_m = np.where(m_norm > antipodal_tol, m_norm, 1.0)
    ux, uy, uz = mx / safe_m, my / safe_m, mz / safe_m

    degenerate = (
        (m_norm < antipodal_tol)
        | (d_norm < 1e-12)
        | (m_xy_sq < 1e-12 * safe_m * safe_m)
        | (~np.isfinite(m_norm))
        | (~np.isfinite(d_norm))
    )

    lon_m = np.arctan2(uy, ux)
    lat_m = np.arcsin(np.clip(uz, -1.0, 1.0))

    sin_lm, cos_lm = np.sin(lon_m), np.cos(lon_m)
    sin_pm, cos_pm = np.sin(lat_m), np.cos(lat_m)

    # Local east and north unit vectors at midpoint m
    e_comp = -sin_lm * dx + cos_lm * dy
    n_comp = -sin_pm * cos_lm * dx - sin_pm * sin_lm * dy + cos_pm * dz

    en_sq = e_comp * e_comp + n_comp * n_comp
    degenerate = degenerate | (en_sq < 1e-24)
    safe_en_sq = np.where(~degenerate, en_sq, 1.0)

    axis_deg = np.degrees(np.arctan2(e_comp, n_comp)) % 180.0
    # Canonical wrap guard so values at 180.0 - 1e-15 map cleanly to 0.0
    axis_deg = np.where(axis_deg >= 180.0 - 1e-12, 0.0, axis_deg)
    axis_deg = np.where(axis_deg < 1e-12, 0.0, axis_deg)
    zonal_q = (e_comp * e_comp - n_comp * n_comp) / safe_en_sq

    axis_deg = np.where(degenerate, np.nan, axis_deg)
    zonal_q = np.where(degenerate, np.nan, zonal_q)

    if is_scalar:
        return float(axis_deg), float(zonal_q), bool(degenerate)
    return axis_deg, zonal_q, degenerate
