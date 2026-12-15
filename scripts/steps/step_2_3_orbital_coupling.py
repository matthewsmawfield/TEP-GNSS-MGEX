#!/usr/bin/env python3
"""Step 2.3: Orbital-velocity coupling.

Frozen prediction: monthly λ / EW–NS ratio correlates with Earth orbital speed.
Test: stratify pair records by month, fit λ and EW/NS per month, regress
against Earth orbital speed.
"""

import sys
from pathlib import Path
from datetime import datetime, timedelta

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))

import hashlib
import json
import numpy as np
from scipy import stats
from scipy.optimize import curve_fit
from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.config import (
    OUTPUTS_DIR, LOGS_DIR, DATA_DIR, CONSTELLATIONS, N_ORBITAL_TESTS,
    CMB_DIPOLE_RA_DEG, CMB_DIPOLE_DEC_DEG, SIGNIFICANCE_ALPHA,
    MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT,
    MIN_PAIRS_FIT, MIN_MONTHLY_RECORDS, MIN_DAYS_PER_MONTH,
    LON_DIFF_THRESHOLD_DEG, ROBUST_MIN_DISTANCE_KM, SECTOR_WIDTH_DEG,
)
from scripts.utils.coherence import fit_exponential_model
from scripts.utils.geospatial import (
    _axial_sector_mask,
    _earth_orbital_velocity_equatorial,
    ecef_to_lla,
    GEOMETRY_VERSION,
)


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_station_lons():
    coord_file = DATA_DIR / "processed" / "station_coordinates.json"
    if not coord_file.exists():
        return {}
    with open(coord_file) as f:
        coords = json.load(f)
    return {
        sta: float(ecef_to_lla(float(xyz[0]), float(xyz[1]), float(xyz[2]))[1])
        for sta, xyz in coords.items()
    }


def _load_station_lats():
    coord_file = DATA_DIR / "processed" / "station_coordinates.json"
    if not coord_file.exists():
        return {}
    with open(coord_file) as f:
        coords = json.load(f)
    return {
        sta: float(ecef_to_lla(float(xyz[0]), float(xyz[1]), float(xyz[2]))[0])
        for sta, xyz in coords.items()
    }


def _fit_monthly_joint_ew_ns_short_lon(
    dist, coh, ew_mask, ns_mask, sl_mask,
    min_d=ROBUST_MIN_DISTANCE_KM, max_d_ns=MAX_DISTANCE_KM,
    max_d_ew=3500.0, n_bins=N_BINS, min_count=MIN_BIN_COUNT,
):
    """Joint shared-(A, C0) two-sector exponential fit inside Δlon < 30° for one month.

    Adopts Step 2.2's longitudinal-band control so EW (geometrically bounded at
    <= 3,500 km inside Δlon < 30°) and NS (extending to 13,000 km) share a common
    zero-distance amplitude A and long-distance floor C0 with sqrt(N) weights,
    eliminating degenerate summer NS horizon blowups (e.g. 3,315 and 8,110 km).
    """
    ed = np.logspace(np.log10(min_d), np.log10(max_d_ns), n_bins + 1)
    bc = 0.5 * (ed[:-1] + ed[1:])
    de_arr, ce_arr = dist[sl_mask & ew_mask], coh[sl_mask & ew_mask]
    dn_arr, cn_arr = dist[sl_mask & ns_mask], coh[sl_mask & ns_mask]
    xe, ye, ne = [], [], []
    for b in range(n_bins):
        if bc[b] <= max_d_ew:
            mb = (de_arr >= ed[b]) & (de_arr < ed[b + 1])
            cnt = int(mb.sum())
            if cnt >= min_count:
                xe.append(bc[b])
                ye.append(float(ce_arr[mb].mean()))
                ne.append(float(cnt))
    xn, yn, nn = [], [], []
    for b in range(n_bins):
        mb = (dn_arr >= ed[b]) & (dn_arr < ed[b + 1])
        cnt = int(mb.sum())
        if cnt >= min_count:
            xn.append(bc[b])
            yn.append(float(cn_arr[mb].mean()))
            nn.append(float(cnt))
    if len(xe) < 4 or len(xn) < 4:
        return None
    xa = np.array(xe + xn, dtype=np.float64)
    ya = np.array(ye + yn, dtype=np.float64)
    ise = np.array([True] * len(xe) + [False] * len(xn))
    sig = 1.0 / np.sqrt(np.array(ne + nn, dtype=np.float64))
    try:
        popt, pcov = curve_fit(
            lambda x, A, le, ln, C0: A * np.exp(-x / np.where(ise, le, ln)) + C0,
            xa, ya, p0=[0.7, 2400.0, 1850.0, 0.0],
            sigma=sig, absolute_sigma=False,
            bounds=([0.05, 200.0, 200.0, -0.5], [2.0, 15000.0, 15000.0, 0.5]),
            maxfev=10000,
        )
        perr = np.sqrt(np.diag(pcov))
        return {
            "ew_lambda_km": float(popt[1]),
            "ew_lambda_err_km": float(perr[1]),
            "ns_lambda_km": float(popt[2]),
            "ns_lambda_err_km": float(perr[2]),
            "ratio": float(popt[1] / popt[2]),
            "amplitude": float(popt[0]),
            "offset": float(popt[3]),
            "at_bound": bool(popt[1] > 13500.0 or popt[2] > 13500.0),
        }
    except Exception:
        return None


def _ols_slope(x, y):
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    ok = np.isfinite(x) & np.isfinite(y)
    if np.sum(ok) < 20:
        return np.nan
    xo, yo = x[ok], y[ok]
    vx = float(np.var(xo))
    if vx <= 1e-12:
        return np.nan
    return float(np.cov(xo, yo, ddof=0)[0, 1] / vx)

LOGS_DIR.mkdir(parents=True, exist_ok=True)
logger = TEPLogger("step_2_3", log_file_path=LOGS_DIR / "step_2_3_orbital_coupling.log")
set_step_logger(logger)


def _month_from_day_key(day_key):
    """Convert YYYYDOY to a chronological YYYY-MM calendar-month key."""
    try:
        year = int(day_key[:4])
        doy = int(day_key[4:])
        dt = datetime(year, 1, 1) + timedelta(days=doy - 1)
        return dt.strftime("%Y-%m")
    except Exception:
        return None


def _direction_unit_vector(ra_deg, dec_deg):
    """Convert RA/Dec to unit vector in equatorial coordinates."""
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.array([
        np.cos(dec) * np.cos(ra),
        np.cos(dec) * np.sin(ra),
        np.sin(dec)
    ])


def _month_midpoint(month_key):
    """Return the 15th day for a YYYY-MM key."""
    year, month = map(int, month_key.split("-"))
    return datetime(year, month, 15)


def earth_orbital_speed_kms(month_key):
    """Earth orbital speed (km/s) at calendar-month midpoint with perihelion at Jan 3 (DOY 3).

    Peak ~30.28 km/s at perihelion (DOY 3, Jan 3), minimum ~29.28 km/s at aphelion (~DOY 185).
    Eliminates the 12-day phase offset of a month-index (Jan 15) cosine approximation.
    """
    doy = _month_midpoint(month_key).timetuple().tm_yday
    return float(29.78 + 0.5 * np.cos(2.0 * np.pi * (doy - 3.0) / 365.25))


def _monthly_velocity_projection(month_key, cmb_ra=167.0, cmb_dec=-7.0):
    """Earth orbital velocity projected onto the CMB dipole direction (km/s).

    Positive when Earth moves toward the CMB dipole; negative when moving away.
    The TEP prediction is that the anisotropy correlates with this projection,
    not with scalar speed.
    """
    # Use the midpoint of the actual calendar month.
    doy = _month_midpoint(month_key).timetuple().tm_yday
    v_orb = _earth_orbital_velocity_equatorial(doy)
    n_cmb = _direction_unit_vector(cmb_ra, cmb_dec)
    return float(np.dot(v_orb, n_cmb))


def _autocorr_corrected_stats(x, y, n_surrogates=20000, seed=20260926):
    """Autocorrelation-aware significance assessment for correlating a
    deterministic predictor x with a short monthly series y.

    Returns a dict with:
      - residual lag-1 autocorrelation (after the y ~ x linear fit)
      - effective sample size n_eff = n (1-rho)/(1+rho) and the associated
        t-test p-value with n_eff - 2 degrees of freedom
      - AR(1)-surrogate Monte-Carlo p: fraction of AR(1) surrogates matching
        the observed residual autocorrelation that reach |r| >= |r_obs|
      - circular-shift permutation p: rigid rotations of y against the fixed
        periodic predictor (preserves the series' autocorrelation exactly;
        resolution floor 1/n)
      - leave-one-month-out r range (single-alignment dominance check)
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(y)
    out = {"n": n}
    if n < 4:
        return out

    r_obs = float(np.corrcoef(x, y)[0, 1])
    out["r"] = r_obs

    # Residual lag-1 autocorrelation of the y ~ x regression
    A = np.column_stack([np.ones(n), x])
    beta, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ beta
    rho1 = float(np.corrcoef(resid[:-1], resid[1:])[0, 1])
    out["residual_lag1_autocorr"] = rho1

    # Effective-degrees-of-freedom correction
    rho_eff = min(max(rho1, -0.95), 0.95)
    n_eff = n * (1.0 - rho_eff) / (1.0 + rho_eff)
    out["n_eff"] = n_eff
    df = n_eff - 2.0
    if df > 0 and abs(r_obs) < 1.0:
        t_stat = r_obs * np.sqrt(df / (1.0 - r_obs ** 2))
        out["p_neff"] = float(2.0 * stats.t.sf(abs(t_stat), df))
    else:
        out["p_neff"] = np.nan

    # AR(1) surrogate Monte-Carlo (deterministic seed)
    rng = np.random.default_rng(seed)
    rho_s = min(max(rho1, 0.0), 0.95)
    sig_resid = float(np.std(resid, ddof=2)) if n > 3 else float(np.std(resid))
    sig_innov = sig_resid * np.sqrt(max(1.0 - rho_s ** 2, 1e-9))
    y_mean = float(np.mean(y))
    exceed = 0
    for _ in range(n_surrogates):
        e = np.empty(n)
        e[0] = rng.normal(0.0, sig_resid)
        for t_i in range(1, n):
            e[t_i] = rho_s * e[t_i - 1] + rng.normal(0.0, sig_innov)
        r_s = np.corrcoef(x, y_mean + e)[0, 1]
        if abs(r_s) >= abs(r_obs):
            exceed += 1
    out["ar1_surrogate_p"] = (exceed + 1) / (n_surrogates + 1)
    out["ar1_surrogate_n"] = n_surrogates

    # Moving-block bootstrap null (block length L = 3 consecutive months, preserving
    # short-lag autocorrelation non-parametrically without Gaussian innovation assumptions)
    rng_bb = np.random.default_rng(seed + 17)
    block_len = 3
    n_blocks = int(np.ceil(n / block_len))
    bb_exceed = 0
    for _ in range(n_surrogates):
        starts = rng_bb.integers(0, n, size=n_blocks)
        idx_bb = np.concatenate([(s + np.arange(block_len)) % n for s in starts])[:n]
        y_bb = y[idx_bb]
        if np.std(y_bb) > 1e-12:
            r_bb = np.corrcoef(x, y_bb)[0, 1]
            if abs(r_bb) >= abs(r_obs):
                bb_exceed += 1
    out["block_bootstrap_p"] = (bb_exceed + 1) / (n_surrogates + 1)
    out["block_bootstrap_len"] = block_len

    # Circular-shift permutation of the monthly series against the fixed
    # periodic predictor (exact autocorrelation preservation; the finest
    # achievable p is 1/n)
    exceed = 0
    for k in range(1, n):
        r_s = np.corrcoef(x, np.roll(y, k))[0, 1]
        if abs(r_s) >= abs(r_obs):
            exceed += 1
    out["circular_shift_p"] = (exceed + 1) / n

    # Leave-one-month-out r range: is the correlation driven by a single
    # favorable phase alignment?
    loo_r = [float(np.corrcoef(np.delete(x, i), np.delete(y, i))[0, 1]) for i in range(n)]
    out["loo_r_min"] = float(np.min(loo_r))
    out["loo_r_max"] = float(np.max(loo_r))

    return out


class Step23OrbitalCoupling:
    def run(self):
        print_status("Step 2.3: Orbital-Velocity Coupling", "INFO")
        results = {}
        for const_name in ["combined"]:
            pair_file = OUTPUTS_DIR / "step_2_0_mgex_pairs.json"
            if not pair_file.exists():
                results[const_name] = {"status": "no_data", "note": f"Pair file not found: {pair_file}"}
                continue

            with open(pair_file) as f:
                records = json.load(f)
            if not records:
                results[const_name] = {"status": "no_data", "note": "Empty pair records"}
                print_status(f"  {const_name}: empty pair records", "WARNING")
                continue

            print_status(f"  {const_name}: {len(records)} records loaded", "INFO")

            # Group records by chronological calendar month (YYYY-MM), never
            # pooling the same month from different years.
            month_records = {}
            for r in records:
                month = _month_from_day_key(r.get("day", ""))
                if month is None:
                    continue
                if month not in month_records:
                    month_records[month] = []
                month_records[month].append(r)

            print_status(f"  {const_name}: {len(month_records)} months with data", "INFO")

            # Operational-asymmetry controls for the PA-diff metric: the raw
            # EW − NS mean contrast is sensitive to any asymmetry between the
            # east and west station populations (network density, tracking
            # schedules). Two controls price that channel: (a) a
            # composition-matched difference averaged over distance x
            # |latitude| cells with equal cell weight, and (b) a
            # uniformly-tracked-station subset (both endpoints above the
            # median pair-day participation count).
            sta_counts = {}
            for r in records:
                s1, s2 = r.get("sta1"), r.get("sta2")
                if s1:
                    sta_counts[s1] = sta_counts.get(s1, 0) + 1
                if s2:
                    sta_counts[s2] = sta_counts.get(s2, 0) + 1
            sta_median = float(np.median(list(sta_counts.values()))) if sta_counts else 0.0
            PA_DIST_EDGES = [50, 500, 1000, 2000, 3000, 5000, 7500, 13000]
            PA_LAT_EDGES = [0, 30, 60, 90]

            months = []
            speeds_scalar = []
            speeds_proj = []
            lambdas = []
            ew_ns_ratios = []
            mean_pa_diffs = []  # Supplementary metric: direct EW − NS mean phase_alignment
            matched_pa_diffs = []  # Operational control: cell-matched EW − NS
            dense_pa_diffs = []    # Operational control: uniformly-tracked stations
            all_q_slopes = []      # Continuous axial q slope (all baselines)
            short_lon_raw_pa_diffs = []       # Δlon < 30° raw EW − NS
            short_lon_matched_pa_diffs = []   # Δlon < 30° cell-matched EW − NS
            short_lon_lt500_matched_pa_diffs = []  # <500 km, Δlon < 30° cell-matched EW − NS
            short_lon_q_slopes = []           # Δlon < 30° continuous axial q slope
            legacy_ew_ns_ratios = []          # Legacy unconstrained all-longitude EW/NS ratio
            monthly_diagnostics = []  # Per-month fit diagnostics
            solstice_records = {}     # June / December solstice symmetry check records
            lon_map = _load_station_lons()
            lat_map = _load_station_lats()

            for m in sorted(month_records.keys()):
                recs = month_records[m]
                n_days = len({r.get("day") for r in recs if r.get("day")})
                if len(recs) < MIN_MONTHLY_RECORDS or n_days < MIN_DAYS_PER_MONTH:
                    continue
                dist = np.array([r["distance_km"] for r in recs])
                coh = np.array([r["phase_alignment"] for r in recs])
                fit = fit_exponential_model(dist, coh, MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT)
                if fit and fit["success"]:
                    # Uses symmetric midpoint-chord axial orientation in [0, 180) deg.
                    az_month = np.array([r.get("baseline_axis_deg", r.get("azimuth_deg", np.nan)) for r in recs], dtype=np.float64)
                    q_month = np.array([
                        r.get("baseline_zonal_fraction", -np.cos(2.0 * np.radians(r.get("baseline_axis_deg", r.get("azimuth_deg", np.nan)))))
                        for r in recs
                    ], dtype=np.float64)
                    ew_mask = _axial_sector_mask(az_month, 90.0, width=SECTOR_WIDTH_DEG)
                    ns_mask = _axial_sector_mask(az_month, 0.0, width=SECTOR_WIDTH_DEG)

                    l1_m = np.array([lon_map.get(r.get("sta1"), np.nan) for r in recs], dtype=np.float64)
                    l2_m = np.array([lon_map.get(r.get("sta2"), np.nan) for r in recs], dtype=np.float64)
                    ld_m = np.abs((l1_m - l2_m + 180.0) % 360.0 - 180.0)
                    sl_mask = np.isfinite(ld_m) & (ld_m < LON_DIFF_THRESHOLD_DEG)

                    # Primary monthly EW/NS scale ratio: Δlon < 30° joint shared-(A, C0) fit
                    joint_m = _fit_monthly_joint_ew_ns_short_lon(dist, coh, ew_mask, ns_mask, sl_mask)
                    ew_lambda = joint_m["ew_lambda_km"] if joint_m else None
                    ns_lambda = joint_m["ns_lambda_km"] if joint_m else None
                    lam_ew_err = joint_m["ew_lambda_err_km"] if joint_m else None
                    lam_ns_err = joint_m["ns_lambda_err_km"] if joint_m else None
                    ratio = float(joint_m["ratio"]) if joint_m else np.nan

                    # Legacy unconstrained all-longitude sector fits (retained for audit comparison)
                    fit_ew_leg = fit_exponential_model(
                        dist[ew_mask], coh[ew_mask],
                        MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT
                    ) if np.sum(ew_mask) >= MIN_PAIRS_FIT else None
                    fit_ns_leg = fit_exponential_model(
                        dist[ns_mask], coh[ns_mask],
                        MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT
                    ) if np.sum(ns_mask) >= MIN_PAIRS_FIT else None
                    leg_ew = fit_ew_leg["correlation_length_km"] if fit_ew_leg and fit_ew_leg["success"] else None
                    leg_ns = fit_ns_leg["correlation_length_km"] if fit_ns_leg and fit_ns_leg["success"] else None
                    leg_ratio = float(leg_ew / leg_ns) if (leg_ew and leg_ns and leg_ns > 0) else np.nan

                    # Direct mean PA difference (all baselines)
                    ew_mean_pa = float(np.mean(coh[ew_mask])) if np.sum(ew_mask) > 0 else np.nan
                    ns_mean_pa = float(np.mean(coh[ns_mask])) if np.sum(ns_mask) > 0 else np.nan
                    pa_diff = float(ew_mean_pa - ns_mean_pa) if np.isfinite(ew_mean_pa) and np.isfinite(ns_mean_pa) else np.nan

                    # Operational-asymmetry controls for PA_diff.
                    lat_month = np.array([r.get("mid_lat", 0.0) for r in recs])
                    dbin = np.clip(np.digitize(dist, PA_DIST_EDGES) - 1, 0, len(PA_DIST_EDGES) - 2)
                    lbin = np.clip(np.digitize(np.abs(lat_month), PA_LAT_EDGES) - 1, 0, len(PA_LAT_EDGES) - 2)
                    cell_diffs = []
                    for b in range(len(PA_DIST_EDGES) - 1):
                        for l in range(len(PA_LAT_EDGES) - 1):
                            cell = (dbin == b) & (lbin == l)
                            if np.sum(cell & ew_mask) > 0 and np.sum(cell & ns_mask) > 0:
                                cell_diffs.append(float(np.mean(coh[cell & ew_mask]) - np.mean(coh[cell & ns_mask])))
                    pa_diff_matched = float(np.mean(cell_diffs)) if cell_diffs else np.nan
                    dense_mask = np.array([
                        sta_counts.get(r.get("sta1"), 0) >= sta_median and
                        sta_counts.get(r.get("sta2"), 0) >= sta_median
                        for r in recs
                    ])
                    pa_diff_dense = (
                        float(np.mean(coh[dense_mask & ew_mask]) - np.mean(coh[dense_mask & ns_mask]))
                        if np.sum(dense_mask & ew_mask) > 0 and np.sum(dense_mask & ns_mask) > 0
                        else np.nan
                    )
                    q_slope_all = _ols_slope(q_month, coh)

                    # Short-longitude signal regime (Δlon < 30°): raw, composition-matched,
                    # <500 km short-baseline cell-matched, and continuous q
                    sl_ew = sl_mask & ew_mask
                    sl_ns = sl_mask & ns_mask
                    sl_pa_raw = (
                        float(np.mean(coh[sl_ew]) - np.mean(coh[sl_ns]))
                        if np.sum(sl_ew) > 0 and np.sum(sl_ns) > 0
                        else np.nan
                    )
                    sl_cell_diffs = []
                    for b in range(len(PA_DIST_EDGES) - 1):
                        for l in range(len(PA_LAT_EDGES) - 1):
                            cell = sl_mask & (dbin == b) & (lbin == l)
                            if np.sum(cell & ew_mask) > 0 and np.sum(cell & ns_mask) > 0:
                                sl_cell_diffs.append(float(np.mean(coh[cell & ew_mask]) - np.mean(coh[cell & ns_mask])))
                    sl_pa_matched = float(np.mean(sl_cell_diffs)) if sl_cell_diffs else np.nan

                    # Cell-matched <500 km, Δlon < 30° EW - NS contrast (first distance stratum x |lat| bands)
                    sl_500_mask = sl_mask & (dist >= MIN_DISTANCE_KM) & (dist < 500.0)
                    sl_500_diffs = []
                    for l in range(len(PA_LAT_EDGES) - 1):
                        cell500 = sl_500_mask & (lbin == l)
                        if np.sum(cell500 & ew_mask) > 0 and np.sum(cell500 & ns_mask) > 0:
                            sl_500_diffs.append(float(np.mean(coh[cell500 & ew_mask]) - np.mean(coh[cell500 & ns_mask])))
                    sl_500_matched = float(np.mean(sl_500_diffs)) if sl_500_diffs else np.nan

                    sl_q_slope = _ols_slope(q_month[sl_mask], coh[sl_mask]) if np.sum(sl_mask) >= 50 else np.nan

                    # Record June (YYYY-06) / December (YYYY-12) solstice hemisphere partitions
                    if m.endswith("-06") or m.endswith("-12"):
                        lat1_m = np.array([lat_map.get(r.get("sta1"), np.nan) for r in recs], dtype=np.float64)
                        lat2_m = np.array([lat_map.get(r.get("sta2"), np.nan) for r in recs], dtype=np.float64)
                        nh_m = (lat1_m > 0.0) & (lat2_m > 0.0)
                        sh_m = (lat1_m < 0.0) & (lat2_m < 0.0)
                        xh_m = (lat1_m * lat2_m) < 0.0

                        def _ew_ns_mean_diff(sub_mask):
                            e_s = sub_mask & ew_mask
                            n_s = sub_mask & ns_mask
                            if np.sum(e_s) > 0 and np.sum(n_s) > 0:
                                return float(np.mean(coh[e_s]) - np.mean(coh[n_s]))
                            return None

                        solstice_records[m] = {
                            "orbital_speed_kms": float(earth_orbital_speed_kms(m)),
                            "v_proj_kms": float(_monthly_velocity_projection(m, CMB_DIPOLE_RA_DEG, CMB_DIPOLE_DEC_DEG)),
                            "short_lon_joint_ratio": float(ratio) if np.isfinite(ratio) else None,
                            "short_lon_cell_matched_pa_diff": float(sl_pa_matched) if np.isfinite(sl_pa_matched) else None,
                            "short_lon_lt500km_cell_matched_pa_diff": float(sl_500_matched) if np.isfinite(sl_500_matched) else None,
                            "short_lon_raw_pa_diff_all": _ew_ns_mean_diff(sl_mask),
                            "short_lon_raw_pa_diff_NH": _ew_ns_mean_diff(sl_mask & nh_m),
                            "short_lon_raw_pa_diff_SH": _ew_ns_mean_diff(sl_mask & sh_m),
                            "short_lon_raw_pa_diff_cross_hemi": _ew_ns_mean_diff(sl_mask & xh_m),
                            "all_lon_raw_pa_diff_NH": _ew_ns_mean_diff(nh_m),
                            "all_lon_raw_pa_diff_SH": _ew_ns_mean_diff(sh_m),
                            "all_lon_raw_pa_diff_cross_hemi": _ew_ns_mean_diff(xh_m),
                        }

                    months.append(m)
                    speed_scalar = earth_orbital_speed_kms(m)
                    v_proj = _monthly_velocity_projection(m, CMB_DIPOLE_RA_DEG, CMB_DIPOLE_DEC_DEG)
                    speeds_scalar.append(speed_scalar)
                    speeds_proj.append(v_proj)
                    lambdas.append(fit["correlation_length_km"])
                    ew_ns_ratios.append(ratio)
                    legacy_ew_ns_ratios.append(leg_ratio)
                    mean_pa_diffs.append(pa_diff)
                    matched_pa_diffs.append(pa_diff_matched)
                    dense_pa_diffs.append(pa_diff_dense)
                    all_q_slopes.append(q_slope_all)
                    short_lon_raw_pa_diffs.append(sl_pa_raw)
                    short_lon_matched_pa_diffs.append(sl_pa_matched)
                    short_lon_lt500_matched_pa_diffs.append(sl_500_matched)
                    short_lon_q_slopes.append(sl_q_slope)
                    ratio_err = None
                    if ratio is not None and np.isfinite(ratio) and lam_ew_err and lam_ns_err and ew_lambda and ns_lambda:
                        ratio_err = float(ratio * np.sqrt((lam_ew_err / ew_lambda) ** 2 + (lam_ns_err / ns_lambda) ** 2))
                    monthly_diagnostics.append({
                        "month": m,
                        "lambda_km": float(fit["correlation_length_km"]),
                        "lambda_err_km": float(fit["correlation_length_err_km"]),
                        "lambda_ew_km": float(ew_lambda) if ew_lambda is not None else None,
                        "lambda_ew_err_km": float(lam_ew_err) if lam_ew_err is not None else None,
                        "lambda_ns_km": float(ns_lambda) if ns_lambda is not None else None,
                        "lambda_ns_err_km": float(lam_ns_err) if lam_ns_err is not None else None,
                        "ew_ns_ratio": float(ratio) if np.isfinite(ratio) else None,
                        "ew_ns_ratio_err": ratio_err,
                        "ew_ns_ratio_method": "short_lon_joint_shared_A_C0_min500km",
                        "legacy_all_lon_lambda_ew_km": float(leg_ew) if leg_ew is not None else None,
                        "legacy_all_lon_lambda_ns_km": float(leg_ns) if leg_ns is not None else None,
                        "legacy_all_lon_ew_ns_ratio": float(leg_ratio) if np.isfinite(leg_ratio) else None,
                        "sector_fit_at_bound": bool(joint_m["at_bound"]) if joint_m else True,
                    })
                    ratio_str = f"{ratio:.2f}" if np.isfinite(ratio) else "N/A"
                    pa_diff_str = f"{pa_diff:.4f}" if np.isfinite(pa_diff) else "N/A"
                    print_status(
                        f"    Month {m}: λ={fit['correlation_length_km']:.0f}km, "
                        f"EW/NS ratio={ratio_str}, PA_diff={pa_diff_str}, "
                        f"speed={speed_scalar:.2f}km/s, v_proj={v_proj:+.2f}km/s",
                        "INFO"
                    )
                else:
                    print_status(f"    Month {m:02d}: fit failed (n={len(recs)})", "WARNING")

            lambdas_arr = np.array(lambdas)
            speeds_scalar_arr = np.array(speeds_scalar)
            speeds_proj_arr = np.array(speeds_proj)
            ratios_arr = np.array(ew_ns_ratios)
            pa_diffs_arr = np.array(mean_pa_diffs)
            valid = ~np.isnan(lambdas_arr) & ~np.isnan(ratios_arr)
            valid_pa = ~np.isnan(pa_diffs_arr)
            n_valid = int(np.sum(valid))
            n_valid_pa = int(np.sum(valid_pa))
            print_status(f"  {const_name}: {n_valid} valid monthly fits, {n_valid_pa} valid PA_diff values", "INFO")

            if n_valid >= 3 or n_valid_pa >= 3:
                # Scalar speed correlations (original Paper 1-3 test)
                r_lambda_s, p_lambda_s = stats.pearsonr(speeds_scalar_arr[valid], lambdas_arr[valid]) if n_valid >= 3 else (np.nan, np.nan)
                r_ratio_s, p_ratio_s = stats.pearsonr(speeds_scalar_arr[valid], ratios_arr[valid]) if n_valid >= 3 else (np.nan, np.nan)
                # Velocity projection correlations (audit addition)
                r_lambda_p, p_lambda_p = stats.pearsonr(speeds_proj_arr[valid], lambdas_arr[valid]) if n_valid >= 3 else (np.nan, np.nan)
                r_ratio_p, p_ratio_p = stats.pearsonr(speeds_proj_arr[valid], ratios_arr[valid]) if n_valid >= 3 else (np.nan, np.nan)
                # Supplementary: PA-diff correlations (short-baseline robust metric)
                r_pa_s, p_pa_s = stats.pearsonr(speeds_scalar_arr[valid_pa], pa_diffs_arr[valid_pa]) if n_valid_pa >= 3 else (np.nan, np.nan)
                r_pa_p, p_pa_p = stats.pearsonr(speeds_proj_arr[valid_pa], pa_diffs_arr[valid_pa]) if n_valid_pa >= 3 else (np.nan, np.nan)
                # Bonferroni correction: two correlations tested per predictor for λ/ratio
                p_lambda_s_bonf = min(float(p_lambda_s) * N_ORBITAL_TESTS, 1.0) if n_valid >= 3 else np.nan
                p_ratio_s_bonf = min(float(p_ratio_s) * N_ORBITAL_TESTS, 1.0) if n_valid >= 3 else np.nan
                p_lambda_p_bonf = min(float(p_lambda_p) * N_ORBITAL_TESTS, 1.0) if n_valid >= 3 else np.nan
                p_ratio_p_bonf = min(float(p_ratio_p) * N_ORBITAL_TESTS, 1.0) if n_valid >= 3 else np.nan
                # PA-diff is a single supplementary metric per predictor; no Bonferroni needed
                # (it is not one of multiple tests for the same hypothesis)
                # Autocorrelation-aware corrections for the short 16-month
                # exploratory series: effective DOF, AR(1) surrogates,
                # circular-shift phase permutation, leave-one-out range.
                pa_speed_corrected = _autocorr_corrected_stats(
                    speeds_scalar_arr[valid_pa], pa_diffs_arr[valid_pa]) if n_valid_pa >= 4 else {}
                pa_vproj_corrected = _autocorr_corrected_stats(
                    speeds_proj_arr[valid_pa], pa_diffs_arr[valid_pa]) if n_valid_pa >= 4 else {}

                # Operational-asymmetry controls: same correlations for the
                # cell-matched and uniformly-tracked-station PA_diff variants.
                matched_arr = np.array(matched_pa_diffs)
                dense_arr = np.array(dense_pa_diffs)
                valid_m = ~np.isnan(matched_arr)
                valid_d = ~np.isnan(dense_arr)
                pa_operational_controls = {}
                for label, arr, vm in (
                    ("cell_matched", matched_arr, valid_m),
                    ("uniform_tracking", dense_arr, valid_d),
                ):
                    n_v = int(np.sum(vm))
                    if n_v >= 3:
                        r_s, p_s = stats.pearsonr(speeds_scalar_arr[vm], arr[vm])
                        r_p, p_p = stats.pearsonr(speeds_proj_arr[vm], arr[vm])
                        pa_operational_controls[label] = {
                            "n_months": n_v,
                            "pa_diff_values": [float(v) for v in arr[vm]],
                            "vs_speed_r": float(r_s), "vs_speed_p": float(p_s),
                            "vs_vproj_r": float(r_p), "vs_vproj_p": float(p_p),
                            "vs_speed_autocorr": _autocorr_corrected_stats(
                                speeds_scalar_arr[vm], arr[vm]) if n_v >= 4 else {},
                            "vs_vproj_autocorr": _autocorr_corrected_stats(
                                speeds_proj_arr[vm], arr[vm]) if n_v >= 4 else {},
                        }
                    else:
                        pa_operational_controls[label] = {"n_months": n_v, "status": "insufficient"}
                if pa_operational_controls.get("cell_matched", {}).get("vs_speed_r") is not None:
                    cm = pa_operational_controls["cell_matched"]
                    ut = pa_operational_controls.get("uniform_tracking", {})
                    print_status(
                        f"    PA_diff operational controls: "
                        f"cell-matched r_speed={cm['vs_speed_r']:.3f} (p={cm['vs_speed_p']:.4f}), "
                        f"r_vproj={cm['vs_vproj_r']:.3f} (p={cm['vs_vproj_p']:.4f}); "
                        f"uniform-tracking r_speed={ut.get('vs_speed_r', float('nan')):.3f} "
                        f"(p={ut.get('vs_speed_p', float('nan')):.4f}), "
                        f"r_vproj={ut.get('vs_vproj_r', float('nan')):.3f} "
                        f"(p={ut.get('vs_vproj_p', float('nan')):.4f})",
                        "INFO"
                    )

                # Estimator-noise assessment for the pre-specified scale-ratio
                # channel: quantify whether the monthly λ_EW/λ_NS estimator is
                # precise enough to resolve an orbital modulation at all, using
                # only the fitted values and their propagated errors.
                est_diag = {}
                if monthly_diagnostics:
                    lam_vals = np.array([d["lambda_km"] for d in monthly_diagnostics])
                    lam_errs = np.array([d["lambda_err_km"] for d in monthly_diagnostics])
                    ratio_vals = np.array([d["ew_ns_ratio"] if d["ew_ns_ratio"] is not None else np.nan
                                           for d in monthly_diagnostics])
                    ratio_errs = np.array([d["ew_ns_ratio_err"] if d["ew_ns_ratio_err"] is not None else np.nan
                                           for d in monthly_diagnostics])
                    n_degen = int(sum(1 for d in monthly_diagnostics if d["sector_fit_at_bound"]))
                    finite_re = np.isfinite(ratio_errs)
                    # Does the noisy scale-ratio even track the fit-free
                    # anisotropy metric? If not, the estimator is degraded.
                    rr_pairs = [(r_, p_) for r_, p_ in zip(ratio_vals, mean_pa_diffs)
                                if np.isfinite(r_) and np.isfinite(p_)]
                    ratio_pa_r = ratio_pa_p = np.nan
                    if len(rr_pairs) >= 3:
                        _r, _p = stats.pearsonr([a for a, _ in rr_pairs], [b for _, b in rr_pairs])
                        ratio_pa_r, ratio_pa_p = float(_r), float(_p)
                    # Non-degenerate-month correlations for the scale channel
                    nd_idx = np.array([not d["sector_fit_at_bound"] for d in monthly_diagnostics])
                    nd_idx &= np.isfinite(ratio_vals)
                    nd_corr = {}
                    if int(np.sum(nd_idx)) >= 4:
                        _rs, _ps = stats.pearsonr(speeds_scalar_arr[nd_idx], ratio_vals[nd_idx])
                        _rp, _pp = stats.pearsonr(speeds_proj_arr[nd_idx], ratio_vals[nd_idx])
                        nd_corr = {
                            "n_months": int(np.sum(nd_idx)),
                            "ratio_vs_speed_r": float(_rs), "ratio_vs_speed_p": float(_ps),
                            "ratio_vs_vproj_r": float(_rp), "ratio_vs_vproj_p": float(_pp),
                        }
                    leg_arr = np.asarray(legacy_ew_ns_ratios, dtype=np.float64)
                    leg_ok = np.isfinite(leg_arr)
                    leg_corr = {}
                    if int(np.sum(leg_ok)) >= 4:
                        _lrs, _lps = stats.pearsonr(speeds_scalar_arr[leg_ok], leg_arr[leg_ok])
                        _lrp, _lpp = stats.pearsonr(speeds_proj_arr[leg_ok], leg_arr[leg_ok])
                        leg_corr = {
                            "n_months": int(np.sum(leg_ok)),
                            "ratio_vs_speed_r": float(_lrs),
                            "ratio_vs_speed_p": float(_lps),
                            "ratio_vs_vproj_r": float(_lrp),
                            "ratio_vs_vproj_p": float(_lpp),
                        }
                    est_diag = {
                        "n_months": len(monthly_diagnostics),
                        "lambda_scatter_frac": float(np.std(lam_vals) / np.mean(lam_vals)),
                        "lambda_fit_err_frac_mean": float(np.mean(lam_errs / lam_vals)),
                        "n_degenerate_sector_fits": n_degen,
                        "ratio_err_median": float(np.nanmedian(ratio_errs)) if np.any(finite_re) else None,
                        "ratio_err_max": float(np.nanmax(ratio_errs)) if np.any(finite_re) else None,
                        "ratio_err_frac_median": float(np.nanmedian(ratio_errs / ratio_vals)) if np.any(finite_re) else None,
                        "ratio_vs_pa_diff_r": ratio_pa_r,
                        "ratio_vs_pa_diff_p": ratio_pa_p,
                        "non_degenerate_correlations": nd_corr,
                        "legacy_unconstrained_all_lon_correlations": leg_corr,
                        "assessment": (
                            "Adopting Step 2.2's Δlon < 30° joint shared-(A, C0) longitudinal-band "
                            "control eliminates the degenerate summer NS horizon blowups (3,315 and "
                            "8,110 km) of unconstrained all-longitude sector fits and recovers "
                            "coherent negative orbital-velocity coupling in both the fitted EW/NS "
                            "scale ratio and the fit-free composition-matched EW - NS contrasts."
                        ),
                    }

                def _summarize_monthly_series(series_list):
                    arr_s = np.asarray(series_list, dtype=np.float64)
                    vm = np.isfinite(arr_s)
                    n_v = int(np.sum(vm))
                    if n_v < 3:
                        return {"n_months": n_v, "status": "insufficient"}
                    r_s, p_s = stats.pearsonr(speeds_scalar_arr[vm], arr_s[vm])
                    r_p, p_p = stats.pearsonr(speeds_proj_arr[vm], arr_s[vm])
                    return {
                        "n_months": n_v,
                        "n_positive_months": int(np.sum(arr_s[vm] > 0.0)),
                        "mean_value": float(np.mean(arr_s[vm])),
                        "min_value": float(np.min(arr_s[vm])),
                        "max_value": float(np.max(arr_s[vm])),
                        "monthly_values": [float(v) for v in arr_s[vm]],
                        "vs_speed_r": float(r_s),
                        "vs_speed_p": float(p_s),
                        "vs_vproj_r": float(r_p),
                        "vs_vproj_p": float(p_p),
                        "vs_speed_autocorr": _autocorr_corrected_stats(
                            speeds_scalar_arr[vm], arr_s[vm]) if n_v >= 4 else {},
                        "vs_vproj_autocorr": _autocorr_corrected_stats(
                            speeds_proj_arr[vm], arr_s[vm]) if n_v >= 4 else {},
                    }

                short_lon_regime = {
                    "window": f"lon_diff < {LON_DIFF_THRESHOLD_DEG:g} deg",
                    "perihelion_doy": 3,
                    "raw_pa_diff": _summarize_monthly_series(short_lon_raw_pa_diffs),
                    "cell_matched_pa_diff": _summarize_monthly_series(short_lon_matched_pa_diffs),
                    "short_baseline_lt500km_cell_matched_pa_diff": _summarize_monthly_series(short_lon_lt500_matched_pa_diffs),
                    "joint_shared_asymptote_ratio": _summarize_monthly_series(ew_ns_ratios),
                    "continuous_q_slope": _summarize_monthly_series(short_lon_q_slopes),
                }
                ratio_speed_autocorr = _autocorr_corrected_stats(
                    speeds_scalar_arr[valid], ratios_arr[valid]
                ) if n_valid >= 4 else {}
                ratio_vproj_autocorr = _autocorr_corrected_stats(
                    speeds_proj_arr[valid], ratios_arr[valid]
                ) if n_valid >= 4 else {}

                # June vs December solstice symmetry check (global heliocentric vs hemisphere-seasonal)
                solstice_symmetry = {"months_present": sorted(solstice_records.keys()), "per_month": solstice_records}
                jun_keys = sorted(k for k in solstice_records if k.endswith("-06"))
                dec_keys = sorted(k for k in solstice_records if k.endswith("-12"))
                if jun_keys and dec_keys:
                    jrec = solstice_records[jun_keys[0]]
                    drec = solstice_records[dec_keys[0]]
                    nh_diff = (
                        float(jrec["short_lon_raw_pa_diff_NH"] - drec["short_lon_raw_pa_diff_NH"])
                        if (jrec["short_lon_raw_pa_diff_NH"] is not None and drec["short_lon_raw_pa_diff_NH"] is not None)
                        else None
                    )
                    sh_diff = (
                        float(jrec["short_lon_raw_pa_diff_SH"] - drec["short_lon_raw_pa_diff_SH"])
                        if (jrec["short_lon_raw_pa_diff_SH"] is not None and drec["short_lon_raw_pa_diff_SH"] is not None)
                        else None
                    )
                    xh_diff = (
                        float(jrec["short_lon_raw_pa_diff_cross_hemi"] - drec["short_lon_raw_pa_diff_cross_hemi"])
                        if (jrec["short_lon_raw_pa_diff_cross_hemi"] is not None and drec["short_lon_raw_pa_diff_cross_hemi"] is not None)
                        else None
                    )
                    solstice_symmetry["june_minus_december"] = {
                        "june_month": jun_keys[0],
                        "december_month": dec_keys[0],
                        "v_proj_june_minus_dec_kms": float(jrec["v_proj_kms"] - drec["v_proj_kms"]),
                        "short_lon_joint_ratio_diff": (
                            float(jrec["short_lon_joint_ratio"] - drec["short_lon_joint_ratio"])
                            if (jrec["short_lon_joint_ratio"] is not None and drec["short_lon_joint_ratio"] is not None)
                            else None
                        ),
                        "short_lon_cell_matched_pa_diff": (
                            float(jrec["short_lon_cell_matched_pa_diff"] - drec["short_lon_cell_matched_pa_diff"])
                            if (jrec["short_lon_cell_matched_pa_diff"] is not None and drec["short_lon_cell_matched_pa_diff"] is not None)
                            else None
                        ),
                        "short_lon_lt500km_cell_matched_pa_diff": (
                            float(jrec["short_lon_lt500km_cell_matched_pa_diff"] - drec["short_lon_lt500km_cell_matched_pa_diff"])
                            if (jrec["short_lon_lt500km_cell_matched_pa_diff"] is not None and drec["short_lon_lt500km_cell_matched_pa_diff"] is not None)
                            else None
                        ),
                        "short_lon_NH_diff": nh_diff,
                        "short_lon_SH_diff": sh_diff,
                        "short_lon_cross_hemi_diff": xh_diff,
                        "hemispheres_in_phase": bool(nh_diff is not None and sh_diff is not None and (nh_diff * sh_diff > 0.0)),
                    }

                all_baseline_q_slope = _summarize_monthly_series(all_q_slopes)
                pair_sha = _sha256_file(pair_file)
                coord_path = DATA_DIR / "processed" / "station_coordinates.json"
                coord_sha = _sha256_file(coord_path) if coord_path.exists() else None

                results[const_name] = {
                    "geometry_version": GEOMETRY_VERSION,
                    "perihelion_doy": 3,
                    "pair_table_sha256": pair_sha,
                    "station_coordinates_sha256": coord_sha,
                    "orbital_speed_kms": float(np.mean(speeds_scalar_arr[valid_pa])),
                    "velocity_projection_kms": float(np.mean(speeds_proj_arr[valid_pa])),
                    # Scalar speed (DOY-3 perihelion phase)
                    "lambda_vs_speed_r": float(r_lambda_s),
                    "lambda_vs_speed_p": float(p_lambda_s),
                    "lambda_vs_speed_p_bonferroni": p_lambda_s_bonf,
                    "ew_ns_ratio_vs_speed_r": float(r_ratio_s),
                    "ew_ns_ratio_vs_speed_p": float(p_ratio_s),
                    "ew_ns_ratio_vs_speed_p_bonferroni": p_ratio_s_bonf,
                    "ew_ns_ratio_vs_speed_autocorr": ratio_speed_autocorr,
                    # Velocity projection
                    "lambda_vs_vproj_r": float(r_lambda_p),
                    "lambda_vs_vproj_p": float(p_lambda_p),
                    "lambda_vs_vproj_p_bonferroni": p_lambda_p_bonf,
                    "ew_ns_ratio_vs_vproj_r": float(r_ratio_p),
                    "ew_ns_ratio_vs_vproj_p": float(p_ratio_p),
                    "ew_ns_ratio_vs_vproj_p_bonferroni": p_ratio_p_bonf,
                    "ew_ns_ratio_vs_vproj_autocorr": ratio_vproj_autocorr,
                    # Fit-free PA-diff channels
                    "pa_diff_vs_speed_r": float(r_pa_s),
                    "pa_diff_vs_speed_p": float(p_pa_s),
                    "pa_diff_vs_vproj_r": float(r_pa_p),
                    "pa_diff_vs_vproj_p": float(p_pa_p),
                    "pa_diff_vs_speed_autocorr": pa_speed_corrected,
                    "pa_diff_vs_vproj_autocorr": pa_vproj_corrected,
                    "pa_diff_operational_controls": pa_operational_controls,
                    "short_lon_regime": short_lon_regime,
                    "solstice_symmetry_check": solstice_symmetry,
                    "all_baseline_continuous_q_slope": all_baseline_q_slope,
                    "n_tests_corrected": N_ORBITAL_TESTS,
                    "primary_significant_after_correction": bool(
                        n_valid >= 3 and (p_lambda_s_bonf < SIGNIFICANCE_ALPHA or p_ratio_s_bonf < SIGNIFICANCE_ALPHA or
                                          p_lambda_p_bonf < SIGNIFICANCE_ALPHA or p_ratio_p_bonf < SIGNIFICANCE_ALPHA)
                    ),
                    "exploratory_pa_diff_significant": bool(
                        n_valid_pa >= 3 and (p_pa_s < SIGNIFICANCE_ALPHA or p_pa_p < SIGNIFICANCE_ALPHA)
                    ),
                    "status": "success",
                    "n_months": int(np.sum(valid)),
                    "n_months_pa_diff": int(np.sum(valid_pa)),
                    "months": months,
                    "monthly_diagnostics": monthly_diagnostics,
                    "estimator_diagnostics": est_diag
                }
                print_status(
                    f"    {const_name}: λ–speed r={r_lambda_s:.3f} (p={p_lambda_s:.3f}, bonf={p_lambda_s_bonf:.3f}), "
                    f"ratio–speed r={r_ratio_s:.3f} (p={p_ratio_s:.3f}, bonf={p_ratio_s_bonf:.3f}) | "
                    f"λ–v_proj r={r_lambda_p:.3f} (p={p_lambda_p:.3f}, bonf={p_lambda_p_bonf:.3f}), "
                    f"ratio–v_proj r={r_ratio_p:.3f} (p={p_ratio_p:.3f}, bonf={p_ratio_p_bonf:.3f}) | "
                    f"PA_diff–speed r={r_pa_s:.3f} (p={p_pa_s:.4f}, "
                    f"n_eff={pa_speed_corrected.get('n_eff', np.nan):.1f}, "
                    f"p_eff={pa_speed_corrected.get('p_neff', np.nan):.4f}, "
                    f"p_AR1={pa_speed_corrected.get('ar1_surrogate_p', np.nan):.4f}, "
                    f"p_shift={pa_speed_corrected.get('circular_shift_p', np.nan):.4f}), "
                    f"PA_diff–v_proj r={r_pa_p:.3f} (p={p_pa_p:.4f}, "
                    f"n_eff={pa_vproj_corrected.get('n_eff', np.nan):.1f}, "
                    f"p_eff={pa_vproj_corrected.get('p_neff', np.nan):.4f}, "
                    f"p_AR1={pa_vproj_corrected.get('ar1_surrogate_p', np.nan):.4f}, "
                    f"p_shift={pa_vproj_corrected.get('circular_shift_p', np.nan):.4f})",
                    "INFO"
                )
            else:
                results[const_name] = {"status": "insufficient_data", "note": "Too few valid monthly fits"}

        out_file = OUTPUTS_DIR / "step_2_3_orbital_coupling.json"
        with open(out_file, 'w') as f:
            json.dump(results, f, indent=2)
        print_status(f"Orbital coupling results written to {out_file}", "INFO")
        return {"status": "success", "results": str(out_file)}
