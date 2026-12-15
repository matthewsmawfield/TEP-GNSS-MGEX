#!/usr/bin/env python3
"""Step 2.2: EW > NS anisotropy test.

Frozen prediction: east–west phase_alignment exceeds north–south.
Test: azimuth-sector matched station pairs, EW vs NS correlation-length ratio.

STATISTICAL RIGOR AND MULTIPLE-TESTING CORRECTION
-------------------------------------------------
This step performs ONE primary directional test per constellation:
  - H0: lambda_EW / lambda_NS <= 1 (null, no anisotropy)
  - H1: lambda_EW / lambda_NS > 1   (TEP prediction)

The p_value reported for the full-range ratio is the primary test.
The longitude-difference-filtered subset (lon_diff < 30deg) is an
EXPLORATORY secondary test motivated by the RINEX-era finding that
ionospheric decorrelation inverts the ratio at long baselines.
Its p-value is reported but NOT treated as an independent replication;
instead it provides a physical-consistency check.

No Bonferroni/FDR correction is applied to the primary full-range test
because it is a single directional hypothesis. The four constellations
share identical pair tables (combined-clock architecture), so they are
NOT independent tests; replication is assessed via bootstrap CI, not via
a family-wise correction across constellations.

NOTE: This test was NOT formally pre-registered (no pre-registration
document exists for TEP-GNSS-MGEX). The directional hypothesis was
motivated by the TEP framework, but the specific analysis choices
(phase_alignment metric, Welch CSD, 10-degree CMB grid) were refined
through exploratory development.
"""

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))

import hashlib
import json
import numpy as np
from scipy import stats
from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.config import (
    OUTPUTS_DIR, LOGS_DIR, DATA_DIR, CONSTELLATIONS, MIN_ANISOTROPY_RATIO,
    MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT, N_BOOTSTRAP,
    MIN_PAIRS_FIT, MIN_PAIRS_ANALYSIS, MIN_PAIRS_BOOTSTRAP, SIGNIFICANCE_ALPHA,
    SECTOR_WIDTH_DEG, LON_DIFF_THRESHOLD_DEG, BOOTSTRAP_SEED,
    ROBUST_MIN_DISTANCE_KM, ROBUST_MIN_BIN_COUNT, SENSITIVITY_MIN_DISTANCES
)
from scripts.utils.coherence import fit_exponential_model
from scripts.utils.geospatial import (
    _axial_sector_mask,
    _sector_mask,
    ecef_to_lla,
    GEOMETRY_VERSION,
)


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

PROCESSED_DIR = DATA_DIR / "processed"

LOGS_DIR.mkdir(parents=True, exist_ok=True)
logger = TEPLogger("step_2_2", log_file_path=LOGS_DIR / "step_2_2_anisotropy.log")
set_step_logger(logger)


def _load_station_longitudes():
    """Load station coordinates (ECEF XYZ) and return {sta: lon_deg}."""
    coord_file = PROCESSED_DIR / "station_coordinates.json"
    if not coord_file.exists():
        return {}
    with open(coord_file) as f:
        coords = json.load(f)
    lon_map = {}
    for sta, (x, y, z) in coords.items():
        lon = float(np.degrees(np.arctan2(float(y), float(x))))
        lon_map[sta] = lon
    return lon_map


def _load_station_latitudes():
    """Load station coordinates (ECEF XYZ) and return {sta: geodetic_lat_deg} via ecef_to_lla."""
    coord_file = PROCESSED_DIR / "station_coordinates.json"
    if not coord_file.exists():
        return {}
    with open(coord_file) as f:
        coords = json.load(f)
    lat_map = {}
    for sta, (x, y, z) in coords.items():
        lat, _ = ecef_to_lla(float(x), float(y), float(z))
        lat_map[sta] = float(lat)
    return lat_map


def _compute_lon_diff(sta1_list, sta2_list, lon_map):
    """Compute absolute longitude difference for each pair, handling wrap-around."""
    lons1 = np.array([lon_map.get(s, np.nan) for s in sta1_list])
    lons2 = np.array([lon_map.get(s, np.nan) for s in sta2_list])
    diff = np.abs((lons1 - lons2 + 180.0) % 360.0 - 180.0)
    return diff


def _bootstrap_ratio(dist, coh, az, sector_centers, sector_names,
                     ew_sectors, ns_sectors, n_boot, seed=BOOTSTRAP_SEED, max_sample=None):
    """Bootstrap the λ_EW/λ_NS ratio by resampling pairs with replacement.

    For large datasets each resample draws at most ``max_sample`` pairs (with
    replacement). With ~40 log-spaced distance bins this still leaves thousands
    of pairs per bin, so the exponential fit is stable while runtime stays
    bounded.

    Returns dict with ratio_mean, ratio_std, ci_low, ci_high (95%), p_value
    (one-sided P(ratio <= 1)), and n_boot_valid. Returns None if too few
    valid bootstrap samples were obtained.
    """
    rng = np.random.default_rng(seed)
    n = len(dist)
    draw = n if max_sample is None else min(n, max_sample)
    if max_sample is not None and n > max_sample:
        logger.warning(f"Bootstrap subsampling {max_sample}/{n} pairs for stability")
    ratios = []
    for _ in range(n_boot):
        idx = rng.choice(n, size=draw, replace=True)
        b_dist, b_coh, b_az = dist[idx], coh[idx], az[idx]
        b_lambdas = {}
        for sector, center in zip(sector_names, sector_centers):
            mask = _axial_sector_mask(b_az, center, width=SECTOR_WIDTH_DEG)
            if np.sum(mask) < MIN_PAIRS_FIT:
                continue
            fit = fit_exponential_model(
                b_dist[mask], b_coh[mask],
                MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT
            )
            if fit and fit.get('success'):
                b_lambdas[sector] = fit['correlation_length_km']
        b_ew = [b_lambdas[s] for s in ew_sectors if s in b_lambdas]
        b_ns = [b_lambdas[s] for s in ns_sectors if s in b_lambdas]
        if len(b_ew) >= 1 and len(b_ns) >= 1:
            ns_mean = np.mean(b_ns)
            if ns_mean > 0:
                ratios.append(float(np.mean(b_ew) / ns_mean))
    if len(ratios) < max(10, n_boot // 10):
        return None
    arr = np.array(ratios)
    return {
        "ratio_mean": float(np.mean(arr)),
        "ratio_std": float(np.std(arr)),
        "ci_low": float(np.percentile(arr, 2.5)),
        "ci_high": float(np.percentile(arr, 97.5)),
        "p_value": float(np.mean(arr <= 1.0)),
        "n_boot_valid": int(len(arr)),
    }


def _fit_lambda_weighted(dist, coh, weights, min_d, max_d, n_bins, min_count):
    """Weighted exponential fit returning λ only. Bin means are weighted by the
    per-pair weights; the effective per-bin count is the summed weight."""
    from scipy.optimize import curve_fit
    bin_edges = np.logspace(np.log10(min_d), np.log10(max_d), n_bins + 1)
    x, y, w = [], [], []
    for i in range(n_bins):
        m = (dist >= bin_edges[i]) & (dist < bin_edges[i + 1])
        if not np.any(m):
            continue
        wm = weights[m]
        sw = wm.sum()
        if sw < min_count:
            continue
        x.append((bin_edges[i] + bin_edges[i + 1]) / 2.0)
        y.append(float(np.sum(wm * coh[m]) / sw))
        w.append(np.sqrt(sw))
    if len(x) < 5:
        return None
    x, y, w = np.array(x), np.array(y), np.array(w)
    try:
        lambda_guess = (min_d + max_d) / 2.0
        lambda_upper = max_d * 2.0
        popt, _ = curve_fit(
            lambda r, A, lam, C0: A * np.exp(-r / lam) + C0, x, y,
            p0=[0.5, lambda_guess, 0], sigma=1.0 / w,
            bounds=([0, min_d, -1], [2, lambda_upper, 1]), maxfev=5000
        )
        return float(popt[1])
    except Exception:
        return None


def _bootstrap_ratio_clustered(dist, coh, az, s1_idx, s2_idx, n_stations,
                               sector_centers, sector_names, ew_sectors,
                               ns_sectors, n_boot, seed=BOOTSTRAP_SEED, max_sample=None):
    """Station-clustered (dyadic vertex) bootstrap of the λ_EW/λ_NS ratio.

    Each iteration resamples the ``n_stations`` stations with replacement and
    weights every pair by the product of its two endpoints' resample
    multiplicities. This respects the fact that pairs sharing a station are not
    independent, so the resulting CI is wider and more honest than a naive
    pair-resampling bootstrap. Returns the same dict shape as ``_bootstrap_ratio``.
    """
    rng = np.random.default_rng(seed)
    n = len(dist)
    if max_sample is not None and n > max_sample:
        logger.warning(f"Station-clustered bootstrap subsampling {max_sample}/{n} pairs for stability")
        sel = rng.choice(n, size=max_sample, replace=False)
        dist, coh, az = dist[sel], coh[sel], az[sel]
        s1_idx, s2_idx = s1_idx[sel], s2_idx[sel]
    ratios = []
    for _ in range(n_boot):
        draw = rng.integers(0, n_stations, size=n_stations)
        counts = np.bincount(draw, minlength=n_stations).astype(np.float64)
        pw = counts[s1_idx] * counts[s2_idx]
        nz = pw > 0
        if np.sum(nz) < MIN_PAIRS_BOOTSTRAP:
            continue
        d, c, a, w = dist[nz], coh[nz], az[nz], pw[nz]
        lambdas = {}
        for sector, center in zip(sector_names, sector_centers):
            mask = _axial_sector_mask(a, center, width=SECTOR_WIDTH_DEG)
            if np.sum(mask) < MIN_PAIRS_FIT:
                continue
            lam = _fit_lambda_weighted(
                d[mask], c[mask], w[mask],
                MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT
            )
            if lam is not None:
                lambdas[sector] = lam
        b_ew = [lambdas[s] for s in ew_sectors if s in lambdas]
        b_ns = [lambdas[s] for s in ns_sectors if s in lambdas]
        if len(b_ew) >= 1 and len(b_ns) >= 1:
            ns_mean = np.mean(b_ns)
            if ns_mean > 0:
                ratios.append(float(np.mean(b_ew) / ns_mean))
    if len(ratios) < max(10, n_boot // 10):
        return None
    arr = np.array(ratios)
    return {
        "method": "station_clustered",
        "ratio_mean": float(np.mean(arr)),
        "ratio_std": float(np.std(arr)),
        "ci_low": float(np.percentile(arr, 2.5)),
        "ci_high": float(np.percentile(arr, 97.5)),
        "p_value": float(np.mean(arr <= 1.0)),
        "n_boot_valid": int(len(arr)),
    }


def _azimuthal_profile(dist, coh, az, window=45, step=15):
    """Continuous λ(θ) profile over undirected axial orientations [0°, 180°)."""
    profile = []
    for center in range(0, 180, step):
        mask = _axial_sector_mask(az, center, width=window)
        if np.sum(mask) < MIN_PAIRS_FIT:
            continue
        fit = fit_exponential_model(
            dist[mask], coh[mask],
            MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT
        )
        if fit and fit.get('success'):
            profile.append({
                "axis_deg": int(center),
                "azimuth_deg": int(center),
                "lambda_km": float(fit['correlation_length_km']),
                "lambda_err_km": float(fit.get('correlation_length_err_km', 0.0)),
                "r_squared": float(fit['r_squared']),
                "n_pairs": int(np.sum(mask)),
            })
    return profile


def _longitude_stratified(dist, coh, az, lon_diff, sector_names, sector_centers,
                          ew_sectors, ns_sectors):
    """EW/NS ratio as a function of station-pair longitude difference.

    Demonstrates whether the anisotropy degrades as pairs span larger
    longitude separations (i.e. larger local-solar-time differences), the
    signature of ionospheric rather than geometric/TEP origin.
    """
    ld_bins = [(0, 15), (15, 30), (30, 60), (60, 120), (120, 180)]
    out = {}
    for low, high in ld_bins:
        key = f"{low}-{high}deg"
        m = (lon_diff >= low) & (lon_diff < high) & np.isfinite(lon_diff)
        if np.sum(m) < MIN_PAIRS_ANALYSIS // 2:
            out[key] = {"status": "insufficient_data", "n_pairs": int(np.sum(m))}
            continue
        d, c, a = dist[m], coh[m], az[m]
        ew_mask = _axial_sector_mask(a, 90.0)
        ns_mask = _axial_sector_mask(a, 0.0)
        ew_mean = float(np.mean(c[ew_mask])) if np.any(ew_mask) else np.nan
        ns_mean = float(np.mean(c[ns_mask])) if np.any(ns_mask) else np.nan
        ratio = float(ew_mean / ns_mean) if (np.isfinite(ew_mean) and np.isfinite(ns_mean) and ns_mean != 0) else None
        out[key] = {
            "method": "mean_phase_alignment",
            "ew_mean": ew_mean,
            "ns_mean": ns_mean,
            "contrast_ew_minus_ns": float(ew_mean - ns_mean) if (np.isfinite(ew_mean) and np.isfinite(ns_mean)) else None,
            "ratio": ratio,
            "n_pairs": int(np.sum(m)),
            "n_ew": int(np.sum(ew_mask)),
            "n_ns": int(np.sum(ns_mask)),
        }
    m_lt30 = (lon_diff >= 0) & (lon_diff < 30) & np.isfinite(lon_diff)
    if np.sum(m_lt30) >= MIN_PAIRS_ANALYSIS // 2:
        c30, a30 = coh[m_lt30], az[m_lt30]
        ew30 = _axial_sector_mask(a30, 90.0)
        ns30 = _axial_sector_mask(a30, 0.0)
        ew_m30 = float(np.mean(c30[ew30])) if np.any(ew30) else np.nan
        ns_m30 = float(np.mean(c30[ns30])) if np.any(ns30) else np.nan
        out["pooled_0-30deg"] = {
            "method": "mean_phase_alignment",
            "ew_mean": ew_m30,
            "ns_mean": ns_m30,
            "contrast_ew_minus_ns": float(ew_m30 - ns_m30),
            "ratio": float(ew_m30 / ns_m30) if (np.isfinite(ew_m30) and np.isfinite(ns_m30) and ns_m30 != 0) else None,
            "n_pairs": int(np.sum(m_lt30)),
            "n_ew": int(np.sum(ew30)),
            "n_ns": int(np.sum(ns30)),
        }
        # Internal consistency gate: the pooled row MUST equal the pair-day-weighted
        # combination of the two bin-level rows computed from the same pair mask.
        b1, b2 = out.get("0-15deg", {}), out.get("15-30deg", {})
        if "ew_mean" in b1 and "ew_mean" in b2:
            def _wmean(v1, v2, n1, n2):
                return (v1 * n1 + v2 * n2) / (n1 + n2)
            n1e = b1["n_ew"]
            n2e = b2["n_ew"]
            n1n = b1["n_ns"]
            n2n = b2["n_ns"]
            ew_check = _wmean(b1["ew_mean"], b2["ew_mean"], n1e, n2e)
            ns_check = _wmean(b1["ns_mean"], b2["ns_mean"], n1n, n2n)
            tol = 1e-9 * max(1.0, abs(ew_m30), abs(ns_m30))
            assert abs(ew_check - ew_m30) <= tol, \
                f"pooled EW mean {ew_m30} != bin-weighted {ew_check}"
            assert abs(ns_check - ns_m30) <= tol, \
                f"pooled NS mean {ns_m30} != bin-weighted {ns_check}"
    return out


def _sensitivity_analysis(dist, coh, az, sector_centers, sector_names,
                          ew_sectors, ns_sectors):
    """Tabulate the EW/NS ratio as a function of minimum baseline length.

    This demonstrates whether the anisotropy is a robust feature of the
    data or an artifact of short-baseline fitting noise.  At each minimum
    distance the exponential fit is re-run for all four cardinal sectors
    and the ratio is recomputed.
    """
    out = {}
    for min_d in SENSITIVITY_MIN_DISTANCES:
        ew_lambdas = []
        ns_lambdas = []
        sector_lams = {}
        for sector, center in zip(sector_names, sector_centers):
            mask = _axial_sector_mask(az, center, width=SECTOR_WIDTH_DEG) & (dist >= min_d)
            if np.sum(mask) < MIN_PAIRS_FIT:
                continue
            fit = fit_exponential_model(
                dist[mask], coh[mask],
                min_d, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT
            )
            if fit and fit.get('success'):
                sector_lams[sector] = float(fit['correlation_length_km'])
                if sector in ew_sectors:
                    ew_lambdas.append(float(fit['correlation_length_km']))
                elif sector in ns_sectors:
                    ns_lambdas.append(float(fit['correlation_length_km']))
        if len(ew_lambdas) >= 1 and len(ns_lambdas) >= 1:
            ns_mean = np.mean(ns_lambdas)
            ratio = float(np.mean(ew_lambdas) / ns_mean) if ns_mean > 0 else None
            out[f"min_{min_d}km"] = {
                "min_distance_km": min_d,
                "ratio": ratio,
                "ew_lambda_km": float(np.mean(ew_lambdas)),
                "ns_lambda_km": float(ns_mean),
                "sector_lambdas": sector_lams,
            }
        else:
            out[f"min_{min_d}km"] = {
                "min_distance_km": min_d,
                "status": "insufficient_sectors"
            }
    return out


def _declustered_ratio(dist, coh, az, s1_idx, s2_idx, n_stations,
                      sector_centers, sector_names, ew_sectors, ns_sectors):
    """Station-declustered point estimate of the EW/NS ratio.

    Each pair is weighted by 1/sqrt(n_pairs_sta1 * n_pairs_sta2) so that
    stations in dense regional clusters do not dominate the exponential
    fit.  This is the standard geodetic de-clustering correction applied
    to the point estimate (not just the bootstrap).
    """
    from collections import Counter
    counts = Counter()
    for i in range(len(s1_idx)):
        counts[s1_idx[i]] += 1
        counts[s2_idx[i]] += 1
    weights = np.array([
        1.0 / np.sqrt(counts[s1_idx[i]] * counts[s2_idx[i]])
        for i in range(len(s1_idx))
    ])

    ew_lambdas = []
    ns_lambdas = []
    sector_lams = {}
    # Use a lower bin-count threshold for weighted fits: the de-clustering
    # weights are O(1/sqrt(n)), so the summed weight per bin is much
    # smaller than the pair count.  A threshold of 0.1 ensures all bins
    # with non-trivial weight are included.
    decluster_min_count = 0.1
    for sector, center in zip(sector_names, sector_centers):
        mask = _axial_sector_mask(az, center, width=SECTOR_WIDTH_DEG)
        if np.sum(mask) < MIN_PAIRS_FIT:
            continue
        lam = _fit_lambda_weighted(
            dist[mask], coh[mask], weights[mask],
            MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, decluster_min_count
        )
        if lam is not None:
            sector_lams[sector] = lam
            if sector in ew_sectors:
                ew_lambdas.append(lam)
            elif sector in ns_sectors:
                ns_lambdas.append(lam)
    if len(ew_lambdas) >= 1 and len(ns_lambdas) >= 1:
        ns_mean = np.mean(ns_lambdas)
        ratio = float(np.mean(ew_lambdas) / ns_mean) if ns_mean > 0 else None
        return {
            "ratio": ratio,
            "ew_lambda_km": float(np.mean(ew_lambdas)),
            "ns_lambda_km": float(ns_mean),
            "sector_lambdas": sector_lams,
            "method": "station_declustered",
        }
    return {"status": "insufficient_sectors"}


def _robust_ratio(dist, coh, az, sector_centers, sector_names,
                  ew_sectors, ns_sectors):
    """Robust EW/NS ratio using conservative minimum distance and bin count.

    Uses ROBUST_MIN_DISTANCE_KM (500 km) and ROBUST_MIN_BIN_COUNT (50)
    to eliminate short-baseline fitting noise.  This is a supplementary
    analysis reported alongside the primary pre-specified result.
    """
    ew_lambdas = []
    ns_lambdas = []
    sector_lams = {}
    for sector, center in zip(sector_names, sector_centers):
        mask = _axial_sector_mask(az, center, width=SECTOR_WIDTH_DEG) & (dist >= ROBUST_MIN_DISTANCE_KM)
        if np.sum(mask) < MIN_PAIRS_FIT:
            continue
        fit = fit_exponential_model(
            dist[mask], coh[mask],
            ROBUST_MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, ROBUST_MIN_BIN_COUNT
        )
        if fit and fit.get('success'):
            sector_lams[sector] = float(fit['correlation_length_km'])
            if sector in ew_sectors:
                ew_lambdas.append(float(fit['correlation_length_km']))
            elif sector in ns_sectors:
                ns_lambdas.append(float(fit['correlation_length_km']))
    if len(ew_lambdas) >= 1 and len(ns_lambdas) >= 1:
        ns_mean = np.mean(ns_lambdas)
        ratio = float(np.mean(ew_lambdas) / ns_mean) if ns_mean > 0 else None
        return {
            "ratio": ratio,
            "ew_lambda_km": float(np.mean(ew_lambdas)),
            "ns_lambda_km": float(ns_mean),
            "sector_lambdas": sector_lams,
            "min_distance_km": ROBUST_MIN_DISTANCE_KM,
            "min_bin_count": ROBUST_MIN_BIN_COUNT,
        }
    return {"status": "insufficient_sectors"}


def _direct_pa_contrast_clustered(dist, coh, az, s1_idx, s2_idx, n_stations,
                                  ew_sectors, ns_sectors, sector_centers,
                                  sector_names, pair_mask, n_boot,
                                  seed=BOOTSTRAP_SEED):
    """Distance-matched direct EW - NS phase_alignment contrast with a
    station-clustered (dyadic-vertex) bootstrap.

    The lambda-ratio estimator fits two exponential decay scales per resample
    and inherits large fit noise; the direct contrast of the signature metric
    (mean phase_alignment in EW sectors minus NS sectors) is the pre-fit
    observable the anisotropy prediction is written on.  The contrast is
    formed per log-distance bin so the EW and NS samples are compared at
    matched baselines, then combined with effective-count weights
    w_i = We*Wn/(We+Wn).  Each bootstrap draw resamples stations with
    replacement and weights every pair by the product of its endpoints'
    multiplicities, exactly as in ``_bootstrap_ratio_clustered``.

    ``pair_mask`` restricts the sample (e.g. the lon_diff < 30 deg
    pre-specified TEP window).  Returns contrast, one-sided bootstrap
    p_value = P(contrast <= 0), and a 95% CI, or None if under-sampled.
    """
    ew_sel = np.zeros(len(az), dtype=bool)
    ns_sel = np.zeros(len(az), dtype=bool)
    for sector, center in zip(sector_names, sector_centers):
        sm = _axial_sector_mask(az, center, width=SECTOR_WIDTH_DEG)
        if sector in ew_sectors:
            ew_sel |= sm
        elif sector in ns_sectors:
            ns_sel |= sm
    ew_sel &= pair_mask
    ns_sel &= pair_mask
    if int(ew_sel.sum()) < MIN_PAIRS_ANALYSIS // 2 or int(ns_sel.sum()) < MIN_PAIRS_ANALYSIS // 2:
        return None

    edges = np.logspace(np.log10(MIN_DISTANCE_KM), np.log10(MAX_DISTANCE_KM), 9)

    def _contrast(weights=None):
        num, den = 0.0, 0.0
        for i in range(len(edges) - 1):
            dm = (dist >= edges[i]) & (dist < edges[i + 1]) & pair_mask
            e = dm & ew_sel
            n = dm & ns_sel
            if weights is None:
                we, wn = float(e.sum()), float(n.sum())
                if we < 1 or wn < 1:
                    continue
                me = float(np.mean(coh[e]))
                mn = float(np.mean(coh[n]))
            else:
                we = float(weights[e].sum())
                wn = float(weights[n].sum())
                if we <= 0 or wn <= 0:
                    continue
                me = float(np.sum(weights[e] * coh[e]) / we)
                mn = float(np.sum(weights[n] * coh[n]) / wn)
            wi = we * wn / (we + wn)
            num += wi * (me - mn)
            den += wi
        return num / den if den > 0 else np.nan

    observed = _contrast()
    if not np.isfinite(observed):
        return None

    rng = np.random.default_rng(seed)
    boot = []
    for _ in range(n_boot):
        draw = rng.integers(0, n_stations, size=n_stations)
        counts = np.bincount(draw, minlength=n_stations).astype(np.float64)
        pw = counts[s1_idx] * counts[s2_idx]
        if pw.sum() <= 0:
            continue
        c = _contrast(pw)
        if np.isfinite(c):
            boot.append(c)
    if len(boot) < max(10, n_boot // 10):
        return None
    arr = np.array(boot)
    return {
        "method": "distance_matched_mean_phase_alignment_contrast",
        "window": "lon_diff < {:g} deg".format(LON_DIFF_THRESHOLD_DEG),
        "contrast_ew_minus_ns": float(observed),
        "bootstrap_mean": float(np.mean(arr)),
        "bootstrap_std": float(np.std(arr)),
        "ci_low": float(np.percentile(arr, 2.5)),
        "ci_high": float(np.percentile(arr, 97.5)),
        "p_value": float(np.mean(arr <= 0.0)),
        "n_boot_valid": int(len(arr)),
        "n_pairs_ew": int(ew_sel.sum()),
        "n_pairs_ns": int(ns_sel.sum()),
    }


def _joint_ew_ns_exponential_fit(
    dist, coh, az, s1_idx, s2_idx, n_stations, pair_mask, n_boot,
    seed=BOOTSTRAP_SEED + 314, min_d=ROBUST_MIN_DISTANCE_KM, max_d_ns=MAX_DISTANCE_KM,
    max_d_ew=3500.0, n_bins=N_BINS, min_count=ROBUST_MIN_BIN_COUNT,
):
    """Joint shared-(A, C0) two-sector exponential fit for EW vs NS inside Δlon < 30°.

    Inside Δlon < 30°, EW baselines are geometrically bounded at <= 3,500 km
    (where EW phase alignment remains elevated at +0.15 to +0.26), whereas NS
    baselines extend to 13,000 km and anchor the incoherent asymptote C0.
    Fitting two separate 3-parameter exponentials absorbs the EW plateau into
    a spurious positive offset (C0_EW ≈ +0.155, R² = -0.71) and suffers from
    a 1/SEM weight singularity on tiny (n ≈ 11) saturated bins near +1.0.

    Enforcing a shared zero-distance amplitude A and long-distance floor C0
    with sqrt(N) weights, min_d = 500 km, n_bins = 40 (matching the headline
    correlation-length grid), and min_count >= 50 removes both pathologies and
    evaluates λ_EW / λ_NS on a common physical scale, with 500 station-clustered
    (dyadic-vertex) bootstrap resamples whose R² matches the headline fit cleanly.
    """
    from scipy.optimize import curve_fit

    ew_m = pair_mask & _axial_sector_mask(az, 90.0, width=SECTOR_WIDTH_DEG)
    ns_m = pair_mask & _axial_sector_mask(az, 0.0, width=SECTOR_WIDTH_DEG)

    def _fit_spec(dmin_s, dmax_n, dmax_e, min_cnt, weight_mode="sqrtN"):
        ed = np.logspace(np.log10(dmin_s), np.log10(dmax_n), n_bins + 1)
        bc = 0.5 * (ed[:-1] + ed[1:])
        xe, ye, ne, se = [], [], [], []
        de_arr, ce_arr = dist[ew_m], coh[ew_m]
        dn_arr, cn_arr = dist[ns_m], coh[ns_m]
        for b in range(n_bins):
            if bc[b] <= dmax_e:
                me = (de_arr >= ed[b]) & (de_arr < ed[b + 1])
                cnt = int(me.sum())
                if cnt >= min_cnt:
                    xe.append(bc[b])
                    ye.append(float(ce_arr[me].mean()))
                    ne.append(float(cnt))
                    se.append(max(float(ce_arr[me].std(ddof=1)) / np.sqrt(cnt), 1e-4))
        xn, yn, nn, sn = [], [], [], []
        for b in range(n_bins):
            mn = (dn_arr >= ed[b]) & (dn_arr < ed[b + 1])
            cnt = int(mn.sum())
            if cnt >= min_cnt:
                xn.append(bc[b])
                yn.append(float(cn_arr[mn].mean()))
                nn.append(float(cnt))
                sn.append(max(float(cn_arr[mn].std(ddof=1)) / np.sqrt(cnt), 1e-4))
        if len(xe) < 5 or len(xn) < 5:
            return None
        xa = np.array(xe + xn, dtype=np.float64)
        ya = np.array(ye + yn, dtype=np.float64)
        ise = np.array([True] * len(xe) + [False] * len(xn))
        sig = (
            1.0 / np.sqrt(np.array(ne + nn, dtype=np.float64))
            if weight_mode == "sqrtN"
            else np.array(se + sn, dtype=np.float64)
        )
        try:
            popt, pcov = curve_fit(
                lambda x, A, le, ln, C0: A * np.exp(-x / np.where(ise, le, ln)) + C0,
                xa, ya, p0=[0.7, 2500.0, 1800.0, 0.0],
                sigma=sig, absolute_sigma=False,
                bounds=([0.05, 100.0, 100.0, -0.5], [2.0, 20000.0, 20000.0, 0.5]),
                maxfev=10000,
            )
            perr = np.sqrt(np.diag(pcov))
            pred = popt[0] * np.exp(-xa / np.where(ise, popt[1], popt[2])) + popt[3]
            ye_a, yn_a = np.asarray(ye), np.asarray(yn)
            r2_j = float(1.0 - np.sum((ya - pred) ** 2) / np.sum((ya - ya.mean()) ** 2))
            r2_e = float(1.0 - np.sum((ye_a - pred[ise]) ** 2) / np.sum((ye_a - ye_a.mean()) ** 2))
            r2_n = float(1.0 - np.sum((yn_a - pred[~ise]) ** 2) / np.sum((yn_a - yn_a.mean()) ** 2))
            return {
                "ew_lambda_km": float(popt[1]),
                "ew_lambda_err_km": float(perr[1]),
                "ns_lambda_km": float(popt[2]),
                "ns_lambda_err_km": float(perr[2]),
                "ratio": float(popt[1] / popt[2]),
                "amplitude": float(popt[0]),
                "offset": float(popt[3]),
                "r2_joint": r2_j,
                "r2_ew": r2_e,
                "r2_ns": r2_n,
                "n_bins_ew": int(len(xe)),
                "n_bins_ns": int(len(xn)),
                "min_distance_km": float(dmin_s),
                "max_distance_ns_km": float(dmax_n),
                "n_bins_grid": int(n_bins),
                "weight_mode": weight_mode,
            }
        except Exception:
            return None

    primary = _fit_spec(min_d, max_d_ns, max_d_ew, min_count, "sqrtN")
    if primary is None:
        return None

    # Sensitivity grid across cutoffs (50/200/500 km), matched vs anchored range, and weighting
    specs = [
        ("matched_50_3500km_sqrtN", 50.0, 3500.0, 3500.0, min_count, "sqrtN"),
        ("matched_200_3500km_sqrtN", 200.0, 3500.0, 3500.0, min_count, "sqrtN"),
        ("matched_500_3500km_sqrtN", 500.0, 3500.0, 3500.0, min_count, "sqrtN"),
        ("anchored_50_13000km_sqrtN", 50.0, 13000.0, 3500.0, min_count, "sqrtN"),
        ("anchored_200_13000km_sqrtN", 200.0, 13000.0, 3500.0, min_count, "sqrtN"),
        ("anchored_500_13000km_sqrtN", 500.0, 13000.0, 3500.0, min_count, "sqrtN"),
        ("anchored_50_13000km_sem", 50.0, 13000.0, 3500.0, min_count, "sem"),
        ("anchored_200_13000km_sem", 200.0, 13000.0, 3500.0, min_count, "sem"),
    ]
    sensitivity_grid = {}
    for label, dmin_s, dmax_n, dmax_e, mc, wm in specs:
        res_s = _fit_spec(dmin_s, dmax_n, dmax_e, mc, wm)
        if res_s is not None:
            sensitivity_grid[label] = res_s

    # Station-clustered (dyadic-vertex) bootstrap aligned on min_d = 500 km and n_bins = N_BINS
    ed = np.logspace(np.log10(min_d), np.log10(max_d_ns), n_bins + 1)
    bc = 0.5 * (ed[:-1] + ed[1:])
    idx_e = np.flatnonzero(ew_m & (dist >= min_d) & (dist <= max_d_ew))
    idx_n = np.flatnonzero(ns_m & (dist >= min_d) & (dist <= max_d_ns))
    be = np.clip(np.digitize(dist[idx_e], ed) - 1, 0, n_bins - 1)
    bn = np.clip(np.digitize(dist[idx_n], ed) - 1, 0, n_bins - 1)
    ce, cn = coh[idx_e], coh[idx_n]
    s1e, s2e = s1_idx[idx_e], s2_idx[idx_e]
    s1n, s2n = s1_idx[idx_n], s2_idx[idx_n]

    rng = np.random.default_rng(seed)
    b_ratios, b_r2_j, b_r2_e, b_r2_n = [], [], [], []
    for _ in range(n_boot):
        draw = rng.integers(0, n_stations, size=n_stations)
        cnts = np.bincount(draw, minlength=n_stations).astype(np.float64)
        we = cnts[s1e] * cnts[s2e]
        wn = cnts[s1n] * cnts[s2n]
        xe_l, ye_l, ne_l = [], [], []
        for b in range(n_bins):
            m = be == b
            if not np.any(m):
                continue
            sw = float(we[m].sum())
            if sw < min_count:
                continue
            xe_l.append(bc[b])
            ye_l.append(float(np.sum(we[m] * ce[m]) / sw))
            ne_l.append(sw)
        xn_l, yn_l, nn_l = [], [], []
        for b in range(n_bins):
            m = bn == b
            if not np.any(m):
                continue
            sw = float(wn[m].sum())
            if sw < min_count:
                continue
            xn_l.append(bc[b])
            yn_l.append(float(np.sum(wn[m] * cn[m]) / sw))
            nn_l.append(sw)
        if len(xe_l) < 5 or len(xn_l) < 5:
            continue
        xa = np.array(xe_l + xn_l, dtype=np.float64)
        ya = np.array(ye_l + yn_l, dtype=np.float64)
        ise = np.array([True] * len(xe_l) + [False] * len(xn_l))
        sig = 1.0 / np.sqrt(np.array(ne_l + nn_l, dtype=np.float64))
        try:
            popt, _ = curve_fit(
                lambda x, A, le, ln, C0: A * np.exp(-x / np.where(ise, le, ln)) + C0,
                xa, ya, p0=[0.7, 2500.0, 1800.0, 0.0], sigma=sig,
                bounds=([0.05, 100.0, 100.0, -0.5], [2.0, 20000.0, 20000.0, 0.5]),
                maxfev=5000,
            )
            if popt[2] > 0:
                b_ratios.append(float(popt[1] / popt[2]))
                pred_b = popt[0] * np.exp(-xa / np.where(ise, popt[1], popt[2])) + popt[3]
                ye_b, yn_b = np.asarray(ye_l), np.asarray(yn_l)
                dj = float(np.sum((ya - ya.mean()) ** 2))
                de = float(np.sum((ye_b - ye_b.mean()) ** 2))
                dn = float(np.sum((yn_b - yn_b.mean()) ** 2))
                if dj > 0:
                    b_r2_j.append(float(1.0 - np.sum((ya - pred_b) ** 2) / dj))
                if de > 0:
                    b_r2_e.append(float(1.0 - np.sum((ye_b - pred_b[ise]) ** 2) / de))
                if dn > 0:
                    b_r2_n.append(float(1.0 - np.sum((yn_b - pred_b[~ise]) ** 2) / dn))
        except Exception:
            continue

    boot_dict = None
    if len(b_ratios) >= max(10, n_boot // 10):
        arr = np.asarray(b_ratios, dtype=np.float64)
        boot_dict = {
            "method": "station_clustered_joint_shared_asymptote",
            "min_distance_km": float(min_d),
            "n_bins_grid": int(n_bins),
            "ratio_mean": float(np.mean(arr)),
            "ratio_median": float(np.median(arr)),
            "ratio_std": float(np.std(arr)),
            "ci_low": float(np.percentile(arr, 2.5)),
            "ci_high": float(np.percentile(arr, 97.5)),
            "p_value": float(np.mean(arr <= 1.0)),
            "r2_joint_median": float(np.median(b_r2_j)) if b_r2_j else None,
            "r2_ew_median": float(np.median(b_r2_e)) if b_r2_e else None,
            "r2_ns_median": float(np.median(b_r2_n)) if b_r2_n else None,
            "n_boot_valid": int(len(arr)),
        }

    primary["bootstrap_station_clustered"] = boot_dict
    primary["sensitivity_grid"] = sensitivity_grid
    return primary


class Step22EWNSAnisotropy:
    def run(self):
        print_status("Step 2.2: EW/NS Anisotropy", "INFO")
        import copy
        results = {}
        # MGEX is a single solution; compute once
        for const_name in ["combined"]:
            pair_file = OUTPUTS_DIR / "step_2_0_mgex_pairs.json"
            if not pair_file.exists():
                results[const_name] = {"status": "no_data", "note": f"Pair file not found: {pair_file}"}
                continue

            with open(pair_file) as f:
                records = json.load(f)
            if not records:
                results[const_name] = {"status": "no_data", "note": "Empty pair records"}
                continue

            # Use phase_alignment (cos of magnitude-weighted CSD phase) — the TEP signature metric,
            # paired with the symmetric midpoint-chord axial orientation in [0, 180) deg.
            dist = np.array([r["distance_km"] for r in records], dtype=np.float64)
            coh = np.array([r["phase_alignment"] for r in records], dtype=np.float64)
            az = np.array([r.get("baseline_axis_deg", r["azimuth_deg"]) for r in records], dtype=np.float64)
            zonal_q = np.array([
                r.get("baseline_zonal_fraction", -np.cos(2.0 * np.radians(r.get("baseline_axis_deg", r["azimuth_deg"]))))
                for r in records
            ], dtype=np.float64)
            az_fwd = np.array([r.get("azimuth_fwd_deg", np.nan) for r in records], dtype=np.float64)

            sta1_all = np.array([r["sta1"] for r in records])
            sta2_all = np.array([r["sta2"] for r in records])

            # Filter invalid values (failed CSD computations or degenerate orientations)
            valid = np.isfinite(dist) & np.isfinite(coh) & np.isfinite(az) & np.isfinite(zonal_q)
            dist, coh, az, zonal_q, az_fwd = (
                dist[valid], coh[valid], az[valid], zonal_q[valid], az_fwd[valid]
            )
            sta1_arr = sta1_all[valid]
            sta2_arr = sta2_all[valid]

            if len(coh) < MIN_PAIRS_ANALYSIS:
                results[const_name] = {"status": "insufficient_data", "n_valid": int(len(coh))}
                continue

            # Integer station codes for the station-clustered (dyadic) bootstrap
            uniq_sta = np.unique(np.concatenate([sta1_arr, sta2_arr]))
            sta_code = {s: i for i, s in enumerate(uniq_sta)}
            n_stations = len(uniq_sta)
            s1_idx = np.array([sta_code[s] for s in sta1_arr])
            s2_idx = np.array([sta_code[s] for s in sta2_arr])

            # 4 canonical undirected axial sectors in [0, 180) deg (invariant under endpoint swap)
            sector_names = ['NS', 'NE_SW', 'EW', 'NW_SE']
            sector_centers = [0.0, 45.0, 90.0, 135.0]

            sector_lambdas = {}
            sector_fits = {}
            for sector, center in zip(sector_names, sector_centers):
                mask = _axial_sector_mask(az, center, width=SECTOR_WIDTH_DEG)
                n_sector = int(np.sum(mask))
                if n_sector < MIN_PAIRS_FIT:
                    continue
                fit = fit_exponential_model(
                    dist[mask], coh[mask],
                    MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT
                )
                if fit and fit.get('success'):
                    sector_lambdas[sector] = float(fit['correlation_length_km'])
                    # Strip heavy arrays from JSON output
                    sector_fits[sector] = {
                        k: v for k, v in fit.items()
                        if k not in ('bin_centers', 'bin_means', 'bin_counts')
                    }

            if len(sector_lambdas) < 2:
                results[const_name] = {
                    "status": "insufficient_sectors",
                    "n_sectors": len(sector_lambdas),
                    "sector_lambdas": sector_lambdas
                }
                continue

            # λ_EW from unified axial EW sector (90° ± 22.5°); λ_NS from unified axial NS sector (0°/180° ± 22.5°)
            ew_sectors = ['EW']
            ns_sectors = ['NS']
            ew_lambdas = [sector_lambdas[s] for s in ew_sectors if s in sector_lambdas]
            ns_lambdas = [sector_lambdas[s] for s in ns_sectors if s in sector_lambdas]

            if len(ew_lambdas) < 1 or len(ns_lambdas) < 1:
                results[const_name] = {
                    "status": "insufficient_ew_ns",
                    "ew_n": len(ew_lambdas),
                    "ns_n": len(ns_lambdas),
                    "sector_lambdas": sector_lambdas
                }
                continue

            ew_lambda = float(np.mean(ew_lambdas))
            ns_lambda = float(np.mean(ns_lambdas))
            ratio = float(ew_lambda / ns_lambda) if ns_lambda > 0 else None

            # Distance-stratified anisotropy analysis
            # RINEX finding: <500 km → TEP dominates (ratio > 1)
            #               >1000 km → ionospheric decorrelation dominates (ratio < 1)
            # For short distances λ fitting is impossible (no long-baseline pairs to
            # constrain the exponential).  Use mean phase_alignment as proxy instead.
            dist_bins = {
                "short": (0, 500),
                "medium": (500, 1000),
                "long": (1000, float('inf'))
            }
            dist_stratified = {}
            for bin_name, (low, high) in dist_bins.items():
                if high == float('inf'):
                    dmask = (dist >= low)
                else:
                    dmask = (dist >= low) & (dist < high)
                if np.sum(dmask) < MIN_PAIRS_ANALYSIS // 2:
                    dist_stratified[bin_name] = {"status": "insufficient_data"}
                    continue

                # For short/medium distances: use mean phase_alignment as coherence proxy
                # For long distances: fit λ per sector when enough data spans full range
                if high != float('inf') and high <= 1000:
                    ew_mask = dmask & _axial_sector_mask(az, 90.0)
                    ns_mask = dmask & _axial_sector_mask(az, 0.0)
                    ew_mean = float(np.mean(coh[ew_mask])) if np.sum(ew_mask) > 0 else np.nan
                    ns_mean = float(np.mean(coh[ns_mask])) if np.sum(ns_mask) > 0 else np.nan
                    if np.isfinite(ew_mean) and np.isfinite(ns_mean) and ns_mean != 0:
                        bin_ratio = float(ew_mean / ns_mean)
                        dist_stratified[bin_name] = {
                            "method": "mean_phase_alignment",
                            "ew_mean": ew_mean,
                            "ns_mean": ns_mean,
                            "ratio": bin_ratio,
                            "n_ew": int(np.sum(ew_mask)),
                            "n_ns": int(np.sum(ns_mask))
                        }
                    else:
                        dist_stratified[bin_name] = {"status": "insufficient_data"}
                else:
                    # Long distances: fit λ per sector
                    bin_sector_lambdas = {}
                    for sector, center in zip(sector_names, sector_centers):
                        mask = dmask & _axial_sector_mask(az, center, width=SECTOR_WIDTH_DEG)
                        if np.sum(mask) < MIN_PAIRS_FIT // 2:
                            continue
                        fit = fit_exponential_model(
                            dist[mask], coh[mask],
                            MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT
                        )
                        if fit and fit.get('success'):
                            bin_sector_lambdas[sector] = float(fit['correlation_length_km'])
                    b_ew = [bin_sector_lambdas[s] for s in ew_sectors if s in bin_sector_lambdas]
                    b_ns = [bin_sector_lambdas[s] for s in ns_sectors if s in bin_sector_lambdas]
                    if len(b_ew) >= 1 and len(b_ns) >= 1:
                        bin_ratio = float(np.mean(b_ew) / np.mean(b_ns))
                        dist_stratified[bin_name] = {
                            "method": "lambda_fit",
                            "ew_lambda_km": float(np.mean(b_ew)),
                            "ns_lambda_km": float(np.mean(b_ns)),
                            "ratio": bin_ratio,
                            "n_sectors": len(bin_sector_lambdas),
                            "sector_lambdas": bin_sector_lambdas
                        }
                    else:
                        dist_stratified[bin_name] = {"status": "insufficient_sectors"}

            # --- Longitude-difference filtered analysis ---
            # RINEX finding: lon_diff < 30° isolates TEP signal by keeping
            # stations at similar local solar times, reducing ionospheric
            # decorrelation that inverts the anisotropy at long baselines.
            lon_map = _load_station_longitudes()
            lon_diff = _compute_lon_diff(sta1_arr, sta2_arr, lon_map)
            ld_mask = lon_diff < LON_DIFF_THRESHOLD_DEG
            n_ld = int(np.sum(ld_mask))
            ld_result = {"n_pairs": n_ld}
            if n_ld >= MIN_PAIRS_ANALYSIS:
                ld_dist = dist[ld_mask]
                ld_coh = coh[ld_mask]
                ld_az = az[ld_mask]
                ld_sector_lambdas = {}
                for sector, center in zip(sector_names, sector_centers):
                    mask = _axial_sector_mask(ld_az, center, width=SECTOR_WIDTH_DEG)
                    if np.sum(mask) < MIN_PAIRS_FIT:
                        continue
                    fit = fit_exponential_model(
                        ld_dist[mask], ld_coh[mask],
                        MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT
                    )
                    if fit and fit.get('success'):
                        ld_sector_lambdas[sector] = float(fit['correlation_length_km'])
                ld_ew = [ld_sector_lambdas[s] for s in ew_sectors if s in ld_sector_lambdas]
                ld_ns = [ld_sector_lambdas[s] for s in ns_sectors if s in ld_sector_lambdas]
                if len(ld_ew) >= 1 and len(ld_ns) >= 1:
                    ld_ew_lambda = float(np.mean(ld_ew))
                    ld_ns_lambda = float(np.mean(ld_ns))
                    ld_ratio = float(ld_ew_lambda / ld_ns_lambda) if ld_ns_lambda > 0 else None
                    ld_result.update({
                        "ew_lambda_km": ld_ew_lambda,
                        "ns_lambda_km": ld_ns_lambda,
                        "ratio": ld_ratio,
                        "n_sectors": len(ld_sector_lambdas),
                        "sector_lambdas": ld_sector_lambdas
                    })
                    # Bootstrap CI + significance for the headline filtered ratio.
                    # Pair-resampling bootstrap (legacy, CI likely too tight):
                    ld_boot = _bootstrap_ratio(
                        ld_dist, ld_coh, ld_az, sector_centers, sector_names,
                        ew_sectors, ns_sectors, N_BOOTSTRAP
                    )
                    if ld_boot is not None:
                        ld_result["bootstrap"] = ld_boot
                    # Station-clustered bootstrap (honest CI accounting for shared stations):
                    ld_boot_c = _bootstrap_ratio_clustered(
                        ld_dist, ld_coh, ld_az, s1_idx[ld_mask], s2_idx[ld_mask],
                        n_stations, sector_centers, sector_names,
                        ew_sectors, ns_sectors, N_BOOTSTRAP
                    )
                    if ld_boot_c is not None:
                        ld_result["bootstrap_station_clustered"] = ld_boot_c
                    # Joint shared-(A, C0) two-sector exponential fit inside Δlon < 30°:
                    # avoids the truncated-EW offset degeneracy (C0_EW = +0.155 vs C0_NS = -0.011)
                    # and the tiny-bin (n=11) 1/SEM singularity that corrupted separate fits.
                    joint_ld = _joint_ew_ns_exponential_fit(
                        dist, coh, az, s1_idx, s2_idx, n_stations, ld_mask, N_BOOTSTRAP
                    )
                    if joint_ld is not None:
                        ld_result["unconstrained_separate_fit"] = {
                            "ew_lambda_km": ld_ew_lambda,
                            "ns_lambda_km": ld_ns_lambda,
                            "ratio": ld_ratio,
                            "sector_lambdas": ld_sector_lambdas,
                            "bootstrap": ld_boot,
                            "bootstrap_station_clustered": ld_boot_c,
                            "note": (
                                "Unconstrained separate 3-parameter fits inside Δlon < 30° suffer "
                                "from truncated EW range (<=3,485 km vs 13,000 km NS), absorbing "
                                "the EW plateau into a spurious C0_EW ≈ +0.155 and weighting an "
                                "n=11 saturated bin at 124 km 40x higher than 3,871-pair bins."
                            ),
                        }
                        ld_result["joint_shared_asymptote_fit"] = joint_ld
                        ld_result["ew_lambda_km"] = joint_ld["ew_lambda_km"]
                        ld_result["ns_lambda_km"] = joint_ld["ns_lambda_km"]
                        ld_result["ratio"] = joint_ld["ratio"]
                        ld_result["ratio_method"] = "joint_shared_A_C0_sqrtN_min50"
                        jb = joint_ld.get("bootstrap_station_clustered")
                        if jb is not None:
                            ld_result["bootstrap_station_clustered"] = jb
                            ld_result["bootstrap"] = jb
                            print_status(
                                f"    {const_name} (lon_diff<30°) joint shared-(A,C0) fit: "
                                f"λ_EW={joint_ld['ew_lambda_km']:.0f}km, λ_NS={joint_ld['ns_lambda_km']:.0f}km, "
                                f"ratio={joint_ld['ratio']:.3f}, boot_median={jb['ratio_median']:.3f}, "
                                f"95%CI=[{jb['ci_low']:.2f},{jb['ci_high']:.2f}], p={jb['p_value']:.4f} (clustered)",
                                "INFO",
                            )
                    # Direct pre-fit contrast of the signature metric in the
                    # same pre-specified window: higher-power estimator that
                    # does not route through per-sector exponential fits.
                    pa_contrast = _direct_pa_contrast_clustered(
                        dist, coh, az, s1_idx, s2_idx, n_stations,
                        ew_sectors, ns_sectors, sector_centers, sector_names,
                        ld_mask, N_BOOTSTRAP
                    )
                    if pa_contrast is not None:
                        ld_result["direct_pa_contrast"] = pa_contrast
                        print_status(
                            f"    {const_name} (lon_diff<30°) direct PA contrast: "
                            f"EW-NS={pa_contrast['contrast_ew_minus_ns']:+.4f}, "
                            f"95%CI=[{pa_contrast['ci_low']:+.4f},{pa_contrast['ci_high']:+.4f}], "
                            f"p={pa_contrast['p_value']:.4f} (clustered)",
                            "INFO"
                        )
                    # Climate-zone / latitude-band control inside lon_diff < 30°:
                    # restricts to same-hemisphere pairs with |dlat| < 10° and matches
                    # across (distance x |mean_lat|) cells using unified WGS84 geodetic
                    # latitudes, with a station-clustered (dyadic-vertex) bootstrap.
                    lat_map = _load_station_latitudes()
                    if lat_map:
                        lat1_arr = np.array([lat_map.get(s, np.nan) for s in sta1_arr], dtype=np.float64)
                        lat2_arr = np.array([lat_map.get(s, np.nan) for s in sta2_arr], dtype=np.float64)
                        dlat_arr = np.abs(lat1_arr - lat2_arr)
                        mean_abs_lat = 0.5 * (np.abs(lat1_arr) + np.abs(lat2_arr))
                        same_hemi = (lat1_arr * lat2_arr) > 0
                        ew_m = _axial_sector_mask(az, 90.0, width=SECTOR_WIDTH_DEG)
                        ns_m = _axial_sector_mask(az, 0.0, width=SECTOR_WIDTH_DEG)
                        d_edges = [50.0, 300.0, 600.0, 1000.0, 1500.0, 2500.0]
                        lat_edges = [0.0, 25.0, 45.0, 60.0, 90.0]
                        clim_base = ld_mask & (dlat_arr < 10.0) & same_hemi
                        cell_masks = []
                        for i_d in range(len(d_edges) - 1):
                            for j_l in range(len(lat_edges) - 1):
                                cell = (
                                    clim_base
                                    & (dist >= d_edges[i_d]) & (dist < d_edges[i_d + 1])
                                    & (mean_abs_lat >= lat_edges[j_l]) & (mean_abs_lat < lat_edges[j_l + 1])
                                )
                                ec, nc = cell & ew_m, cell & ns_m
                                if int(ec.sum()) >= 20 and int(nc.sum()) >= 20:
                                    cell_masks.append((np.flatnonzero(ec), np.flatnonzero(nc)))

                        def _clim_contrast(weights=None):
                            cn, cd = 0.0, 0.0
                            for ei, ni in cell_masks:
                                if weights is None:
                                    we, wn = float(len(ei)), float(len(ni))
                                    me = float(np.mean(coh[ei]))
                                    mn = float(np.mean(coh[ni]))
                                else:
                                    w_e, w_n = weights[ei], weights[ni]
                                    we, wn = float(w_e.sum()), float(w_n.sum())
                                    if we <= 0.0 or wn <= 0.0:
                                        continue
                                    me = float(np.sum(w_e * coh[ei]) / we)
                                    mn = float(np.sum(w_n * coh[ni]) / wn)
                                wi = we * wn / (we + wn)
                                cn += wi * (me - mn)
                                cd += wi
                            return cn / cd if cd > 0.0 else np.nan

                        clim_obs = _clim_contrast()
                        clim_boot_dict = None
                        if np.isfinite(clim_obs) and cell_masks:
                            rng_c = np.random.default_rng(BOOTSTRAP_SEED + 114)
                            c_boots = []
                            for _ in range(N_BOOTSTRAP):
                                draw = rng_c.integers(0, n_stations, size=n_stations)
                                cnts = np.bincount(draw, minlength=n_stations).astype(np.float64)
                                pw = cnts[s1_idx] * cnts[s2_idx]
                                cv = _clim_contrast(pw)
                                if np.isfinite(cv):
                                    c_boots.append(cv)
                            if len(c_boots) >= max(10, N_BOOTSTRAP // 10):
                                cb_arr = np.asarray(c_boots)
                                clim_boot_dict = {
                                    "method": "station_clustered",
                                    "bootstrap_mean": float(np.mean(cb_arr)),
                                    "bootstrap_std": float(np.std(cb_arr)),
                                    "ci_low": float(np.percentile(cb_arr, 2.5)),
                                    "ci_high": float(np.percentile(cb_arr, 97.5)),
                                    "p_value": float(np.mean(cb_arr <= 0.0)),
                                    "n_boot_valid": int(len(cb_arr)),
                                }

                        mid_mask = clim_base & (dist >= 200.0) & (dist <= 1500.0)
                        dm_c_val = pa_contrast["contrast_ew_minus_ns"] if pa_contrast else np.nan
                        ld_result["climate_band_matched_pa_contrast"] = {
                            "window": "lon_diff < 30 deg, |dlat| < 10 deg, same_hemisphere",
                            "latitude_convention": "wgs84_geodetic_ecef_to_lla",
                            "n_active_cells": len(cell_masks),
                            "cell_matched_contrast_ew_minus_ns": float(clim_obs) if np.isfinite(clim_obs) else None,
                            "bootstrap_station_clustered": clim_boot_dict,
                            "stratum_200_1500km_ew_pa": float(np.mean(coh[mid_mask & ew_m])) if np.any(mid_mask & ew_m) else None,
                            "stratum_200_1500km_ns_pa": float(np.mean(coh[mid_mask & ns_m])) if np.any(mid_mask & ns_m) else None,
                            "stratum_200_1500km_contrast": (
                                float(np.mean(coh[mid_mask & ew_m]) - np.mean(coh[mid_mask & ns_m]))
                                if np.any(mid_mask & ew_m) and np.any(mid_mask & ns_m) else None
                            ),
                            "stratum_200_1500km_n_ew": int((mid_mask & ew_m).sum()),
                            "stratum_200_1500km_n_ns": int((mid_mask & ns_m).sum()),
                            "note": (
                                f"Controls for latitude-band / climate-zone confounding via same-hemisphere "
                                f"|dlat| < 10 deg pairs matched across (distance x |geodetic lat|) cells: "
                                f"EW-NS contrast shifts from {dm_c_val:+.4f} (distance-only) to {clim_obs:+.4f}."
                                if np.isfinite(clim_obs) and np.isfinite(dm_c_val) else "Climate-band matched contrast."
                            ),
                        }

                        # Continuous axial zonal-fraction sensitivity: phase_alignment ~ q
                        # avoids arbitrary 22.5° sector boundaries.
                        q_edges = np.logspace(np.log10(MIN_DISTANCE_KM), np.log10(MAX_DISTANCE_KM), 9)
                        ld_idx = np.flatnonzero(ld_mask)
                        q_ld = zonal_q[ld_idx]
                        c_ld = coh[ld_idx]
                        d_ld = dist[ld_idx]
                        s1_ld = s1_idx[ld_idx]
                        s2_ld = s2_idx[ld_idx]
                        db_ld = np.clip(np.digitize(d_ld, q_edges) - 1, 0, len(q_edges) - 2)

                        def _q_slope(q_v, c_v, weights=None, demean_bins=None):
                            if weights is None:
                                w_v = np.ones_like(q_v)
                            else:
                                w_v = weights
                            if demean_bins is not None:
                                qr = np.empty_like(q_v)
                                cr = np.empty_like(c_v)
                                for b in range(len(q_edges) - 1):
                                    mb = demean_bins == b
                                    if not np.any(mb):
                                        continue
                                    wb = w_v[mb]
                                    sw = wb.sum()
                                    if sw <= 0.0:
                                        qr[mb] = 0.0
                                        cr[mb] = 0.0
                                    else:
                                        qr[mb] = q_v[mb] - np.sum(wb * q_v[mb]) / sw
                                        cr[mb] = c_v[mb] - np.sum(wb * c_v[mb]) / sw
                                q_use, c_use = qr, cr
                            else:
                                sw = w_v.sum()
                                if sw <= 0.0:
                                    return np.nan
                                q_use = q_v - np.sum(w_v * q_v) / sw
                                c_use = c_v - np.sum(w_v * c_v) / sw
                            den = float(np.sum(w_v * q_use * q_use))
                            if den <= 1e-12:
                                return np.nan
                            return float(np.sum(w_v * q_use * c_use) / den)

                        q_raw_obs = _q_slope(q_ld, c_ld)
                        q_dm_obs = _q_slope(q_ld, c_ld, demean_bins=db_ld)
                        rng_q = np.random.default_rng(BOOTSTRAP_SEED + 214)
                        q_raw_b, q_dm_b = [], []
                        for _ in range(N_BOOTSTRAP):
                            draw = rng_q.integers(0, n_stations, size=n_stations)
                            cnts = np.bincount(draw, minlength=n_stations).astype(np.float64)
                            pw = cnts[s1_ld] * cnts[s2_ld]
                            if pw.sum() <= 0.0:
                                continue
                            sr = _q_slope(q_ld, c_ld, weights=pw)
                            sd = _q_slope(q_ld, c_ld, weights=pw, demean_bins=db_ld)
                            if np.isfinite(sr):
                                q_raw_b.append(sr)
                            if np.isfinite(sd):
                                q_dm_b.append(sd)

                        def _q_summary(obs_v, boots_v):
                            arr_b = np.asarray(boots_v, dtype=np.float64)
                            return {
                                "slope_per_unit_q": float(obs_v),
                                "implied_ew_minus_ns_2slope": float(2.0 * obs_v),
                                "bootstrap_mean": float(np.mean(arr_b)) if len(arr_b) else None,
                                "bootstrap_std": float(np.std(arr_b)) if len(arr_b) else None,
                                "ci_low": float(np.percentile(arr_b, 2.5)) if len(arr_b) else None,
                                "ci_high": float(np.percentile(arr_b, 97.5)) if len(arr_b) else None,
                                "p_value": float(np.mean(arr_b <= 0.0)) if len(arr_b) else None,
                                "n_boot_valid": int(len(arr_b)),
                            }

                        ld_result["continuous_q_sensitivity"] = {
                            "window": f"lon_diff < {LON_DIFF_THRESHOLD_DEG:g} deg",
                            "definition": "q = (e^2 - n^2)/(e^2 + n^2) in midpoint tangent frame (+1 EW, -1 NS)",
                            "n_pairs": int(len(ld_idx)),
                            "raw_ols": _q_summary(q_raw_obs, q_raw_b),
                            "distance_demeaned_ols": _q_summary(q_dm_obs, q_dm_b),
                        }

                        # Transparent stratum-by-stratum comparison: midpoint-chord vs legacy forward bearing
                        has_fwd = np.any(np.isfinite(az_fwd))
                        if has_fwd:
                            ew_fwd = _sector_mask(az_fwd, 90.0, width=SECTOR_WIDTH_DEG) | _sector_mask(az_fwd, 270.0, width=SECTOR_WIDTH_DEG)
                            ns_fwd = _sector_mask(az_fwd, 0.0, width=SECTOR_WIDTH_DEG) | _sector_mask(az_fwd, 180.0, width=SECTOR_WIDTH_DEG)
                            strata_bins = [(50, 200), (200, 500), (500, 1000), (1000, 1500), (1500, 2500), (2500, 13000)]
                            strata_cmp = {}
                            for dlo, dhi in strata_bins:
                                sm = ld_mask & (dist >= dlo) & (dist < dhi)
                                e_m, n_m = sm & ew_m, sm & ns_m
                                e_f, n_f = sm & ew_fwd, sm & ns_fwd
                                c_mid = float(np.mean(coh[e_m]) - np.mean(coh[n_m])) if np.any(e_m) and np.any(n_m) else None
                                c_fwd = float(np.mean(coh[e_f]) - np.mean(coh[n_f])) if np.any(e_f) and np.any(n_f) else None
                                strata_cmp[f"{dlo}-{dhi}km"] = {
                                    "midpoint_contrast": c_mid,
                                    "midpoint_n_ew": int(e_m.sum()),
                                    "midpoint_n_ns": int(n_m.sum()),
                                    "legacy_forward_contrast": c_fwd,
                                    "legacy_forward_n_ew": int(e_f.sum()),
                                    "legacy_forward_n_ns": int(n_f.sum()),
                                    "delta_mid_minus_fwd": (float(c_mid - c_fwd) if (c_mid is not None and c_fwd is not None) else None),
                                }
                            # Legacy pooled 0-30° and distance-matched comparison
                            ew30_f = ld_mask & ew_fwd
                            ns30_f = ld_mask & ns_fwd
                            ew_f_m = float(np.mean(coh[ew30_f])) if np.any(ew30_f) else np.nan
                            ns_f_m = float(np.mean(coh[ns30_f])) if np.any(ns30_f) else np.nan
                            dm_num_f, dm_den_f = 0.0, 0.0
                            for i_e in range(len(q_edges) - 1):
                                dm_e = (dist >= q_edges[i_e]) & (dist < q_edges[i_e + 1]) & ld_mask
                                ef, nf = dm_e & ew_fwd, dm_e & ns_fwd
                                if ef.sum() >= 1 and nf.sum() >= 1:
                                    we, wn = float(ef.sum()), float(nf.sum())
                                    wi = we * wn / (we + wn)
                                    dm_num_f += wi * (float(np.mean(coh[ef])) - float(np.mean(coh[nf])))
                                    dm_den_f += wi
                            ld_result["distance_resolved_short_lon_comparison"] = strata_cmp
                            ld_result["legacy_forward_bearing_comparison"] = {
                                "pooled_0_30deg_ew_mean": ew_f_m,
                                "pooled_0_30deg_ns_mean": ns_f_m,
                                "pooled_0_30deg_contrast": float(ew_f_m - ns_f_m),
                                "pooled_0_30deg_ratio": float(ew_f_m / ns_f_m) if ns_f_m != 0 else None,
                                "distance_matched_contrast": float(dm_num_f / dm_den_f) if dm_den_f > 0 else None,
                            }
                    boot_str = (
                        f", 95%CI=[{ld_boot_c['ci_low']:.2f},{ld_boot_c['ci_high']:.2f}], "
                        f"p={ld_boot_c['p_value']:.4f} (clustered)" if ld_boot_c else ""
                    )
                    print_status(
                        f"    {const_name} (lon_diff<30°): λ_EW={ld_ew_lambda:.0f}km, "
                        f"λ_NS={ld_ns_lambda:.0f}km, ratio={ld_ratio:.3f}{boot_str}",
                        "INFO"
                    )
                else:
                    ld_result["status"] = "insufficient_ew_ns"
            else:
                ld_result["status"] = "insufficient_data"

            # Bootstrap significance for the full-range ratio: resample pairs and refit
            main_boot = _bootstrap_ratio(
                dist, coh, az, sector_centers, sector_names,
                ew_sectors, ns_sectors, N_BOOTSTRAP
            )
            main_boot_c = _bootstrap_ratio_clustered(
                dist, coh, az, s1_idx, s2_idx, n_stations,
                sector_centers, sector_names, ew_sectors, ns_sectors, N_BOOTSTRAP
            )
            if main_boot_c is not None:
                p_value = main_boot_c["p_value"]
                ratio_err = main_boot_c["ratio_std"]
            elif main_boot is not None:
                p_value = main_boot["p_value"]
                ratio_err = main_boot["ratio_std"]
            else:
                p_value = 1.0
                ratio_err = None

            # Continuous azimuthal λ(θ) profile and longitude-stratified ratio
            az_profile = _azimuthal_profile(dist, coh, az)
            lon_strat = _longitude_stratified(
                dist, coh, az, lon_diff, sector_names, sector_centers,
                ew_sectors, ns_sectors
            )

            # Sensitivity analysis: ratio vs minimum baseline length
            sensitivity = _sensitivity_analysis(
                dist, coh, az, sector_centers, sector_names,
                ew_sectors, ns_sectors
            )
            print_status(f"    Sensitivity analysis (ratio vs min distance):", "INFO")
            for key, vals in sensitivity.items():
                if "ratio" in vals:
                    print_status(
                        f"      {key}: ratio={vals['ratio']:.3f} "
                        f"(λ_EW={vals['ew_lambda_km']:.0f}, λ_NS={vals['ns_lambda_km']:.0f})",
                        "INFO"
                    )

            # Station-declustered point estimate
            declustered = _declustered_ratio(
                dist, coh, az, s1_idx, s2_idx, n_stations,
                sector_centers, sector_names, ew_sectors, ns_sectors
            )
            if "ratio" in declustered:
                print_status(
                    f"    De-clustered: ratio={declustered['ratio']:.3f} "
                    f"(λ_EW={declustered['ew_lambda_km']:.0f}, λ_NS={declustered['ns_lambda_km']:.0f})",
                    "INFO"
                )

            # Robust analysis (min=500 km, min_bin_count=50)
            robust = _robust_ratio(
                dist, coh, az, sector_centers, sector_names,
                ew_sectors, ns_sectors
            )
            if "ratio" in robust:
                print_status(
                    f"    Robust (min={ROBUST_MIN_DISTANCE_KM}km, min_bin={ROBUST_MIN_BIN_COUNT}): "
                    f"ratio={robust['ratio']:.3f} "
                    f"(λ_EW={robust['ew_lambda_km']:.0f}, λ_NS={robust['ns_lambda_km']:.0f})",
                    "INFO"
                )

            effect_size_met = ratio is not None and ratio >= MIN_ANISOTROPY_RATIO
            significance_met = p_value < SIGNIFICANCE_ALPHA

            pair_sha = _sha256_file(pair_file)
            coord_path = PROCESSED_DIR / "station_coordinates.json"
            coord_sha = _sha256_file(coord_path) if coord_path.exists() else None
            results[const_name] = {
                "geometry_version": GEOMETRY_VERSION,
                "pair_table_sha256": pair_sha,
                "station_coordinates_sha256": coord_sha,
                "ew_lambda_km": ew_lambda,
                "ns_lambda_km": ns_lambda,
                "ew_ns_ratio": ratio,
                "ew_ns_ratio_err": ratio_err,
                "p_value": p_value,
                "sector_lambdas": sector_lambdas,
                "sector_fits": sector_fits,
                "distance_stratified": dist_stratified,
                "lon_diff_filtered": ld_result,
                "longitude_stratified": lon_strat,
                "azimuthal_profile": az_profile,
                "sensitivity_analysis": sensitivity,
                "declustered_estimate": declustered,
                "robust_estimate": robust,
                "bootstrap_full_range": main_boot,
                "bootstrap_full_range_clustered": main_boot_c,
                "n_pairs": int(len(coh)),
                "n_stations": int(n_stations),
                "min_ratio_threshold": MIN_ANISOTROPY_RATIO,
                "effect_size_met": bool(effect_size_met),
                "significance_met": bool(significance_met),
                "status": "success",
                "replicated": bool(effect_size_met and significance_met)
            }
            rep_str = "REPLICATED" if (effect_size_met and significance_met) else "NOT_REPLICATED"
            print_status(
                f"    {const_name}: λ_EW={ew_lambda:.0f}km, λ_NS={ns_lambda:.0f}km, "
                f"ratio={ratio:.3f}, p={p_value:.4f} [{rep_str}]",
                "INFO"
            )
            for bin_name, vals in dist_stratified.items():
                if "ratio" in vals:
                    if vals.get("method") == "mean_phase_alignment":
                        print_status(
                            f"      {bin_name}: ew_mean={vals['ew_mean']:.4f}, "
                            f"ns_mean={vals['ns_mean']:.4f}, ratio={vals['ratio']:.3f}",
                            "INFO"
                        )
                    else:
                        print_status(
                            f"      {bin_name}: λ_EW={vals['ew_lambda_km']:.0f}km, "
                            f"λ_NS={vals['ns_lambda_km']:.0f}km, ratio={vals['ratio']:.3f}",
                            "INFO"
                        )

        out_file = OUTPUTS_DIR / "step_2_2_ew_ns_anisotropy.json"
        with open(out_file, 'w') as f:
            json.dump(results, f, indent=2)
        print_status(f"Anisotropy results written to {out_file}", "INFO")
        return {"status": "success", "results": str(out_file)}
