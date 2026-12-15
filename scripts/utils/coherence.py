#!/usr/bin/env python3
"""Phase-coherent correlation utilities for TEP-GNSS-MGEX.

These functions are ported from the proven TEP-GNSS-RINEX (Kathmandu) pipeline
and are identical to the CODE-longspan methodology where noted.
"""

import datetime as _dt
from zoneinfo import ZoneInfo
import numpy as np
from scipy.signal import csd, welch, detrend, windows

_TZ_LONDON = ZoneInfo("Europe/London")
_TZ_UTC = _dt.timezone.utc


def recover_utc_from_npz_timestamps(ts_arr, day_key):
    """Recover exact monotonic UTC POSIX timestamps from archived NPZ files.

    The September 2026 NPZ cache was written using naive ``datetime.timestamp()``
    in the ``Europe/London`` timezone, which shifted BST (summer) days by -3600 s
    and created a 1-hour step at 01:00 UTC on UK DST transition days. If timestamps
    already lie in ``[day_utc, day_utc + 86400)`` with monotonic order, they are
    returned unchanged; otherwise the exact ``Europe/London -> UTC`` inverse is applied.
    """
    ts = np.asarray(ts_arr, dtype=np.float64)
    if ts.size == 0:
        return ts
    day_utc = _dt.datetime.strptime(day_key, "%Y%j").replace(tzinfo=_TZ_UTC).timestamp()

    # Fast check: already exact UTC within [day_utc, day_utc + 86400) and monotonic
    if ts[0] >= day_utc - 1.0 and ts[-1] < day_utc + 86400.0 + 1.0 and np.all(np.diff(ts) >= 0.0):
        return ts

    # Check if constant -3600 s BST shift with no DST transition
    if (
        ts[0] >= day_utc - 3601.0
        and ts[-1] < day_utc + 86400.0 - 3599.0
        and np.all(np.diff(ts) >= 0.0)
    ):
        dt0 = _dt.datetime.fromtimestamp(float(ts[0]), tz=_TZ_LONDON)
        dt1 = _dt.datetime.fromtimestamp(float(ts[-1]), tz=_TZ_LONDON)
        if dt0.utcoffset() == dt1.utcoffset():
            off = float(dt0.utcoffset().total_seconds())
            return ts + off

    # General per-element Europe/London -> UTC inversion (handles DST transition days)
    out = np.empty_like(ts)
    for i, t in enumerate(ts):
        dt_lon = _dt.datetime.fromtimestamp(float(t), tz=_TZ_LONDON)
        out[i] = dt_lon.replace(tzinfo=_TZ_UTC).timestamp()
    # Handle spring-forward fold where naive 01:00..01:59 UTC mapped onto 02:00..02:59 BST
    if out.size >= 2:
        drops = np.where(np.diff(ts) < 0.0)[0]
        if drops.size > 0:
            drop_idx = int(drops[0])
            mask = (
                (np.arange(out.size) <= drop_idx)
                & (out >= day_utc + 7200.0)
                & (out < day_utc + 10800.0)
            )
            out[mask] -= 3600.0
    return out


def detrend_physical_time(timestamps, values):
    """Linearly detrend values against physical elapsed time (not array index).

    Parameters
    ----------
    timestamps : array-like
        Physical timestamps in seconds (need not be uniformly spaced).
    values : array-like
        Corresponding measurements.

    Returns
    -------
    residuals : np.ndarray
        Linear-detrended residuals on the finite entries (NaN preserved).
    """
    t = np.asarray(timestamps, dtype=np.float64)
    y = np.asarray(values, dtype=np.float64)
    out = np.full_like(y, np.nan, dtype=np.float64)
    fin = np.isfinite(t) & np.isfinite(y)
    if np.sum(fin) < 2:
        return out
    tf = t[fin]
    yf = y[fin]
    tc = tf - np.mean(tf)
    denom = float(np.dot(tc, tc))
    yc = yf - np.mean(yf)
    if denom > 0.0:
        slope = float(np.dot(tc, yc)) / denom
        out[fin] = yc - slope * tc
    else:
        out[fin] = yc
    return out


def align_station_to_utc_grid(timestamps, values, day_start_utc, dt=300.0, n_slots=288, tol_sec=1.0):
    """Map raw (timestamps, values) onto an exact uniform UTC daily grid with NaN gaps.

    Thins higher-cadence series (e.g. 30 s GRG products) onto exact integer multiples
    of ``dt`` seconds from ``day_start_utc`` without interpolating across missing slots.

    Returns
    -------
    grid : np.ndarray, shape (n_slots,)
        Values on the exact UTC grid, with NaN where no valid sample exists.
    n_duplicates : int
        Number of duplicate on-grid timestamps dropped (first chronological sample kept).
    n_off_grid : int
        Number of finite samples not aligned to the ``dt`` UTC grid (e.g. intermediate 30 s epochs).
    """
    ts = np.asarray(timestamps, dtype=np.float64)
    vals = np.asarray(values, dtype=np.float64)
    fin = np.isfinite(ts) & np.isfinite(vals)
    ts = ts[fin]
    vals = vals[fin]

    grid = np.full(n_slots, np.nan, dtype=np.float64)
    if ts.size == 0:
        return grid, 0, 0

    order = np.argsort(ts, kind="mergesort")
    ts = ts[order]
    vals = vals[order]

    rel = (ts - day_start_utc) / dt
    slots = np.rint(rel).astype(np.int64)
    in_day = (slots >= 0) & (slots < n_slots)
    on_grid = in_day & (np.abs(ts - (day_start_utc + slots * dt)) <= tol_sec)
    n_off_grid = int(np.sum(in_day & ~on_grid))

    slots_g = slots[on_grid]
    vals_g = vals[on_grid]
    if slots_g.size == 0:
        return grid, 0, n_off_grid

    # Keep first chronological occurrence for any duplicate slot
    _, first_idx = np.unique(slots_g, return_index=True)
    n_duplicates = int(slots_g.size - first_idx.size)
    grid[slots_g[first_idx]] = vals_g[first_idx]
    return grid, n_duplicates, n_off_grid


def compute_coherence_phase_timestamped(
    t1, v1, t2, v2,
    dt=300.0, f1=1e-5, f2=5e-4, nperseg=96,
    mode="fixed_lattice", day_start_utc=None, n_slots=288,
    already_detrended=False,
):
    """Compute timestamp-valid contiguous-segment Welch coherence and phase alignment.

    Never packs gappy arrays into contiguous indices and never interpolates across gaps.
    Every Welch segment is verified to consist of ``nperseg`` strictly contiguous epochs
    separated by exactly ``dt`` seconds.

    Parameters
    ----------
    t1, v1, t2, v2 : array-like
        Physical UTC timestamps (seconds) and clock residual series for stations 1 and 2.
    dt : float
        Canonical sampling period in seconds (default 300.0 s).
    f1, f2 : float
        Frequency band limits in Hz.
    nperseg : int
        Contiguous Welch segment length in samples (default 96 = 8 h at 300 s).
    mode : {'fixed_lattice', 'run_anchored'}
        'fixed_lattice': frozen UTC-anchored 50%-overlap window starts [0, 48, 96, 144, 192].
        'run_anchored': sensitivity mode anchoring 50%-overlap segments at each contiguous run start.
    day_start_utc : float, optional
        UTC midnight timestamp of the day. If None, inferred from ``floor(min(t) / 86400) * 86400``.
    n_slots : int
        Number of slots per day (default 288 for 300 s).
    already_detrended : bool
        If False, applies physical-time linear detrending to each station before segmentation.

    Returns
    -------
    mean_coh : float
    weighted_phase : float
    phase_alignment : float
    n_segments : int
        Number of valid contiguous ``nperseg`` segments aggregated.
    n_shared_epochs : int
        Total simultaneous on-grid epochs shared by the pair (bounded by ``n_slots``).
    """
    t1 = np.asarray(t1, dtype=np.float64)
    v1 = np.asarray(v1, dtype=np.float64)
    t2 = np.asarray(t2, dtype=np.float64)
    v2 = np.asarray(v2, dtype=np.float64)

    fin1 = np.isfinite(t1) & np.isfinite(v1)
    fin2 = np.isfinite(t2) & np.isfinite(v2)
    if np.sum(fin1) < nperseg or np.sum(fin2) < nperseg:
        return np.nan, np.nan, np.nan, 0, 0

    if day_start_utc is None:
        t_min = min(float(np.min(t1[fin1])), float(np.min(t2[fin2])))
        day_start_utc = np.floor(t_min / 86400.0) * 86400.0

    g1, _, _ = align_station_to_utc_grid(t1, v1, day_start_utc, dt=dt, n_slots=n_slots)
    g2, _, _ = align_station_to_utc_grid(t2, v2, day_start_utc, dt=dt, n_slots=n_slots)

    t_grid = np.arange(n_slots, dtype=np.float64) * dt
    if not already_detrended:
        g1 = detrend_physical_time(t_grid, g1)
        g2 = detrend_physical_time(t_grid, g2)

    both = np.isfinite(g1) & np.isfinite(g2)
    n_shared = int(np.sum(both))
    if n_shared < nperseg:
        return np.nan, np.nan, np.nan, 0, n_shared

    step = nperseg // 2
    seg_starts = []
    if mode == "fixed_lattice":
        for s0 in range(0, n_slots - nperseg + 1, step):
            if np.all(both[s0:s0 + nperseg]):
                seg_starts.append(s0)
    elif mode == "run_anchored":
        idx = 0
        while idx < n_slots:
            if not both[idx]:
                idx += 1
                continue
            run_end = idx
            while run_end < n_slots and both[run_end]:
                run_end += 1
            run_len = run_end - idx
            if run_len >= nperseg:
                s0 = idx
                while s0 + nperseg <= run_end:
                    seg_starts.append(s0)
                    s0 += step
            idx = run_end
    else:
        raise ValueError(f"Unsupported segmentation mode: {mode}")

    if not seg_starts:
        return np.nan, np.nan, np.nan, 0, n_shared

    win = windows.hann(nperseg, sym=False)
    freqs = np.fft.rfftfreq(nperseg, d=dt)
    mask = (freqs >= f1) & (freqs <= f2)
    if not np.any(mask):
        return np.nan, np.nan, np.nan, 0, n_shared

    Pxy_sum = np.zeros(int(np.sum(mask)), dtype=np.complex128)
    Pxx_sum = np.zeros(int(np.sum(mask)), dtype=np.float64)
    Pyy_sum = np.zeros(int(np.sum(mask)), dtype=np.float64)

    for s0 in seg_starts:
        x = g1[s0:s0 + nperseg]
        y = g2[s0:s0 + nperseg]
        x = (x - np.mean(x)) * win
        y = (y - np.mean(y)) * win
        X = np.fft.rfft(x)[mask]
        Y = np.fft.rfft(y)[mask]
        Pxy_sum += np.conj(X) * Y
        Pxx_sum += X.real**2 + X.imag**2
        Pyy_sum += Y.real**2 + Y.imag**2

    denom = Pxx_sum * Pyy_sum
    valid_denom = denom > 0.0
    if not np.any(valid_denom):
        return np.nan, np.nan, np.nan, len(seg_starts), n_shared

    coh_sq = (Pxy_sum[valid_denom].real**2 + Pxy_sum[valid_denom].imag**2) / denom[valid_denom]
    mean_coh = float(np.mean(np.sqrt(np.clip(coh_sq, 0.0, 1.0))))

    # Note: |Pxy| * exp(i * arg(Pxy)) == Pxy, so magnitude-weighted circular mean
    # phase is identically arg(sum(Pxy)).
    V = np.sum(Pxy_sum)
    absV = float(np.abs(V))
    if absV > 0.0:
        weighted_phase = float(np.angle(V))
        phase_alignment = float(V.real / absV)
    else:
        weighted_phase = np.nan
        phase_alignment = np.nan

    return mean_coh, weighted_phase, phase_alignment, len(seg_starts), n_shared


def assemble_day_grid_matrix(
    station_raw_ts_ns,
    day_start_utc,
    dt=300.0,
    n_slots=288,
    min_epochs=64,
    max_station_std_ns=1000.0,
    min_station_std_ns=1.0,
    common_mode="high_cov_median",
    ref_min_slots=287,
):
    """Assemble a timestamp-valid (N_sta x 288) station matrix with NaN for missing slots.

    Applies cadence thinning to exact ``dt`` UTC slots, physical-time linear detrending,
    frozen outlier/flat-line station rejection, and missing-data-aware common-mode removal.

    Parameters
    ----------
    station_raw_ts_ns : dict[str, tuple[np.ndarray, np.ndarray]]
        Mapping ``station_id -> (timestamps_sec, clock_bias_ns)``.
    day_start_utc : float
        UTC midnight timestamp of the day.
    common_mode : {'high_cov_median', 'all_median', 'none'}
        Common-mode reference subtraction strategy.

    Returns
    -------
    stations : list[str]
    matrix : np.ndarray, shape (len(stations), n_slots)
    diagnostics : dict
    """
    t_grid = np.arange(n_slots, dtype=np.float64) * dt
    stations = []
    rows = []
    cov_counts = []
    n_duplicates_total = 0
    n_off_grid_total = 0
    outlier_stations = []
    flatline_stations = []
    low_epoch_stations = 0

    for sta in sorted(station_raw_ts_ns.keys()):
        ts, vals = station_raw_ts_ns[sta]
        grid, n_dup, n_off = align_station_to_utc_grid(ts, vals, day_start_utc, dt=dt, n_slots=n_slots)
        n_duplicates_total += n_dup
        n_off_grid_total += n_off
        n_fin = int(np.sum(np.isfinite(grid)))
        if n_fin < min_epochs:
            low_epoch_stations += 1
            continue

        resid = detrend_physical_time(t_grid, grid)
        std = float(np.nanstd(resid))
        if not np.isfinite(std) or std > max_station_std_ns:
            outlier_stations.append((sta, std))
            continue
        if std < min_station_std_ns:
            flatline_stations.append((sta, std))
            continue

        stations.append(sta)
        rows.append(resid)
        cov_counts.append(n_fin)

    if len(stations) < 2:
        return [], np.empty((0, n_slots), dtype=np.float64), {
            "n_valid_stations": len(stations),
            "n_ref_stations": 0,
            "n_duplicates_dropped": n_duplicates_total,
            "n_off_grid_thinned": n_off_grid_total,
            "n_outliers": len(outlier_stations),
            "n_flatlines": len(flatline_stations),
            "n_low_epochs": low_epoch_stations,
        }

    M = np.vstack(rows)
    cov_arr = np.asarray(cov_counts, dtype=np.int64)
    n_ref = 0
    ref_tier = "none"

    if common_mode == "high_cov_median":
        ref_mask = cov_arr >= ref_min_slots
        ref_tier = f">={ref_min_slots}/{n_slots}"
        if int(np.sum(ref_mask)) < 5:
            thresh95 = int(np.floor(0.95 * n_slots))
            ref_mask = cov_arr >= thresh95
            ref_tier = f">={thresh95}/{n_slots}"
        if int(np.sum(ref_mask)) < 5:
            ref_mask = np.ones(len(stations), dtype=bool)
            ref_tier = "all_valid_fallback"
        n_ref = int(np.sum(ref_mask))
        M_ref = M[ref_mask]
        epoch_med = np.full(n_slots, np.nan, dtype=np.float64)
        has_any = np.any(np.isfinite(M_ref), axis=0)
        if np.any(has_any):
            epoch_med[has_any] = np.nanmedian(M_ref[:, has_any], axis=0)
        M = M - epoch_med[None, :]
    elif common_mode == "all_median":
        n_ref = len(stations)
        ref_tier = "all_valid"
        epoch_med = np.full(n_slots, np.nan, dtype=np.float64)
        has_any = np.any(np.isfinite(M), axis=0)
        if np.any(has_any):
            epoch_med[has_any] = np.nanmedian(M[:, has_any], axis=0)
        M = M - epoch_med[None, :]
    elif common_mode == "none":
        n_ref = 0
        ref_tier = "none"
    else:
        raise ValueError(f"Unsupported common_mode: {common_mode}")

    diagnostics = {
        "n_valid_stations": len(stations),
        "n_ref_stations": n_ref,
        "ref_tier": ref_tier,
        "median_station_coverage": float(np.median(cov_arr)) / n_slots,
        "min_station_coverage": float(np.min(cov_arr)) / n_slots,
        "n_duplicates_dropped": n_duplicates_total,
        "n_off_grid_thinned": n_off_grid_total,
        "n_outliers": len(outlier_stations),
        "n_flatlines": len(flatline_stations),
        "n_low_epochs": low_epoch_stations,
        "outlier_stations": outlier_stations[:5],
        "flatline_stations": flatline_stations[:5],
    }
    return stations, M, diagnostics


def compute_day_pairs_fixed_lattice(
    stations,
    matrix,
    station_coords,
    day_key,
    dt=300.0,
    f1=1e-5,
    f2=5e-4,
    nperseg=96,
    min_distance_km=50.0,
    max_distance_km=13000.0,
    min_segments=1,
    compute_full_records=True,
):
    """Vectorized fixed-UTC-lattice contiguous-segment Welch CSD for all station pairs in a day.

    Uses frozen UTC window starts ``range(0, n_slots - nperseg + 1, nperseg // 2)``
    (for 288 slots and nperseg=96: [0, 48, 96, 144, 192]), strictly requiring all 96
    samples inside each window to be finite for both stations (zero cross-gap windows,
    zero gap interpolation). Mathematically equivalent to ``scipy.signal.csd``/``welch``
    to machine precision (<1e-12).
    """
    S, n_slots = matrix.shape
    if S < 2:
        return [], {"n_pairs": 0, "segment_hist": {}, "max_n_points": 0}

    step = nperseg // 2
    starts = list(range(0, n_slots - nperseg + 1, step))
    n_win = len(starts)
    win = windows.hann(nperseg, sym=False)
    freqs = np.fft.rfftfreq(nperseg, d=dt)
    band_mask = (freqs >= f1) & (freqs <= f2)
    n_band = int(np.sum(band_mask))
    if n_band == 0:
        return [], {"n_pairs": 0, "segment_hist": {}, "max_n_points": 0}

    valid_w = np.zeros((n_win, S), dtype=bool)
    X_w = np.zeros((n_win, S, n_band), dtype=np.complex128)
    for w_idx, s0 in enumerate(starts):
        seg = matrix[:, s0:s0 + nperseg]
        ok = np.all(np.isfinite(seg), axis=1)
        valid_w[w_idx] = ok
        if np.any(ok):
            seg_ok = seg[ok]
            seg_ok = seg_ok - np.mean(seg_ok, axis=1, keepdims=True)
            X_w[w_idx, ok] = np.fft.rfft(seg_ok * win[None, :], axis=1)[:, band_mask]

    lats = np.array([station_coords[s]["lat"] for s in stations], dtype=np.float64)
    lons = np.array([station_coords[s]["lon"] for s in stations], dtype=np.float64)
    iu, ju = np.triu_indices(S, k=1)

    lat1_r = np.radians(lats[iu])
    lat2_r = np.radians(lats[ju])
    dlat = lat2_r - lat1_r
    dlon = np.radians(lons[ju] - lons[iu])
    a = np.sin(dlat / 2.0)**2 + np.cos(lat1_r) * np.cos(lat2_r) * np.sin(dlon / 2.0)**2
    dists = 6371.0 * 2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))

    shared_w = valid_w[:, iu] & valid_w[:, ju]  # (n_win, P)
    n_seg = np.sum(shared_w, axis=0)
    keep = (dists >= min_distance_km) & (dists <= max_distance_km) & (n_seg >= min_segments)
    if not np.any(keep):
        return [], {"n_pairs": 0, "segment_hist": {}, "max_n_points": 0}

    iu_k = iu[keep]
    ju_k = ju[keep]
    dists_k = dists[keep]
    n_seg_k = n_seg[keep]
    shared_k = shared_w[:, keep]

    # Exact shared on-grid finite epoch count per pair (strictly <= n_slots = 288)
    fin_mat = np.isfinite(matrix)
    n_shared_k = np.sum(fin_mat[iu_k] & fin_mat[ju_k], axis=1)

    Pxy_sum = np.zeros((len(iu_k), n_band), dtype=np.complex128)
    Pxx_sum = np.zeros((len(iu_k), n_band), dtype=np.float64)
    Pyy_sum = np.zeros((len(iu_k), n_band), dtype=np.float64)
    for w_idx in range(n_win):
        m = shared_k[w_idx]
        if not np.any(m):
            continue
        xi = X_w[w_idx, iu_k[m]]
        xj = X_w[w_idx, ju_k[m]]
        Pxy_sum[m] += np.conj(xi) * xj
        Pxx_sum[m] += xi.real**2 + xi.imag**2
        Pyy_sum[m] += xj.real**2 + xj.imag**2

    denom = Pxx_sum * Pyy_sum
    valid_denom = denom > 0.0
    coh_sq = np.where(valid_denom, (Pxy_sum.real**2 + Pxy_sum.imag**2) / np.where(valid_denom, denom, 1.0), np.nan)
    coh_sqrt = np.sqrt(np.clip(coh_sq, 0.0, 1.0))
    n_v = np.sum(valid_denom, axis=1)
    mean_coh = np.where(n_v > 0, np.nansum(coh_sqrt, axis=1) / np.where(n_v > 0, n_v, 1), np.nan)

    V = np.sum(Pxy_sum, axis=1)
    absV = np.abs(V)
    ok_v = (absV > 0.0) & np.isfinite(mean_coh)
    pa = np.where(ok_v, V.real / np.where(ok_v, absV, 1.0), np.nan)

    if not compute_full_records:
        fin = np.isfinite(pa) & np.isfinite(mean_coh)
        seg_vals, seg_cnts = np.unique(n_seg_k[fin], return_counts=True)
        return (dists_k[fin], pa[fin], mean_coh[fin], n_seg_k[fin], n_shared_k[fin]), {
            "n_pairs": int(np.sum(fin)),
            "segment_hist": {int(k): int(v) for k, v in zip(seg_vals, seg_cnts)},
            "max_n_points": int(np.max(n_shared_k[fin])) if np.any(fin) else 0,
        }

    # Vectorized symmetric midpoint-chord orientation (canonical unordered axis)
    # plus legacy forward/reverse bearings retained strictly as diagnostics.
    from scripts.utils.geospatial import baseline_axis_midpoint_chord, calculate_azimuth

    lat1_d = lats[iu_k]
    lon1_d = lons[iu_k]
    lat2_d = lats[ju_k]
    lon2_d = lons[ju_k]

    axis_deg, zonal_q, is_degen = baseline_axis_midpoint_chord(lat1_d, lon1_d, lat2_d, lon2_d)
    az_fwd = calculate_azimuth(lat1_d, lon1_d, lat2_d, lon2_d)
    az_rev = calculate_azimuth(lat2_d, lon2_d, lat1_d, lon1_d)
    mid_lat = 0.5 * (lat1_d + lat2_d)

    fin = np.isfinite(pa) & np.isfinite(mean_coh) & (~is_degen) & np.isfinite(axis_deg)
    seg_vals, seg_cnts = np.unique(n_seg_k[fin], return_counts=True)
    records = []
    for idx in np.flatnonzero(fin):
        s1 = stations[int(iu_k[idx])]
        s2 = stations[int(ju_k[idx])]
        # stations is sorted, guaranteeing canonical s1 < s2 across all days
        if s1 > s2:
            s1, s2 = s2, s1
            af, ar = float(az_rev[idx]), float(az_fwd[idx])
        else:
            af, ar = float(az_fwd[idx]), float(az_rev[idx])
        ax_v = float(axis_deg[idx])
        records.append({
            "sta1": s1,
            "sta2": s2,
            "distance_km": float(dists_k[idx]),
            "baseline_axis_deg": ax_v,
            "baseline_zonal_fraction": float(zonal_q[idx]),
            "azimuth_deg": ax_v,
            "azimuth_fwd_deg": af,
            "azimuth_rev_deg": ar,
            "mid_lat": float(mid_lat[idx]),
            "metric": "clock_bias_ns",
            "coherence": float(mean_coh[idx]),
            "phase_alignment": float(pa[idx]),
            "day": day_key,
            "n_points": int(n_shared_k[idx]),
            "n_segments": int(n_seg_k[idx]),
        })
    return records, {
        "n_pairs": len(records),
        "n_degenerate_orientation": int(np.sum(is_degen)),
        "segment_hist": {int(k): int(v) for k, v in zip(seg_vals, seg_cnts)},
        "max_n_points": int(np.max(n_shared_k[fin])) if np.any(fin) else 0,
    }


def compute_coherence_phase(v1, v2, fs, f1, f2):
    """Compute coherence and magnitude-weighted phase for a strictly uniform-grid pair.

    WARNING: ``v1`` and ``v2`` MUST lie on an unbroken uniform time grid with spacing
    ``1/fs``. For gappy or timestamped GNSS clock series, use
    ``compute_coherence_phase_timestamped`` or ``compute_day_pairs_fixed_lattice``.

    Parameters
    ----------
    v1, v2 : array-like
        Time series (same length, same sampling).
    fs : float
        Sampling frequency in Hz.
    f1, f2 : float
        Frequency band limits in Hz.

    Returns
    -------
    mean_coh : float
        Mean normalized coherence in band (0–1).
    weighted_phase : float
        Magnitude-weighted circular mean phase (rad).
    phase_alignment : float
        cos(weighted_phase), the TEP signature metric.
    """
    n_points = len(v1)
    if n_points < 64:
        return np.nan, np.nan, np.nan

    v1_d = detrend(v1, type='linear')
    v2_d = detrend(v2, type='linear')

    from scripts.utils.config import NPERSEG_MAX
    nperseg = min(NPERSEG_MAX, n_points // 2)
    if nperseg < 32:
        return np.nan, np.nan, np.nan

    try:
        f, Pxy = csd(v1_d, v2_d, fs=fs, nperseg=nperseg, detrend='constant')
        _, Pxx = welch(v1_d, fs=fs, nperseg=nperseg, detrend='constant')
        _, Pyy = welch(v2_d, fs=fs, nperseg=nperseg, detrend='constant')

        mask = (f >= f1) & (f <= f2)
        if not np.any(mask):
            return np.nan, np.nan, np.nan

        Pxy_band = Pxy[mask]
        Pxx_band = Pxx[mask]
        Pyy_band = Pyy[mask]

        denom = Pxx_band * Pyy_band
        valid_denom = denom > 0
        if not np.any(valid_denom):
            return np.nan, np.nan, np.nan

        coh_squared = np.abs(Pxy_band[valid_denom])**2 / denom[valid_denom]
        mean_coh = np.mean(np.sqrt(coh_squared))

        raw_magnitudes = np.abs(Pxy_band)
        phases = np.angle(Pxy_band)

        if np.sum(raw_magnitudes) > 0:
            complex_phases = np.exp(1j * phases)
            weighted_complex = np.average(complex_phases, weights=raw_magnitudes)
            weighted_phase = np.angle(weighted_complex)
            phase_alignment = np.cos(weighted_phase)
        else:
            weighted_phase = np.nan
            phase_alignment = np.nan

        return float(mean_coh), float(weighted_phase), float(phase_alignment)
    except Exception:
        return np.nan, np.nan, np.nan


def exponential_decay(r, A, lam, C0):
    return A * np.exp(-r / lam) + C0


def fit_exponential_model(distances, coherences, min_distance_km, max_distance_km, n_bins, min_bin_count):
    """Fit C(r) = A exp(−r/λ) + C₀ to distance-binned coherence data.

    Returns a dict with keys: amplitude, correlation_length_km, offset,
    r_squared, success, or None if fitting fails.
    """
    if len(distances) < 100:
        return None

    from scipy.optimize import curve_fit

    bin_edges = np.logspace(np.log10(min_distance_km), np.log10(max_distance_km), n_bins + 1)
    bin_centers, bin_means, bin_counts, bin_stds = [], [], [], []

    for i in range(n_bins):
        mask = (distances >= bin_edges[i]) & (distances < bin_edges[i + 1])
        n_mask = np.sum(mask)
        if n_mask >= min_bin_count:
            bin_centers.append((bin_edges[i] + bin_edges[i + 1]) / 2)
            bin_means.append(np.mean(coherences[mask]))
            bin_counts.append(n_mask)
            bin_stds.append(float(np.std(coherences[mask], ddof=1)))

    if len(bin_centers) < 5:
        return None

    x = np.array(bin_centers)
    y = np.array(bin_means)
    counts = np.array(bin_counts)
    # Weight by 1/SEM where SEM = sigma_bin / sqrt(count).
    # We do not know the per-bin population sigma, so we approximate it by the
    # sample std within each bin; for large N this is well-constrained.
    sigmas = np.array(bin_stds)
    sem = sigmas / np.sqrt(counts)
    # Guard against zero SEM (all identical values in a bin)
    sem = np.where(sem > 0, sem, np.mean(sem[sem > 0]) if np.any(sem > 0) else 1.0)
    w = 1.0 / sem

    try:
        # Dynamic bounds: lambda cannot sensibly exceed ~2x the max distance sampled
        lambda_guess = (min_distance_km + max_distance_km) / 2.0
        lambda_upper = max_distance_km * 2.0
        popt, pcov = curve_fit(
            exponential_decay, x, y,
            p0=[0.5, lambda_guess, 0],
            sigma=1.0 / w,
            bounds=([0, min_distance_km, -1], [2, lambda_upper, 1]),
            maxfev=5000
        )

        predicted = exponential_decay(x, *popt)
        ss_res = np.sum((y - predicted)**2)
        ss_tot = np.sum((y - np.mean(y))**2)
        r2 = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0

        # Parameter uncertainties from covariance matrix
        perr = np.sqrt(np.diag(pcov))

        return {
            'amplitude': float(popt[0]),
            'correlation_length_km': float(popt[1]),
            'correlation_length_err_km': float(perr[1]),
            'offset': float(popt[2]),
            'r_squared': float(r2),
            'bin_centers': [float(v) for v in bin_centers],
            'bin_means': [float(v) for v in bin_means],
            'bin_counts': [int(v) for v in bin_counts],
            'success': True
        }
    except Exception:
        return None
