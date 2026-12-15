#!/usr/bin/env python3
"""Step 3.5: Timestamp-valid estimator decomposition of the MGEX correlation scale.

Evaluates the factorial decomposition of Welch segment length / band floor
({nperseg=96 fixed UTC lattice, full-day 288-slot contiguous}) x {common-mode
high-coverage median on, off} on identical real MGEX station-days using the
shared timestamp-valid primitives from ``scripts/utils/coherence.py``.

Zero network-wide timestamp intersections and zero cross-gap Welch windows are
permitted. Supports both raw CLK inputs and automatic fallback to the
hash-verified processed NPZ archive.

Outputs: results/outputs/step_3_5_estimator_decomposition.json
"""

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))

import datetime
import json
import numpy as np
from collections import defaultdict
from scipy.signal.windows import hann
from scipy.optimize import curve_fit

from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.config import (
    RAW_DIR, PROCESSED_DIR, OUTPUTS_DIR, LOGS_DIR,
    F1_HZ, F2_HZ, FS_HZ, SAMPLING_PERIOD_SEC, NPERSEG_MAX,
    MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT, MIN_EPOCHS,
    MAX_STATION_STD_NS, MIN_STATION_STD_NS,
)
from scripts.utils.geospatial import ecef_to_lla
from scripts.utils.coherence import (
    exponential_decay,
    recover_utc_from_npz_timestamps,
    assemble_day_grid_matrix,
    compute_day_pairs_fixed_lattice,
    compute_coherence_phase_timestamped,
)
from scripts.steps.step_2_0_mgex_clock_correlation import (
    _parse_clk_ar_records,
    build_coordinate_verified_alias_map,
    load_provenance_day_ac_map,
    load_verified_npz_day_index,
)

LOGS_DIR.mkdir(parents=True, exist_ok=True)
logger = TEPLogger("step_3_5", log_file_path=LOGS_DIR / "step_3_5_estimator_decomposition.log")
set_step_logger(logger)

F_MGEX_FLOOR_HZ = FS_HZ / float(NPERSEG_MAX)

PAPER1_BANDS_UHZ = {
    "10-20": (10.0, 20.0),
    "20-30": (20.0, 30.0),
    "30-40": (30.0, 40.0),
    "40-50": (40.0, 50.0),
    "50-75": (50.0, 75.0),
    "75-100": (75.0, 100.0),
    "100-200": (100.0, 200.0),
    "200-350": (200.0, 350.0),
    "350-500": (350.0, 500.0),
}

N_DAY_BOOTSTRAP = 200
EARTH_R_KM = 6371.0
RNG_SEED = 20260927

_BIN_EDGES = np.logspace(np.log10(MIN_DISTANCE_KM), np.log10(MAX_DISTANCE_KM), N_BINS + 1)
_BIN_CENTERS = (_BIN_EDGES[:-1] + _BIN_EDGES[1:]) / 2.0


def _segmented_fft(X, nperseg):
    """Hann-windowed, mean-detrended segmented rFFT (scipy csd conventions)."""
    T = X.shape[1]
    nperseg = min(nperseg, T)
    step = max(1, nperseg - nperseg // 2)
    win = hann(nperseg, sym=False)
    segs = []
    for s in range(0, T - nperseg + 1, step):
        seg = X[:, s:s + nperseg].astype(float)
        seg = seg - seg.mean(axis=1, keepdims=True)
        segs.append(seg * win)
    F = np.stack([np.fft.rfft(sg, axis=1) for sg in segs], axis=1)
    freqs = np.fft.rfftfreq(nperseg, d=1.0 / FS_HZ)
    return F, freqs


def _distance_matrix(stations, station_coords):
    lats = np.deg2rad([station_coords[s]["lat"] for s in stations])
    lons = np.deg2rad([station_coords[s]["lon"] for s in stations])
    dlat = lats[:, None] - lats[None, :]
    dlon = lons[:, None] - lons[None, :]
    a = np.sin(dlat / 2) ** 2 + np.cos(lats[:, None]) * np.cos(lats[None, :]) * np.sin(dlon / 2) ** 2
    return EARTH_R_KM * 2 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


class _Agg:
    """Per-day binned aggregate store: day -> (cnt, sum, sumsq)."""

    def __init__(self):
        self.days = {}

    def add(self, day_key, agg):
        if agg is not None:
            self.days[day_key] = agg

    def pooled(self):
        if not self.days:
            return None
        cnt = np.sum([v[0] for v in self.days.values()], axis=0)
        s = np.sum([v[1] for v in self.days.values()], axis=0)
        q = np.sum([v[2] for v in self.days.values()], axis=0)
        return cnt, s, q

    def bootstrap(self, rng, n_boot=N_DAY_BOOTSTRAP):
        days = list(self.days.keys())
        if len(days) < 3:
            return {}
        lam = []
        for _ in range(n_boot):
            pick = rng.choice(days, size=len(days), replace=True)
            cnt = np.sum([self.days[k][0] for k in pick], axis=0)
            s = np.sum([self.days[k][1] for k in pick], axis=0)
            q = np.sum([self.days[k][2] for k in pick], axis=0)
            fit = _fit_from_aggregates(cnt, s, q)
            if fit:
                lam.append(fit["lambda_km"])
        if len(lam) < 20:
            return {}
        lam = np.array(lam)
        return {
            "sigma_lambda_km": float(np.std(lam, ddof=1)),
            "ci95_km": [float(np.percentile(lam, 2.5)), float(np.percentile(lam, 97.5))],
            "median_km": float(np.median(lam)),
            "n_boot_used": int(len(lam)),
        }


def _bin_arrays(dists, pas):
    keep = np.isfinite(pas) & (dists >= MIN_DISTANCE_KM) & (dists < MAX_DISTANCE_KM)
    d = dists[keep]
    p = pas[keep]
    if d.size == 0:
        return None
    idx = np.clip(np.digitize(d, _BIN_EDGES) - 1, 0, N_BINS - 1)
    cnt = np.bincount(idx, minlength=N_BINS).astype(float)
    s = np.bincount(idx, weights=p, minlength=N_BINS)
    q = np.bincount(idx, weights=p * p, minlength=N_BINS)
    return cnt, s, q


def _fit_from_aggregates(counts, sums, sumsq):
    mask = counts >= MIN_BIN_COUNT
    if np.sum(mask) < 5:
        return None
    n = counts[mask]
    means = sums[mask] / n
    var = (sumsq[mask] - n * means**2) / np.maximum(n - 1, 1)
    stds = np.sqrt(np.maximum(var, 0.0))
    sem = stds / np.sqrt(n)
    good = sem > 0
    fallback = np.mean(sem[good]) if np.any(good) else 1.0
    sem = np.where(sem > 0, sem, fallback)
    x = _BIN_CENTERS[mask]
    try:
        lam0 = (MIN_DISTANCE_KM + MAX_DISTANCE_KM) / 2.0
        lam_hi = MAX_DISTANCE_KM * 2.0
        popt, pcov = curve_fit(
            exponential_decay, x, means,
            p0=[0.5, lam0, 0.0],
            sigma=sem,
            bounds=([0, MIN_DISTANCE_KM, -1], [2, lam_hi, 1]),
            maxfev=5000,
        )
        pred = exponential_decay(x, *popt)
        ss_res = float(np.sum((means - pred) ** 2))
        ss_tot = float(np.sum((means - np.mean(means)) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
        perr = np.sqrt(np.diag(pcov))
        return {
            "lambda_km": float(popt[1]),
            "lambda_err_km": float(perr[1]),
            "amplitude": float(popt[0]),
            "offset": float(popt[2]),
            "r_squared": float(r2),
            "n_bins_used": int(np.sum(mask)),
            "n_pairs": int(np.sum(counts)),
        }
    except Exception:
        return None


def _fullday_contiguous_pairs(stations, M, station_coords, f_lo, f_hi):
    """Compute exact 288-slot contiguous full-day phase alignment (zero gaps allowed)."""
    ok = np.all(np.isfinite(M), axis=1)
    if int(np.sum(ok)) < 2:
        return None
    sub_sta = [s for s, m in zip(stations, ok) if m]
    X = M[ok]
    N, T = X.shape
    win = hann(T, sym=False)
    Xc = (X - np.mean(X, axis=1, keepdims=True)) * win[None, :]
    F = np.fft.rfft(Xc, axis=1)
    freqs = np.fft.rfftfreq(T, d=SAMPLING_PERIOD_SEC)
    bm = (freqs > 0) & (freqs >= f_lo) & (freqs <= f_hi)
    if not np.any(bm):
        return None
    Fb = F[:, bm]
    V = np.einsum("if,jf->ij", np.conj(Fb), Fb)
    mag = np.abs(V)
    pa = np.where(mag > 0, V.real / np.where(mag > 0, mag, 1.0), np.nan)

    lats = np.deg2rad([station_coords[s]["lat"] for s in sub_sta])
    lons = np.deg2rad([station_coords[s]["lon"] for s in sub_sta])
    iu, ju = np.triu_indices(N, k=1)
    dlat = lats[ju] - lats[iu]
    dlon = lons[ju] - lons[iu]
    a = np.sin(dlat / 2) ** 2 + np.cos(lats[iu]) * np.cos(lats[ju]) * np.sin(dlon / 2) ** 2
    dists = EARTH_R_KM * 2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))
    return _bin_arrays(dists, pa[iu, ju])


class Step35EstimatorDecomposition:
    def run(self):
        coords_file = PROCESSED_DIR / "station_coordinates.json"
        if not coords_file.exists():
            return {"status": "failed", "reason": "no_station_coordinates"}
        with open(coords_file) as f:
            ecef_coords = json.load(f)
        station_coords = {}
        for sta, xyz in ecef_coords.items():
            if len(xyz) == 3:
                lat, lon = ecef_to_lla(*xyz)
                station_coords[sta] = {"lat": lat, "lon": lon}
        alias_map, _ = build_coordinate_verified_alias_map(ecef_coords, max_distance_m=100.0)
        print_status(f"  Loaded {len(station_coords)} station coordinates", "INFO")

        day_ac_map, _ = load_provenance_day_ac_map()
        clk_dir = RAW_DIR / "clk"
        clk_files = sorted(clk_dir.glob("*.clk")) if clk_dir.exists() else []

        if clk_files:
            input_source = "raw_clk"
            cod_days_all = sorted({p.stem.split("_")[0] for p in clk_files if p.name.endswith("_COD.clk")})
            grg_days_all = sorted({p.stem.split("_")[0] for p in clk_files if p.name.endswith("_GRG.clk")})
            clk_by_day = {p.stem.split("_")[0]: p for p in clk_files}
            npz_index = None
        else:
            input_source = "verified_npz_archive"
            npz_index, _ = load_verified_npz_day_index(day_ac_map)
            if not npz_index:
                return {"status": "failed", "reason": "no_clock_data"}
            cod_days_all = sorted(d for d in npz_index if day_ac_map.get(d) == "COD")
            grg_days_all = sorted(d for d in npz_index if day_ac_map.get(d) == "GRG")
            clk_by_day = None

        cod_sel = cod_days_all[::8]
        sample_days = [(d, "COD") for d in cod_sel] + [(d, "GRG") for d in grg_days_all]
        print_status(
            f"  Day sample ({input_source}): {len(cod_sel)} COD days (every 8th of {len(cod_days_all)}) "
            f"+ {len(grg_days_all)} GRG days",
            "INFO",
        )

        rng = np.random.default_rng(RNG_SEED)
        configs = [
            ("mgex_canonical", "high_cov_median", 96, F1_HZ),
            ("mgex_all_median", "all_median", 96, F1_HZ),
            ("mgex_no_cm", "none", 96, F1_HZ),
            ("fullday_cm_fullband", "high_cov_median", "full", F1_HZ),
            ("fullday_nocm_fullband", "none", "full", F1_HZ),
            ("fullday_cm_35uhz", "high_cov_median", "full", F_MGEX_FLOOR_HZ),
            ("fullday_nocm_35uhz", "none", "full", F_MGEX_FLOOR_HZ),
        ]
        pools = {c[0]: _Agg() for c in configs}
        band_pools = {"fullday_cm": defaultdict(_Agg), "fullday_nocm": defaultdict(_Agg)}
        grg_diag = {k: _Agg() for k in ("decim_fixed_lattice_cm", "decim_fixed_lattice_nocm", "native_30s_truefs_cm")}

        validation = {"checked_pairs": 0, "max_abs_diff": None, "pearson_r": None}
        val_done = False
        n_used = {"COD": 0, "GRG": 0}

        for day_key, center in sample_days:
            day_utc = datetime.datetime.strptime(day_key, "%Y%j").replace(
                tzinfo=datetime.timezone.utc
            ).timestamp()

            sta_raw = {}
            if clk_by_day is not None:
                recs = _parse_clk_ar_records(clk_by_day[day_key])
                for sta, ents in recs.items():
                    canon = alias_map.get(sta, sta)
                    if canon not in station_coords:
                        continue
                    ts_a = np.array([e[0].timestamp() for e in ents], dtype=np.float64)
                    ns_a = np.array([e[1] * 1e9 for e in ents], dtype=np.float64)
                    sta_raw[canon] = (ts_a, ns_a)
            else:
                for sta, npz_path in npz_index[day_key]:
                    canon = alias_map.get(sta, sta)
                    if canon not in station_coords:
                        continue
                    d_npz = np.load(npz_path)
                    ts_u = recover_utc_from_npz_timestamps(d_npz["timestamps"], day_key)
                    sta_raw[canon] = (ts_u, np.asarray(d_npz["clock_bias_ns"], dtype=np.float64))

            if len(sta_raw) < 2:
                continue

            mats = {}
            for cm_mode in ("high_cov_median", "all_median", "none"):
                st_m, M_m, _ = assemble_day_grid_matrix(
                    sta_raw, day_utc, dt=SAMPLING_PERIOD_SEC, n_slots=288,
                    min_epochs=MIN_EPOCHS, max_station_std_ns=MAX_STATION_STD_NS,
                    min_station_std_ns=MIN_STATION_STD_NS, common_mode=cm_mode,
                    ref_min_slots=287,
                )
                mats[cm_mode] = (st_m, M_m)

            st_hc, M_hc = mats["high_cov_median"]
            if len(st_hc) < 2:
                continue
            n_used[center] += 1

            # Fixed-lattice 96-sample configs
            for label, cm_mode in (
                ("mgex_canonical", "high_cov_median"),
                ("mgex_all_median", "all_median"),
                ("mgex_no_cm", "none"),
            ):
                st_c, M_c = mats[cm_mode]
                if len(st_c) < 2:
                    continue
                arrs, _ = compute_day_pairs_fixed_lattice(
                    st_c, M_c, station_coords, day_key,
                    dt=SAMPLING_PERIOD_SEC, f1=F1_HZ, f2=F2_HZ, nperseg=NPERSEG_MAX,
                    min_distance_km=MIN_DISTANCE_KM, max_distance_km=MAX_DISTANCE_KM,
                    compute_full_records=False,
                )
                if arrs and len(arrs[0]) > 0:
                    agg = _bin_arrays(arrs[0], arrs[1])
                    pools[label].add(day_key, agg)
                    if center == "GRG":
                        if label == "mgex_canonical":
                            grg_diag["decim_fixed_lattice_cm"].add(day_key, agg)
                        elif label == "mgex_no_cm":
                            grg_diag["decim_fixed_lattice_nocm"].add(day_key, agg)

            # Full-day 288-slot contiguous configs (zero gaps allowed)
            for label, cm_mode, flo in (
                ("fullday_cm_fullband", "high_cov_median", F1_HZ),
                ("fullday_nocm_fullband", "none", F1_HZ),
                ("fullday_cm_35uhz", "high_cov_median", F_MGEX_FLOOR_HZ),
                ("fullday_nocm_35uhz", "none", F_MGEX_FLOOR_HZ),
            ):
                st_c, M_c = mats[cm_mode]
                if len(st_c) >= 2:
                    pools[label].add(day_key, _fullday_contiguous_pairs(st_c, M_c, station_coords, flo, F2_HZ))

            for cm_label, cm_mode in (("fullday_cm", "high_cov_median"), ("fullday_nocm", "none")):
                st_c, M_c = mats[cm_mode]
                if len(st_c) >= 2:
                    for bname, (lo_u, hi_u) in PAPER1_BANDS_UHZ.items():
                        band_pools[cm_label][bname].add(
                            day_key, _fullday_contiguous_pairs(st_c, M_c, station_coords, lo_u * 1e-6, hi_u * 1e-6)
                        )

            # Native 30-s GRG diagnostic at true fs=1/30 Hz with nperseg=960 (same 8-h window!)
            if center == "GRG":
                st_30, M_30, _ = assemble_day_grid_matrix(
                    sta_raw, day_utc, dt=30.0, n_slots=2880,
                    min_epochs=640, max_station_std_ns=MAX_STATION_STD_NS,
                    min_station_std_ns=MIN_STATION_STD_NS, common_mode="high_cov_median",
                    ref_min_slots=2870,
                )
                if len(st_30) >= 2:
                    arrs30, _ = compute_day_pairs_fixed_lattice(
                        st_30, M_30, station_coords, day_key,
                        dt=30.0, f1=F1_HZ, f2=F2_HZ, nperseg=960,
                        min_distance_km=MIN_DISTANCE_KM, max_distance_km=MAX_DISTANCE_KM,
                        compute_full_records=False,
                    )
                    if arrs30 and len(arrs30[0]) > 0:
                        grg_diag["native_30s_truefs_cm"].add(day_key, _bin_arrays(arrs30[0], arrs30[1]))

            # One-time exact validation against scalar pair function compute_coherence_phase_timestamped
            if not val_done and center == "COD" and len(st_hc) >= 10:
                recs_val, _ = compute_day_pairs_fixed_lattice(
                    st_hc, M_hc, station_coords, day_key,
                    dt=SAMPLING_PERIOD_SEC, f1=F1_HZ, f2=F2_HZ, nperseg=NPERSEG_MAX,
                    min_distance_km=MIN_DISTANCE_KM, max_distance_km=MAX_DISTANCE_KM,
                    compute_full_records=True,
                )
                idx_by_sta = {s: i for i, s in enumerate(st_hc)}
                t_grid = day_utc + np.arange(288, dtype=np.float64) * SAMPLING_PERIOD_SEC
                picks = rng.choice(len(recs_val), size=min(200, len(recs_val)), replace=False)
                refv, newv = [], []
                for pi in picks:
                    rec = recs_val[int(pi)]
                    i1 = idx_by_sta[rec["sta1"]]
                    i2 = idx_by_sta[rec["sta2"]]
                    _, _, pa_ref, _, _ = compute_coherence_phase_timestamped(
                        t_grid, M_hc[i1], t_grid, M_hc[i2],
                        dt=SAMPLING_PERIOD_SEC, f1=F1_HZ, f2=F2_HZ, nperseg=NPERSEG_MAX,
                        mode="fixed_lattice", day_start_utc=day_utc, already_detrended=True,
                    )
                    if np.isfinite(pa_ref):
                        refv.append(pa_ref)
                        newv.append(rec["phase_alignment"])
                if refv:
                    diffs = np.abs(np.array(refv) - np.array(newv))
                    validation = {
                        "checked_pairs": int(len(diffs)),
                        "max_abs_diff": float(np.max(diffs)),
                        "pearson_r": float(np.corrcoef(refv, newv)[0, 1]),
                    }
                    val_done = True

        results = {}
        for label, cm, nps, flo in configs:
            agg = pools[label].pooled()
            if agg is None:
                continue
            fit = _fit_from_aggregates(*agg)
            if not fit:
                continue
            fit["bootstrap"] = pools[label].bootstrap(rng)
            fit["n_days"] = len(pools[label].days)
            results[label] = fit
            print_status(
                f"  {label:24s} lambda = {fit['lambda_km']:8.1f} km  "
                f"R2 = {fit['r_squared']:.3f}  ({fit['n_days']} days, {fit['n_pairs']:,} pairs)",
                "INFO",
            )

        band_results = {}
        for cm_label, bands in band_pools.items():
            band_results[cm_label] = {}
            for bname, aggobj in bands.items():
                agg = aggobj.pooled()
                if agg is None:
                    continue
                fit = _fit_from_aggregates(*agg)
                if fit:
                    fit["n_days"] = len(aggobj.days)
                    band_results[cm_label][bname] = fit

        grg_results = {}
        for label, aggobj in grg_diag.items():
            agg = aggobj.pooled()
            if agg is None:
                continue
            fit = _fit_from_aggregates(*agg)
            grg_results[label] = {
                "lambda_km": fit["lambda_km"] if fit else None,
                "r_squared": fit["r_squared"] if fit else None,
                "n_pairs": int(np.sum(agg[0])),
                "n_days": len(aggobj.days),
            }
            if fit:
                print_status(
                    f"  GRG {label:24s} lambda = {fit['lambda_km']:8.1f} km  R2 = {fit['r_squared']:.3f}",
                    "INFO",
                )

        # Read refreshed canonical Step 2.1 lambda if present
        ref_lambda = None
        s21_path = OUTPUTS_DIR / "step_2_1_correlation_length.json"
        if s21_path.exists():
            ref_lambda = json.loads(s21_path.read_text()).get("combined", {}).get("lambda_km")

        out = {
            "step": "3_5_estimator_decomposition",
            "schema_version": "3.0-timestamp-valid-fixed-utc-lattice",
            "input_source": input_source,
            "purpose": (
                "Timestamp-valid factorial estimator decomposition (Welch segment length / "
                "band floor and common-mode subtraction) using shared fixed-UTC-lattice "
                "contiguous-segment primitives (zero cross-gap windows, zero network-wide "
                "timestamp intersection)."
            ),
            "configs": {
                label: {
                    "common_mode": cm,
                    "nperseg": (288 if nps == "full" else nps),
                    "f_lo_hz": flo,
                    "f_hi_hz": F2_HZ,
                }
                for label, cm, nps, flo in configs
            },
            "day_sample": {
                "cod_files_every": 8,
                "cod_days_used": n_used["COD"],
                "grg_days_used": n_used["GRG"],
            },
            "pooled_fits": results,
            "per_band_lambda": band_results,
            "grg_cadence_diagnostic": grg_results,
            "vectorized_path_validation": validation,
            "reference_values": {
                "mgex_canonical_pooled_lambda_km": ref_lambda,
                "igs_final_family_lambda_km": [3329.8, 3394.6, 3763.6, 4548.6],
                "r_t_earth_paper6_km": 4150.0,
            },
        }

        out_file = OUTPUTS_DIR / "step_3_5_estimator_decomposition.json"
        with open(out_file, "w") as f:
            json.dump(out, f, indent=2)
        print_status(f"  Results written to {out_file}", "SUCCESS")
        return {"status": "success", "results": str(out_file), "n_cod_days": n_used["COD"], "n_grg_days": n_used["GRG"]}


if __name__ == "__main__":
    Step35EstimatorDecomposition().run()
