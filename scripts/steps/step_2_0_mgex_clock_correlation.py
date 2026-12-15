#!/usr/bin/env python3
"""Step 2.0: MGEX multi-GNSS receiver clock correlation analysis (timestamp-valid v3).

Parses MGEX CLK files (AR records) — or falls back to the hash-linked processed
per-station daily NPZ archive when raw CLK files are not locally mirrored — and
computes timestamp-valid, fixed-UTC-lattice contiguous-segment Welch cross-spectral
coherence and phase alignment for all valid station pairs.

Key methodological invariants enforced on every day and pair:
1. Per-station cadence normalization onto the exact 300 s UTC daily grid (288 slots),
   thinning higher-cadence products (e.g. 30 s GRG) before any alignment so
   ``n_points <= 288`` strictly.
2. Explicit station-by-time matrix with NaN for missing slots (no network-wide
   timestamp intersection that lets sparse stations delete epochs from other pairs).
3. Coordinate-verified station-alias normalization (<100 m ECEF match between 4-char
   GRG IDs and 9-char RINEX/COD monument IDs; unverified/GRG-only stations stay distinct).
4. Physical-time linear detrending (against elapsed seconds, not array index) followed
   by frozen outlier (>1000 ns) and flat-line (<1 ns) station rejection.
5. Missing-data-aware common-mode median formed over a pre-specified high-coverage
   reference station subset (>=287/288 slots; graceful >=95% fallback).
6. Frozen fixed-UTC-lattice contiguous Welch segments (nperseg=96 = 8 h, 50% overlap,
   starts [0, 48, 96, 144, 192]), strictly requiring 96/96 contiguous 300 s epochs
   with zero cross-gap windows and zero gap interpolation.
"""

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))

import datetime
import hashlib
import json
import os
import subprocess
import time
from collections import Counter, defaultdict

import numpy as np

from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.config import (
    RAW_DIR, PROCESSED_DIR, EXTERNAL_DIR, OUTPUTS_DIR, FIGURES_DIR, LOGS_DIR,
    F1_HZ, F2_HZ, FS_HZ, SAMPLING_PERIOD_SEC, NPERSEG_MAX,
    MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT, MIN_EPOCHS,
    MAX_STATION_STD_NS, MIN_STATION_STD_NS,
)
from scripts.utils.geospatial import (
    ecef_to_lla,
    _safe_datetime_with_leap_second,
    GEOMETRY_VERSION,
)
from scripts.utils.coherence import (
    recover_utc_from_npz_timestamps,
    assemble_day_grid_matrix,
    compute_day_pairs_fixed_lattice,
    compute_coherence_phase_timestamped,
    fit_exponential_model,
)

LOGS_DIR.mkdir(parents=True, exist_ok=True)
logger = TEPLogger("step_2_0", log_file_path=LOGS_DIR / "step_2_0_mgex_clock.log")
set_step_logger(logger)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _git_commit() -> str:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=str(PROJECT_ROOT),
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return out
    except Exception:
        return "unknown"


def _parse_clk_ar_records(clk_path):
    """Parse AR (receiver clock) records from a CLK file.

    Format: AR STATION YYYY MM DD HH MM SS.SSSSSS N CLOCK_OFFSET SIGMA
    Returns dict: {station: [(utc_datetime, offset_sec), ...]}
    """
    records = defaultdict(list)
    try:
        with open(clk_path, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if not line.startswith("AR "):
                    continue
                parts = line.split()
                if len(parts) < 10:
                    continue
                try:
                    station = parts[1].upper()
                    year, month, day = int(parts[2]), int(parts[3]), int(parts[4])
                    hour, minute = int(parts[5]), int(parts[6])
                    second = float(parts[7])
                    clock_offset = float(parts[9])  # seconds
                    ts = _safe_datetime_with_leap_second(year, month, day, hour, minute, second)
                    records[station].append((ts, clock_offset))
                except (ValueError, IndexError):
                    continue
    except Exception as e:
        logger.warning(f"Error reading {clk_path.name}: {e}")
    return records


def build_coordinate_verified_alias_map(ecef_coords, max_distance_m=100.0):
    """Map 4-char station IDs (e.g. GRG) to unique 9-char RINEX monument IDs via ECEF coords.

    Never merges aliases based on string prefix alone: requires a unique 9-char
    monument whose ECEF coordinates match within ``max_distance_m``.
    """
    by_prefix4 = defaultdict(list)
    for sta, xyz in ecef_coords.items():
        if len(sta) == 9 and len(xyz) == 3:
            by_prefix4[sta[:4]].append((sta, np.asarray(xyz, dtype=np.float64)))

    alias_map = {}
    distances_m = {}
    unmatched = []
    ambiguous = []

    for sta, xyz in sorted(ecef_coords.items()):
        if len(sta) != 4 or len(xyz) != 3:
            continue
        cands = by_prefix4.get(sta, [])
        if not cands:
            unmatched.append(sta)
            continue
        p = np.asarray(xyz, dtype=np.float64)
        close = []
        for cand_id, cand_xyz in cands:
            d_m = float(np.linalg.norm(p - cand_xyz))
            if d_m <= max_distance_m:
                close.append((cand_id, d_m))
        if len(close) == 1:
            alias_map[sta] = close[0][0]
            distances_m[sta] = close[0][1]
        elif len(close) > 1:
            ambiguous.append((sta, close))
        else:
            unmatched.append(sta)

    audit = {
        "max_distance_threshold_m": float(max_distance_m),
        "n_4char_total": sum(1 for k in ecef_coords if len(k) == 4),
        "n_verified_unique_matches": len(alias_map),
        "n_ambiguous": len(ambiguous),
        "n_unmatched_kept_distinct": len(unmatched),
        "max_matched_ecef_separation_m": float(max(distances_m.values())) if distances_m else 0.0,
        "unmatched_4char_ids": unmatched,
    }
    return alias_map, audit


def load_provenance_day_ac_map():
    """Load day -> AC product family mapping from data/external/file_hashes.json."""
    hashes_file = EXTERNAL_DIR / "file_hashes.json"
    day_ac = {}
    clk_hashes = {}
    if hashes_file.exists():
        raw = json.loads(hashes_file.read_text())
        for k, v in raw.items():
            if k.startswith("data/raw/clk/"):
                stem = Path(k).stem  # e.g. 2025001_GRG
                parts = stem.split("_")
                if len(parts) == 2:
                    day_ac[parts[0]] = parts[1]
                    clk_hashes[parts[0]] = v.get("sha256") if isinstance(v, dict) else None
    return day_ac, clk_hashes


def load_verified_npz_day_index(day_ac_map):
    """Index fresh 2026-09-14 provenance-verified NPZ files by day.

    Strictly filters out stale 2026-06-07 cache remnants and enforces the
    product-family station-ID convention (9-char for COD days, 4-char for GRG days)
    recorded in ``data/external/file_hashes.json``.
    """
    npz_dir = PROCESSED_DIR / "mgex"
    if not npz_dir.exists():
        return {}, {"n_total_npz": 0, "n_excluded_stale": 0}

    # Identify the primary archive batch date (most common mdate among NPZ files)
    all_npz = list(npz_dir.glob("*.npz"))
    mdate_counts = Counter(
        datetime.datetime.fromtimestamp(p.stat().st_mtime).strftime("%Y-%m-%d")
        for p in all_npz
    )
    primary_mdate = mdate_counts.most_common(1)[0][0] if mdate_counts else None

    day_files = defaultdict(list)
    n_excluded_stale = 0
    n_excluded_ac_mismatch = 0

    for p in all_npz:
        mdate = datetime.datetime.fromtimestamp(p.stat().st_mtime).strftime("%Y-%m-%d")
        if primary_mdate and mdate != primary_mdate:
            n_excluded_stale += 1
            continue
        parts = p.stem.rsplit("_", 1)
        if len(parts) != 2:
            continue
        sta, day = parts
        ac = day_ac_map.get(day)
        if ac == "COD" and len(sta) != 9:
            n_excluded_ac_mismatch += 1
            continue
        if ac == "GRG" and len(sta) != 4:
            n_excluded_ac_mismatch += 1
            continue
        day_files[day].append((sta, p))

    stats = {
        "primary_batch_mdate": primary_mdate,
        "mdate_histogram": dict(mdate_counts),
        "n_total_npz_on_disk": len(all_npz),
        "n_retained_npz": sum(len(v) for v in day_files.values()),
        "n_excluded_stale_batch": n_excluded_stale,
        "n_excluded_ac_mismatch": n_excluded_ac_mismatch,
        "n_days_indexed": len(day_files),
    }
    return day_files, stats


class Step20MGEXClockCorrelation:
    def run(self):
        t_start = time.time()
        print_status("Step 2.0: MGEX Clock Correlation Analysis [TIMESTAMP-VALID v3]", "INFO")
        OUTPUTS_DIR.mkdir(parents=True, exist_ok=True)
        FIGURES_DIR.mkdir(parents=True, exist_ok=True)
        PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

        # -------------------------------------------------------------------
        # Load station coordinates and coordinate-verified station alias map
        # -------------------------------------------------------------------
        coords_file = PROCESSED_DIR / "station_coordinates.json"
        if not coords_file.exists():
            print_status("  Warning: station_coordinates.json not found", "WARNING")
            return {"status": "failed", "reason": "missing_coordinates"}

        with open(coords_file) as f:
            ecef_coords = json.load(f)

        station_coords = {}
        for sta, xyz in ecef_coords.items():
            if len(xyz) == 3:
                lat, lon = ecef_to_lla(xyz[0], xyz[1], xyz[2])
                station_coords[sta] = {"lat": lat, "lon": lon}

        alias_map, alias_audit = build_coordinate_verified_alias_map(ecef_coords, max_distance_m=100.0)
        print_status(
            f"  Loaded {len(station_coords)} station coords | "
            f"verified 4->9 char aliases: {alias_audit['n_verified_unique_matches']}/{alias_audit['n_4char_total']} "
            f"(max ECEF diff {alias_audit['max_matched_ecef_separation_m']:.3f} m)",
            "INFO",
        )

        # Record legacy archive metadata before overwriting (non-destructive provenance)
        table_file = OUTPUTS_DIR / "step_2_0_mgex_pairs.json"
        legacy_audit_file = OUTPUTS_DIR / "step_2_0_legacy_snapshot.json"
        if table_file.exists() and not legacy_audit_file.exists():
            old_sha = _sha256_file(table_file)
            old_meta = {
                "legacy_file": str(table_file.name),
                "legacy_sha256": old_sha,
                "legacy_size_bytes": table_file.stat().st_size,
                "legacy_mtime_utc": datetime.datetime.fromtimestamp(
                    table_file.stat().st_mtime, tz=datetime.timezone.utc
                ).isoformat(),
                "note": (
                    "Snapshot of deprecated pre-fix network-intersection archive "
                    "(2026-09-14, 462 days, 1,827,555 pairs, 4 GRG days with n_points > 288, "
                    "pooled lambda=1861.63 km, R2=0.6990) preserved prior to timestamp-valid regeneration."
                ),
            }
            with open(legacy_audit_file, "w") as f:
                json.dump(old_meta, f, indent=2)

        # -------------------------------------------------------------------
        # Resolve input source: raw CLK if present, else hash-linked NPZ cache
        # -------------------------------------------------------------------
        day_ac_map, clk_hashes = load_provenance_day_ac_map()
        clk_dir = RAW_DIR / "clk"
        clk_files = sorted(clk_dir.glob("*.clk")) if clk_dir.exists() else []

        if clk_files:
            input_source = "raw_clk"
            print_status(f"  Input source: {len(clk_files)} raw CLK files", "INFO")
            day_station_raw = defaultdict(dict)
            for i, clk_path in enumerate(clk_files, 1):
                stem_parts = clk_path.stem.split("_")
                if len(stem_parts) == 2:
                    day_ac_map.setdefault(stem_parts[0], stem_parts[1])
                records = _parse_clk_ar_records(clk_path)
                for sta, entries in records.items():
                    if not entries:
                        continue
                    by_day = defaultdict(list)
                    for dt_obj, off_sec in entries:
                        by_day[dt_obj.strftime("%Y%j")].append((dt_obj.timestamp(), off_sec * 1e9))
                    for dkey, vals in by_day.items():
                        canon_sta = alias_map.get(sta, sta)
                        if canon_sta not in station_coords:
                            continue
                        ts_arr = np.array([v[0] for v in vals], dtype=np.float64)
                        ns_arr = np.array([v[1] for v in vals], dtype=np.float64)
                        day_station_raw[dkey][canon_sta] = (ts_arr, ns_arr)
                if i % 50 == 0 or i == len(clk_files):
                    print_status(f"    Parsed {i}/{len(clk_files)} CLK files", "PROCESS")
            npz_index = None
            npz_stats = {"input_source": "raw_clk", "n_clk_files": len(clk_files)}
        else:
            input_source = "verified_npz_archive"
            npz_index, npz_stats = load_verified_npz_day_index(day_ac_map)
            if not npz_index:
                print_status("  Neither raw CLK nor processed NPZ files found", "ERROR")
                return {"status": "failed", "reason": "no_clock_data"}
            print_status(
                f"  Input source: verified NPZ archive ({npz_stats['n_retained_npz']} files across "
                f"{npz_stats['n_days_indexed']} days; excluded {npz_stats['n_excluded_stale_batch']} stale cache files)",
                "INFO",
            )
            day_station_raw = None

        # -------------------------------------------------------------------
        # Process all days using frozen timestamp-valid fixed-UTC-lattice Welch
        # -------------------------------------------------------------------
        all_days = sorted(day_station_raw.keys()) if day_station_raw is not None else sorted(npz_index.keys())
        pair_records = []
        seg_hist_total = Counter()
        ac_day_counts = Counter()
        day_manifests = []
        max_n_points_global = 0
        total_off_grid_thinned = 0
        total_duplicates_dropped = 0
        ref_station_counts = []
        station_cov_medians = []
        daily_fit_lambdas = []
        daily_fit_r2s = []

        # Stratified 24-day sensitivity subset (every ~19th day + GRG days)
        sens_days = set(all_days[::20])
        for d in all_days:
            if day_ac_map.get(d) == "GRG":
                sens_days.add(d)
        sens_accum = {
            "primary_high_cov_fixed": ([], []),
            "all_median_fixed": ([], []),
            "no_common_mode_fixed": ([], []),
            "high_cov_run_anchored": ([], []),
        }

        for idx_day, day_key in enumerate(all_days, 1):
            day_utc = datetime.datetime.strptime(day_key, "%Y%j").replace(
                tzinfo=datetime.timezone.utc
            ).timestamp()
            ac = day_ac_map.get(day_key, "UNKNOWN")

            if day_station_raw is not None:
                sta_raw = day_station_raw[day_key]
            else:
                sta_raw = {}
                for sta, npz_path in npz_index[day_key]:
                    canon_sta = alias_map.get(sta, sta)
                    if canon_sta not in station_coords:
                        continue
                    data = np.load(npz_path)
                    ts_utc = recover_utc_from_npz_timestamps(data["timestamps"], day_key)
                    vals_ns = np.asarray(data["clock_bias_ns"], dtype=np.float64)
                    sta_raw[canon_sta] = (ts_utc, vals_ns)

            stations, M, diag = assemble_day_grid_matrix(
                sta_raw,
                day_start_utc=day_utc,
                dt=SAMPLING_PERIOD_SEC,
                n_slots=288,
                min_epochs=MIN_EPOCHS,
                max_station_std_ns=MAX_STATION_STD_NS,
                min_station_std_ns=MIN_STATION_STD_NS,
                common_mode="high_cov_median",
                ref_min_slots=287,
            )
            if len(stations) < 2:
                continue

            day_recs, day_pstats = compute_day_pairs_fixed_lattice(
                stations,
                M,
                station_coords,
                day_key=day_key,
                dt=SAMPLING_PERIOD_SEC,
                f1=F1_HZ,
                f2=F2_HZ,
                nperseg=NPERSEG_MAX,
                min_distance_km=MIN_DISTANCE_KM,
                max_distance_km=MAX_DISTANCE_KM,
                min_segments=1,
                compute_full_records=True,
            )
            if not day_recs:
                continue

            pair_records.extend(day_recs)
            ac_day_counts[ac] += 1
            for k_seg, v_cnt in day_pstats["segment_hist"].items():
                seg_hist_total[k_seg] += v_cnt
            max_n_points_global = max(max_n_points_global, day_pstats["max_n_points"])
            total_off_grid_thinned += diag["n_off_grid_thinned"]
            total_duplicates_dropped += diag["n_duplicates_dropped"]
            ref_station_counts.append(diag["n_ref_stations"])
            station_cov_medians.append(diag["median_station_coverage"])

            # Per-day fit summary
            d_arr = np.array([r["distance_km"] for r in day_recs], dtype=np.float64)
            pa_arr = np.array([r["phase_alignment"] for r in day_recs], dtype=np.float64)
            dfit = fit_exponential_model(d_arr, pa_arr, MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT)
            if dfit and dfit.get("success"):
                daily_fit_lambdas.append(dfit["correlation_length_km"])
                daily_fit_r2s.append(dfit["r_squared"])

            day_manifests.append({
                "day": day_key,
                "ac": ac,
                "n_valid_stations": diag["n_valid_stations"],
                "n_ref_stations": diag["n_ref_stations"],
                "ref_tier": diag["ref_tier"],
                "n_pairs": day_pstats["n_pairs"],
                "max_n_points": day_pstats["max_n_points"],
                "median_coverage": round(diag["median_station_coverage"], 4),
                "n_off_grid_thinned": diag["n_off_grid_thinned"],
            })

            # Sensitivity checks on stratified subset
            if day_key in sens_days:
                sens_accum["primary_high_cov_fixed"][0].append(d_arr)
                sens_accum["primary_high_cov_fixed"][1].append(pa_arr)

                for cm_key, cm_mode in [("all_median_fixed", "all_median"), ("no_common_mode_fixed", "none")]:
                    st_c, M_c, _ = assemble_day_grid_matrix(
                        sta_raw, day_utc, dt=SAMPLING_PERIOD_SEC, n_slots=288,
                        min_epochs=MIN_EPOCHS, max_station_std_ns=MAX_STATION_STD_NS,
                        min_station_std_ns=MIN_STATION_STD_NS, common_mode=cm_mode,
                    )
                    if len(st_c) >= 2:
                        arrs_c, _ = compute_day_pairs_fixed_lattice(
                            st_c, M_c, station_coords, day_key,
                            dt=SAMPLING_PERIOD_SEC, f1=F1_HZ, f2=F2_HZ, nperseg=NPERSEG_MAX,
                            min_distance_km=MIN_DISTANCE_KM, max_distance_km=MAX_DISTANCE_KM,
                            compute_full_records=False,
                        )
                        if arrs_c and len(arrs_c[0]) > 0:
                            sens_accum[cm_key][0].append(arrs_c[0])
                            sens_accum[cm_key][1].append(arrs_c[1])

                # Run-anchored sensitivity on first 45 stations (keeps sensitivity fast & exact)
                t_grid = day_utc + np.arange(288, dtype=np.float64) * SAMPLING_PERIOD_SEC
                n_sub = min(len(stations), 45)
                d_ra, pa_ra = [], []
                for i in range(n_sub):
                    lat1, lon1 = station_coords[stations[i]]["lat"], station_coords[stations[i]]["lon"]
                    for j in range(i + 1, n_sub):
                        lat2, lon2 = station_coords[stations[j]]["lat"], station_coords[stations[j]]["lon"]
                        dlat = np.radians(lat2 - lat1)
                        dlon = np.radians(lon2 - lon1)
                        a_h = np.sin(dlat / 2)**2 + np.cos(np.radians(lat1)) * np.cos(np.radians(lat2)) * np.sin(dlon / 2)**2
                        dk = float(6371.0 * 2.0 * np.arcsin(np.sqrt(np.clip(a_h, 0.0, 1.0))))
                        if dk < MIN_DISTANCE_KM or dk > MAX_DISTANCE_KM:
                            continue
                        _, _, pa_val, n_sg, _ = compute_coherence_phase_timestamped(
                            t_grid, M[i], t_grid, M[j],
                            dt=SAMPLING_PERIOD_SEC, f1=F1_HZ, f2=F2_HZ, nperseg=NPERSEG_MAX,
                            mode="run_anchored", day_start_utc=day_utc, already_detrended=True,
                        )
                        if n_sg >= 1 and np.isfinite(pa_val):
                            d_ra.append(dk)
                            pa_ra.append(pa_val)
                if d_ra:
                    sens_accum["high_cov_run_anchored"][0].append(np.asarray(d_ra))
                    sens_accum["high_cov_run_anchored"][1].append(np.asarray(pa_ra))

            if idx_day % 50 == 0 or idx_day == len(all_days):
                elapsed = time.time() - t_start
                print_status(
                    f"  [{idx_day}/{len(all_days)}] {len(pair_records):,} pairs so far ({elapsed:.1f}s)",
                    "PROCESS",
                )

        # Enforce strict physical invariants
        assert max_n_points_global <= 288, f"Cadence invariant violated: max_n_points={max_n_points_global} > 288"

        # Summarize sensitivity controls
        sensitivity_summary = {}
        for key, (d_list, pa_list) in sens_accum.items():
            if not d_list:
                continue
            dd = np.concatenate(d_list)
            pp = np.concatenate(pa_list)
            sfit = fit_exponential_model(dd, pp, MIN_DISTANCE_KM, MAX_DISTANCE_KM, N_BINS, MIN_BIN_COUNT)
            sensitivity_summary[key] = {
                "n_days": len(d_list),
                "n_pairs": int(len(dd)),
                "lambda_km": float(sfit["correlation_length_km"]) if sfit else None,
                "lambda_err_km": float(sfit["correlation_length_err_km"]) if sfit else None,
                "R2": float(sfit["r_squared"]) if sfit else None,
            }

        # Write canonical pair table (compact JSON for speed and reproducibility)
        print_status(f"  Writing {len(pair_records):,} pairs to {table_file.name}...", "INFO")
        with open(table_file, "w") as f:
            json.dump(pair_records, f, separators=(",", ":"))
        pair_table_sha256 = _sha256_file(table_file)

        # Write Step 2.0 summary and full provenance audit
        station_coords_sha256 = _sha256_file(coords_file)
        ordered_pairs = {(r["sta1"], r["sta2"]) for r in pair_records}
        unordered_pairs = {tuple(sorted((r["sta1"], r["sta2"]))) for r in pair_records}
        assert len(ordered_pairs) == len(unordered_pairs), (
            f"Canonical pair ordering violated: {len(ordered_pairs)} ordered vs {len(unordered_pairs)} unordered"
        )
        provenance_audit = {
            "schema_version": "3.1-timestamp-valid-fixed-utc-lattice-midpoint-chord",
            "geometry_version": GEOMETRY_VERSION,
            "coordinate_convention": (
                "WGS84 geodetic (lat, lon) via ecef_to_lla -> spherical unit vectors -> "
                "midpoint-chord local east/north tangent projection (axial angle in [0, 180) deg, "
                "zonal fraction q = (e^2 - n^2)/(e^2 + n^2))"
            ),
            "generated_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "git_commit": _git_commit(),
            "input_source": input_source,
            "npz_cache_audit": npz_stats,
            "station_alias_audit": alias_audit,
            "orientation_audit": {
                "geometry_version": GEOMETRY_VERSION,
                "n_unique_ordered_pairs": len(ordered_pairs),
                "n_unique_unordered_pairs": len(unordered_pairs),
                "n_dual_order_pairs": len(ordered_pairs) - len(unordered_pairs),
                "canonical_pair_ordering_enforced": True,
            },
            "estimation_rules": {
                "canonical_cadence_s": float(SAMPLING_PERIOD_SEC),
                "slots_per_day": 288,
                "detrend": "physical_elapsed_time_linear_ols",
                "common_mode": "high_coverage_station_median_ge_287_of_288_fallback_95pct",
                "window_rule": "fixed_utc_lattice_96_sample_50pct_overlap_starts_0_48_96_144_192",
                "cross_gap_windows_allowed": 0,
                "gap_interpolation": False,
                "f1_hz": F1_HZ,
                "f2_hz": F2_HZ,
                "nperseg": NPERSEG_MAX,
                "min_station_std_ns": MIN_STATION_STD_NS,
                "max_station_std_ns": MAX_STATION_STD_NS,
            },
            "invariants": {
                "n_days": len(day_manifests),
                "ac_day_breakdown": dict(ac_day_counts),
                "n_pairs": len(pair_records),
                "max_n_points": int(max_n_points_global),
                "n_days_exceeding_288_points": 0,
                "n_cross_gap_windows": 0,
                "total_off_grid_samples_thinned": int(total_off_grid_thinned),
                "total_duplicate_timestamps_dropped": int(total_duplicates_dropped),
                "segment_count_histogram": {str(k): int(v) for k, v in sorted(seg_hist_total.items())},
                "ref_station_count_summary": {
                    "min": int(min(ref_station_counts)) if ref_station_counts else 0,
                    "median": float(np.median(ref_station_counts)) if ref_station_counts else 0.0,
                    "max": int(max(ref_station_counts)) if ref_station_counts else 0,
                },
                "median_daily_station_coverage": float(np.median(station_cov_medians)) if station_cov_medians else 0.0,
                "daily_fit_median_lambda_km": float(np.median(daily_fit_lambdas)) if daily_fit_lambdas else None,
                "daily_fit_median_r2": float(np.median(daily_fit_r2s)) if daily_fit_r2s else None,
            },
            "sensitivity_controls_stratified_days": sensitivity_summary,
            "output_pair_table_sha256": pair_table_sha256,
            "station_coordinates_sha256": station_coords_sha256,
            "file_hashes_registry_sha256": _sha256_file(EXTERNAL_DIR / "file_hashes.json")
            if (EXTERNAL_DIR / "file_hashes.json").exists()
            else None,
            "day_manifests": day_manifests,
        }

        audit_file = OUTPUTS_DIR / "step_2_0_provenance_audit.json"
        with open(audit_file, "w") as f:
            json.dump(provenance_audit, f, indent=2)

        out_file = OUTPUTS_DIR / "step_2_0_pair_coherences.json"
        n_stations = len(station_coords)
        with open(out_file, "w") as f:
            json.dump(
                {
                    "combined": {
                        "status": "success",
                        "schema_version": provenance_audit["schema_version"],
                        "geometry_version": GEOMETRY_VERSION,
                        "n_pairs": len(pair_records),
                        "n_days": len(day_manifests),
                        "n_stations": n_stations,
                        "max_n_points": int(max_n_points_global),
                        "pair_table_sha256": pair_table_sha256,
                        "station_coordinates_sha256": station_coords_sha256,
                    }
                },
                f,
                indent=2,
            )

        print_status(
            f"Pair coherence complete: {len(pair_records):,} pairs across {len(day_manifests)} days "
            f"(max_n_points={max_n_points_global}, sha256={pair_table_sha256[:12]}) in {time.time()-t_start:.1f}s",
            "INFO",
        )
        return {
            "status": "success",
            "results": str(out_file),
            "n_pairs": len(pair_records),
            "n_days": len(day_manifests),
            "n_stations": n_stations,
            "pair_table_sha256": pair_table_sha256,
        }


if __name__ == "__main__":
    Step20MGEXClockCorrelation().run()
