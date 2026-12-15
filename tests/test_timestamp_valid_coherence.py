"""Regression tests for Issue #99: timestamp-valid fixed-UTC-lattice Welch coherence."""

import datetime
import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal import csd, welch

MGEX_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(MGEX_ROOT))

from scripts.utils.coherence import (  # noqa: E402
    align_station_to_utc_grid,
    assemble_day_grid_matrix,
    compute_coherence_phase_timestamped,
    compute_day_pairs_fixed_lattice,
    detrend_physical_time,
    recover_utc_from_npz_timestamps,
)
from scripts.utils.geospatial import (  # noqa: E402
    GEOMETRY_VERSION,
    _axial_sector_mask,
    baseline_axis_midpoint_chord,
    calculate_azimuth,
    ecef_to_lla,
)


def test_timestamped_welch_matches_scipy_on_complete_grid():
    rng = np.random.default_rng(12345)
    day_utc = datetime.datetime(2025, 1, 22, tzinfo=datetime.timezone.utc).timestamp()
    t = day_utc + np.arange(288, dtype=float) * 300.0
    common = np.cumsum(rng.normal(0.0, 1.0, size=288))
    v1 = common + rng.normal(0.0, 0.3, size=288)
    v2 = common + rng.normal(0.0, 0.3, size=288)

    coh_ts, ph_ts, pa_ts, n_seg, n_sh = compute_coherence_phase_timestamped(
        t, v1, t, v2, dt=300.0, f1=1e-5, f2=5e-4, nperseg=96, mode="fixed_lattice", day_start_utc=day_utc
    )
    assert n_seg == 5
    assert n_sh == 288

    # Exact reference via scipy.signal.csd/welch after physical-time detrend
    v1_d = detrend_physical_time(t, v1)
    v2_d = detrend_physical_time(t, v2)
    f, Pxy = csd(v1_d, v2_d, fs=1.0 / 300.0, nperseg=96, detrend="constant")
    _, Pxx = welch(v1_d, fs=1.0 / 300.0, nperseg=96, detrend="constant")
    _, Pyy = welch(v2_d, fs=1.0 / 300.0, nperseg=96, detrend="constant")
    m = (f >= 1e-5) & (f <= 5e-4)
    coh_ref = float(np.mean(np.sqrt(np.abs(Pxy[m]) ** 2 / (Pxx[m] * Pyy[m]))))
    V = np.sum(Pxy[m])
    pa_ref = float(V.real / np.abs(V))

    assert abs(coh_ts - coh_ref) < 1e-12
    assert abs(pa_ts - pa_ref) < 1e-12


def test_cross_gap_windows_strictly_rejected_and_cadence_thinned():
    day_utc = datetime.datetime(2025, 1, 22, tzinfo=datetime.timezone.utc).timestamp()
    # 30 s input (2880 epochs) with a single missing 300 s slot at index 100 (kills windows starting at 48 and 96)
    t_30 = day_utc + np.arange(2880, dtype=float) * 30.0
    rng = np.random.default_rng(7)
    v1 = rng.normal(0.0, 5.0, size=2880)
    v2 = v1 + rng.normal(0.0, 1.0, size=2880)
    keep = np.abs(t_30 - (day_utc + 100 * 300.0)) > 1.0
    coh, _, pa, n_seg, n_sh = compute_coherence_phase_timestamped(
        t_30[keep], v1[keep], t_30, v2, dt=300.0, f1=1e-5, f2=5e-4, nperseg=96, mode="fixed_lattice", day_start_utc=day_utc
    )
    assert n_sh == 287
    # Windows [0:96], [144:240], [192:288] survive -> exactly 3 contiguous segments (48:144 and 96:192 cross slot 100)
    assert n_seg == 3
    assert np.isfinite(coh) and np.isfinite(pa)


def test_dst_recovery_and_regenerated_outputs_invariants():
    # Verify exact UK DST transition recovery on archived 2025089 (spring forward) and 2025299 (fall back)
    npz_dir = MGEX_ROOT / "data" / "processed" / "mgex"
    for day in ("2025089", "2025299", "2026088"):
        files = sorted(npz_dir.glob(f"*_{day}.npz"))
        if files:
            ts_raw = np.load(files[0])["timestamps"]
            ts_utc = recover_utc_from_npz_timestamps(ts_raw, day)
            on5 = ts_utc[(np.rint(ts_utc).astype(np.int64) % 300) == 0]
            assert len(on5) == 288
            assert np.all(np.diff(on5) == 300.0)

    # Verify Step 2.0 provenance invariants
    audit = json.loads((MGEX_ROOT / "results" / "outputs" / "step_2_0_provenance_audit.json").read_text())
    inv = audit["invariants"]
    assert inv["n_days"] == 466
    assert inv["max_n_points"] <= 288
    assert inv["n_days_exceeding_288_points"] == 0
    assert inv["n_cross_gap_windows"] == 0
    assert audit["station_alias_audit"]["n_ambiguous"] == 0

    # Verify Step 2.1, Step 2.7 (4/4 primary + 4/4 robust nulls), and Step 3.5 bit-exact validation
    s21 = json.loads((MGEX_ROOT / "results" / "outputs" / "step_2_1_correlation_length.json").read_text())["combined"]
    assert s21["n_pairs"] == inv["n_pairs"]
    assert 1500.0 < s21["lambda_km"] < 2500.0
    assert s21["R2"] > 0.70

    s27 = json.loads((MGEX_ROOT / "results" / "outputs" / "step_2_7_null_tests.json").read_text())["combined"]
    assert s27["null_tests_passed"] == 4
    assert s27["robust"]["null_tests_passed"] == 4

    s35 = json.loads((MGEX_ROOT / "results" / "outputs" / "step_3_5_estimator_decomposition.json").read_text())
    assert s35["vectorized_path_validation"]["max_abs_diff"] < 1e-12
    assert s35["vectorized_path_validation"]["pearson_r"] > 0.999999999


def test_midpoint_chord_orientation_is_endpoint_swap_invariant():
    """Issue #114: unordered baseline axis and zonal fraction q must be invariant under 1 <-> 2."""
    coords = json.loads((MGEX_ROOT / "data" / "processed" / "station_coordinates.json").read_text())
    # Real high-latitude / long-baseline pairs where forward/reverse bearings differ sharply
    test_pairs = [
        ("RESO00CAN", "TLSE00FRA"),
        ("IMPZ00GBR", "MAW100ATA"),
    ]
    for s1, s2 in test_pairs:
        if s1 in coords and s2 in coords:
            lat1, lon1 = ecef_to_lla(*coords[s1])
            lat2, lon2 = ecef_to_lla(*coords[s2])
            ax12, q12, deg12 = baseline_axis_midpoint_chord(lat1, lon1, lat2, lon2)
            ax21, q21, deg21 = baseline_axis_midpoint_chord(lat2, lon2, lat1, lon1)
            assert not deg12 and not deg21
            assert 0.0 <= ax12 < 180.0
            assert abs(ax12 - ax21) < 1e-10
            assert abs(q12 - q21) < 1e-12
            # Confirm forward bearings genuinely differed for these pairs
            fwd12 = calculate_azimuth(lat1, lon1, lat2, lon2) % 180.0
            fwd21 = calculate_azimuth(lat2, lon2, lat1, lon1) % 180.0
            assert abs(((fwd12 - fwd21 + 90.0) % 180.0) - 90.0) > 10.0

    # Pure EW, pure NS, and 0°/180° wrap boundary
    ax_ew, q_ew, deg_ew = baseline_axis_midpoint_chord(45.0, -10.0, 45.0, 10.0)
    assert not deg_ew
    assert abs(ax_ew - 90.0) < 1e-10
    assert abs(q_ew - 1.0) < 1e-12

    ax_ns, q_ns, deg_ns = baseline_axis_midpoint_chord(-20.0, 15.0, 40.0, 15.0)
    ax_sn, q_sn, deg_sn = baseline_axis_midpoint_chord(40.0, 15.0, -20.0, 15.0)
    assert not deg_ns and not deg_sn
    assert ax_ns == 0.0 and ax_sn == 0.0
    assert abs(q_ns + 1.0) < 1e-12 and abs(q_sn + 1.0) < 1e-12

    # Antipodal pair must be flagged degenerate
    ax_ap, q_ap, deg_ap = baseline_axis_midpoint_chord(30.0, 20.0, -30.0, -160.0)
    assert deg_ap and np.isnan(ax_ap) and np.isnan(q_ap)

    # Vectorized random swap invariance across 500 random baselines
    rng = np.random.default_rng(114)
    la1 = rng.uniform(-75.0, 75.0, size=500)
    lo1 = rng.uniform(-180.0, 180.0, size=500)
    la2 = rng.uniform(-75.0, 75.0, size=500)
    lo2 = rng.uniform(-180.0, 180.0, size=500)
    a12, q12, d12 = baseline_axis_midpoint_chord(la1, lo1, la2, lo2)
    a21, q21, d21 = baseline_axis_midpoint_chord(la2, lo2, la1, lo1)
    assert np.array_equal(d12, d21)
    ok = ~d12
    adiff = np.abs(((a12[ok] - a21[ok] + 90.0) % 180.0) - 90.0)
    assert float(np.max(adiff)) < 1e-10
    assert float(np.max(np.abs(q12[ok] - q21[ok]))) < 1e-12
    assert np.array_equal(_axial_sector_mask(a12[ok], 90.0), _axial_sector_mask(a21[ok], 90.0))
    assert np.array_equal(_axial_sector_mask(a12[ok], 0.0), _axial_sector_mask(a21[ok], 0.0))


def test_canonical_pair_table_geometry_invariants():
    """Verify regenerated Step 2.0–3.4 artifacts enforce midpoint-chord geometry and provenance."""
    audit = json.loads((MGEX_ROOT / "results" / "outputs" / "step_2_0_provenance_audit.json").read_text())
    assert audit["geometry_version"] == GEOMETRY_VERSION
    oa = audit["orientation_audit"]
    assert oa["canonical_pair_ordering_enforced"] is True
    assert oa["n_dual_order_pairs"] == 0
    assert oa["n_unique_ordered_pairs"] == oa["n_unique_unordered_pairs"]
    pair_sha = audit["output_pair_table_sha256"]
    coord_sha = audit["station_coordinates_sha256"]
    assert pair_sha and coord_sha

    # Verify every directional consumer carries the same geometry_version and exact pair-table SHA-256
    for fname, nested in [
        ("step_2_2_ew_ns_anisotropy.json", True),
        ("step_2_3_orbital_coupling.json", True),
        ("step_2_4_cmb_alignment.json", True),
        ("step_2_7_null_tests.json", True),
        ("step_3_4_hemisphere_phase_test.json", False),
    ]:
        data = json.loads((MGEX_ROOT / "results" / "outputs" / fname).read_text())
        node = data["combined"] if nested else data
        assert node["geometry_version"] == GEOMETRY_VERSION
        assert node["pair_table_sha256"] == pair_sha
        assert node["station_coordinates_sha256"] == coord_sha

    # Issue #115 arithmetic consistency gate on regenerated Step 2.2 pooled_0-30deg
    s22 = json.loads((MGEX_ROOT / "results" / "outputs" / "step_2_2_ew_ns_anisotropy.json").read_text())["combined"]
    ls = s22["longitude_stratified"]
    b1, b2, bp = ls["0-15deg"], ls["15-30deg"], ls["pooled_0-30deg"]
    ew_w = (b1["ew_mean"] * b1["n_ew"] + b2["ew_mean"] * b2["n_ew"]) / (b1["n_ew"] + b2["n_ew"])
    ns_w = (b1["ns_mean"] * b1["n_ns"] + b2["ns_mean"] * b2["n_ns"]) / (b1["n_ns"] + b2["n_ns"])
    assert abs(bp["ew_mean"] - ew_w) < 1e-12
    assert abs(bp["ns_mean"] - ns_w) < 1e-12
    assert set(s22["sector_lambdas"].keys()) == {"NS", "NE_SW", "EW", "NW_SE"}

    # Joint shared-(A, C0) fit inside Δlon < 30° eliminates truncated-EW offset degeneracy
    jf = s22["lon_diff_filtered"]["joint_shared_asymptote_fit"]
    assert jf["ew_lambda_km"] > jf["ns_lambda_km"]
    assert 1.2 < jf["ratio"] < 1.5
    assert len(jf["sensitivity_grid"]) == 8
    assert all(v["ratio"] > 1.2 for v in jf["sensitivity_grid"].values())

    # Step 2.3 short-longitude composition-matched orbital channel & continuous q present
    s23 = json.loads((MGEX_ROOT / "results" / "outputs" / "step_2_3_orbital_coupling.json").read_text())["combined"]
    assert s23["short_lon_regime"]["cell_matched_pa_diff"]["n_months"] == 16
    assert s23["short_lon_regime"]["cell_matched_pa_diff"]["vs_vproj_r"] < -0.75
    assert s23["all_baseline_continuous_q_slope"]["vs_vproj_r"] < -0.75
