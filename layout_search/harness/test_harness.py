"""`layout_search.harness` için kapsamlı birim ve doğrulama testleri."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam import Beamformer, BeamformerConfig, GridConfig, angle_between_deg, direction  # noqa: E402
from acam.sim import Impairments, band_noise, simulate_free_field  # noqa: E402

from layout_search.harness import (  # noqa: E402
    LEGACY_GRID,
    PITCH_M,
    PRIMARY_GRID,
    HarnessBeamformer,
    HarnessBeamformerConfig,
    PSFEvaluator,
    SceneSuite,
    benchmark_cost,
    board_size_estimate,
    bootstrap_median_ci,
    check_camera_region,
    check_constraints,
    evaluate_json,
    evaluate_psf,
    evaluate_psf_batch,
    evaluate_psf_legacy_compat,
    evaluate_scenarios,
    get_reference,
    holes_to_pos,
    is_on_grid,
    pent_perfboard,
    pixel_solid_angle_deg2,
    save_candidate_json,
    snap_to_grid,
    snap_to_grid_within_radius,
    verify_candidate_json,
    wilson_ci,
)


# ------------------------------------------------------------------ 1. Kısıtlar & Izgara
def test_grid_snap_and_holes_roundtrip():
    holes = [(0, 0), (0, 39), (-37, 12), (-22, -32), (22, -32), (37, 12)]
    pos = holes_to_pos(holes)
    assert pos.shape == (6, 3)
    assert np.allclose(pos[:, 2], 0.0)
    assert is_on_grid(pos)

    snapped, holes_back = snap_to_grid(pos + np.array([0.0004, -0.0003, 0.0]))
    assert np.array_equal(holes_back, np.asarray(holes))
    assert np.allclose(snapped, pos)


def test_pent10_perfboard_vs_naive_round():
    ref_pf = get_reference("pent10_perfboard")
    ref_naive = get_reference("pent10_perfboard_naive_round")

    # Standart pent10_perfboard: 187.96 x 180.34 mm ve r_max = 99.06 mm <= 100 mm
    b = board_size_estimate(ref_pf.mics_m, r_max_m=0.10)
    assert abs(b["span_x_mm"] - 187.96) < 0.05
    assert abs(b["span_y_mm"] - 180.34) < 0.05
    assert abs(b["r_max_actual_mm"] - 99.06) < 0.05
    assert abs(b["board_xy_mm"][0] - 217.96) < 0.05
    assert abs(b["board_from_rmax_mm"] - 230.0) < 0.05

    c_pf = check_constraints(ref_pf.mics_m, r_max_m=0.10, camera_mode="top", require_grid=True)
    assert c_pf["valid"] is True
    assert c_pf["camera"]["valid"] is True
    cx, cy = c_pf["camera"]["camera_center_m"]
    assert abs(cx) < 1e-6
    assert 0.0219 <= cy <= 0.026

    # Saf round (±23, -32): r_max = 100.097 mm > 100 mm -> dış yarıçap ihlali!
    c_naive = check_constraints(ref_naive.mics_m, r_max_m=0.10, camera_mode="top", require_grid=True)
    assert c_naive["valid"] is False
    assert c_naive["r_max_actual_m"] > 0.10005
    assert any("dis_yaricap" in v for v in c_naive["violations"])


def test_snap_within_radius_all_references():
    for name in ("pent10_perfboard", "tur1_pareto_perfboard", "pent6_perfboard"):
        ref = get_reference(name)
        c = check_constraints(
            ref.mics_m,
            r_max_m=ref.r_max_class_m,
            camera_mode="top",
            expected_m=6,
            require_grid=True,
        )
        assert c["valid"], f"{name} geçersiz: {c['violations']}"

    tri8 = get_reference("tri8_perfboard")
    c4 = check_constraints(
        tri8.mics_m,
        r_max_m=0.08,
        camera_mode="top",
        expected_m=4,
        require_grid=True,
    )
    assert c4["valid"], f"tri8_perfboard geçersiz: {c4['violations']}"


def test_camera_center_and_top_modes_and_7th_rear_mic():
    # pent10 ve pent6 üst kamera modunda geçmeli, merkez modunda (0,0) mikrofon yüzünden kalmalı
    for pos in (get_reference("pent10_continuous").mics_m, pent_perfboard(0.06)[0]):
        cam_top = check_camera_region(pos, camera_mode="top")
        assert cam_top["valid"] is True
        assert cam_top["camera_center_m"][1] >= 0.0219
        cam_ctr = check_camera_region(pos, camera_mode="center")
        assert cam_ctr["valid"] is False
        assert cam_ctr["hole_only_valid"] is False

    # Çember yerleşim (r=60 mm, merkezde mik yok): hem center hem top geçer
    ang = np.linspace(0, 2 * np.pi, 6, endpoint=False)
    ring6 = np.column_stack([0.06 * np.cos(ang), 0.06 * np.sin(ang), np.zeros(6)])
    assert check_camera_region(ring6, camera_mode="center")["valid"] is True
    assert check_camera_region(ring6, camera_mode="top")["valid"] is True

    # Fiziksel 7 mm modül yarıçapı vs saf delik (mic_radius_m=0) farkı:
    # (0.018, 0.0) deliği 30x30 mm kutunun (half=15 mm) dışındadır (+3 mm) ama 7 mm yarıçapla kesişir!
    ring_tight = ring6.copy()
    ring_tight[0, :2] = [0.018, 0.0]
    cam_tight = check_camera_region(ring_tight, camera_mode="center")
    assert cam_tight["hole_only_valid"] is True
    assert cam_tight["valid"] is False

    # 7. arka mikrofon (z != 0) desteği
    pos7 = np.vstack([get_reference("pent10_perfboard").mics_m, [[0.0, 0.0, -0.04]]])
    c_planar = check_constraints(pos7, r_max_m=0.10, expected_m=7, allow_nonplanar=False)
    assert c_planar["valid"] is False
    c_3d = check_constraints(pos7, r_max_m=0.10, expected_m=7, allow_nonplanar=True)
    assert c_3d["valid"] is True

    # min_spacing duyarlılık testi (15-22 mm)
    close_pos = ring6.copy()
    close_pos[1, :2] = close_pos[0, :2] + np.array([0.0, 0.019])
    assert check_constraints(close_pos, r_max_m=0.10, min_spacing_m=0.018, camera_mode="none")["valid"] is True
    assert check_constraints(close_pos, r_max_m=0.10, min_spacing_m=0.020, camera_mode="none")["valid"] is False


# ------------------------------------------------------------------ 2. PSF (Gerçek & Eski)
def test_psf_legacy_compat_exact_match_turn1():
    pent10 = get_reference("pent10_continuous").mics_m
    res = evaluate_psf_legacy_compat(pent10)

    # research/dsp-audit/logs/verify_c2_strict_pareto.log satır 1:
    # {'genislik': 13.405, 'yan_lob': -10.305, 'yan_lob_ort': -10.869, 'sizinti': -8.39}
    assert abs(res["genislik"] - 13.405) < 0.01
    assert abs(res["yan_lob"] - (-10.305)) < 0.01
    assert abs(res["yan_lob_ort"] - (-10.869)) < 0.01
    assert abs(res["sizinti"] - (-8.390)) < 0.01

    # Gerçek ölçekte 3-10 kHz yan lobu ~ -6.12 dB (Tur 1 audit_math_and_sim.log)
    assert abs(res["band_3_10_psl_worst_true_db"] - (-6.12)) < 0.25


def test_psf_dirichlet_matches_explicit_freq_sum_and_scale_identity():
    pent10 = get_reference("pent10_continuous").mics_m
    ev = PSFEvaluator(grid=LEGACY_GRID, use_lut=False)
    p_true, p_legacy = ev.psf_maps(pent10, "band_3_10", which="in")

    # P_true = (1 + (M-1) * P_legacy) / M kimliği
    M = pent10.shape[0]
    assert np.allclose(p_true, (1.0 + (M - 1) * p_legacy) / M, atol=1e-12)
    assert float(p_true.min()) >= -1e-12
    assert float(p_true.max()) <= 1.0 + 1e-12

    # Açık frekans döngüsüyle makine hassasiyetinde eşleşme
    freqs = ev.bands["band_3_10"]
    k = 2j * np.pi * freqs[None, :, None] / ev.c
    Ag = np.exp(k * (ev.dirs @ pent10.T)[:, None, :])
    As = np.exp(k * (ev.in_dirs @ pent10.T)[:, None, :])
    B = np.einsum("gfm,sfm->sgf", Ag.conj(), As)
    P_ref_true = ((np.abs(B) ** 2).sum(-1) / (len(freqs) * M * M)).reshape(ev.S_in, ev.H, ev.W)
    assert np.max(np.abs(p_true - P_ref_true)) < 1e-11

    # LUT hızlandırması vs tam float64 Dirichlet eşleşmesi (<= 1e-3 dB)
    ev_lut = PSFEvaluator(grid=PRIMARY_GRID, use_lut=True)
    ev_exact = PSFEvaluator(grid=PRIMARY_GRID, use_lut=False)
    r_lut = ev_lut.evaluate(pent10)
    r_ex = ev_exact.evaluate(pent10)
    for k_name, v_ex in r_ex["summary"].items():
        assert abs(r_lut["summary"][k_name] - v_ex) < 1e-3, f"LUT sapması {k_name}"

    # Batch değerlendirme tekil değerlendirmeyle birebir aynı
    batch = evaluate_psf_batch([pent10, get_reference("pent10_perfboard").mics_m])
    single = evaluate_psf(pent10)
    assert batch[0]["summary"] == single["summary"]

    # Katı açı merkezde köşeden büyük olmalı
    sa = pixel_solid_angle_deg2(PRIMARY_GRID)
    assert sa[PRIMARY_GRID.height // 2, PRIMARY_GRID.width // 2] > sa[0, 0]


# ------------------------------------------------------------------ 3. Beamformer & STFT-PHAT
@pytest.mark.parametrize("weighting", ["csm_phat", "none"])
@pytest.mark.parametrize("remove_diag", [True, False])
@pytest.mark.parametrize("focus_distance", [None, 1.0])
def test_harness_beamformer_matches_acam_within_1e4(weighting, remove_diag, focus_distance):
    pent10 = get_reference("pent10_continuous").mics_m
    rng = np.random.default_rng(77)
    u = direction(14.0, -8.0)
    sig = band_noise(4800, 48000, 3000, 10000, rng)
    x = simulate_free_field(sig, 2.0 * u, pent10, 48000, Impairments(snr_db=20.0), rng=rng)

    acam_w = "phat" if weighting == "csm_phat" else "none"
    bf_ref = Beamformer(
        BeamformerConfig(
            mic_pos=pent10,
            fs=48000,
            nfft=512,
            f_lo=3000,
            f_hi=10000,
            weighting=acam_w,
            remove_diag=remove_diag,
            focus_distance=focus_distance,
            grid=PRIMARY_GRID,
        )
    )
    h_ref = bf_ref.process(x)

    for method in ("gcc_ifft", "hermitian_gemv", "blas_complex"):
        bf = HarnessBeamformer(
            HarnessBeamformerConfig(
                mic_pos=pent10,
                fs=48000,
                nfft=512,
                f_lo=3000,
                f_hi=10000,
                weighting=weighting,
                remove_diag=remove_diag,
                focus_distance=focus_distance,
                grid=PRIMARY_GRID,
            ),
            method=method,
            ifft_oversample=8,
        )
        h = bf.process(x)
        rel_err = float(np.max(np.abs(h - h_ref)) / (np.max(np.abs(h_ref)) + 1e-12))
        assert rel_err <= 1e-4, f"{method} bağıl hata çok büyük: {rel_err}"


def test_stft_phat_psd_and_gcc_ifft_equivalence_and_custom_csm_hook():
    pent10 = get_reference("pent10_continuous").mics_m
    rng = np.random.default_rng(301)
    u1, u2 = direction(-18.0, 0.0), direction(18.0, 0.0)
    s1 = band_noise(4800, 48000, 3000, 10000, rng)
    s2 = band_noise(4800, 48000, 3000, 10000, rng) * 0.5
    x = simulate_free_field([s1, s2], [2.0 * u1, 2.0 * u2], pent10, 48000, Impairments(snr_db=20.0), rng=rng)

    cfg = HarnessBeamformerConfig(
        mic_pos=pent10, fs=48000, nfft=512, f_lo=3000, f_hi=10000,
        weighting="stft_phat", remove_diag=False, grid=PRIMARY_GRID,
    )
    bf_gcc = HarnessBeamformer(cfg, method="gcc_ifft", ifft_oversample=8)
    bf_gemv = HarnessBeamformer(cfg, method="hermitian_gemv")
    bf_blas = HarnessBeamformer(cfg, method="blas_complex")

    # PSD özelliği: STFT-PHAT min_eig >= 0; CSM-PHAT min_eig < -0.5
    R_stft = bf_gcc.stft_phat_csm(x)
    R_csm = bf_gcc.csm_phat_csm(x)
    min_eig_stft = float(np.linalg.eigvalsh(R_stft).min())
    min_eig_csm = float(np.linalg.eigvalsh(R_csm).min())
    assert min_eig_stft >= -1e-5
    assert min_eig_csm < -0.5

    # gcc_ifft vs hermitian_gemv vs blas_complex vs process_from_csm denkliği (<= 1e-4)
    h_gcc = bf_gcc.process(x)
    h_gemv = bf_gemv.process(x)
    h_blas = bf_blas.process(x)
    h_hook = bf_gcc.process_from_csm(R_stft, apply_weighting=False)

    denom = float(np.max(h_gemv)) + 1e-12
    assert float(np.max(np.abs(h_gcc - h_gemv)) / denom) <= 1e-4
    assert float(np.max(np.abs(h_blas - h_gemv)) / denom) <= 1e-4
    assert float(np.max(np.abs(h_hook - h_gcc)) / denom) <= 1e-5

    # İki yerel tepe bulunabilmeli
    pks = bf_gcc.top_peaks(h_gcc, k=2, min_sep_deg=6.0)
    assert len(pks) == 2
    assert min(angle_between_deg(pks[0]["dir"], u1), angle_between_deg(pks[1]["dir"], u1)) < 3.0
    assert min(angle_between_deg(pks[0]["dir"], u2), angle_between_deg(pks[1]["dir"], u2)) < 3.0


def test_patched_peak_edge_cases():
    pent10 = get_reference("pent10_continuous").mics_m
    for w, h in ((1, 1), (1, 5), (5, 1), (8, 6)):
        g = GridConfig(width=w, height=h)
        bf = HarnessBeamformer(HarnessBeamformerConfig(mic_pos=pent10, grid=g))
        # Sıfır harita
        pk0 = bf.peak(np.zeros((h, w), dtype=np.float32))
        assert np.all(np.isfinite(pk0["dir"]))
        assert np.isfinite(pk0["az_deg"]) and np.isfinite(pk0["el_deg"])
        assert pk0["is_zero"] is True
        # Düz plato
        pk1 = bf.peak(np.ones((h, w), dtype=np.float32) * 5.0)
        assert np.all(np.isfinite(pk1["dir"]))
        assert pk1["is_zero"] is False


# ------------------------------------------------------------------ 4. İstatistik & Senaryolar
def test_wilson_and_bootstrap_ci():
    p, lo, hi = wilson_ci(156, 200)
    assert abs(p - 0.78) < 1e-9
    assert 0.71 <= lo < p < hi <= 0.84

    p0, lo0, hi0 = wilson_ci(0, 20)
    assert p0 == 0.0 and lo0 == 0.0 and 0.0 < hi0 < 0.25

    med, blo, bhi = bootstrap_median_ci([1.0, 2.0, 2.5, 3.0, 4.0, 10.0], n_boot=500, seed=7)
    assert blo <= med <= bhi


def test_scenarios_and_cost_smoke():
    pent10 = get_reference("pent10_perfboard").mics_m
    suite = SceneSuite(n_trials=3, seed=99)
    res = evaluate_scenarios(pent10, suite=suite, include_robustness=True, include_cost=True)

    for key in (
        "S1_snr20",
        "S2_snr0",
        "S3_two_src_3d",
        "S4_out_of_fov",
        "S5_near_0p6m",
        "S8_dead_mic",
        "robustness_z",
        "robustness_i2s",
        "cost",
    ):
        assert key in res

    assert res["S1_snr20"]["median_deg"] < 3.0
    assert res["S8_dead_mic"]["worst_channel"] in range(6)
    part = res["robustness_i2s"]["best_partition"]["i2s_pairs"]
    assert len(part) == 3
    assert sorted(i for pair in part for i in pair) == [0, 1, 2, 3, 4, 5]
    assert "beklenen_tahmin" in res["cost"]["methods"]["gcc_ifft"]["unoq_1c_ms_est"]


# ------------------------------------------------------------------ 5. JSON Roundtrip & Doğrulama
def test_json_roundtrip_and_tamper_detection(tmp_path: Path):
    ref = get_reference("pent10_perfboard")
    psf = evaluate_psf(ref.mics_m)
    cam = check_camera_region(ref.mics_m, camera_mode="top")
    jpath = tmp_path / "pent10_pf.json"

    save_candidate_json(
        jpath,
        name="pent10_perfboard",
        holes_col_row=ref.holes_col_row,
        camera_mode="top",
        camera_center_m=cam["camera_center_m"],
        i2s_pairs=[[0, 1], [2, 3], [4, 5]],
        metrics={"psf": psf},
    )

    ver = verify_candidate_json(jpath, r_max_m=0.10)
    assert ver["valid"] is True
    assert ver["pos_matches_holes"] is True
    assert ver["metrics_match"] is True

    # Kayıtlı metriği sahte olarak değiştir -> verify_candidate_json yakalamalı!
    raw = json.loads(jpath.read_text(encoding="utf-8"))
    raw["metrics"]["psf"]["summary"]["psl_worst_true_db"] = -25.0
    jpath.write_text(json.dumps(raw, indent=2), encoding="utf-8")
    ver_bad = verify_candidate_json(jpath, r_max_m=0.10)
    assert ver_bad["valid"] is False
    assert ver_bad["metrics_match"] is False

    # mics_m deliklerle tutarsızsa yakalamalı!
    raw2 = json.loads(jpath.read_text(encoding="utf-8"))
    raw2["metrics"]["psf"] = psf
    raw2["mics_m"][1][1] += 0.005
    jpath.write_text(json.dumps(raw2, indent=2), encoding="utf-8")
    ver_shift = verify_candidate_json(jpath, r_max_m=0.10)
    assert ver_shift["pos_matches_holes"] is False
    assert ver_shift["valid"] is False
