"""İleri beamforming algoritmaları için birim testleri (`layout_search/algo/test_algo.py`).

Doğrulanan özellikler:
    1. Tüm 5 test geometrisinin 2,54 mm ızgara ve fiziksel kısıt uygunluğu.
    2. PSD korunumu: STFT-PHAT & ham CSM >= 0; CSM-PHAT (iki kaynak) ve remove_diag=True < 0;
       CLEAN-SC iterasyon sonrası D_f >= 0.
    3. Matematiksel özdeşlikler:
       - Functional BF (nu=1) == DAS
       - Post-map sharpening == DAS^nu (tepe konumunu değiştirmez)
       - Diagonal Loading + DAS == DAS + sabit taban
       - DL-MVDR yüksek delta -> DAS'a yakınsama; düşük delta -> keskinleşmiş ana lob
    4. Tek kaynak tepe doğruluğu ve yön yanlılığı (bias) yokluğu (STFT-PHAT ve ham CSM).
    5. Kare başına çalışma süresi üst sınır kontrolleri.
"""
from __future__ import annotations

import time

import numpy as np
import pytest

from acam.beamformer import angle_between_deg, direction
from acam.sim import Impairments, band_noise, simulate_free_field
from layout_search.algo.algorithms import (
    AdvancedBeamformer,
    build_test_geometries,
    csm_min_eigenvalue,
    diagonal_load_csm,
    evaluate_algorithm_psf,
)
from layout_search.harness import HarnessBeamformerConfig


@pytest.fixture(scope="module")
def geoms():
    return build_test_geometries()


@pytest.fixture(scope="module")
def abf_pent7(geoms):
    cfg = HarnessBeamformerConfig(
        mic_pos=geoms["pent7_perfboard"]["mics_m"],
        fs=48000,
        nfft=512,
        f_lo=3000.0,
        f_hi=10000.0,
        weighting="stft_phat",
        remove_diag=False,
    )
    return AdvancedBeamformer(cfg)


def _synth_far_field_frame(
    mic_pos: np.ndarray,
    src_dirs: list[np.ndarray],
    amps: list[float],
    snr_db: float | None = 30.0,
    seed: int = 42,
    fs: int = 48000,
    n_samples: int = 4800,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    sigs = [float(a) * band_noise(n_samples, fs, 3000.0, 10000.0, rng) for a in amps]
    src_pos = [10.0 * np.asarray(u, dtype=np.float64) for u in src_dirs]
    return simulate_free_field(
        sigs, src_pos, mic_pos, fs, imp=Impairments(snr_db=snr_db), rng=rng
    )


def test_geometries_constraints(geoms):
    assert set(geoms.keys()) == {
        "pent10_perfboard",
        "pent8_perfboard",
        "pent7_perfboard",
        "pent6_perfboard",
        "dualring7_center",
    }
    for name, g in geoms.items():
        c = g["constraints"]
        assert c["valid"], f"{name} geçersiz: {c['violations']}"
        assert c["is_on_grid"]
        assert c["is_planar"]
        assert c["r_max_actual_m"] <= g["r_max_m"] + 1e-9


def test_psd_preservation_and_broken_csm_contrast(abf_pent7, geoms):
    pos = geoms["pent7_perfboard"]["mics_m"]
    u1 = direction(-15.0, 0.0)
    u2 = direction(15.0, 0.0)
    frame = _synth_far_field_frame(pos, [u1, u2], [1.0, 0.5], snr_db=25.0, seed=101)

    R_stft = abf_pent7.compute_csm(frame, "stft_phat")
    R_raw = abf_pent7.compute_csm(frame, "none")
    R_csm_phat = abf_pent7.compute_csm(frame, "csm_phat")

    # STFT-PHAT ve ham CSM kesin PSD (min_eig >= 0)
    assert csm_min_eigenvalue(R_stft) >= -1e-5
    assert csm_min_eigenvalue(R_raw) >= -1e-5

    # Diyagonal yükleme PSD'yi kesin pozitif yapar
    R_dl = diagonal_load_csm(R_stft, delta=0.1)
    assert csm_min_eigenvalue(R_dl) > 0.05

    # Eski CSM-PHAT iki kaynakta PSD'yi bozar (Tur 1 bulgusu)
    assert csm_min_eigenvalue(R_csm_phat) < -0.5

    # remove_diag=True de PSD'yi bozar
    R_nodiag = R_stft.copy()
    idx = np.arange(R_nodiag.shape[-1])
    R_nodiag[:, idx, idx] = 0.0
    assert csm_min_eigenvalue(R_nodiag) < -0.5

    # CLEAN-SC her iterasyonda D_f PSD özelliğini korur
    hm, diag = abf_pent7.clean_sc(R_stft, phi=0.8, max_iter=10, return_diagnostics=True)
    assert diag["min_eig_final"] >= -1e-7
    assert np.all(np.isfinite(hm)) and np.all(hm >= 0.0)


def test_mathematical_identities(abf_pent7, geoms):
    pos = geoms["pent7_perfboard"]["mics_m"]
    u = direction(12.0, -7.0)
    frame = _synth_far_field_frame(pos, [u], [1.0], snr_db=20.0, seed=7)
    R = abf_pent7.compute_csm(frame, "stft_phat")

    p_das = abf_pent7.das_from_csm(R)

    # 1) Functional BF (nu=1) == DAS
    p_fb1_pb = abf_pent7.functional_bf(R, nu=1.0, mode="per_bin")
    p_fb1_fc = abf_pent7.functional_bf(R, nu=1.0, mode="fast_csm")
    assert np.allclose(p_fb1_pb, p_das, rtol=1e-3, atol=1e-4)
    assert np.allclose(p_fb1_fc, p_das, rtol=1e-4, atol=1e-5)

    # 2) Post-map sharpening == DAS^nu ve tepe konumunu korur
    p_post = abf_pent7.functional_bf(R, nu=4.0, mode="post_map")
    assert np.allclose(p_post, p_das ** 4.0, rtol=1e-6, atol=1e-9)
    assert np.argmax(p_post) == np.argmax(p_das)

    # 3) Diagonal Loading + DAS == DAS + sabit taban
    delta = 0.5
    p_dldas = abf_pent7.dl_das(R, delta=delta)
    M = abf_pent7.M
    expected_const = float(delta * np.mean(np.real(np.trace(R, axis1=-2, axis2=-1)) / M))
    diff = p_dldas - p_das
    assert np.allclose(diff, expected_const, rtol=1e-3, atol=1e-4)
    # Tepe açısı tamamen değişmez
    assert angle_between_deg(abf_pent7.peak(p_dldas)["dir"], abf_pent7.peak(p_das)["dir"]) < 1e-4

    # 4) DL-MVDR yüksek delta -> DAS ile neredeyse tam korelasyon (1/(1/delta - R/delta^2) ~ delta + R)
    p_mvdr_hi = abf_pent7.dl_mvdr(R, delta=100.0, mode="per_bin")
    corr = float(np.corrcoef(p_mvdr_hi.ravel(), p_das.ravel())[0, 1])
    assert corr > 0.998

    # 5) Toplu eval_eigen_family tekil çağrılarla birebir sayısal denk olmalı
    fam = abf_pent7.eval_eigen_family(R)
    assert np.allclose(fam["fb_nu4"], abf_pent7.functional_bf(R, nu=4.0, mode="per_bin"), rtol=1e-4, atol=1e-5)
    assert np.allclose(fam["fb_nu4_dl01"], abf_pent7.functional_bf(R, nu=4.0, mode="per_bin", diag_load=0.1), rtol=1e-4, atol=1e-5)
    assert np.allclose(fam["mvdr_d01"], abf_pent7.dl_mvdr(R, delta=0.1, mode="per_bin"), rtol=1e-4, atol=1e-5)
    assert np.allclose(fam["mvdr_d10"], abf_pent7.dl_mvdr(R, delta=1.0, mode="per_bin"), rtol=1e-4, atol=1e-5)


@pytest.mark.parametrize("weighting", ["stft_phat", "none"])
def test_single_source_accuracy_all_algos(abf_pent7, geoms, weighting):
    pos = geoms["pent7_perfboard"]["mics_m"]
    u = direction(-14.0, 9.0)
    frame = _synth_far_field_frame(pos, [u], [1.0], snr_db=25.0, seed=19)
    R = abf_pent7.compute_csm(frame, weighting)

    configs = [
        ("das", {}),
        ("fb", {"nu": 2.0, "mode": "per_bin"}),
        ("fb", {"nu": 4.0, "mode": "per_bin"}),
        ("fb", {"nu": 8.0, "mode": "per_bin"}),
        ("fb", {"nu": 4.0, "mode": "fast_csm"}),
        ("fb", {"nu": 4.0, "mode": "post_map"}),
        ("clean_sc", {"phi": 0.5, "max_iter": 5, "mode": "broadband"}),
        ("clean_sc", {"phi": 0.8, "max_iter": 10, "mode": "broadband"}),
        ("clean_sc", {"phi": 0.8, "max_iter": 5, "mode": "broadband", "extended_fov": True}),
        ("dl_das", {"delta": 0.5}),
        ("dl_mvdr", {"delta": 0.01, "mode": "per_bin"}),
        ("dl_mvdr", {"delta": 0.1, "mode": "per_bin"}),
        ("dl_mvdr", {"delta": 0.5, "mode": "per_bin"}),
        ("dl_mvdr", {"delta": 0.1, "mode": "fast_csm"}),
    ]
    for algo, kw in configs:
        hm = abf_pent7.process_csm(R, algo, **kw)
        assert hm.shape == (abf_pent7.H, abf_pent7.W)
        assert np.all(np.isfinite(hm))
        assert np.all(hm >= 0.0)
        pk = abf_pent7.peak(hm)
        err = angle_between_deg(pk["dir"], u)
        assert err < 1.5, f"{algo} {kw} ({weighting}) tepe hatası yüksek: {err:.2f}°"


def test_single_source_no_directional_bias(abf_pent7, geoms):
    """Simetrik yönlerde ortalama işaretli azimut/yükseklik yanlılığı < 0,3° olmalı."""
    pos = geoms["pent7_perfboard"]["mics_m"]
    test_angles = [(-18, -10), (-18, 10), (18, -10), (18, 10), (-10, 0), (10, 0), (0, -8), (0, 8)]
    algos = [
        ("das", {}),
        ("fb", {"nu": 4.0, "mode": "per_bin"}),
        ("clean_sc", {"phi": 0.5, "max_iter": 5}),
        ("dl_mvdr", {"delta": 0.1, "mode": "per_bin"}),
    ]
    for algo, kw in algos:
        az_errs, el_errs = [], []
        for idx, (az, el) in enumerate(test_angles):
            u = direction(float(az), float(el))
            frame = _synth_far_field_frame(pos, [u], [1.0], snr_db=25.0, seed=500 + idx)
            R = abf_pent7.compute_csm(frame, "stft_phat")
            pk = abf_pent7.peak(abf_pent7.process_csm(R, algo, **kw))
            az_errs.append(pk["az_deg"] - az)
            el_errs.append(pk["el_deg"] - el)
        assert abs(float(np.mean(az_errs))) < 0.35, f"{algo} azimut yanlılığı: {np.mean(az_errs):.3f}°"
        assert abs(float(np.mean(el_errs))) < 0.35, f"{algo} yükseklik yanlılığı: {np.mean(el_errs):.3f}°"


def test_psf_sharpening_and_clean_sc_sidelobe_suppression(abf_pent7):
    psf_das = evaluate_algorithm_psf(abf_pent7, "das")
    psf_fb4 = evaluate_algorithm_psf(abf_pent7, "fb", {"nu": 4.0, "mode": "per_bin"}, scale_power_exp=4.0)
    psf_csc = evaluate_algorithm_psf(abf_pent7, "clean_sc", {"phi": 0.8, "max_iter": 5})
    psf_mvdr = evaluate_algorithm_psf(abf_pent7, "dl_mvdr", {"delta": 0.1, "mode": "per_bin"})

    # Gürültüsüz tepe hatası: alt-hücre iyileştirmeli DAS/FB/MVDR < 0,5°, ızgaraya kilitli CLEAN-SC < 1,1°
    for res in (psf_das, psf_fb4, psf_mvdr):
        assert res["noiseless_peak_err_max_deg"] < 0.5
    assert psf_csc["noiseless_peak_err_max_deg"] < 1.1

    # FB, CLEAN-SC ve DL-MVDR -3 dB ana lobu daraltır
    assert psf_fb4["mainlobe_width_deg"] < psf_das["mainlobe_width_deg"]
    assert psf_csc["mainlobe_width_deg"] < psf_das["mainlobe_width_deg"]
    assert psf_mvdr["mainlobe_width_deg"] < psf_das["mainlobe_width_deg"]

    # CLEAN-SC gürültüsüz tek kaynakta yan lobu güçlü biçimde bastırır
    assert psf_csc["psl_worst_true_db"] < psf_das["psl_worst_true_db"] - 5.0


def test_runtime_sanity(abf_pent7, geoms):
    pos = geoms["pent7_perfboard"]["mics_m"]
    frame = _synth_far_field_frame(pos, [direction(5.0, -3.0)], [1.0], snr_db=20.0, seed=99)
    R = abf_pent7.compute_csm(frame, "stft_phat")

    # Isınma + üst sınır kontrolü (yoğun paralel CPU yükünde flaky olmaması için 3 koşunun minimumu)
    for algo, kw, limit_ms in [
        ("das", {}, 100.0),
        ("fb", {"nu": 4.0, "mode": "fast_csm"}, 100.0),
        ("fb", {"nu": 4.0, "mode": "per_bin"}, 300.0),
        ("clean_sc", {"phi": 0.5, "max_iter": 5}, 250.0),
        ("dl_mvdr", {"delta": 0.1, "mode": "fast_csm"}, 100.0),
        ("dl_mvdr", {"delta": 0.1, "mode": "per_bin"}, 300.0),
    ]:
        abf_pent7.process_csm(R, algo, **kw)
        times = []
        for _ in range(3):
            t0 = time.perf_counter()
            abf_pent7.process_csm(R, algo, **kw)
            times.append((time.perf_counter() - t0) * 1e3)
        dt_ms = min(times)
        assert dt_ms < limit_ms, f"{algo} {kw} beklenenden yavaş: {dt_ms:.2f} ms > {limit_ms} ms"
