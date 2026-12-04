"""DSP kod tabani matematiksel ve sinir-durum denetim testleri.

Calistirma:
    .venv/bin/python -m pytest research/dsp-audit -q
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acam import Beamformer, BeamformerConfig, GridConfig, angle_between_deg, direction, geometry, to_display
from acam.sim import Impairments, band_noise, simulate_free_field, simulate_room
import experiments.optimize_layout as ol
from experiments.front_back import front_and_back

FS = 48000
PENT10 = geometry.from_json(ROOT / "configs" / "geometry_pent10.json")


# ------------------------------------------------------------------ 1. Kapali form PSF
@pytest.mark.parametrize("geom_name", ["ula", "pent10"])
@pytest.mark.parametrize("remove_diag", [True, False])
@pytest.mark.parametrize("focus_distance", [None, 1.0])
def test_closed_form_psf_matches_beamformer(geom_name, remove_diag, focus_distance):
    pos = (
        np.stack([np.linspace(-0.10, 0.10, 6), np.zeros(6), np.zeros(6)], axis=1)
        if geom_name == "ula"
        else PENT10
    )
    grid = GridConfig(width=32, height=24)
    cfg = BeamformerConfig(
        mic_pos=pos, fs=FS, nfft=512, f_lo=3000, f_hi=10000,
        weighting="none", remove_diag=remove_diag, focus_distance=focus_distance, grid=grid,
    )
    bf = Beamformer(cfg)
    u = direction(10.0, -8.0)

    if focus_distance is None:
        tau_s = -(u @ pos.T) / cfg.c
        tau_g = -(bf.dirs @ pos.T) / cfg.c
    else:
        src_p = u * focus_distance
        tau_s = (np.linalg.norm(src_p[None, :] - pos, axis=-1) - focus_distance) / cfg.c
        src_g = bf.dirs * focus_distance
        tau_g = (np.linalg.norm(src_g[:, None, :] - pos[None], axis=-1) - focus_distance) / cfg.c

    a_s = np.exp(-2j * np.pi * bf.freqs[:, None] * tau_s[None, :])
    R_exact = np.einsum("fm,fn->fmn", a_s, a_s.conj()).astype(np.complex64)
    P_bf = bf.from_csm(R_exact)

    dtau = tau_s[None, :] - tau_g
    af = np.exp(-2j * np.pi * bf.freqs[None, :, None] * dtau[:, None, :]).sum(axis=-1)
    P_cf = (np.abs(af) ** 2).sum(axis=-1) / pos.shape[0]
    if remove_diag:
        P_cf = P_cf - len(bf.freqs)
    P_cf = np.maximum(P_cf, 0.0).reshape(grid.height, grid.width)

    rel_err = np.max(np.abs(P_bf - P_cf)) / np.max(P_cf)
    assert rel_err < 1e-5


# ------------------------------------------------------------------ 2. Isaret kurallari & yakin alan
def test_near_field_focus_reduces_parallax_bias():
    # Asimetrik dizi: opt_r12_w110 veya merkezi kayik dizi; 0.6 m yakin kaynakta focus_distance=0.6 daha isabetli olmali
    pos = geometry.from_json(ROOT / "configs" / "geometry_opt_r12_w110.json")
    u = direction(15.0, 8.0)
    sig = band_noise(4800, FS, 3000, 10000, 7)
    x = simulate_free_field(sig, 0.6 * u, pos, FS, Impairments(snr_db=None), rng=7)
    bf_far = Beamformer(BeamformerConfig(mic_pos=pos, fs=FS, f_lo=3000, f_hi=10000, focus_distance=None))
    bf_near = Beamformer(BeamformerConfig(mic_pos=pos, fs=FS, f_lo=3000, f_hi=10000, focus_distance=0.6))
    err_far = angle_between_deg(bf_far.peak(bf_far.process(x))["dir"], u)
    err_near = angle_between_deg(bf_near.peak(bf_near.process(x))["dir"], u)
    assert err_near < 0.3
    assert err_near < err_far


# ------------------------------------------------------------------ 3. CSM ozellikleri
def test_csm_is_hermitian_and_psd_and_truncates_tail():
    bf = Beamformer(BeamformerConfig(mic_pos=PENT10, fs=FS, nfft=512, f_lo=3000, f_hi=10000))
    rng = np.random.default_rng(1)
    x = rng.standard_normal((6, 4800)).astype(np.float32)
    R = bf.csm(x)
    # Hermitian simetri
    assert np.max(np.abs(R - np.conj(np.swapaxes(R, -1, -2)))) < 1e-5 * np.max(np.abs(R))
    # Pozitif yari-tanimli (PSD)
    min_eig = float(np.linalg.eigvalsh(R).min())
    assert min_eig >= -1e-4 * float(np.max(np.abs(R)))
    # Son 192 ornek (4800 - 4608) sessizce atilir: son 192 ornegi degistirmek R'yi degistirmez!
    x2 = x.copy()
    x2[:, 4608:] = 999.0
    R2 = bf.csm(x2)
    assert np.array_equal(R, R2)


def test_csm_phat_can_be_non_psd_for_two_sources():
    """CSM-PHAT giris-bazli normalizasyon iki kaynakta PSD ozelligini bozar (negatif ozdeger)."""
    bf = Beamformer(BeamformerConfig(mic_pos=PENT10, fs=FS, f_lo=3000, f_hi=10000, weighting="phat"))
    rng = np.random.default_rng(5)
    s1 = band_noise(4800, FS, 3000, 10000, rng)
    s2 = band_noise(4800, FS, 3000, 10000, rng)
    x = simulate_free_field([s1, s2], [2 * direction(-18, 0), 2 * direction(18, 0)], PENT10, FS, Impairments(snr_db=20), rng=rng)
    R = bf.csm(x)
    R_phat = R / (np.abs(R) + 1e-12)
    min_eig = float(np.linalg.eigvalsh(R_phat).min())
    assert min_eig < -0.1  # kesinlikle PSD degil


# ------------------------------------------------------------------ 4. Diyagonal atma sabit kaydirma ozelligi
def test_diagonal_removal_is_exact_constant_shift():
    bf_rm = Beamformer(BeamformerConfig(mic_pos=PENT10, fs=FS, f_lo=3000, f_hi=10000, weighting="phat", remove_diag=True))
    bf_kp = Beamformer(BeamformerConfig(mic_pos=PENT10, fs=FS, f_lo=3000, f_hi=10000, weighting="phat", remove_diag=False))
    rng = np.random.default_rng(9)
    x = simulate_free_field(band_noise(4800, FS, 3000, 10000, rng), 2 * direction(5, -5), PENT10, FS, Impairments(snr_db=20), rng=rng)
    R = bf_rm.csm(x)
    # Kirpmadan once P_kp - P_rm == F (PHAT'ta kosegen elemanlari ~1.0, trace/M == 1 -> toplam F)
    R_ph = R / (np.abs(R) + 1e-12)
    P_kp = np.einsum("gfm,fmn,gfn->g", bf_kp.A.conj(), R_ph, bf_kp.A, optimize=True).real
    R_ph_nd = R_ph.copy()
    R_ph_nd[:, np.arange(6), np.arange(6)] = 0
    P_rm = np.einsum("gfm,fmn,gfn->g", bf_rm.A.conj(), R_ph_nd, bf_rm.A, optimize=True).real
    diff = P_kp - P_rm
    assert np.allclose(diff, len(bf_rm.bins), atol=1e-3)
    assert np.any(P_rm < 0)  # negatif degerler gercekten olusur


# ------------------------------------------------------------------ 5. peak() ve pinhole izgara sinir durumlari
def test_peak_parabolic_recovers_exact_quadratic_vertex():
    grid = GridConfig(width=21, height=15, hfov_deg=60.0, vfov_deg=45.0)
    bf = Beamformer(BeamformerConfig(mic_pos=PENT10, fs=FS, f_lo=3000, f_hi=10000, grid=grid))
    r0, c0 = 7.32, 10.41
    rr, cc = np.mgrid[0:15, 0:21]
    h = 100.0 - 2.0 * (rr - r0) ** 2 - 3.0 * (cc - c0) ** 2
    pk = bf.peak(h)
    assert np.isclose(pk["row"], r0, atol=1e-6)
    assert np.isclose(pk["col"], c0, atol=1e-6)


def test_peak_edge_clamping_and_all_zero_behavior():
    grid = GridConfig(width=48, height=36, hfov_deg=60.0, vfov_deg=45.0)
    bf = Beamformer(BeamformerConfig(mic_pos=PENT10, fs=FS, f_lo=3000, f_hi=10000, grid=grid))
    # Kenar hucresi: c=0, r=18
    h_edge = np.zeros((36, 48), dtype=float)
    h_edge[18, 0] = 10.0
    h_edge[18, 1] = 8.0
    h_edge[17, 0] = 6.0
    h_edge[19, 0] = 4.0
    pk_e = bf.peak(h_edge)
    assert pk_e["col"] == 0.0  # kenarda dc=0'a kilitlenir
    assert abs(pk_e["az_deg"] - (-30.0)) < 1e-6
    assert pk_e["row"] != 18.0  # ic satirda dr hala calisir

    # Tamamen sifir harita (ornegin sessiz kare): peak() uyari vermeden sol-ust koseyi (0, 0) dondurur!
    h_zero = np.zeros((36, 48), dtype=float)
    pk_z = bf.peak(h_zero)
    assert pk_z["row"] == 0.0 and pk_z["col"] == 0.0
    assert abs(pk_z["az_deg"] - (-30.0)) < 1e-6
    assert np.all(to_display(h_zero) == 0.0)


def test_peak_1x1_grid_produces_nan():
    """Bilinen sinir-durumu hatasi: W=1 veya H=1 izgarada peak() 0/0 bolmesiyle NaN uretir."""
    grid = GridConfig(width=1, height=1)
    bf = Beamformer(BeamformerConfig(mic_pos=PENT10, fs=FS, f_lo=3000, f_hi=10000, grid=grid))
    with pytest.warns(RuntimeWarning):
        pk = bf.peak(np.array([[1.0]]))
    assert np.isnan(pk["az_deg"]) and np.isnan(pk["el_deg"])
    assert np.all(np.isnan(pk["dir"]))


def test_pinhole_direction_and_peak_roundtrip():
    grid = GridConfig(width=48, height=36, hfov_deg=60.0, vfov_deg=45.0)
    bf = Beamformer(BeamformerConfig(mic_pos=PENT10, fs=FS, f_lo=3000, f_hi=10000, grid=grid))
    dirs = grid.directions()
    for r, c in [(0, 0), (0, 47), (35, 0), (35, 47), (17, 23)]:
        h = np.zeros((36, 48))
        h[r, c] = 1.0
        pk = bf.peak(h)
        assert np.allclose(pk["dir"], dirs[r, c], atol=1e-12)
        assert np.allclose(direction(pk["az_deg"], pk["el_deg"]), dirs[r, c], atol=1e-12)


# ------------------------------------------------------------------ 6. sim.py kesirli gecikme dogrulugu
def test_sim_fractional_delay_accurate_in_3_10khz_interior():
    n = 4800
    t = np.arange(n) / FS
    tau_target = 0.5 / FS
    pos = np.array([[0.0, 0.0, 0.0], [-tau_target * 343.0, 0.0, 0.0]])
    src_p = np.array([1e6, 0.0, 0.0])
    for f0 in (3000.0, 6500.0, 10000.0):
        s = np.sin(2 * np.pi * f0 * t)
        y_sim = simulate_free_field(s, src_p, pos, FS, Impairments(snr_db=None), rng=0)[1]
        y_ex = np.sin(2 * np.pi * f0 * (t - tau_target))
        sl = slice(256, n - 256)
        rmse = float(np.sqrt(np.mean((y_sim[sl] - y_ex[sl]) ** 2)))
        assert rmse < 5e-4


def test_sim_fractional_delay_degrades_near_nyquist():
    """Nyquist'e cok yakin (23.9 kHz) ve Nyquist'te (24 kHz) yarim-ornek FFT gecikmesinde ic-bolge hatasi buyur."""
    n = 4800
    t = np.arange(n) / FS
    tau_target = 0.5 / FS
    pos = np.array([[0.0, 0.0, 0.0], [-tau_target * 343.0, 0.0, 0.0]])
    src_p = np.array([1e6, 0.0, 0.0])
    sl = slice(256, n - 256)

    # 23.9 kHz (Nyquist'ten 100 Hz asagida): ic bolge RMSE > 0.02 (3-10 kHz'de < 2e-4 idi)
    s_near = np.sin(2 * np.pi * 23900.0 * t)
    y_near = simulate_free_field(s_near, src_p, pos, FS, Impairments(snr_db=None), rng=0)[1]
    y_near_ex = np.sin(2 * np.pi * 23900.0 * (t - tau_target))
    assert float(np.sqrt(np.mean((y_near[sl] - y_near_ex[sl]) ** 2))) > 0.02

    # 24 kHz (tam Nyquist): cos(pi*(n - 0.5)) == 0 olmali, ancak sifir-dolgulu FFT kesintisi ~0.40 RMS kalinti uretir
    s_nyq = np.cos(np.pi * np.arange(n))
    y_nyq = simulate_free_field(s_nyq, src_p, pos, FS, Impairments(snr_db=None), rng=0)[1]
    assert float(np.sqrt(np.mean(y_nyq[sl] ** 2))) > 0.30


# ------------------------------------------------------------------ 7. optimize_layout.py bug tespiti
def test_saved_opt_r12_configs_violate_reported_metrics_due_to_centering_bug():
    """experiments/optimize_layout.py:123-124 merkezleme+projeksiyon hatasi kayitli JSON'lari bozmustur."""
    p110 = geometry.from_json(ROOT / "configs" / "geometry_opt_r12_w110.json")
    m110 = ol.evaluate(p110)
    # results/opt_layouts.md 10.9 deg / -9.5 dB raporlar, ama gercek JSON 11.5 deg (> 11.0 kisiti!) / -8.9 dB
    assert m110["genislik"] > 11.0
    assert m110["yan_lob"] > -9.0

    p120 = geometry.from_json(ROOT / "configs" / "geometry_opt_r12_w120.json")
    m120 = ol.evaluate(p120)
    # results/opt_layouts.md 11.9 deg / -10.1 dB raporlar, ama gercek JSON 12.3 deg / -8.1 dB (2 dB kotu!)
    assert m120["genislik"] > 12.0
    assert m120["yan_lob"] > -8.5


# ------------------------------------------------------------------ 8. front_back.py bulgulari
def test_front_back_planar_is_exact_tie_and_on_axis_hits_wall():
    bf, bfb = front_and_back(PENT10)
    assert np.array_equal(bf.A, bfb.A)
    rng = np.random.default_rng(0)
    x = simulate_free_field(band_noise(4800, FS, 3000, 10000, rng), 2 * direction(10, 5), PENT10, FS, rng=rng)
    R = bf.csm(x)
    assert float(bf.from_csm(R).max()) == float(bfb.from_csm(R).max())
    # Orijinal front_back.py varsayilan room_dim=(6,5,3) + array_center=(3,3,1.2) ile az=0,el=0'da y=5.0 -> ValueError!
    with pytest.raises(ValueError, match="Kaynak oda dışında"):
        simulate_room(band_noise(4800, FS, 3000, 10000, 0), 2 * direction(0, 0), PENT10, FS, array_center=(3.0, 3.0, 1.2), rng=0)


# ------------------------------------------------------------------ 9. Donanim tuzagi teshis testleri
def test_hardware_trap_x_mirror_flips_azimuth_sign():
    bf = Beamformer(BeamformerConfig(mic_pos=PENT10, fs=FS, f_lo=3000, f_hi=10000, weighting="phat"))
    u = direction(18.0, 10.0)
    x = simulate_free_field(band_noise(4800, FS, 3000, 10000, 42), 2 * u, PENT10, FS, Impairments(snr_db=25), rng=42)
    x_mirror = x[[0, 1, 5, 4, 3, 2]]  # saat yonu tersi yerine saat yonu kablolama
    pk_clean = bf.peak(bf.process(x))
    pk_mirror = bf.peak(bf.process(x_mirror))
    assert abs(pk_clean["az_deg"] - 18.0) < 1.0
    assert abs(pk_mirror["az_deg"] - (-18.0)) < 1.0  # azimut isareti ters doner!
    assert abs(pk_mirror["el_deg"] - 10.0) < 1.0     # elevasyon degismez


def test_hardware_trap_unsigned_24bit_sign_extension_signature():
    rng = np.random.default_rng(11)
    x = simulate_free_field(band_noise(4800, FS, 3000, 10000, rng), 2 * direction(15, 5), PENT10, FS, Impairments(snr_db=25), rng=rng)
    scale24 = (1 << 23) - 1
    q24 = np.clip(np.round(x * 0.1 * scale24), -(1 << 23), (1 << 23) - 1).astype(np.int32)
    x_unsigned = (q24 & 0xFFFFFF).astype(np.float32) / float(1 << 24)
    # Teshis imzasi: tum degerler >= 0, ortalama ~0.5 civari ve buyuk sicramalar (> 0.5) cok yuksek
    assert x_unsigned.min() >= 0.0
    assert 0.35 < x_unsigned.mean() < 0.65
    assert np.mean(np.abs(np.diff(x_unsigned, axis=1)) > 0.5) > 0.25
