"""Matematiksel, algoritmik ve simülatör denetim betiği (C1 & donanım tuzakları).

Çalıştırma:
    .venv/bin/python research/dsp-audit/audit_math_and_sim.py [--quick]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acam import Beamformer, BeamformerConfig, GridConfig, angle_between_deg, direction, geometry
from acam.sim import Impairments, band_noise, simulate_free_field, simulate_room, tone

FS = 48000


def closed_form_psf_from_csm(
    pos: np.ndarray,
    src_dir: np.ndarray,
    grid: GridConfig,
    freqs: np.ndarray,
    remove_diag: bool = True,
    focus_distance: float | None = None,
    c: float = 343.0,
) -> np.ndarray:
    """Tek gürültüsüz birim genlikli kaynak için kapalı form PSF (Beamformer.from_csm ölçeğinde)."""
    dirs = grid.directions().reshape(-1, 3)
    M = pos.shape[0]
    if focus_distance is None:
        tau_g = -(dirs @ pos.T) / c
        tau_s = -(src_dir @ pos.T) / c
    else:
        src_g = dirs * focus_distance
        tau_g = (np.linalg.norm(src_g[:, None, :] - pos[None], axis=-1) - focus_distance) / c
        src_p = src_dir * focus_distance
        tau_s = (np.linalg.norm(src_p[None, :] - pos, axis=-1) - focus_distance) / c

    # R_mn(f) = exp(-j 2 pi f (tau_s[m] - tau_s[n]))
    # P_full(g) = (1/M) * sum_f |sum_m exp(-j 2 pi f (tau_s[m] - tau_g[g, m]))|^2
    dtau = tau_s[None, :] - tau_g  # [G, M]
    # |sum_m exp(-j 2 pi f dtau_gm)|^2
    af = np.exp(-2j * np.pi * freqs[None, :, None] * dtau[:, None, :]).sum(axis=-1)  # [G, F]
    P_full = (np.abs(af) ** 2).sum(axis=-1) / M
    if remove_diag:
        P = P_full - len(freqs) * 1.0  # diagonal sum: F * (1/M) * M = F
    else:
        P = P_full
    return np.maximum(P, 0.0).reshape(grid.height, grid.width)


def section_1_analytical_psf():
    print("=" * 72)
    print("1. KAPALI FORM PSF vs Beamformer.from_csm KARSILASTIRMASI")
    print("=" * 72)
    pent = geometry.from_json(ROOT / "configs" / "geometry_pent10.json")
    # 6-elemanli ULA (x ekseni boyunca, 4 cm aralik)
    ula = np.stack([np.linspace(-0.10, 0.10, 6), np.zeros(6), np.zeros(6)], axis=1)
    grid = GridConfig(width=48, height=36)

    for gname, pos in [("ULA-6 (d=4cm)", ula), ("Besgen+merkez r=10", pent)]:
        for focus_d in [None, 1.0]:
            for remove_diag in [True, False]:
                cfg = BeamformerConfig(
                    mic_pos=pos, fs=FS, nfft=512, f_lo=3000, f_hi=10000,
                    weighting="none", remove_diag=remove_diag, focus_distance=focus_d, grid=grid,
                )
                bf = Beamformer(cfg)
                src_dir = direction(12.0, -7.0)
                if focus_d is None:
                    tau_s = -(src_dir @ pos.T) / cfg.c
                else:
                    src_p = src_dir * focus_d
                    tau_s = (np.linalg.norm(src_p[None, :] - pos, axis=-1) - focus_d) / cfg.c
                a_s = np.exp(-2j * np.pi * bf.freqs[:, None] * tau_s[None, :])  # [F, M]
                R_exact = np.einsum("fm,fn->fmn", a_s, a_s.conj()).astype(np.complex64)
                P_bf = bf.from_csm(R_exact)
                P_cf = closed_form_psf_from_csm(pos, src_dir, grid, bf.freqs, remove_diag, focus_d, cfg.c)
                max_abs = float(np.max(np.abs(P_bf - P_cf)))
                max_rel = max_abs / (float(np.max(P_cf)) + 1e-12)
                print(
                    f"  {gname:20s} focus={str(focus_d):4s} diag_rm={str(remove_diag):5s} | "
                    f"max_P={P_cf.max():7.2f} max_abs={max_abs:.2e} max_rel={max_rel:.2e}"
                )

    # Ayrica simulate_free_field uzerinden sonlu-pencere STFT ile PSF karsilastirmasi
    print("\n  Simule edilmis genis bant sinyal vs analitik PSF (pent10, uzak alan 100 m):")
    cfg = BeamformerConfig(mic_pos=pent, fs=FS, nfft=512, f_lo=3000, f_hi=10000, weighting="phat", remove_diag=True)
    bf = Beamformer(cfg)
    src_dir = direction(0.0, 0.0)
    rng = np.random.default_rng(42)
    # Uzun sinyal (1 saniye) -> istatistiksel varyans dusuk
    sig = band_noise(FS, FS, 3000, 10000, rng)
    x = simulate_free_field(sig, 100.0 * src_dir, pent, FS, Impairments(snr_db=None), rng=rng)
    P_sim = bf.process(x)
    P_sim_norm = P_sim / P_sim.max()
    P_cf = closed_form_psf_from_csm(pent, src_dir, cfg.grid, bf.freqs, remove_diag=True)
    P_cf_norm = P_cf / P_cf.max()
    corr = float(np.corrcoef(P_sim_norm.ravel(), P_cf_norm.ravel())[0, 1])
    rmse = float(np.sqrt(np.mean((P_sim_norm - P_cf_norm) ** 2)))
    max_diff = float(np.max(np.abs(P_sim_norm - P_cf_norm)))
    print(f"    1s sinyal, PHAT+diag_rm: corr={corr:.6f}, RMSE={rmse:.5f}, max_diff={max_diff:.5f}")


def section_2_fractional_delay():
    print("\n" + "=" * 72)
    print("2. acam/sim.py KESIRLI GECIKME (FRACTIONAL DELAY) DOGRULUGU")
    print("=" * 72)
    n = 4800
    t = np.arange(n) / FS
    # 2 mikrofon: orijinde ve x=+d konumunda; kaynak +x yonunde cok uzakta (1000 m)
    # Boylece 1/r zayiflama ihmal edilir (<= 1e-4) ve tau_1 = -d / c (negatif: erken varis)
    # veya kaynak -x yonunde ise tau_1 = +d / c (pozitif: gecikme)
    freqs_test = [500, 1000, 3000, 5000, 8000, 10000, 15000, 20000, 22000, 23500, 23900, 24000]
    delays_samples = [0.5, 0.25, 1.5, -0.5, 3.0]
    print("  Tek ton sinuzoid testi (N=4800, pad=16384), ic bolge [256:-256] vs tam kare:")
    print(f"  {'f (Hz)':>8s} | {'delay(smp)':>10s} | {'amp_err_ic(%)':>13s} | {'faz_err_ic(deg)':>15s} | {'rmse_ic':>10s} | {'rmse_tam':>10s}")
    for f0 in freqs_test:
        for ds in [0.5, -0.5, 3.0] if f0 in (3000, 10000, 20000, 23900, 24000) else [0.5]:
            tau_target = ds / FS
            # Exact distance difference via far source along x
            d_mic = -tau_target * 343.0  # tau = (dist - r)/c ~ -x_m/c -> x_m = -tau*c
            pos = np.array([[0.0, 0.0, 0.0], [d_mic, 0.0, 0.0]])
            src_p = np.array([1e6, 0.0, 0.0])  # uzak alan, 1/r farki < 1e-8
            # Gercek tau:
            dist = np.linalg.norm(src_p[None] - pos, axis=1)
            tau_true = (dist[1] - np.linalg.norm(src_p)) / 343.0
            if f0 == 24000:
                # Nyquist: cos(pi * n) (sin(pi * n) == 0!)
                s = np.cos(2 * np.pi * f0 * t).astype(np.float64)
                y_exact = np.cos(2 * np.pi * f0 * (t - tau_true))
            else:
                s = np.sin(2 * np.pi * f0 * t).astype(np.float64)
                y_exact = np.sin(2 * np.pi * f0 * (t - tau_true))
            out = simulate_free_field(s, src_p, pos, FS, Impairments(snr_db=None), rng=0)
            y_sim = out[1].astype(np.float64)
            # Ic bolge analizi
            sl = slice(256, n - 256)
            rmse_ic = float(np.sqrt(np.mean((y_sim[sl] - y_exact[sl]) ** 2)))
            rmse_tam = float(np.sqrt(np.mean((y_sim - y_exact) ** 2)))
            if f0 == 24000:
                amp_sim = float(np.sqrt(np.mean(y_sim[sl] ** 2)))
                amp_ex = float(np.sqrt(np.mean(y_exact[sl] ** 2))) + 1e-15
                amp_err_pct = 100.0 * (amp_sim - amp_ex) / amp_ex if amp_ex > 1e-6 else float("nan")
                phase_err_deg = float("nan")
            else:
                # Kompleks demodulasyon ile genlik ve faz olcumu
                c_ref = np.exp(-2j * np.pi * f0 * t[sl])
                z_sim = np.mean(y_sim[sl] * c_ref) * 2
                z_ex = np.mean(y_exact[sl] * c_ref) * 2
                amp_err_pct = 100.0 * (abs(z_sim) - abs(z_ex)) / abs(z_ex)
                phase_err_deg = float(np.degrees(np.angle(z_sim * np.conj(z_ex))))
            print(f"  {f0:8d} | {ds:10.2f} | {amp_err_pct:13.4f} | {phase_err_deg:15.4f} | {rmse_ic:10.2e} | {rmse_tam:10.2e}")

    # Kenar (boundary) Gibbs halkalanmasi ayrintisi (5 kHz, 0.5 ornek gecikme)
    f0 = 5000.0
    tau_target = 0.5 / FS
    pos = np.array([[0.0, 0.0, 0.0], [-tau_target * 343.0, 0.0, 0.0]])
    src_p = np.array([1e6, 0.0, 0.0])
    s = np.cos(2 * np.pi * f0 * t)  # t=0'da 1.0 -> adim sureksizligi!
    y_ex = np.cos(2 * np.pi * f0 * (t - tau_target))
    y_sim = simulate_free_field(s, src_p, pos, FS, Impairments(snr_db=None), rng=0)[1]
    err = np.abs(y_sim - y_ex)
    print("\n  Adim sureksizligi (cos, 5 kHz, +0.5 ornek gecikme) kenar Gibbs hatasi:")
    print(f"    Ilk 16 ornek max hata: {err[:16].max():.4f}, 16..64: {err[16:64].max():.4f}, "
          f"256..-256: {err[256:-256].max():.4e}, son 16: {err[-16:].max():.4f}")


def stft_phat_process(bf: Beamformer, frame: np.ndarray) -> np.ndarray:
    """Blok bazli anlik STFT-PHAT (her STFT blogunda ayri PHAT normalizasyonu, sonra ortalama)."""
    nfft, hop = bf.cfg.nfft, bf.cfg.nfft // 2
    frame = np.asarray(frame, dtype=np.float32)
    n_blocks = 1 + (frame.shape[1] - nfft) // hop
    idx = np.arange(nfft)[None, :] + hop * np.arange(n_blocks)[:, None]
    blocks = frame[:, idx] * bf.window
    X = np.fft.rfft(blocks, axis=-1)[..., bf.bins]  # [M, B, F]
    Xn = X / (np.abs(X) + 1e-12)
    R = np.einsum("mbf,nbf->fmn", Xn, Xn.conj()) / n_blocks
    if bf.cfg.remove_diag:
        di = np.arange(bf.M)
        R[:, di, di] = 0
    P = np.einsum("gfm,fmn,gfn->g", bf.A.conj(), R.astype(np.complex64), bf.A, optimize=True).real
    g = bf.cfg.grid
    return np.maximum(P, 0).reshape(g.height, g.width)


def section_3_csm_phat_vs_stft_phat(quick: bool):
    print("\n" + "=" * 72)
    print("3. CSM-PHAT vs STFT-PHAT vs DAS (AGIRLIKSIZ) KARSILASTIRMASI")
    print("=" * 72)
    pent = geometry.from_json(ROOT / "configs" / "geometry_pent10.json")
    bf_csm = Beamformer(BeamformerConfig(mic_pos=pent, fs=FS, f_lo=3000, f_hi=10000, weighting="phat"))
    bf_das = Beamformer(BeamformerConfig(mic_pos=pent, fs=FS, f_lo=3000, f_hi=10000, weighting="none"))
    n_trials = 10 if quick else 30

    # 3a: Genis bant (3-10 kHz) tek kaynak, farkli SNR
    print("  3a) Genis bant kaynak (3-10 kHz) @ farkli genis-bant SNR (bant-ici SNR = SNR + 5.35 dB):")
    print(f"  {'SNR(dB)':>7s} | {'CSM-PHAT med/p90':>17s} | {'STFT-PHAT med/p90':>18s} | {'DAS med/p90':>14s}")
    for snr in [-10, -5, 0, 10, 20]:
        rng = np.random.default_rng(100 + snr + 20)
        e_csm, e_stft, e_das = [], [], []
        for _ in range(n_trials):
            u = direction(rng.uniform(-20, 20), rng.uniform(-12, 12))
            x = simulate_free_field(band_noise(4800, FS, 3000, 10000, rng), 2 * u, pent, FS, Impairments(snr_db=snr), rng=rng)
            e_csm.append(angle_between_deg(bf_csm.peak(bf_csm.process(x))["dir"], u))
            e_stft.append(angle_between_deg(bf_csm.peak(stft_phat_process(bf_csm, x))["dir"], u))
            e_das.append(angle_between_deg(bf_das.peak(bf_das.process(x))["dir"], u))
        print(
            f"  {snr:7d} | {np.median(e_csm):6.2f}° / {np.percentile(e_csm, 90):6.2f}° | "
            f"{np.median(e_stft):6.2f}° / {np.percentile(e_stft, 90):6.2f}° | "
            f"{np.median(e_das):5.2f}° / {np.percentile(e_das, 90):5.2f}°"
        )

    # 3b: Daraltilmis bantli kaynak (4-5 kHz) 3-10 kHz beamformer icinde (bos frekans binleri!)
    print("\n  3b) Kismi bantli kaynak (4-5 kHz) 3-10 kHz bandi icinde (binlerin %86'si saf gurultu!):")
    print(f"  {'SNR(dB)':>7s} | {'CSM-PHAT med/p90':>17s} | {'STFT-PHAT med/p90':>18s} | {'DAS med/p90':>14s}")
    for snr in [-5, 0, 10, 20]:
        rng = np.random.default_rng(200 + snr + 20)
        e_csm, e_stft, e_das = [], [], []
        for _ in range(n_trials):
            u = direction(rng.uniform(-20, 20), rng.uniform(-12, 12))
            x = simulate_free_field(band_noise(4800, FS, 4000, 5000, rng), 2 * u, pent, FS, Impairments(snr_db=snr), rng=rng)
            e_csm.append(angle_between_deg(bf_csm.peak(bf_csm.process(x))["dir"], u))
            e_stft.append(angle_between_deg(bf_csm.peak(stft_phat_process(bf_csm, x))["dir"], u))
            e_das.append(angle_between_deg(bf_das.peak(bf_das.process(x))["dir"], u))
        print(
            f"  {snr:7d} | {np.median(e_csm):6.2f}° / {np.percentile(e_csm, 90):6.2f}° | "
            f"{np.median(e_stft):6.2f}° / {np.percentile(e_stft, 90):6.2f}° | "
            f"{np.median(e_das):5.2f}° / {np.percentile(e_das, 90):5.2f}°"
        )

    # 3c: Iki kaynak (-18°, +18°), ikincisi 0 dB veya -6 dB, zayif kaynak/guclu kaynak orani
    print("\n  3c) Iki iliskisiz kaynak (-18° ve +18°, 3-10 kHz, SNR=20 dB) — zayif/guclu tepe orani & PSD kontrolu:")
    for atten_db in [0.0, -6.0]:
        rng = np.random.default_rng(300 + int(abs(atten_db)))
        ratios_csm, ratios_stft, ratios_das = [], [], []
        min_eig_csm, min_eig_stft = [], []
        for _ in range(n_trials):
            s1 = band_noise(4800, FS, 3000, 10000, rng)
            s2 = band_noise(4800, FS, 3000, 10000, rng) * (10 ** (atten_db / 20))
            u1, u2 = direction(-18, 0), direction(18, 0)
            x = simulate_free_field([s1, s2], [2 * u1, 2 * u2], pent, FS, Impairments(snr_db=20), rng=rng)
            # PSD check before diag removal
            R = bf_csm.csm(x)
            R_phat = R / (np.abs(R) + 1e-12)
            eigs = np.linalg.eigvalsh(R_phat)
            min_eig_csm.append(float(eigs.min()))
            # STFT-PHAT R
            nfft, hop = bf_csm.cfg.nfft, bf_csm.cfg.nfft // 2
            nb = 1 + (x.shape[1] - nfft) // hop
            idx = np.arange(nfft)[None, :] + hop * np.arange(nb)[:, None]
            X = np.fft.rfft(x[:, idx] * bf_csm.window, axis=-1)[..., bf_csm.bins]
            Xn = X / (np.abs(X) + 1e-12)
            R_stft = np.einsum("mbf,nbf->fmn", Xn, Xn.conj()) / nb
            min_eig_stft.append(float(np.linalg.eigvalsh(R_stft).min()))

            for lst, h in [(ratios_csm, bf_csm.process(x)), (ratios_stft, stft_phat_process(bf_csm, x)), (ratios_das, bf_das.process(x))]:
                W = h.shape[1]
                p_left, p_right = h[:, : W // 2].max(), h[:, W // 2:].max()
                lst.append(float(p_right / (p_left + 1e-12)))
        print(
            f"    2. kaynak {atten_db:4.1f} dB | R_sag/R_sol medyan: "
            f"CSM-PHAT={np.median(ratios_csm):.3f}, STFT-PHAT={np.median(ratios_stft):.3f}, DAS={np.median(ratios_das):.3f} | "
            f"min_eig(CSM-PHAT)={min(min_eig_csm):.3f}, min_eig(STFT-PHAT)={min(min_eig_stft):.3e}"
        )

    # 3d: Yankili oda (RT60=0.4 s)
    print("\n  3d) Yankili oda (RT60=0.4 s, SNR=20 dB, 3-10 kHz):")
    rng = np.random.default_rng(400)
    e_csm, e_stft, e_das = [], [], []
    for _ in range(n_trials):
        u = direction(rng.uniform(-20, 20), rng.uniform(-12, 12))
        x = simulate_room(band_noise(4800, FS, 3000, 10000, rng), 2 * u, pent, FS, rt60=0.4, imp=Impairments(snr_db=20), rng=rng)
        e_csm.append(angle_between_deg(bf_csm.peak(bf_csm.process(x))["dir"], u))
        e_stft.append(angle_between_deg(bf_csm.peak(stft_phat_process(bf_csm, x))["dir"], u))
        e_das.append(angle_between_deg(bf_das.peak(bf_das.process(x))["dir"], u))
    print(
        f"    CSM-PHAT: med={np.median(e_csm):.2f}° p90={np.percentile(e_csm, 90):.2f}° | "
        f"STFT-PHAT: med={np.median(e_stft):.2f}° p90={np.percentile(e_stft, 90):.2f}° | "
        f"DAS: med={np.median(e_das):.2f}° p90={np.percentile(e_das, 90):.2f}°"
    )


def section_4_diag_removal_and_pinhole():
    print("\n" + "=" * 72)
    print("4. DIYAGONAL ATMA ETKISI, NEGATIF GUC VE PINHOLE IZGARA ANALIZI")
    print("=" * 72)
    pent = geometry.from_json(ROOT / "configs" / "geometry_pent10.json")
    grid = GridConfig(width=48, height=36)
    bf_rm = Beamformer(BeamformerConfig(mic_pos=pent, fs=FS, f_lo=3000, f_hi=10000, weighting="phat", remove_diag=True, grid=grid))
    bf_kp = Beamformer(BeamformerConfig(mic_pos=pent, fs=FS, f_lo=3000, f_hi=10000, weighting="phat", remove_diag=False, grid=grid))

    rng = np.random.default_rng(7)
    u = direction(0, 0)
    x = simulate_free_field(band_noise(4800, FS, 3000, 10000, rng), 2 * u, pent, FS, Impairments(snr_db=20), rng=rng)
    R = bf_rm.csm(x)
    # Ham (kirpilmamis) P_rm ve P_kp karsilastirmasi
    R_ph = R / (np.abs(R) + 1e-12)
    P_kp_raw = np.einsum("gfm,fmn,gfn->g", bf_kp.A.conj(), R_ph, bf_kp.A, optimize=True).real
    R_ph_nd = R_ph.copy()
    R_ph_nd[:, np.arange(6), np.arange(6)] = 0
    P_rm_raw = np.einsum("gfm,fmn,gfn->g", bf_rm.A.conj(), R_ph_nd, bf_rm.A, optimize=True).real
    diff = P_kp_raw - P_rm_raw
    print(f"  P_full - P_nodiag (sabit olmali, F={len(bf_rm.bins)}): "
          f"min={diff.min():.5f}, max={diff.max():.5f}, std={diff.std():.2e}")
    neg_frac = float(np.mean(P_rm_raw < 0))
    print(f"  Tek kaynak (SNR=20 dB) P_nodiag negatif hucre orani: {neg_frac*100:.1f}%, min={P_rm_raw.min():.2f}, max={P_rm_raw.max():.2f}")

    # Saf gurultu durumu
    x_noise = rng.standard_normal((6, 4800)).astype(np.float32)
    R_n = bf_rm.csm(x_noise)
    R_n_ph = R_n / (np.abs(R_n) + 1e-12)
    R_n_ph[:, np.arange(6), np.arange(6)] = 0
    P_noise_raw = np.einsum("gfm,fmn,gfn->g", bf_rm.A.conj(), R_n_ph, bf_rm.A, optimize=True).real
    print(f"  Saf beyaz gurultu P_nodiag negatif hucre orani: {np.mean(P_noise_raw < 0)*100:.1f}%, "
          f"min={P_noise_raw.min():.2f}, max={P_noise_raw.max():.2f}")

    # Yan lob donusumu: M=6 icin PSF
    import experiments.optimize_layout as ol
    m_rm = ol.evaluate(pent)
    sl_lin_rm = 10 ** (m_rm["yan_lob"] / 10)
    sl_lin_full = (1.0 + 5.0 * sl_lin_rm) / 6.0
    print(f"  pent10 PSF en kotu yan lob: diag_rm=True -> {m_rm['yan_lob']:.2f} dB (lin {sl_lin_rm:.4f}), "
          f"diag_rm=False -> {10*np.log10(sl_lin_full):.2f} dB (lin {sl_lin_full:.4f})")

    # Pinhole izgara analizi
    print("\n  Pinhole izgara hucre acisal boyutlari (HFOV=60°, VFOV=45°, 32x24):")
    g32 = GridConfig(width=32, height=24)
    dirs32 = g32.directions()  # [24, 32, 3]
    # Merkezde (12, 16) ve kosede (0, 31) adim acilari
    dx_c = angle_between_deg(dirs32[12, 15], dirs32[12, 16])
    dy_c = angle_between_deg(dirs32[11, 16], dirs32[12, 16])
    dx_e = angle_between_deg(dirs32[0, 30], dirs32[0, 31])
    dy_e = angle_between_deg(dirs32[0, 31], dirs32[1, 31])
    cell_const = (60.0 / 31.0) * (45.0 / 23.0)
    print(f"    optimize_layout sabit _cell_deg2 = {cell_const:.4f} deg^2")
    print(f"    Gercek merkez hucre: dx={dx_c:.4f}° dy={dy_c:.4f}° alan={dx_c*dy_c:.4f} deg^2 (fark +{(dx_c*dy_c/cell_const - 1)*100:.1f}%)")
    print(f"    Gercek kose hucre  : dx={dx_e:.4f}° dy={dy_e:.4f}° alan={dx_e*dy_e:.4f} deg^2 (fark {(dx_e*dy_e/cell_const - 1)*100:.1f}%)")
    corner_u = dirs32[0, 31]
    az_corner = float(np.degrees(np.arctan2(corner_u[0], corner_u[2])))
    el_corner = float(np.degrees(np.arcsin(corner_u[1])))
    print(f"    Sag-ust kose (r=0,c=31) pinhole acilari: az={az_corner:.2f}° (beklenen 30.00°), el={el_corner:.2f}° (duzlemde 22.5° -> kosede kuculur)")


def section_5_hardware_traps():
    print("\n" + "=" * 72)
    print("5. GERCEK DONANIM TUZAKLARI SIMULASYONU VE TESHIS METRIKLERI")
    print("=" * 72)
    pent = geometry.from_json(ROOT / "configs" / "geometry_pent10.json")
    bf = Beamformer(BeamformerConfig(mic_pos=pent, fs=FS, f_lo=3000, f_hi=10000, weighting="phat"))
    rng = np.random.default_rng(123)
    u_true = direction(18.0, 10.0)  # sag-ust (+az, +el)
    x_clean = simulate_free_field(band_noise(4800, FS, 3000, 10000, rng), 2 * u_true, pent, FS, Impairments(snr_db=25), rng=rng)

    def summarize(label, x):
        h = bf.process(x)
        pk = bf.peak(h)
        err = angle_between_deg(pk["dir"], u_true)
        # Peak-to-mean contrast
        pmr = float(h.max() / (h.mean() + 1e-12))
        print(f"  {label:38s} | az={pk['az_deg']:+6.2f}° el={pk['el_deg']:+6.2f}° | hata={err:5.2f}° | max={h.max():6.2f} | PMR={pmr:5.2f}")

    summarize("Referans (temiz, dogru sira)", x_clean)

    # 1. Kanal sirasi hatasi (or. I2S L/R yer degismis: 0<->1, 2<->3, 4<->5)
    x_lr_swap = x_clean[[1, 0, 3, 2, 5, 4]]
    summarize("I2S L/R kanal takasi [1,0,3,2,5,4]", x_lr_swap)

    # 2. Saat yonu tersi yerine saat yonu sirasi (x aynasi)
    # pent10: 0=merkez, 1=ust, 2=sol-ust, 3=sol-alt, 4=sag-alt, 5=sag-ust
    # x aynasi -> 2<->5, 3<->4
    x_mirror_x = x_clean[[0, 1, 5, 4, 3, 2]]
    summarize("X aynasi (arkadan kablolama) [0,1,5,4,3,2]", x_mirror_x)

    # 3. 180 derece donmus dizi (x ve y ters: 180 deg)
    # Tam 180 derece degil ama y aynasi testi icin konum tersleme yerine sinyal uzerinde
    x_rot72 = x_clean[[0, 2, 3, 4, 5, 1]]  # 72 deg dondurme (1 indeks kayma)
    summarize("Cevre 1 adim kayik (+72° rot) [0,2,3,4,5,1]", x_rot72)

    # 4. 24-bit I2S isaret genisletme hatasi (unsigned 24-bit olarak okuma)
    # 24-bit signed [-2^23, 2^23-1] -> negatif sayilar +2^24 eklenmis gibi!
    scale24 = (1 << 23) - 1
    q24 = np.clip(np.round(x_clean * 0.1 * scale24), -(1 << 23), (1 << 23) - 1).astype(np.int32)
    q24_unsigned_bug = (q24 & 0xFFFFFF).astype(np.float32) / float(1 << 24)
    summarize("24-bit isaret genisletme hatasi (unsigned)", q24_unsigned_bug)
    print(f"    -> unsigned bug DC ort={q24_unsigned_bug.mean():.3f}, "
          f"sifir gecis sicrama orani={np.mean(np.abs(np.diff(q24_unsigned_bug, axis=1)) > 0.5)*100:.1f}%")

    # 5. I2S 1-bit sola kayma (MSB tasması / wrap-around)
    q24_shift1 = (((q24 << 1) & 0xFFFFFF) ^ 0x800000) - 0x800000  # 24-bit signed wrap
    x_shift1 = q24_shift1.astype(np.float32) / scale24
    # Eger sinyal -6 dBFS altindaysa 1-bit sola kayma sadece +6 dB kazanc;
    # yuksek genlikte (-3 dBFS) wrap-around bozar!
    q24_loud = np.clip(np.round(x_clean * 0.35 * scale24), -(1 << 23), (1 << 23) - 1).astype(np.int32)
    q24_loud_shift1 = ((((q24_loud << 1) & 0xFFFFFF) + (1 << 23)) % (1 << 24)) - (1 << 23)
    x_loud_shift1 = q24_loud_shift1.astype(np.float32) / scale24
    summarize("24-bit 1-bit sola kayma (yuksek seviye)", x_loud_shift1)

    # 6. DC ofset etkisi (f_lo=500 Hz ve 3000 Hz)
    for dc in [1.0, 100.0, 1e4, 1e6]:
        x_dc = (x_clean + dc).astype(np.float32)
        summarize(f"DC ofset = +{dc:g} (3-10 kHz, float32)", x_dc)
    bf_500 = Beamformer(BeamformerConfig(mic_pos=pent, fs=FS, f_lo=500, f_hi=4000, weighting="phat"))
    x_500 = simulate_free_field(band_noise(4800, FS, 500, 4000, rng), 2 * u_true, pent, FS, Impairments(snr_db=25), rng=rng)
    for dc in [0.0, 100.0, 1e4]:
        h = bf_500.process((x_500 + dc).astype(np.float32))
        pk = bf_500.peak(h)
        err = angle_between_deg(pk["dir"], u_true)
        print(f"  DC ofset = +{dc:g} (0.5-4 kHz, float32)    | az={pk['az_deg']:+6.2f}° el={pk['el_deg']:+6.2f}° | hata={err:5.2f}° | max={h.max():6.2f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    section_1_analytical_psf()
    section_2_fractional_delay()
    section_3_csm_phat_vs_stft_phat(args.quick)
    section_4_diag_removal_and_pinhole()
    section_5_hardware_traps()


if __name__ == "__main__":
    main()
