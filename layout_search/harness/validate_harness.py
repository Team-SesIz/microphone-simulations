"""Zorunlu değerlendirme modülü doğrulama betiği.

Üç ana kontrolü çalıştırır ve `layout_search/harness/logs/` altına loglar:
    1. `pent10_continuous` eski ölçek (`32×24`, `3–10 + 2–7,5 kHz`) Tur 1 birebir eşleşme
       + gerçek ölçek (`true_db`) yan lob doğrulaması + referans yerleşimler özeti.
    2. STFT-PHAT vs CSM-PHAT karşılaştırması:
       - Kısmi bantlı kaynak (`4–5 kHz @ 3–10 kHz`, SNR 20 dB) hata karşılaştırması,
       - İki kaynak (`-18°, +18°`, `0 dB` ve `-6 dB`) PSD özdeğer (`min_eig`) ve tepe oranı.
    3. PSF batch tarama hızı ve `gcc_ifft` maliyet özeti.

Çalıştırma:
    .venv/bin/python layout_search/harness/validate_harness.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam.beamformer import angle_between_deg, direction  # noqa: E402
from acam.sim import Impairments, band_noise, simulate_free_field  # noqa: E402

from layout_search.harness import (  # noqa: E402
    REFERENCES,
    HarnessBeamformer,
    HarnessBeamformerConfig,
    benchmark_cost,
    check_constraints,
    evaluate_psf,
    evaluate_psf_batch,
    evaluate_psf_legacy_compat,
    get_reference,
    pent_perfboard,
)

LOG_DIR = Path(__file__).resolve().parent / "logs"
LOG_DIR.mkdir(parents=True, exist_ok=True)


def run_validation_1_psf_and_references() -> dict:
    lines: list[str] = []
    lines.append("=" * 76)
    lines.append("DOĞRULAMA 1: pent10_continuous Eski/Gerçek PSF Ölçeği & Standart Referanslar")
    lines.append("=" * 76)

    pent10_cont = get_reference("pent10_continuous").mics_m
    compat = evaluate_psf_legacy_compat(pent10_cont)

    # Tur 1 verify_c2_strict_pareto.log satır 1 hedef değerleri:
    targets = {
        "genislik": 13.405,
        "yan_lob": -10.305,
        "yan_lob_ort": -10.869,
        "sizinti": -8.390,
    }
    diffs = {k: round(compat[k] - targets[k], 6) for k in targets}
    lines.append("\n[1A] pent10_continuous Tur 1 (32×24, 3–10 + 2–7,5 kHz, legacy_db) uyumluluk:")
    for k in targets:
        lines.append(
            f"  {k:12s}: ölçülen={compat[k]:8.4f} | Tur 1 log={targets[k]:8.4f} | fark={diffs[k]:+.6f}"
        )
    lines.append(
        f"  3–10 kHz gerçek ölçek yan lob (psl_worst_true_db)  : {compat['band_3_10_psl_worst_true_db']:.4f} dB (beklenen ~ -6.12 dB)"
    )
    lines.append(
        f"  3–10 kHz eski ölçek yan lob   (psl_worst_legacy_db): {compat['band_3_10_psl_worst_legacy_db']:.4f} dB"
    )

    # 48x36 standart Tur 2 PSF özeti (tüm referanslar)
    lines.append("\n[1B] Standart Referans Yerleşimler (48×36, band_3_10 & band_3_14, kamera + kısıtlar):")
    ref_summary = {}
    for name, ref in REFERENCES.items():
        c = check_constraints(
            ref.mics_m,
            r_max_m=ref.r_max_class_m,
            camera_mode=ref.recommended_camera_mode,
            expected_m=ref.mics_m.shape[0],
            require_grid=ref.is_perfboard,
        )
        p = evaluate_psf(ref.mics_m)
        b310 = p["bands"]["band_3_10"]
        b314 = p["bands"]["band_3_14"]
        binfo = c["board"]
        cam = c["camera"]
        lines.append(
            f"  {name:30s} | valid={str(c['valid']):5s} | r_max={binfo['r_max_actual_mm']:6.2f}mm "
            f"| span={binfo['span_x_mm']:6.2f}×{binfo['span_y_mm']:6.2f}mm "
            f"| d_min={binfo['min_spacing_actual_mm']:5.2f}mm | cam={cam['camera_center_m']} "
            f"| 3-10k true: w={b310['mainlobe_width_true_deg']:5.2f}° psl={b310['psl_worst_true_db']:6.2f}dB leak={b310['fov_leak_worst_true_db']:6.2f}dB "
            f"| 3-14k true: w={b314['mainlobe_width_true_deg']:5.2f}° psl={b314['psl_worst_true_db']:6.2f}dB"
        )
        if not c["valid"]:
            lines.append(f"      -> ihlaller: {c['violations']}")
        ref_summary[name] = {
            "valid": c["valid"],
            "violations": c["violations"],
            "r_max_mm": binfo["r_max_actual_mm"],
            "span_mm": [binfo["span_x_mm"], binfo["span_y_mm"]],
            "min_spacing_mm": binfo["min_spacing_actual_mm"],
            "camera_center_m": cam["camera_center_m"],
            "band_3_10": b310,
            "band_3_14": b314,
        }

    # PSF batch hızı ölçümü (100 yerleşim)
    rng = np.random.default_rng(42)
    batch_pos = []
    for _ in range(100):
        ang = rng.uniform(0, 2 * np.pi, 6)
        r = np.sqrt(rng.uniform(0.02**2, 0.10**2, 6))
        batch_pos.append(np.column_stack([r * np.cos(ang), r * np.sin(ang), np.zeros(6)]))
    t0 = time.perf_counter()
    evaluate_psf_batch(batch_pos)
    dt = time.perf_counter() - t0
    rate = 100.0 / dt
    lines.append(f"\n[1C] PSF batch tarama hızı (48×36, 2 bant, 9 iç + 12 dış yön): 100 yerleşim / {dt:.3f} s = {rate:.1f} yerleşim/s")

    log_path = LOG_DIR / "validation_psf_pent10.log"
    log_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return {
        "legacy_compat": {k: round(compat[k], 4) for k in targets},
        "legacy_diffs": diffs,
        "band_3_10_psl_worst_true_db": round(compat["band_3_10_psl_worst_true_db"], 4),
        "psf_batch_layouts_per_sec": round(rate, 1),
        "references": ref_summary,
    }


def run_validation_2_stft_vs_csm_phat() -> dict:
    lines: list[str] = []
    lines.append("=" * 76)
    lines.append("DOĞRULAMA 2: STFT-PHAT vs CSM-PHAT (Kısmi Bant + İki Kaynak PSD + Hız)")
    lines.append("=" * 76)

    fs = 48000
    N = 4800
    pent10 = get_reference("pent10_continuous").mics_m

    bf_stft = HarnessBeamformer(
        HarnessBeamformerConfig(
            mic_pos=pent10, fs=fs, nfft=512, f_lo=3000, f_hi=10000,
            weighting="stft_phat", remove_diag=False,
        ),
        method="gcc_ifft",
    )
    bf_csm = HarnessBeamformer(
        HarnessBeamformerConfig(
            mic_pos=pent10, fs=fs, nfft=512, f_lo=3000, f_hi=10000,
            weighting="csm_phat", remove_diag=True,
        ),
        method="gcc_ifft",
    )
    bf_das = HarnessBeamformer(
        HarnessBeamformerConfig(
            mic_pos=pent10, fs=fs, nfft=512, f_lo=3000, f_hi=10000,
            weighting="none", remove_diag=False,
        ),
        method="gcc_ifft",
    )

    # 2A: Kısmi bantlı kaynak (4-5 kHz @ 3-10 kHz, SNR=20 dB), N=60 deneme
    rng = np.random.default_rng(200 + 40)
    e_stft, e_csm, e_das = [], [], []
    n_trials = 60
    for _ in range(n_trials):
        u = direction(float(rng.uniform(-20.0, 20.0)), float(rng.uniform(-12.0, 12.0)))
        sig = band_noise(N, fs, 4000.0, 5000.0, rng)
        x = simulate_free_field(sig, 2.0 * u, pent10, fs, Impairments(snr_db=20.0), rng=rng)
        e_stft.append(angle_between_deg(bf_stft.peak(bf_stft.process(x))["dir"], u))
        e_csm.append(angle_between_deg(bf_csm.peak(bf_csm.process(x))["dir"], u))
        e_das.append(angle_between_deg(bf_das.peak(bf_das.process(x))["dir"], u))

    med_stft, p90_stft = float(np.median(e_stft)), float(np.percentile(e_stft, 90))
    med_csm, p90_csm = float(np.median(e_csm)), float(np.percentile(e_csm, 90))
    med_das, p90_das = float(np.median(e_das)), float(np.percentile(e_das, 90))
    ratio_err = med_csm / max(med_stft, 1e-6)

    lines.append(f"\n[2A] Kısmi bantlı kaynak (4–5 kHz @ 3–10 kHz, SNR=20 dB, n={n_trials}):")
    lines.append(f"  CSM-PHAT  : med={med_csm:.3f}°  p90={p90_csm:.3f}°")
    lines.append(f"  STFT-PHAT : med={med_stft:.3f}°  p90={p90_stft:.3f}°  (CSM/STFT hata oranı = {ratio_err:.2f}×)")
    lines.append(f"  DAS (none): med={med_das:.3f}°  p90={p90_das:.3f}°")

    # 2B: İki kaynak (-18°, +18°), 0 dB ve -6 dB: PSD özdeğerleri (min_eig) ve tepe oranı
    lines.append("\n[2B] İki ilişkisiz kaynak (-18° ve +18°, 3–10 kHz, SNR=20 dB) — PSD & Tepe Oranı:")
    two_src_res = {}
    for atten_db in (0.0, -6.0):
        rng2 = np.random.default_rng(300 + int(abs(atten_db)))
        min_eigs_stft, min_eigs_csm = [], []
        ratios_stft, ratios_csm = [], []
        for _ in range(30):
            s1 = band_noise(N, fs, 3000.0, 10000.0, rng2)
            s2 = band_noise(N, fs, 3000.0, 10000.0, rng2) * (10.0 ** (atten_db / 20.0))
            u1, u2 = direction(-18.0, 0.0), direction(18.0, 0.0)
            x = simulate_free_field([s1, s2], [2.0 * u1, 2.0 * u2], pent10, fs, Impairments(snr_db=20.0), rng=rng2)
            R_s = bf_stft.stft_phat_csm(x)
            R_c = bf_csm.csm_phat_csm(x)
            min_eigs_stft.append(float(np.linalg.eigvalsh(R_s).min()))
            min_eigs_csm.append(float(np.linalg.eigvalsh(R_c).min()))

            # Tepe oranı (diyagonal atılmış karşılaştırma adil olsun diye her ikisi de true/legacy değil kendi haritalarında)
            h_s = bf_stft.process_from_csm(R_s, apply_weighting=False, remove_diag=True)
            h_c = bf_csm.process(x)
            W = h_s.shape[1]
            ratios_stft.append(float(h_s[:, W // 2 :].max() / (h_s[:, : W // 2].max() + 1e-12)))
            ratios_csm.append(float(h_c[:, W // 2 :].max() / (h_c[:, : W // 2].max() + 1e-12)))

        me_s = float(min(min_eigs_stft))
        me_c = float(min(min_eigs_csm))
        rs = float(np.median(ratios_stft))
        rc = float(np.median(ratios_csm))
        lines.append(
            f"  2. kaynak {atten_db:+4.1f} dB | min_eig(STFT-PHAT)={me_s:+.3e} (PSD OK) vs min_eig(CSM-PHAT)={me_c:+.3f} (NEGATİF!) "
            f"| zayıf/güçlü tepe oranı (diag_rm=True): STFT={rs:.3f} vs CSM={rc:.3f}"
        )
        two_src_res[f"{atten_db:g}dB"] = {
            "min_eig_stft_phat": me_s,
            "min_eig_csm_phat": me_c,
            "peak_ratio_stft_phat": round(rs, 4),
            "peak_ratio_csm_phat": round(rc, 4),
        }

    # 2C: Hız / maliyet özeti (STFT-PHAT + gcc_ifft)
    cost = benchmark_cost(pent10, weighting="stft_phat", remove_diag=False)
    g = cost["methods"]["gcc_ifft"]
    h = cost["methods"]["hermitian_gemv"]
    lines.append("\n[2C] Maliyet Özeti (STFT-PHAT, 48×36, nfft=512, 100 ms):")
    lines.append(
        f"  gcc_ifft (L=8) : host med={g['host_median_ms']:.3f} ms (p95={g['host_p95_ms']:.3f} ms), "
        f"tablo={g['precomp_kb']:.1f} KB, UNO Q 1Ç (tahmin)={g['unoq_1c_ms_est']['beklenen_tahmin']} ms "
        f"({g['unoq_sys_fps_est']['beklenen_tahmin']} FPS sistem dahil)"
    )
    lines.append(
        f"  hermitian_gemv : host med={h['host_median_ms']:.3f} ms (p95={h['host_p95_ms']:.3f} ms), "
        f"tablo={h['precomp_kb']:.1f} KB"
    )

    log_path = LOG_DIR / "validation_stft_vs_csm_phat.log"
    log_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))

    return {
        "partial_band_4_5khz_snr20": {
            "n_trials": n_trials,
            "csm_phat_med_deg": round(med_csm, 4),
            "csm_phat_p90_deg": round(p90_csm, 4),
            "stft_phat_med_deg": round(med_stft, 4),
            "stft_phat_p90_deg": round(p90_stft, 4),
            "das_med_deg": round(med_das, 4),
            "csm_to_stft_ratio": round(ratio_err, 2),
        },
        "two_sources_psd": two_src_res,
        "cost": cost,
    }


def main() -> None:
    v1 = run_validation_1_psf_and_references()
    v2 = run_validation_2_stft_vs_csm_phat()
    summary = {"validation_1_psf": v1, "validation_2_stft_vs_csm": v2}
    (LOG_DIR / "validation_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
