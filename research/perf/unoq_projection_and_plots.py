"""UNO Q (Qualcomm QRB2210) performans tahmin modeli ve grafik üretici.

Girdiler:
    research/perf/logs/baseline_results.json
    research/perf/logs/compare_results.json

Çıktılar:
    research/perf/logs/unoq_projection.json
    research/perf/logs/unoq_projection.md
    research/perf/perf_baseline_profile.png
    research/perf/perf_speedup.png
    research/perf/perf_unoq_projection.png

Kullanım:
    .venv/bin/python research/perf/unoq_projection_and_plots.py [--quick]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

PERF_DIR = Path(__file__).resolve().parent
LOG_DIR = PERF_DIR / "logs"

# QRB2210 (4x Cortex-A53 @ 2.0 GHz, 512 KB L2, 2x16-bit LPDDR4X-1804)
# Olcekleme katsayilari: tek cekirdek Ryzen 5 7500F (Zen 4 @ ~5.0 GHz, AVX-512, 32 MB L3) -> tek cekirdek Cortex-A53 @ 2.0 GHz
# Kaynak dayanaklari:
# - PassMark Single-Thread: 3822 / 580 ~= 6.6x (skaler tamsayi/karisik)
# - PassMark FP / cekirdek: (46803/6) / (1857/4) ~= 16.8x
# - Geekbench 6 Single-Core: ~2775 / ~160 ~= 17.3x
# - OpenBLAS SGEMM 1-cekirdek: 116 GFLOPS (olculen) vs ~2.4 GFLOPS (Cortex-A53 @ 2.0 GHz vekil) ~= 48x tepe FP
# - Bellek bant genisligi (512 KB L2 tasmasi): Ryzen L3 ~104 GB/s vs QRB2210 LPDDR4X tek cekirdek ~4.5 GB/s (2.8-7.0 GB/s)
SCALE = {
    # (iyimser, beklenen, kotumser) tek cekirdek yavaslama carpani (Ryzen 1-thread -> UNO Q 1-thread)
    "orig": (12.0, 18.0, 28.0),           # buyuk kompleks einsum + 6-22 MB ara dizi L2 tasmasi
    "blas_complex": (12.0, 18.0, 28.0),   # 12-43 MB kompleks A + batched CGEMM
    "stft_csm": (10.0, 14.0, 20.0),       # float32 PocketFFT + kucuk cift CSM (L1/L2 ici)
    "gcc_eval": (10.0, 15.0, 22.0),       # 15x irfft + L1/L2 ici 4-noktali kubik toplama
}
# hermitian_gemv icin bellek-bant-genisligi (LPDDR4X) tabanli hibrit model:
# Tek cekirdek etkin LPDDR4X akis bant genisligi (GB/s): (iyimser, beklenen, kotumser)
LPDDR4X_BW_GBS = (7.0, 4.5, 2.8)
# Tek cekirdek etkin NEON SGEMV (GFLOPS): (iyimser, beklenen, kotumser)
A53_SGEMV_GFLOPS = (3.0, 2.0, 1.2)
# Sistem yuku: USB kamera (MJPEG) + web paneli + ses girisi icin 100 ms kare butcesinden dusulen pay (ms)
SYS_OVERHEAD_MS = {"iyimser": 20.0, "beklenen": 35.0, "kotumser": 50.0}


def estimate_unoq(row_1t: dict, prof_stft_csm_ms: float) -> dict:
    """Tek cekirdek host olcumunden UNO Q QRB2210 (1 cekirdek) ms/kare tahmini."""
    variant = row_1t["variant"]
    host_ms = row_1t["median_ms"]
    G = row_1t["G"]
    F = row_1t["F"]
    P_pairs = 15  # 6 mikrofon ust ucgen cift sayisi

    if variant in ("orig", "blas_complex"):
        opt, exp, pess = (host_ms * s for s in SCALE[variant])
        basis = "Ryzen 1T -> A53 1T kompleks einsum/CGEMM + L2 tasma olceklemesi (12x/18x/28x)"
    elif variant == "hermitian_gemv":
        # STFT+CSM+PHAT kismi + bellek/hesaplama roofline SGEMV (W: G x 2*P*F float32)
        w_bytes = G * (2 * P_pairs * F) * 4
        flops = 2.0 * G * (2 * P_pairs * F)
        vals = []
        for idx in range(3):
            t_front = prof_stft_csm_ms * SCALE["stft_csm"][idx]
            t_mem = (w_bytes / (LPDDR4X_BW_GBS[idx] * 1e9)) * 1e3
            t_comp = (flops / (A53_SGEMV_GFLOPS[idx] * 1e9)) * 1e3
            # Roofline: max(mem, comp) + kucuk Python/kopya ek yuku
            t_gemv = max(t_mem, t_comp) + 0.35 * min(t_mem, t_comp)
            vals.append(t_front + t_gemv)
        opt, exp, pess = vals
        basis = f"Hibrit roofline: STFT+CSM (10-20x) + SGEMV {w_bytes/1e6:.1f} MB @ LPDDR4X 2.8-7.0 GB/s"
    elif variant == "gcc_ifft_L8":
        t_eval_host = max(host_ms - prof_stft_csm_ms, 0.05)
        vals = [
            prof_stft_csm_ms * SCALE["stft_csm"][i] + t_eval_host * SCALE["gcc_eval"][i]
            for i in range(3)
        ]
        opt, exp, pess = vals
        basis = "L2-ici islem: STFT+CSM (10-20x) + 15x irfft + kubik interpolasyon (10-22x)"
    else:
        opt, exp, pess = (host_ms * s for s in (10.0, 15.0, 22.0))
        basis = "Genel A53 1T olceklemesi"

    # Cok cekirdek (2-3 aktif is parcacigi, kamera+web 1 cekirdegi kullanirken) kaba iyilestirme carpani:
    # Not: Bellek/Python sinirli islerde 4 cekirdekte bile <2x hizlanma beklenir; asil guvenli deger 1-cekirdek tahminidir.
    return {
        "grid": row_1t["grid"],
        "nfft": row_1t["nfft"],
        "F": F,
        "frame_ms": row_1t["frame_ms"],
        "variant": variant,
        "host_1t_ms": round(host_ms, 3),
        "precomp_kb": row_1t["precomp_kb"],
        "unoq_1c_ms": {
            "iyimser": round(opt, 1),
            "beklenen": round(exp, 1),
            "kotumser": round(pess, 1),
        },
        "unoq_1c_fps_raw": {
            "iyimser": round(1000.0 / opt, 1),
            "beklenen": round(1000.0 / exp, 1),
            "kotumser": round(1000.0 / pess, 1),
        },
        "unoq_sys_fps_est": {
            "iyimser": round(1000.0 / (opt + SYS_OVERHEAD_MS["iyimser"]), 1),
            "beklenen": round(1000.0 / (exp + SYS_OVERHEAD_MS["beklenen"]), 1),
            "kotumser": round(1000.0 / (pess + SYS_OVERHEAD_MS["kotumser"]), 1),
        },
        "meets_10fps_expected_with_sys": (exp + SYS_OVERHEAD_MS["beklenen"]) <= 100.0,
        "meets_10fps_pessimistic_with_sys": (pess + SYS_OVERHEAD_MS["kotumser"]) <= 100.0,
        "basis": basis,
    }


def make_plots(baseline_data: dict, compare_data: dict, projections: list[dict]) -> None:
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3})

    # 1) Baseline sureleri ve adim kirilimi (1_thread, 100 ms)
    b1 = [r for r in baseline_data["results"][0]["rows"] if r["frame_ms"] == 100]
    grids = ["32x24", "48x36", "64x48"]
    nffts = [256, 512, 1024]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    x = np.arange(len(grids))
    w = 0.25
    colors = ["#4C78A8", "#F58518", "#E45756"]
    for i, nf in enumerate(nffts):
        vals = [next(r["median_ms"] for r in b1 if r["grid"] == g and r["nfft"] == nf) for g in grids]
        bars = ax1.bar(x + (i - 1) * w, vals, width=w, label=f"nfft={nf}", color=colors[i])
        for bar, v in zip(bars, vals):
            ax1.text(bar.get_x() + bar.get_width() / 2, v + 0.4, f"{v:.1f}", ha="center", va="bottom", fontsize=7.5)
    ax1.set_xticks(x)
    ax1.set_xticklabels(["32×24\n(768)", "48×36\n(1728)", "64×48\n(3072)"])
    ax1.set_ylabel("Medyan süre (ms / kare)")
    ax1.set_title("Orijinal Beamformer.process (100 ms, 1 thread)")
    ax1.legend()

    # Adim profili (nfft=512, 100 ms)
    b512 = [r for r in b1 if r["nfft"] == 512]
    stft = np.array([r["prof_stft_ms"] for r in b512])
    csm = np.array([r["prof_csm_ms"] for r in b512])
    phat = np.array([r["prof_phat_ms"] for r in b512])
    bf = np.array([r["prof_bf_ms"] for r in b512])
    ax2.bar(grids, stft, label="STFT/FFT", color="#54A24B")
    ax2.bar(grids, csm, bottom=stft, label="CSM", color="#72B7B2")
    ax2.bar(grids, phat, bottom=stft + csm, label="PHAT+diag", color="#EECA3B")
    ax2.bar(grids, bf, bottom=stft + csm + phat, label="Beamforming einsum", color="#E45756")
    for idx, (s, c, p, b) in enumerate(zip(stft, csm, phat, bf)):
        tot = s + c + p + b
        ax2.text(idx, tot + 0.25, f"BF: {100*b/tot:.1f}%", ha="center", fontsize=8, fontweight="bold")
    ax2.set_ylabel("Medyan adım süresi (ms)")
    ax2.set_title("Adım Bazlı Profil (nfft=512, 100 ms, 1 thread)")
    ax2.legend()
    fig.suptitle("Mevcut acam.Beamformer Performans Analizi (Ryzen 5 7500F, beşgen r=10 cm, 3–10 kHz)", fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(PERF_DIR / "perf_baseline_profile.png", dpi=130)
    plt.close(fig)

    # 2) Optimizasyon karsilastirmasi (1_thread, 100 ms)
    c1 = [r for r in compare_data["results"][0]["rows"] if r["frame_ms"] == 100]
    sel_cfgs = [("32x24", 512), ("48x36", 512), ("64x48", 512), ("48x36", 1024), ("64x48", 1024)]
    cfg_labels = [f"{g}\nnfft={nf}" for g, nf in sel_cfgs]
    methods = ["orig", "blas_complex", "hermitian_gemv", "gcc_ifft_L8"]
    m_labels = ["Orijinal (acam)", "BLAS Complex", "Hermitian SGEMV", "GCC-IFFT (L=8)"]
    m_colors = ["#E45756", "#F58518", "#4C78A8", "#54A24B"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.5))
    x = np.arange(len(sel_cfgs))
    w = 0.20
    for i, (m, ml, col) in enumerate(zip(methods, m_labels, m_colors)):
        vals = [next(r["median_ms"] for r in c1 if r["grid"] == g and r["nfft"] == nf and r["variant"] == m) for g, nf in sel_cfgs]
        ax1.bar(x + (i - 1.5) * w, vals, width=w, label=ml, color=col)
    ax1.set_yscale("log")
    ax1.set_xticks(x)
    ax1.set_xticklabels(cfg_labels)
    ax1.set_ylabel("Medyan süre (ms, log ölçek)")
    ax1.set_title("Süre Karşılaştırması (100 ms, 1 thread)")
    ax1.legend(fontsize=8)

    # Bellek vs Hizlanma (referans + buyuk izgaralar)
    for i, (m, ml, col) in enumerate(zip(methods[1:], m_labels[1:], m_colors[1:])):
        sp = [next(r["speedup"] for r in c1 if r["grid"] == g and r["nfft"] == nf and r["variant"] == m) for g, nf in sel_cfgs]
        bars = ax2.bar(x + (i - 1) * 0.26, sp, width=0.26, label=ml, color=col)
        for bar, v in zip(bars, sp):
            ax2.text(bar.get_x() + bar.get_width() / 2, v + 0.8, f"{v:.1f}×", ha="center", va="bottom", fontsize=7.2)
    ax2.set_xticks(x)
    ax2.set_xticklabels(cfg_labels)
    ax2.set_ylabel("Hızlanma (Orijinale göre ×)")
    ax2.set_title("Hızlanma Çarpanı (100 ms, 1 thread)")
    ax2.legend(fontsize=8)
    fig.suptitle("FastBeamformer Optimizasyon Karşılaştırması (Bağıl Hata ≤ 3,5×10⁻⁶)", fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(PERF_DIR / "perf_speedup.png", dpi=130)
    plt.close(fig)

    # 3) UNO Q (QRB2210) Tahmin Grafigi
    key_cfgs = [("32x24", 512), ("48x36", 512), ("64x48", 512), ("48x36", 1024), ("64x48", 1024)]
    fig, ax = plt.subplots(figsize=(10.5, 4.8))
    x = np.arange(len(key_cfgs))
    w = 0.25
    plot_vars = [("orig", "Orijinal (acam)", "#E45756"), ("hermitian_gemv", "Hermitian SGEMV", "#4C78A8"), ("gcc_ifft_L8", "GCC-IFFT (L=8)", "#54A24B")]
    for i, (vname, vlabel, col) in enumerate(plot_vars):
        exps, err_lo, err_hi = [], [], []
        for g, nf in key_cfgs:
            p = next(r for r in projections if r["grid"] == g and r["nfft"] == nf and r["frame_ms"] == 100 and r["variant"] == vname)
            e = p["unoq_1c_ms"]["beklenen"]
            exps.append(e)
            err_lo.append(e - p["unoq_1c_ms"]["iyimser"])
            err_hi.append(p["unoq_1c_ms"]["kotumser"] - e)
        bars = ax.bar(x + (i - 1) * w, exps, width=w, yerr=[err_lo, err_hi], capsize=3, label=vlabel, color=col, alpha=0.9)
        for bar, e in zip(bars, exps):
            ax.text(bar.get_x() + bar.get_width() / 2, e * 1.12, f"{e:.0f}" if e >= 10 else f"{e:.1f}", ha="center", va="bottom", fontsize=7.5)
    ax.axhline(100.0, color="black", ls="--", lw=1.4, label="10 FPS toplam kare bütçesi (100 ms)")
    ax.axhline(65.0, color="#B279A2", ls=":", lw=1.5, label="Kamera+Web (35 ms) sonrası beamforming bütçesi (65 ms)")
    ax.set_yscale("log")
    ax.set_ylim(1.0, 1200.0)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{g}\nnfft={nf}" for g, nf in key_cfgs])
    ax.set_ylabel("Tahmini UNO Q süresi (ms / kare, log ölçek)")
    ax.set_title("Arduino UNO Q (QRB2210, Cortex-A53 @ 2,0 GHz, 1 çekirdek) Süre Tahmini [TAHMİN — İyimser / Beklenen / Kötümser]")
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(PERF_DIR / "perf_unoq_projection.png", dpi=130)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.parse_args()

    baseline_data = json.loads((LOG_DIR / "baseline_results.json").read_text(encoding="utf-8"))
    compare_data = json.loads((LOG_DIR / "compare_results.json").read_text(encoding="utf-8"))

    # Referans STFT+CSM suresi (1_thread, 100 ms, nfft=512: ~0.125 ms; 50 ms: ~0.075 ms)
    c1_rows = compare_data["results"][0]["rows"]
    # Orijinal sureler icin baseline'daki yuksuz/temiz 1_thread 100 ms verisini kullan (50 ms/100 ms karsilastirmasi icin compare ile tutarli)
    base_1t_map = {
        (r["grid"], r["nfft"], r["frame_ms"]): r["median_ms"]
        for r in baseline_data["results"][0]["rows"]
    }

    projections = []
    for r in c1_rows:
        if r["frame_ms"] != 100 or r["variant"] not in ("orig", "blas_complex", "hermitian_gemv", "gcc_ifft_L8"):
            continue
        r_use = dict(r)
        if r["variant"] == "orig":
            # Iki olcumden daha temiz (dusuk) yuksuz medyani al ki UNO Q tahmini orijinale karsi haksiz sismis olmasin
            key = (r["grid"], r["nfft"], r["frame_ms"])
            if key in base_1t_map:
                r_use["median_ms"] = min(r["median_ms"], base_1t_map[key])
        # nfft'e gore front-end (STFT + cift CSM + PHAT) suresi (100 ms icin ~0.125 ms)
        prof_front = 0.125 * (1.0 if r["nfft"] == 512 else (0.95 if r["nfft"] == 256 else 1.15))
        projections.append(estimate_unoq(r_use, prof_front))

    out_json = LOG_DIR / "unoq_projection.json"
    out_md = LOG_DIR / "unoq_projection.md"
    out_json.write_text(json.dumps({
        "note": "TAHMİN — Fiziksel Arduino UNO Q üzerinde doğrudan ölçülmemiştir; QRB2210 (4× Cortex-A53 @ 2.0 GHz, 512 KB L2, LPDDR4X) vekil benchmark + roofline modelidir.",
        "system_overhead_ms": SYS_OVERHEAD_MS,
        "projections": projections,
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    lines = [
        "# Arduino UNO Q (QRB2210) Performans Tahmin Tablosu [TAHMİN]",
        "",
        "- **Hedef donanım:** Qualcomm Dragonwing QRB2210 — 4× Arm Cortex-A53 @ 2,0 GHz, 512 KB L2, 2/4 GB LPDDR4X (2×16-bit @ 1804 MHz), Debian Linux.",
        "- **Sistem yükü varsayımı (USB kamera + MJPEG + web paneli + ses alımı):** İyimser `20 ms`, Beklenen `35 ms`, Kötümser `50 ms` / kare.",
        "- **10 FPS bütçesi:** Toplam `100 ms/kare` (sistem yükü sonrası beamforming bütçesi: beklenen `65 ms`, kötümser `50 ms`).",
        "",
        "| Izgara | nfft (F) | Yöntem | Ryzen 1T (ms) | UNO Q 1Ç İyimser / Beklenen / Kötümser (ms) | Ham FPS (İyi/Bek/Kötü) | Sistem Dahil FPS (İyi/Bek/Kötü) | 10 FPS (Beklenen / Kötümser) |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for p in projections:
        u = p["unoq_1c_ms"]
        fr = p["unoq_1c_fps_raw"]
        fs = p["unoq_sys_fps_est"]
        ok_b = "EVET" if p["meets_10fps_expected_with_sys"] else "HAYIR"
        ok_k = "EVET" if p["meets_10fps_pessimistic_with_sys"] else "HAYIR"
        lines.append(
            f"| {p['grid']} | {p['nfft']} ({p['F']}) | `{p['variant']}` | {p['host_1t_ms']:.3f} "
            f"| {u['iyimser']} / **{u['beklenen']}** / {u['kotumser']} "
            f"| {fr['iyimser']} / {fr['beklenen']} / {fr['kotumser']} "
            f"| {fs['iyimser']} / **{fs['beklenen']}** / {fs['kotumser']} "
            f"| {ok_b} / {ok_k} |"
        )
    out_md.write_text("\n".join(lines), encoding="utf-8")

    make_plots(baseline_data, compare_data, projections)
    print(f"Kaydedildi: {out_json}, {out_md} ve 3 PNG grafik.")


if __name__ == "__main__":
    main()
