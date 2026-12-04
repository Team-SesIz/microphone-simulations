"""Log dosyalarından (research/sim-gaps/logs/*.json) Türkçe PNG grafikleri üretir.

Çalıştırma:
    MPLCONFIGDIR=/tmp/mpl .venv/bin/python research/sim-gaps/make_plots.py [--quick]

Çıktılar (her biri < 5 MB):
    research/sim-gaps/rt60_sensitivity.png
    research/sim-gaps/camera_parallax.png
    research/sim-gaps/diffuse_colored_noise.png
    research/sim-gaps/c4_c5_distributions.png
    research/sim-gaps/c11_band_spot_comparison.png
    research/sim-gaps/unmodeled_quant_moving_fs.png
    research/sim-gaps/claims_c3_c6_c8_summary.png
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_acam")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import (
    LOG_DIR,
    OUT_DIR,
    GridConfig,
    Impairments,
    band_noise,
    direction,
    load_all_geometries,
    make_bf,
    simulate_room,
    to_display,
)

plt.rcParams.update({
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "legend.fontsize": 8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "axes.grid": True,
    "grid.alpha": 0.3,
})

GEOM_LABELS = {
    "pent10": "Beşgen+merkez r=10 (20 cm)",
    "opt_r12_w110": "Optimize R≤12 (24 cm)",
    "tri8": "Üçgen+merkez r=8 (4 mik)",
    "pent12": "Beşgen+merkez r=12",
    "circle10": "Daire r=10",
    "pent15_ap28": "Beşgen r=15 (28,5 cm)",
    "pent20_ap38": "Beşgen r=20 (38,0 cm)",
}


def load_json(name: str) -> dict:
    return json.loads((LOG_DIR / name).read_text(encoding="utf-8"))


def plot_rt60(d_defg: dict, dpi: int):
    rows = d_defg["exp_1e_rt60"]
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
    styles = {
        ("pent10", "phat", "std_6x5x3"): ("-o", "#1f77b4", "pent10 PHAT (6×5×3 m)"),
        ("opt_r12_w110", "phat", "std_6x5x3"): ("-s", "#d62728", "opt R≤12 PHAT (6×5×3 m)"),
        ("pent10", "none", "std_6x5x3"): ("--o", "#1f77b4", "pent10 ağırlıksız (6×5×3 m)"),
        ("opt_r12_w110", "none", "std_6x5x3"): ("--s", "#d62728", "opt R≤12 ağırlıksız (6×5×3 m)"),
        ("pent10", "phat", "hall_12x10x5"): (":^", "#2ca02c", "pent10 PHAT (12×10×5 m hol)"),
        ("opt_r12_w110", "phat", "hall_12x10x5"): (":v", "#ff7f0e", "opt R≤12 PHAT (12×10×5 m hol)"),
    }
    for (g, w, rm), (ls, col, lbl) in styles.items():
        sub = sorted([r for r in rows if r["geometry"] == g and r["weighting"] == w and r["room"] == rm],
                     key=lambda r: r["rt60_s"])
        if not sub:
            continue
        xs = [r["rt60_s"] for r in sub]
        meds = [r["error"]["median"] for r in sub]
        lo = [r["error"]["median"] - r["error"]["median_ci95"][0] for r in sub]
        hi = [r["error"]["median_ci95"][1] - r["error"]["median"] for r in sub]
        axes[0].errorbar(xs, meds, yerr=[lo, hi], fmt=ls, color=col, capsize=3, label=lbl, lw=1.6, ms=5)
        psls = [r["psl_med_db"] for r in sub]
        axes[1].plot(xs, psls, ls, color=col, label=lbl, lw=1.6, ms=5)

    axes[0].set_xlabel("Yankı süresi RT60 (s)")
    axes[0].set_ylabel("Medyan açı hatası (°) [%95 GA]")
    axes[0].set_title("Yankı Süresine Göre Konum Hatası")
    axes[0].legend(loc="upper left", fontsize=7.5)

    axes[1].set_xlabel("Yankı süresi RT60 (s)")
    axes[1].set_ylabel("Medyan en yüksek yan lob — PSL (dB)")
    axes[1].set_title("Yankı Süresine Göre Harita Kontrastı (>5° Hata: %0)")
    axes[1].legend(loc="lower right", fontsize=7.5)

    fig.suptitle("Yankı Süresi (RT60) Duyarlılık Analizi — 3–10 kHz, 2 m, SNR 20 dB", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(OUT_DIR / "rt60_sensitivity.png", dpi=dpi)
    plt.close(fig)


def plot_parallax(d_defg: dict, dpi: int):
    ana = d_defg["exp_1f_parallax"]["analytical"]
    sim = d_defg["exp_1f_parallax"]["simulated"]
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))

    d_dense = np.linspace(0.45, 5.2, 200)
    for h_cm, col in ((3.0, "#1f77b4"), (5.0, "#d62728")):
        h_m = h_cm / 100.0
        ang_dense = np.degrees(np.arctan2(h_m, d_dense))
        cal2_dense = np.abs(ang_dense - np.degrees(np.arctan2(h_m, 2.0)))
        axes[0].plot(d_dense, ang_dense, "-", color=col, lw=1.8, label=f"Analitik: {int(h_cm)} cm ofset")
        axes[0].plot(d_dense, cal2_dense, "--", color=col, lw=1.3, alpha=0.8, label=f"Sabit 2 m kalib. sonrası ({int(h_cm)} cm)")

        # Simülasyon noktaları (pent10, up_Xcm)
        oname = f"up_{int(h_cm)}cm"
        sub = sorted([r for r in sim if r["geometry"] == "pent10" and r["offset_name"] == oname],
                     key=lambda r: r["distance_m"])
        axes[0].scatter([r["distance_m"] for r in sub], [r["fov_ff_err"]["median"] for r in sub],
                        color=col, marker="o", s=36, zorder=5, label=f"Simülasyon FOV med. ({int(h_cm)} cm)")
        axes[0].scatter([r["distance_m"] for r in sub], [r["fov_after_fixed_2m_cal_err"]["median"] for r in sub],
                        color=col, marker="x", s=40, zorder=5)

        # Sağ grafik: % VFOV (45°) ve piksel (480 px yükseklikte)
        vfov_pct = 100.0 * (h_m / d_dense) / (2.0 * np.tan(np.radians(45.0) / 2.0))
        axes[1].plot(d_dense, vfov_pct, "-", color=col, lw=1.8, label=f"{int(h_cm)} cm dikey ofset (% VFOV)")
        sub_ana = [r for r in ana if r["offset_name"] == oname]
        for r in sub_ana:
            axes[1].annotate(f"{r['px_shift_640x480']:.0f} px", (r["distance_m"], r["fov_pct_pinhole"]),
                             textcoords="offset points", xytext=(4, 4), fontsize=7.5, color=col)

    axes[0].axhline(5.5, color="#555555", ls=":", lw=1.2, label="Yarım hüzme genişliği (~5,5°)")
    axes[0].set_xlabel("Kaynak mesafesi d (m)")
    axes[0].set_ylabel("Bindirme açı hatası (°)")
    axes[0].set_title("Analitik vs Simülasyon Paralaks Hatası")
    axes[0].legend(fontsize=7.2, loc="upper right")

    axes[1].set_xlabel("Kaynak mesafesi d (m)")
    axes[1].set_ylabel("Dikey FOV yüzdesi (% VFOV, 45°)")
    axes[1].set_title("Görüntü Bindirme Kayması (% VFOV ve 640×480 piksel)")
    axes[1].legend(fontsize=8, loc="upper right")

    fig.suptitle("Kamera–Mikrofon Dizisi Paralaks Analizi (Kamera Merkezden 3 cm / 5 cm Yukarıda)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(OUT_DIR / "camera_parallax.png", dpi=dpi)
    plt.close(fig)


def plot_diffuse_noise(d_defg: dict, dpi: int):
    rows = [r for r in d_defg["exp_1g_noise"] if r["snr_mode"] == "inband_3_10k"]
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.5))
    nstyles = {
        "white_sensor": ("-o", "#1f77b4", "Beyaz sensör (bağımsız)"),
        "diffuse_white": ("-s", "#d62728", "Yayılı beyaz (izotropik)"),
        "uncorr_pink": ("--^", "#2ca02c", "Pembe 1/f (bağımsız)"),
        "diffuse_pink": ("-v", "#9467bd", "Yayılı pembe (1/f)"),
        "diffuse_fan": ("-D", "#ff7f0e", "Yayılı fan/fabrika"),
    }
    for nt, (ls, col, lbl) in nstyles.items():
        sub = sorted([r for r in rows if r["geometry"] == "pent10" and r["noise_type"] == nt and r["weighting"] == "phat"],
                     key=lambda r: r["target_snr_db"])
        xs = [r["target_snr_db"] for r in sub]
        meds = [r["error"]["median"] for r in sub]
        lo = [r["error"]["median"] - r["error"]["median_ci95"][0] for r in sub]
        hi = [r["error"]["median_ci95"][1] - r["error"]["median"] for r in sub]
        axes[0].errorbar(xs, meds, yerr=[lo, hi], fmt=ls, color=col, capsize=3, lw=1.6, ms=5, label=lbl)

    axes[0].set_xlabel("Bant içi (3–10 kHz) SNR (dB)")
    axes[0].set_ylabel("Medyan açı hatası (°) [%95 GA]")
    axes[0].set_title("pent10 (PHAT): Gürültü Türüne Göre Konum Hatası")
    axes[0].invert_xaxis()
    axes[0].legend(fontsize=7.8, loc="upper left")

    # Sağ panel: PHAT vs Ağırlıksız, pent10 vs opt_r12_w110, beyaz vs yayılı fan (>5° hata oranı)
    comp_cfg = [
        ("pent10", "white_sensor", "phat", "-o", "#1f77b4", "pent10 beyaz PHAT"),
        ("pent10", "diffuse_fan", "phat", "-D", "#ff7f0e", "pent10 yayılı fan PHAT"),
        ("pent10", "diffuse_fan", "none", "--D", "#ff7f0e", "pent10 yayılı fan ağırlıksız"),
        ("opt_r12_w110", "diffuse_fan", "phat", "-s", "#d62728", "opt R≤12 yayılı fan PHAT"),
        ("opt_r12_w110", "diffuse_fan", "none", "--s", "#d62728", "opt R≤12 yayılı fan ağırlıksız"),
    ]
    for g, nt, w, ls, col, lbl in comp_cfg:
        sub = sorted([r for r in rows if r["geometry"] == g and r["noise_type"] == nt and r["weighting"] == w],
                     key=lambda r: r["target_snr_db"])
        xs = [r["target_snr_db"] for r in sub]
        fails = [100.0 * r["error"]["fail_gt5_rate"] for r in sub]
        axes[1].plot(xs, fails, ls, color=col, lw=1.6, ms=5, label=lbl)
    axes[1].set_xlabel("Bant içi (3–10 kHz) SNR (dB)")
    axes[1].set_ylabel("> 5° hata oranı (%)")
    axes[1].set_title("Yayılı Fan Gürültüsünde PHAT vs Ağırlıksız")
    axes[1].invert_xaxis()
    axes[1].legend(fontsize=7.6, loc="upper left")

    fig.suptitle("Yayılı (Diffuse) ve Renkli Arka Plan Gürültüsü Duyarlılığı — Yankılı Oda RT60=0,4 s", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(OUT_DIR / "diffuse_colored_noise.png", dpi=dpi)
    plt.close(fig)


def plot_c4_c5(d_claims: dict, dpi: int):
    c4 = d_claims["C4"]
    c5 = d_claims["C5"]
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))

    # Sol: C4 dağılımları (serbest alan, k=1)
    c4_items = [
        ("pent10", "ch1", "pent10\n1 kan. (ch1)"),
        ("pent10", "random_ch", "pent10\n1 kan. (rast.)"),
        ("pent10", "pair_1_2", "pent10\nI2S çifti"),
        ("opt_r12_w110", "ch1", "opt R≤12\n1 kan. (ch1)"),
        ("opt_r12_w110", "pair_1_2", "opt R≤12\nI2S çifti"),
        ("tri8", "ch1", "tri8 (4m)\n1 kan. (ch1)"),
        ("tri8", "pair_1_2", "tri8 (4m)\nI2S çifti"),
    ]
    c4_data, c4_labels = [], []
    for g, m, lbl in c4_items:
        match = [r for r in c4 if r["geometry"] == g and r["mode"] == m and r["k_samples"] == 1 and r["env"] == "free"]
        if match:
            c4_data.append(match[0]["raw_sample"])
            c4_labels.append(lbl)
    bp = axes[0].boxplot(c4_data, tick_labels=c4_labels, patch_artist=True, showfliers=False,
                         medianprops={"color": "black", "lw": 1.8})
    cols = ["#4c78a8", "#72b7b2", "#f58518", "#e45756", "#b279a2", "#54a24b", "#9d755d"]
    for patch, col in zip(bp["boxes"], cols):
        patch.set_facecolor(col)
        patch.set_alpha(0.75)
    axes[0].axhline(1.6, color="#1f77b4", ls="--", lw=1.1, label="İddia: 6 mik 1 kan. = 1,6°")
    axes[0].axhline(2.7, color="#ff7f0e", ls="--", lw=1.1, label="İddia: 6 mik I2S çifti = 2,7°")
    axes[0].axhline(3.4, color="#2ca02c", ls="--", lw=1.1, label="İddia: 4 mik 1 kan. = 3,4°")
    axes[0].set_ylabel("Açı hatası (°)")
    axes[0].set_title("C4: 1 Örnek (20,8 µs) Senkron Kayması Dağılımları")
    axes[0].legend(fontsize=7.3, loc="upper left")

    # Sağ: C5 dağılımları (serbest alan)
    c5_items = [
        ("pent10", "pos_2d_mm", 5.0, "phat", "pent10\n5 mm 2B"),
        ("pent10", "pos_3d_mm", 5.0, "phat", "pent10\n5 mm 3B"),
        ("opt_r12_w110", "pos_2d_mm", 5.0, "phat", "opt R≤12\n5 mm 2B"),
        ("tri8", "pos_2d_mm", 5.0, "phat", "tri8 (4m)\n5 mm 2B"),
        ("pent10", "gain_db", 3.0, "phat", "pent10\n±3 dB PHAT"),
        ("pent10", "gain_db", 3.0, "none", "pent10\n±3 dB ağr.yok"),
    ]
    c5_data, c5_labels = [], []
    for g, k, v, w, lbl in c5_items:
        match = [r for r in c5 if r["geometry"] == g and r["kind"] == k and r["value"] == v and r["weighting"] == w and r["env"] == "free"]
        if match:
            c5_data.append(match[0]["raw_sample"])
            c5_labels.append(lbl)
    bp2 = axes[1].boxplot(c5_data, tick_labels=c5_labels, patch_artist=True, showfliers=False,
                          medianprops={"color": "black", "lw": 1.8})
    cols2 = ["#4c78a8", "#72b7b2", "#e45756", "#54a24b", "#f58518", "#b279a2"]
    for patch, col in zip(bp2["boxes"], cols2):
        patch.set_facecolor(col)
        patch.set_alpha(0.75)
    axes[1].axhline(0.3, color="#1f77b4", ls="--", lw=1.1, label="İddia: 5 mm montaj ≈ 0,3°")
    axes[1].set_ylabel("Açı hatası (°)")
    axes[1].set_title("C5: 5 mm Montaj ve ±3 dB Kazanç Farkı Dağılımları")
    axes[1].legend(fontsize=7.8, loc="upper right")

    fig.suptitle("C4 ve C5 İddialarının Çoklu Tohum Doğrulaması (Serbest Alan, 3–10 kHz, 48 kHz)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(OUT_DIR / "c4_c5_distributions.png", dpi=dpi)
    plt.close(fig)


def plot_c11(d_claims: dict, dpi: int):
    rows = [r for r in d_claims["C11"] if r["weighting"] == "phat" and r["env"] == "room"]
    geoms = load_all_geometries()
    grid = GridConfig()
    ext = [-grid.hfov_deg / 2, grid.hfov_deg / 2, -grid.vfov_deg / 2, grid.vfov_deg / 2]

    fig = plt.figure(figsize=(11.5, 6.8))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1.0], hspace=0.35, wspace=0.25)

    # Üst sıra: aynı sahnede (0°, 0°), 2 m, RT60=0.4 s örnek ısı haritaları (pent10 500-4000 vs 3-10k + tri8 500-4000)
    rng = np.random.default_rng(42)
    s_lo = band_noise(4800, 48000, 500.0, 4000.0, rng)
    s_hi = band_noise(4800, 48000, 3000.0, 10000.0, rng)
    examples = [
        ("tri8", "500–4000 Hz", (500.0, 4000.0), s_lo, "Üçgen r=8 (4 mik) — 500–4000 Hz"),
        ("pent10", "500–4000 Hz", (500.0, 4000.0), s_lo, "Beşgen r=10 (6 mik) — 500–4000 Hz"),
        ("pent10", "3–10 kHz", (3000.0, 10000.0), s_hi, "Beşgen r=10 (6 mik) — 3–10 kHz"),
    ]
    for j, (g, bname, band, sig, title) in enumerate(examples):
        ax = fig.add_subplot(gs[0, j])
        pos = geoms[g]
        bf = make_bf(pos, 48000, band, weighting="phat", grid=grid)
        x = simulate_room(sig, 2.0 * direction(0.0, 0.0), pos, 48000, rt60=0.4, imp=Impairments(snr_db=20.0), rng=42)
        h = bf.process(x)
        ax.imshow(to_display(h, 4.0), extent=ext, cmap="inferno", vmin=0, vmax=1, aspect="auto")
        # -3 dB konturu
        p = h / (h.max() + 1e-12)
        xs = np.linspace(ext[0], ext[1], grid.width)
        ys = np.linspace(ext[3], ext[2], grid.height)
        ax.contour(xs, ys, p, levels=[0.5], colors=["cyan"], linewidths=1.4)
        ax.plot(0, 0, "w+", ms=10, mew=1.5)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("Azimut (°)")
        if j == 0:
            ax.set_ylabel("Yükseliş (°)")

    # Alt sıra: bar grafikleri (yatay genişlik % HFOV, 2B alan -3 dB % FOV, 2B alan -4 dB % FOV)
    g_order = ["tri8", "pent10", "opt_r12_w110"]
    g_short = ["tri8 (4m)", "pent10", "opt R≤12"]
    metrics = [
        ("h_fov_frac", "Yatay -3 dB Genişlik (% HFOV)"),
        ("area_frac_3db", "2B -3 dB Leke Alanı (% FOV)"),
        ("area_frac_disp4db", "Ekranda Görünen (-4 dB) Alan (% FOV)"),
    ]
    x_pos = np.arange(len(g_order))
    bw = 0.34
    for j, (mkey, mtitle) in enumerate(metrics):
        ax = fig.add_subplot(gs[1, j])
        for bidx, (bname, col) in enumerate((("500-4000 Hz", "#d62728"), ("3-10 kHz", "#1f77b4"))):
            vals, elo, ehi = [], [], []
            for g in g_order:
                r = [x for x in rows if x["geometry"] == g and x["band"] == bname][0]
                m = 100.0 * r[mkey]["median"]
                lo = 100.0 * r[mkey]["ci95"][0]
                hi = 100.0 * r[mkey]["ci95"][1]
                vals.append(m)
                elo.append(m - lo)
                ehi.append(hi - m)
            offs = x_pos + (-bw / 2 if bidx == 0 else bw / 2)
            bars = ax.bar(offs, vals, bw, yerr=[elo, ehi], capsize=3, color=col, alpha=0.85, label=bname)
            for b, v in zip(bars, vals):
                ax.text(b.get_x() + b.get_width() / 2, v + 1.5, f"%{v:.0f}", ha="center", va="bottom", fontsize=7.5)
        ax.axhline(50.0, color="#444444", ls="--", lw=1.0, label="FOV'un yarısı (%50)")
        ax.set_xticks(x_pos)
        ax.set_xticklabels(g_short)
        ax.set_ylim(0, 108)
        ax.set_title(mtitle, fontsize=9)
        if j == 0:
            ax.set_ylabel("Görüş alanı oranı (%)")
            ax.legend(fontsize=7.3, loc="upper right")

    fig.suptitle("C11 Doğrulaması: 500–4000 Hz vs 3–10 kHz Leke Boyutu ve FOV Kapsaması (Yankılı Oda, PHAT)", fontsize=11)
    fig.savefig(OUT_DIR / "c11_band_spot_comparison.png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def plot_quant_moving_fs(d_abc: dict, d_defg: dict, dpi: int):
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.2))

    # (a) 24-bit vs 16-bit nicemleme (room)
    qrows = [r for r in d_abc["exp_1b_quantization"] if r["env"] == "room"]
    for g, mk in (("pent10", "o"), ("opt_r12_w110", "s")):
        for bits, col, ls in ((24, "#1f77b4", "-"), (16, "#d62728", "--")):
            sub = sorted([r for r in qrows if r["geometry"] == g and r["bits"] == bits],
                         key=lambda r: r["rms_dbfs"], reverse=True)
            xs = [r["rms_dbfs"] for r in sub]
            ys = [r["error"]["median"] for r in sub]
            axes[0].plot(xs, ys, ls + mk, color=col, lw=1.5, ms=4.5,
                         alpha=1.0 if g == "pent10" else 0.65, label=f"{g} {bits}-bit")
    axes[0].invert_xaxis()
    axes[0].set_ylim(0.55, 0.72)
    axes[0].set_xlabel("Sinyal seviyesi (dBFS)")
    axes[0].set_ylabel("Medyan açı hatası (°)")
    axes[0].set_title("1(b) 24-bit vs 16-bit Paketleme (Oda, fark <0,03°)")
    axes[0].legend(fontsize=7.2, loc="upper left")

    # (b) Hareket eden kaynak (pent10, 50 ms vs 100 ms)
    mrows = [r for r in d_defg["exp_1d_moving"] if r["geometry"] == "pent10" and r["frame_ms"] in (50, 100)]
    for fms, col in ((50, "#2ca02c"), (100, "#d62728")):
        sub = sorted([r for r in mrows if r["frame_ms"] == fms], key=lambda r: r["omega_deg_s"])
        xs = [r["omega_deg_s"] for r in sub]
        axes[1].plot(xs, [r["err_vs_mid"]["median"] for r in sub], "-o", color=col, lw=1.6, ms=4.5,
                     label=f"{fms} ms — kare ortasına göre")
        axes[1].plot(xs, [r["err_vs_end"]["median"] for r in sub], "--^", color=col, lw=1.4, ms=4.5,
                     label=f"{fms} ms — kare sonuna göre (gecikme)")
    axes[1].set_xlabel("Açısal hız (°/s)")
    axes[1].set_ylabel("Medyan takip hatası (°)")
    axes[1].set_title("1(d) Hareket Eden Kaynak (pent10)")
    axes[1].legend(fontsize=7.1, loc="upper left")

    # (c) Örnekleme hızı ve kare uzunluğu (pent10, SNR 0 dB)
    frows = [r for r in d_abc["exp_1c_fs_frame"] if r["geometry"] == "pent10" and r["snr_db"] == 0]
    cfg_styles = [
        (16000, [2000.0, 7500.0], "#ff7f0e", "-^", "16 kHz (2–7,5 kHz)"),
        (32000, [3000.0, 10000.0], "#2ca02c", "-s", "32 kHz (3–10 kHz)"),
        (48000, [3000.0, 10000.0], "#1f77b4", "-o", "48 kHz (3–10 kHz)"),
    ]
    for fs, band, col, ls, lbl in cfg_styles:
        sub = sorted([r for r in frows if r["fs_hz"] == fs and r["band_hz"] == band], key=lambda r: r["frame_ms"])
        if not sub:
            continue
        xs = [r["frame_ms"] for r in sub]
        ys = [r["error"]["median"] for r in sub]
        axes[2].plot(xs, ys, ls, color=col, lw=1.6, ms=5, label=lbl)
        for r in sub:
            axes[2].annotate(f"{r['spot_diam_med_deg']:.0f}°", (r["frame_ms"], r["error"]["median"]),
                             textcoords="offset points", xytext=(3, 4), fontsize=7, color=col)
    axes[2].set_xlabel("Kare uzunluğu (ms)")
    axes[2].set_ylabel("Medyan açı hatası (°), SNR=0 dB")
    axes[2].set_title("1(c) Örnekleme Hızı & Kare (Etiket: Leke°)")
    axes[2].legend(fontsize=7.3, loc="upper right")

    fig.suptitle("Modellenmemiş Etkiler Özeti: Nicemleme, Hareketli Kaynak ve Örnekleme/Kare Dengesi", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUT_DIR / "unmodeled_quant_moving_fs.png", dpi=dpi)
    plt.close(fig)


def plot_c3_c6_c8(d_claims: dict, dpi: int):
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.3))

    # (a) C3
    c3 = [r for r in d_claims["C3"] if not r["with_sensor_noise_20db"]]
    labels = [r["geometry"] for r in c3]
    rates = [100.0 * r["hit_rate"] for r in c3]
    lo = [100.0 * (r["hit_rate"] - r["wilson_ci95"][0]) for r in c3]
    hi = [100.0 * (r["wilson_ci95"][1] - r["hit_rate"]) for r in c3]
    x = np.arange(len(c3))
    bars = axes[0].bar(x, rates, yerr=[lo, hi], capsize=4, color=["#1f77b4", "#d62728", "#2ca02c", "#7f7f7f"], alpha=0.85)
    axes[0].scatter([0, 1], [87, 70], color="black", marker="D", s=45, zorder=5, label="README iddiası (%87 / %70)")
    for b, v, h_err in zip(bars, rates, hi):
        axes[0].text(b.get_x() + b.get_width() / 2, v + h_err + 2.2, f"%{v:.1f}", ha="center", fontsize=8)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(["pent10", "opt R≤12", "pent12", "daire10"], fontsize=8)
    axes[0].set_ylim(0, 108)
    axes[0].set_ylabel("Doğru tespit oranı (%) [%95 Wilson GA]")
    axes[0].set_title("C3: FOV Dışı Güçlü Kaynakta İçerideki -6 dB")
    axes[0].legend(fontsize=7.3, loc="lower left")

    # (b) C8: açıklık ölçeklemesi + orig vs true_3d
    c8_orig = [r for r in d_claims["C8"] if r["sep_mode"] == "orig_az_12_20" and r["weighting"] == "phat"]
    xs = [r["aperture_cm"] for r in c8_orig]
    ys = [100.0 * r["hit_rate"] for r in c8_orig]
    ylo = [100.0 * (r["hit_rate"] - r["wilson_ci95"][0]) for r in c8_orig]
    yhi = [100.0 * (r["wilson_ci95"][1] - r["hit_rate"]) for r in c8_orig]
    axes[1].errorbar(xs, ys, yerr=[ylo, yhi], fmt="o", color="#1f77b4", capsize=4, ms=6, label="Orijinal azimut 12–20° (PHAT)")
    offsets_txt = {"pent10": (5, 3), "circle10": (5, -2), "pent12": (-38, -10), "opt_r12_w110": (5, 5), "pent15_ap28": (5, 3), "pent20_ap38": (-36, 5)}
    for r in c8_orig:
        ox, oy = offsets_txt.get(r["geometry"], (4, 4))
        axes[1].annotate(r["geometry"].replace("_ap28", "").replace("_ap38", ""),
                         (r["aperture_cm"], 100.0 * r["hit_rate"]),
                         textcoords="offset points", xytext=(ox, oy), fontsize=7.5)
    c8_3d = [r for r in d_claims["C8"] if r["sep_mode"] == "true_3d_12_20" and r["weighting"] == "phat"]
    axes[1].errorbar([r["aperture_cm"] for r in c8_3d], [100.0 * r["hit_rate"] for r in c8_3d],
                     yerr=[[100.0 * (r["hit_rate"] - r["wilson_ci95"][0]) for r in c8_3d],
                           [100.0 * (r["wilson_ci95"][1] - r["hit_rate"]) for r in c8_3d]],
                     fmt="s", color="#d62728", capsize=4, ms=6, label="Gerçek 3B ayrım 12–20°")
    axes[1].axhline(58.0, color="#444444", ls="--", lw=1.0, label="README en iyi iddiası (%58)")
    axes[1].set_xlabel("Dizi açıklığı D (cm)")
    axes[1].set_ylabel("İki kaynağı ayırma oranı (%)")
    axes[1].set_ylim(0, 105)
    axes[1].set_title("C8: Yakın İki Kaynak & Açıklık Sınırı")
    axes[1].legend(fontsize=7.2, loc="upper left")

    # (c) C6: 4 kHz & 7 kHz ton hatası
    c6 = [r for r in d_claims["C6"] if r["geometry"] in ("pent10", "opt_r12_w110") and r["bf_mode"] in ("narrow_none", "wide_phat_ss")]
    lbls, meds, elo, ehi, psls = [], [], [], [], []
    for g in ("pent10", "opt_r12_w110"):
        for f0 in (4000, 7000):
            for bm, bshort in (("narrow_none", "dar/yok"), ("wide_phat_ss", "PHAT-ss")):
                m = [r for r in c6 if r["geometry"] == g and r["freq_hz"] == f0 and r["bf_mode"] == bm]
                if not m:
                    continue
                r = m[0]
                lbls.append(f"{'p10' if g == 'pent10' else 'opt'} {f0//1000}k\n{bshort}")
                meds.append(r["error"]["median"])
                elo.append(r["error"]["median"] - r["error"]["median_ci95"][0])
                ehi.append(r["error"]["median_ci95"][1] - r["error"]["median"])
                psls.append(r["psl_med_db"])
    xx = np.arange(len(lbls))
    cols = ["#1f77b4", "#6baed6", "#d62728", "#fc9272"] * 2
    bars = axes[2].bar(xx, meds, yerr=[elo, ehi], capsize=3, color=cols[:len(xx)], alpha=0.85)
    axes[2].axhspan(5.0, 27.0, color="#aaaaaa", alpha=0.18, label="İddia aralığı (5–27°)")
    for b, h_err, psl in zip(bars, ehi, psls):
        axes[2].text(b.get_x() + b.get_width() / 2, b.get_height() + h_err + 0.6, f"{psl:.1f}dB", ha="center", fontsize=6.6)
    axes[2].set_xticks(xx)
    axes[2].set_xticklabels(lbls, fontsize=6.8, rotation=28, ha="right")
    axes[2].set_ylim(0, 32.5)
    axes[2].set_ylabel("Medyan açı hatası (°) [etiket: PSL]")
    axes[2].set_title("C6: Tek Frekanslı Ton (4 kHz & 7 kHz)")
    axes[2].legend(fontsize=7.3, loc="upper left")

    fig.suptitle("C3, C6 ve C8 İddialarının Çoklu Tohum ve %95 Güven Aralığı Doğrulaması", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUT_DIR / "claims_c3_c6_c8_summary.png", dpi=dpi)
    plt.close(fig)


def main(quick: bool):
    dpi = 100 if quick else 150
    d_abc = load_json("unmodeled_a_b_c.json")
    d_defg = load_json("unmodeled_d_e_f_g.json")
    d_claims = load_json("verify_claims.json")

    plot_rt60(d_defg, dpi)
    plot_parallax(d_defg, dpi)
    plot_diffuse_noise(d_defg, dpi)
    plot_c4_c5(d_claims, dpi)
    plot_c11(d_claims, dpi)
    plot_quant_moving_fs(d_abc, d_defg, dpi)
    plot_c3_c6_c8(d_claims, dpi)

    for p in sorted(OUT_DIR.glob("*.png")):
        sz_kb = p.stat().st_size / 1024.0
        print(f"  {p.name}: {sz_kb:.1f} KB")
        assert sz_kb < 5120, f"{p.name} 5 MB sınırını aştı!"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    main(ap.parse_args().quick)
