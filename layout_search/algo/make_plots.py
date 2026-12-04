"""Tur 2 @algo karşılaştırma grafikleri üreticisi (Türkçe).

Girdiler:
    layout_search/algo/logs/scenarios_n200.json
    layout_search/algo/logs/psf_and_ablations.json
    layout_search/algo/logs/cost_unoq.json

Çıktılar:
    layout_search/algo/algo_psf_vs_real.png
    layout_search/algo/algo_s3_s4_compact.png
    layout_search/algo/algo_single_source_and_stress.png
    layout_search/algo/algo_heatmaps_s3_s4.png
    layout_search/algo/algo_cost_unoq.png

Kullanım:
    .venv/bin/python layout_search/algo/make_plots.py [--quick]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-algo")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam.beamformer import direction  # noqa: E402
from acam.sim import band_noise  # noqa: E402
from layout_search.algo.algorithms import AdvancedBeamformer, build_test_geometries  # noqa: E402
from layout_search.harness import HarnessBeamformerConfig, SceneSuite  # noqa: E402
from layout_search.harness.psf import PRIMARY_GRID  # noqa: E402
from layout_search.harness.scenarios import _add_noise_and_gain, _simulate_room_raw  # noqa: E402

ALGO_DIR = Path(__file__).resolve().parent
LOG_DIR = ALGO_DIR / "logs"

plt.rcParams.update({
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "figure.dpi": 150,
})


def _ci_err(entry: dict) -> tuple[float, float, float]:
    val = entry["hit_rate"] * 100.0
    lo = entry["wilson_ci95"][0] * 100.0
    hi = entry["wilson_ci95"][1] * 100.0
    return val, max(val - lo, 0.0), max(hi - val, 0.0)


def plot_psf_vs_real(psf_data: dict, sc_data: dict, out_path: Path) -> None:
    """1) Görünür PSF daralması/dB gerilmesi vs gerçek N=200 S3/S4 performansı (pent7, 3-10 kHz)."""
    p7_psf = psf_data["psf"]["band_3_10"]["pent7_perfboard"]
    p7_sc = sc_data["bands"]["band_3_10"]["pent7_perfboard"]["algos"]
    stress = psf_data.get("stress_diagnostics", {}).get("algos", {})

    keys = [
        ("das", "DAS\n(referans)"),
        ("fb_nu4_post", "Post-map\nDAS^4"),
        ("fb_nu4", "FB ν=4\n(per-bin)"),
        ("fb_nu8", "FB ν=8\n(per-bin)"),
        ("fb_nu4_fast", "FB ν=4\n(fast-CSM)"),
        ("csc_p08_k5", "CLEAN-SC\nφ=0,8 K=5"),
        ("dl_das_05", "DL-DAS\nδ=0,5"),
        ("mvdr_d01", "DL-MVDR\nδ=0,1"),
        ("mvdr_d01_fast", "DL-MVDR\nfast δ=0,1"),
    ]
    labels = [lbl for _, lbl in keys]
    x = np.arange(len(keys))

    widths = [p7_psf[k]["mainlobe_width_deg"] for k, _ in keys]
    psls = [-p7_psf[k]["psl_worst_true_db"] for k, _ in keys]  # pozitif dB bastırma olarak göster

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.8))

    # Sol: Görünür PSF metrikleri
    w = 0.36
    b1 = ax1.bar(x - w / 2, widths, width=w, color="#4C78A8", label="Etkin −3 dB genişlik (°)")
    ax1.set_ylabel("Etkin −3 dB ana lob genişliği (°)", color="#2B4C7E")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8)
    ax1.set_ylim(0, max(widths) * 1.25)
    for bar, v in zip(b1, widths):
        ax1.text(bar.get_x() + bar.get_width() / 2, v + 0.3, f"{v:.1f}°", ha="center", va="bottom", fontsize=7)

    ax1b = ax1.twinx()
    b2 = ax1b.bar(x + w / 2, psls, width=w, color="#F58518", alpha=0.85, label="Görünür PSL bastırma (−dB)")
    ax1b.set_ylabel("Görünür yan lob bastırması (−dB)", color="#B85D00")
    ax1b.set_ylim(0, 48)
    ax1b.grid(False)
    for bar, v in zip(b2, psls):
        ax1b.text(bar.get_x() + bar.get_width() / 2, v + 0.6, f"{v:.1f}", ha="center", va="bottom", fontsize=7, color="#8C4500")

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True)
    ax1.set_title("Gürültüsüz PSF (pent7, 3–10 kHz): Görünür daralma")

    # Sağ: Gerçek N=200 S3, S4 (-6 dB) ve S4 (-12 dB)
    s3_vals, s3_lo, s3_hi = [], [], []
    s4_vals, s4_lo, s4_hi = [], [], []
    s4h_vals = []
    for k, _ in keys:
        v3, l3, h3 = _ci_err(p7_sc[k]["S3_two_src_3d"])
        v4, l4, h4 = _ci_err(p7_sc[k]["S4_out_of_fov"])
        s3_vals.append(v3); s3_lo.append(l3); s3_hi.append(h3)
        s4_vals.append(v4); s4_lo.append(l4); s4_hi.append(h4)
        if k in stress:
            s4h_vals.append(stress[k]["S4_hard_12dB"]["hit_rate"] * 100.0)
        else:
            s4h_vals.append(np.nan)

    w2 = 0.27
    ax2.bar(x - w2, s3_vals, width=w2, yerr=[s3_lo, s3_hi], capsize=2.5, color="#E45756", label="S3: İki kaynak 12–20° (−6 dB)")
    ax2.bar(x, s4_vals, width=w2, yerr=[s4_lo, s4_hi], capsize=2.5, color="#54A24B", label="S4: FOV dışı bozucu (−6 dB)")
    valid_h = [i for i, v in enumerate(s4h_vals) if np.isfinite(v)]
    if valid_h:
        ax2.bar(
            [x[i] + w2 for i in valid_h],
            [s4h_vals[i] for i in valid_h],
            width=w2,
            color="#72B7B2",
            label="S4-zor: Baskın bozucu (−12 dB)",
        )
    ref_s3 = sc_data["bands"]["band_3_10"]["pent10_perfboard"]["algos"]["das"]["S3_two_src_3d"]["hit_rate"] * 100.0
    ax2.axhline(ref_s3, color="#E45756", linestyle="--", linewidth=1.2, label=f"Referans pent10 DAS S3 ({ref_s3:.1f}%)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=8)
    ax2.set_ylabel("Başarı oranı (%) — Wilson %95 GA")
    ax2.set_ylim(0, 112)
    ax2.legend(loc="upper right", fontsize=7.5, frameon=True)
    ax2.set_title(f"Gerçek Yankılı Oda (pent7, 3–10 kHz, N={sc_data['meta']['n_trials']}): Gerçek ayrım gücü")

    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_s3_s4_compact(sc_data: dict, out_path: Path) -> None:
    """2) Kompakt dizilerde (R=6,7,8 cm + dualring7 vs pent10) S3 & S4 başarı oranları (3-10 & 3-14 kHz)."""
    geom_order = [
        ("pent6_perfboard", "pent6\n(R=6 cm)"),
        ("pent7_perfboard", "pent7\n(R=7 cm)"),
        ("dualring7_center", "dualring7\n(R=7, mrkz)"),
        ("pent8_perfboard", "pent8\n(R=8 cm)"),
        ("pent10_perfboard", "pent10\n(R=10, ref)"),
    ]
    algos = [
        ("das", "STFT-PHAT DAS", "#4C78A8"),
        ("fb_nu4", "FB ν=4 (per-bin)", "#F58518"),
        ("fb_nu4_fast", "FB ν=4 (fast)", "#ECA82C"),
        ("csc_p08_k5", "CLEAN-SC (φ=0,8, K=5)", "#E45756"),
        ("csc_p08_k5_ext", "CLEAN-SC (ext-FOV)", "#B279A2"),
        ("mvdr_d01_fast", "DL-MVDR fast (δ=0,1)", "#54A24B"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(14.0, 8.6), sharex=True, sharey=True)
    bands = [("band_3_10", "3–10 kHz (48 kHz)"), ("band_3_14", "3–14 kHz (32 kHz)")]
    x = np.arange(len(geom_order))
    n_a = len(algos)
    w = 0.80 / n_a

    for row, (bkey, blabel) in enumerate(bands):
        bdata = sc_data["bands"][bkey]
        for col, (skey, stitle) in enumerate([("S3_two_src_3d", "S3: İki Yakın Kaynak (12–20°, −6 dB)"), ("S4_out_of_fov", "S4: FOV Dışı Güçlü Bozucu (−6 dB)")]):
            ax = axes[row, col]
            for i, (akey, alabel, color) in enumerate(algos):
                vals, los, his = [], [], []
                for gkey, _ in geom_order:
                    v, lo, hi = _ci_err(bdata[gkey]["algos"][akey][skey])
                    vals.append(v); los.append(lo); his.append(hi)
                offset = (i - (n_a - 1) / 2.0) * w
                ax.bar(x + offset, vals, width=w, yerr=[los, his], capsize=2.0, color=color, label=alabel)

            ref_val = bdata["pent10_perfboard"]["algos"]["das"][skey]["hit_rate"] * 100.0
            ax.axhline(ref_val, color="#222222", linestyle="--", linewidth=1.2, label=f"pent10+DAS ({ref_val:.1f}%)")
            ax.set_title(f"{blabel} — {stitle}")
            ax.set_ylim(0, 110)
            if col == 0:
                ax.set_ylabel("Başarı oranı (%) — Wilson %95 GA")
            if row == 1:
                ax.set_xticks(x)
                ax.set_xticklabels([gl for _, gl in geom_order])
            if row == 0 and col == 1:
                ax.legend(loc="lower left", fontsize=7.5, ncol=2, frameon=True)
            else:
                ax.legend([f"pent10+DAS ({ref_val:.1f}%)"], loc="upper left" if col == 0 else "lower left", fontsize=7.5)

    fig.suptitle(f"Kompakt Dizilerde Algoritmik Telafi — N={sc_data['meta']['n_trials']} Eşleştirilmiş Oda Deneyi (RT60=0,4 s)", fontsize=12, y=0.995)
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_single_source_and_stress(psf_data: dict, sc_data: dict, out_path: Path) -> None:
    """3) Tek kaynak S1/S2/S5 dayanıklılığı, STFT-PHAT vs Ham vs CSM-PHAT, ve stres testleri (pent7)."""
    p7 = sc_data["bands"]["band_3_10"]["pent7_perfboard"]["algos"]
    wab = psf_data["weighting_ablation"]["weightings"]
    stress = psf_data["stress_diagnostics"]["algos"]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.0, 4.6))

    # (a) S1, S2, S5 (focused 0.6m) medyan & p90
    s_algos = [
        ("das", "DAS"),
        ("fb_nu4", "FB ν=4"),
        ("fb_nu4_fast", "FB fast"),
        ("csc_p08_k5", "CLEAN-SC"),
        ("mvdr_d01", "MVDR δ=0,1"),
        ("mvdr_d01_fast", "MVDR fast"),
    ]
    x1 = np.arange(len(s_algos))
    w = 0.25
    s1_med = [p7[k]["S1_snr20"]["median_deg"] for k, _ in s_algos]
    s2_med = [p7[k]["S2_snr0"]["median_deg"] for k, _ in s_algos]
    s5_med = [p7[k]["S5_near_0p6m"]["focused_0p6m"]["median_deg"] for k, _ in s_algos]
    s2_p90 = [p7[k]["S2_snr0"]["p90_deg"] for k, _ in s_algos]

    ax1.bar(x1 - w, s1_med, width=w, color="#4C78A8", label="S1 (SNR 20 dB, med)")
    ax1.bar(x1, s2_med, width=w, color="#F58518", label="S2 (SNR 0 dB, med)")
    ax1.bar(x1 + w, s5_med, width=w, color="#54A24B", label="S5 (0,6 m odaklı, med)")
    ax1.plot(x1, s2_p90, "o--", color="#B85D00", linewidth=1.2, markersize=4, label="S2 p90 (°)")
    ax1.set_xticks(x1)
    ax1.set_xticklabels([lbl for _, lbl in s_algos], rotation=20, ha="right", fontsize=8)
    ax1.set_ylabel("Açısal hata (°)")
    ax1.set_title("(a) Tek Kaynak Doğruluk & Gürültü (pent7)")
    ax1.legend(fontsize=7.5, loc="upper left")

    # (b) Ağırlıklandırma & PSD kıyaslaması (STFT-PHAT vs Ham vs CSM-PHAT) — S4 & S3
    w_algos = [("das", "DAS"), ("fb_nu4", "FB ν=4"), ("csc_p08_k5", "CLEAN-SC"), ("mvdr_d01", "MVDR δ=0,1")]
    x2 = np.arange(len(w_algos))
    for i, (wkey, wlbl, col) in enumerate([
        ("stft_phat", "STFT-PHAT (PSD ✓)", "#54A24B"),
        ("none", "Ham CSM (PSD ✓)", "#4C78A8"),
        ("csm_phat", "CSM-PHAT (PSD ✗)", "#E45756"),
    ]):
        vals = [wab[wkey]["algos"][ak]["S4_out_of_fov"]["hit_rate"] * 100.0 for ak, _ in w_algos]
        los = [vals[j] - wab[wkey]["algos"][ak]["S4_out_of_fov"]["wilson_ci95"][0] * 100.0 for j, (ak, _) in enumerate(w_algos)]
        his = [wab[wkey]["algos"][ak]["S4_out_of_fov"]["wilson_ci95"][1] * 100.0 - vals[j] for j, (ak, _) in enumerate(w_algos)]
        ax2.bar(x2 + (i - 1) * w, vals, width=w, yerr=[los, his], capsize=2.0, color=col, label=wlbl)
    ax2.set_xticks(x2)
    ax2.set_xticklabels([lbl for _, lbl in w_algos], fontsize=8.5)
    ax2.set_ylabel("S4 Başarı oranı (%) — Wilson %95 GA")
    ax2.set_ylim(0, 112)
    ax2.set_title("(b) CSM Ağırlıklandırma & PSD Etkisi (S4, pent7)")
    ax2.legend(fontsize=7.5, loc="lower left")

    # (c) Hedefli stres testleri: S3 Eşit 0 dB, S3 SNR 0 dB, S4 -12 dB
    st_algos = [
        ("das", "DAS"),
        ("fb_nu4", "FB ν=4"),
        ("csc_p08_k5", "CLEAN-SC"),
        ("csc_p08_k5_ext", "CSC ext"),
        ("mvdr_d01", "MVDR δ=0,1"),
        ("mvdr_d01_fast", "MVDR fast"),
    ]
    x3 = np.arange(len(st_algos))
    for i, (mkey, mlbl, col) in enumerate([
        ("S3_equal_0dB", "S3 Eşit (0 dB)", "#E45756"),
        ("S3_snr0", "S3 SNR=0 dB", "#F58518"),
        ("S4_hard_12dB", "S4 −12 dB bozucu", "#54A24B"),
    ]):
        vals, los, his = [], [], []
        for ak, _ in st_algos:
            v, lo, hi = _ci_err(stress[ak][mkey])
            vals.append(v); los.append(lo); his.append(hi)
        ax3.bar(x3 + (i - 1) * w, vals, width=w, yerr=[los, his], capsize=2.0, color=col, label=mlbl)
    ax3.set_xticks(x3)
    ax3.set_xticklabels([lbl for _, lbl in st_algos], rotation=20, ha="right", fontsize=8)
    ax3.set_ylabel("Başarı oranı (%) — Wilson %95 GA")
    ax3.set_ylim(0, 112)
    ax3.set_title("(c) Zorlu Stres Testleri (pent7, 3–10 kHz)")
    ax3.legend(fontsize=7.5, loc="upper left")

    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_heatmaps_s3_s4(out_path: Path) -> None:
    """4) Örnek oda karesi 2B ısı haritaları: S3 (iki kaynak 15°) ve S4 (FOV dışı güçlü bozucu)."""
    geoms = build_test_geometries()
    suite = SceneSuite(n_trials=2, fs=48000, band=(3000.0, 10000.0), seed=2026)
    rng = np.random.default_rng(777)

    # S3 sahnesi: (-7.5°, 0°) [0 dB] ve (+7.5°, 0°) [-6 dB] -> 15° ayrım
    u1 = direction(-7.5, 0.0)
    u2 = direction(7.5, 0.0)
    s1 = band_noise(suite.frame_n, suite.fs, 3000.0, 10000.0, rng)
    s2 = band_noise(suite.frame_n, suite.fs, 3000.0, 10000.0, rng)

    # S4 sahnesi: FOV dışı +58° [0 dB] ve FOV içi (-10°, +5°) [-6 dB]
    u_out = direction(58.0, 0.0)
    u_in = direction(-10.0, 5.0)
    s_out = band_noise(suite.frame_n, suite.fs, 3000.0, 10000.0, rng)
    s_in = band_noise(suite.frame_n, suite.fs, 3000.0, 10000.0, rng)

    def _sim_mix(pos, d1, sig1, d2, sig2, amp2, seed_n):
        x1 = _simulate_room_raw(sig1, 2.0 * d1, pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        x2 = _simulate_room_raw(sig2, 2.2 * d2, pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        return _add_noise_and_gain(x1 + np.float32(amp2) * x2, 20.0, 1.0, np.random.default_rng(seed_n))

    abf10 = AdvancedBeamformer(HarnessBeamformerConfig(mic_pos=geoms["pent10_perfboard"]["mics_m"], remove_diag=False, grid=PRIMARY_GRID))
    abf7 = AdvancedBeamformer(HarnessBeamformerConfig(mic_pos=geoms["pent7_perfboard"]["mics_m"], remove_diag=False, grid=PRIMARY_GRID))
    abf_dr = AdvancedBeamformer(HarnessBeamformerConfig(mic_pos=geoms["dualring7_center"]["mics_m"], remove_diag=False, grid=PRIMARY_GRID))

    R3_10 = abf10.compute_csm(_sim_mix(geoms["pent10_perfboard"]["mics_m"], u1, s1, u2, s2, 0.5, 11), "stft_phat")
    R3_7 = abf7.compute_csm(_sim_mix(geoms["pent7_perfboard"]["mics_m"], u1, s1, u2, s2, 0.5, 11), "stft_phat")

    R4_10 = abf10.compute_csm(_sim_mix(geoms["pent10_perfboard"]["mics_m"], u_out, s_out, u_in, s_in, 0.5, 22), "stft_phat")
    R4_dr = abf_dr.compute_csm(_sim_mix(geoms["dualring7_center"]["mics_m"], u_out, s_out, u_in, s_in, 0.5, 22), "stft_phat")

    top_row = [
        ("pent10 + DAS (ref)", abf10.das_from_csm(R3_10)),
        ("pent7 + DAS", abf7.das_from_csm(R3_7)),
        ("pent7 + FB ν=4", abf7.functional_bf(R3_7, nu=4.0, mode="per_bin")),
        ("pent7 + CLEAN-SC", abf7.clean_sc(R3_7, phi=0.8, max_iter=5)),
        ("pent7 + DL-MVDR δ=0,1", abf7.dl_mvdr(R3_7, delta=0.1, mode="per_bin")),
        ("pent7 + MVDR fast", abf7.dl_mvdr(R3_7, delta=0.1, mode="fast_csm")),
    ]
    bot_row = [
        ("pent10 + DAS (ref)", abf10.das_from_csm(R4_10)),
        ("dualring7 + DAS", abf_dr.das_from_csm(R4_dr)),
        ("dualring7 + FB ν=4", abf_dr.functional_bf(R4_dr, nu=4.0, mode="per_bin")),
        ("dualring7 + CLEAN-SC", abf_dr.clean_sc(R4_dr, phi=0.8, max_iter=5)),
        ("dualring7 + CSC ext-FOV", abf_dr.clean_sc(R4_dr, phi=0.8, max_iter=5, extended_fov=True)),
        ("dualring7 + MVDR fast", abf_dr.dl_mvdr(R4_dr, delta=0.1, mode="fast_csm")),
    ]

    extent = [-30.0, 30.0, -22.5, 22.5]
    fig, axes = plt.subplots(2, 6, figsize=(15.5, 5.2), sharex=True, sharey=True)

    for col, (title, hm) in enumerate(top_row):
        ax = axes[0, col]
        hm_db = 10.0 * np.log10(np.maximum(hm / max(float(np.max(hm)), 1e-12), 1e-3))
        ax.imshow(hm_db, extent=extent, origin="upper", cmap="inferno", vmin=-15.0, vmax=0.0, aspect="auto")
        ax.plot(-7.5, 0.0, "+", color="cyan", markersize=8, markeredgewidth=1.8, label="0 dB")
        ax.plot(7.5, 0.0, "x", color="lime", markersize=7, markeredgewidth=1.8, label="−6 dB")
        ax.set_title(title, fontsize=8.5)
        ax.grid(False)
        if col == 0:
            ax.set_ylabel("S3: İki kaynak 15°\nYükseklik (°)")

    for col, (title, hm) in enumerate(bot_row):
        ax = axes[1, col]
        hm_db = 10.0 * np.log10(np.maximum(hm / max(float(np.max(hm)), 1e-12), 1e-3))
        im = ax.imshow(hm_db, extent=extent, origin="upper", cmap="inferno", vmin=-15.0, vmax=0.0, aspect="auto")
        ax.plot(-10.0, 5.0, "x", color="lime", markersize=8, markeredgewidth=2.0)
        ax.set_title(title, fontsize=8.5)
        ax.set_xlabel("Azimut (°)")
        ax.grid(False)
        if col == 0:
            ax.set_ylabel("S4: Bozucu +58°\nYükseklik (°)")

    cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.88, pad=0.015)
    cbar.set_label("Normalize güç (dB, tepe = 0 dB)")
    fig.suptitle("Yankılı Oda (RT60=0,4 s, 3–10 kHz) 2B Harita Karşılaştırması — Üst: S3 (+: 0 dB, ×: −6 dB) | Alt: S4 (×: FOV içi −6 dB)", fontsize=11, y=1.01)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_cost_unoq(cost_data: dict, out_path: Path) -> None:
    """5) UNO Q Cortex-A53 1-çekirdek maliyet tahmini (tahmin) vs 10 FPS DSP bütçesi."""
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.0), sharey=True)
    bands = [("band_3_10", "3–10 kHz (48 kHz, F=75)"), ("band_3_14", "3–14 kHz (32 kHz, F=177)")]

    for ax, (bkey, blabel) in zip(axes, bands):
        rows = cost_data["bands"][bkey]["rows"]
        names = [r["name"] for r in rows]
        exp = [r["unoq_1c_ms_est"]["beklenen_tahmin"] for r in rows]
        opt = [r["unoq_1c_ms_est"]["iyimser_tahmin"] for r in rows]
        pess = [r["unoq_1c_ms_est"]["kotumser_tahmin"] for r in rows]
        colors = [
            "#54A24B" if (r["meets_10fps_expected_tahmin"] and r["meets_10fps_pessimistic_tahmin"])
            else ("#F58518" if r["meets_10fps_expected_tahmin"] else "#E45756")
            for r in rows
        ]
        y = np.arange(len(rows))
        err_lo = [max(e - o, 0.0) for e, o in zip(exp, opt)]
        err_hi = [max(p - e, 0.0) for e, p in zip(exp, pess)]

        ax.barh(y, exp, xerr=[err_lo, err_hi], capsize=3, color=colors, alpha=0.9)
        ax.axvline(50.0, color="#B85D00", linestyle="--", linewidth=1.3, label="Kötümser 10 FPS DSP sınırı (50 ms)")
        ax.axvline(65.0, color="#222222", linestyle=":", linewidth=1.3, label="Beklenen 10 FPS DSP sınırı (65 ms)")
        ax.set_xscale("log")
        ax.set_xlim(2.0, 500.0)
        ax.set_yticks(y)
        ax.set_yticklabels(names, fontsize=8.5)
        ax.invert_yaxis()
        ax.set_xlabel("UNO Q 1-çekirdek tahmini ms/kare (tahmin, log ölçek)")
        ax.set_title(blabel)
        for yi, e, r in zip(y, exp, rows):
            ax.text(min(r["unoq_1c_ms_est"]["kotumser_tahmin"] * 1.08, 430.0), yi, f"{e:.1f} ms", va="center", fontsize=7.5)
        ax.legend(loc="lower right", fontsize=7.5)

    fig.suptitle("UNO Q (QRB2210 Cortex-A53, 1 Çekirdek) Kare Maliyeti Tahmini (tahmin) — Yeşil: 10 FPS kesin | Turuncu: sınırda | Kırmızı: aşar", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()

    sfx = "_quick" if args.quick else ""
    sc_path = LOG_DIR / f"scenarios_n200{sfx}.json"
    psf_path = LOG_DIR / f"psf_and_ablations{sfx}.json"
    cost_path = LOG_DIR / "cost_unoq.json"

    sc_data = json.loads(sc_path.read_text(encoding="utf-8"))
    psf_data = json.loads(psf_path.read_text(encoding="utf-8"))
    cost_data = json.loads(cost_path.read_text(encoding="utf-8"))

    plot_psf_vs_real(psf_data, sc_data, ALGO_DIR / "algo_psf_vs_real.png")
    plot_s3_s4_compact(sc_data, ALGO_DIR / "algo_s3_s4_compact.png")
    plot_single_source_and_stress(psf_data, sc_data, ALGO_DIR / "algo_single_source_and_stress.png")
    plot_heatmaps_s3_s4(ALGO_DIR / "algo_heatmaps_s3_s4.png")
    plot_cost_unoq(cost_data, ALGO_DIR / "algo_cost_unoq.png")
    print("5 PNG grafik üretildi:", sorted(p.name for p in ALGO_DIR.glob("*.png")))


if __name__ == "__main__":
    main()
