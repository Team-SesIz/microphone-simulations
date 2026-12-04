"""Tur 2 Parametrik Geometri Aileleri Pareto Cephesi ve En İyi Yerleşim Grafikleri.

Üretilen grafikler:
  1. `pareto_r6_r10_3_10.png` — 3–10 kHz @ 48 kHz, R=6..10 cm Pareto cepheleri (kamera üstte & merkezde)
  2. `pareto_r6_r10_3_14.png` — 3–14 kHz @ 32 kHz, R=6..10 cm Pareto cepheleri (kamera üstte & merkezde)
  3. `family_top_layouts.png` — 4 başarı tanımı için seçilen en iyi 12 parametrik delikli kart yerleşimi

Kullanım:
    .venv/bin/python layout_search/families/make_plots.py
    .venv/bin/python layout_search/families/make_plots.py --quick
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib-families")

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.patches as patches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from layout_search.families.generators import FAMILY_LABELS_TR  # noqa: E402
from layout_search.harness import PITCH_M  # noqa: E402

R_COLORS: dict[int, str] = {
    6: "#d62728",   # kırmızı — ultra kompakt
    7: "#ff7f0e",   # turuncu — kompakt yüksek bant
    8: "#2ca02c",   # yeşil — kompakt hedef
    9: "#1f77b4",   # mavi
    10: "#6a3d9a",  # mor — tam boyut
}

PAIR_COLORS = ["#1f77b4", "#2ca02c", "#9467bd"]


def plot_pareto_band(summary: dict, band: str, out_path: Path) -> None:
    """Belirli bir frekans bandı için R=6..10 cm (kamera üstte & merkezde) Pareto cephesi."""
    band_title = (
        "3–10 kHz @ 48 kHz (Birincil Bant)"
        if band == "band_3_10"
        else "3–14 kHz @ 32 kHz (Yüksek Bant / Kompakt Hedef)"
    )
    refs = summary["references"]
    pareto_b = summary["pareto"][band]
    scatter_b = summary["scatter_sample"][band]

    fig, axes = plt.subplots(1, 2, figsize=(15.5, 6.8), dpi=160, sharey=True)
    cam_titles = {
        "top": "Kamera Üstte (camera_mode='top', paralaks ~15–28 mm)",
        "center": "Kamera Merkezde (camera_mode='center', 0 mm paralaks)",
    }

    pent10_ref = refs["pent10_perfboard"]["psf"]["bands"][band]
    tur1_ref = refs["tur1_pareto_perfboard"]["psf"]["bands"][band]
    pent10_310_w = refs["pent10_perfboard"]["psf"]["bands"]["band_3_10"]["mainlobe_width_true_deg"]
    pent10_310_psl = refs["pent10_perfboard"]["psf"]["bands"]["band_3_10"]["psl_worst_true_db"]

    for ax, cam in zip(axes, ("top", "center")):
        pts = scatter_b[cam]
        # Arka plan bulutu (R'ye göre renkli, saydam)
        for r_cm in (10, 9, 8, 7, 6):
            sub_pts = [p for p in pts if p["r_class_cm"] == r_cm]
            if not sub_pts:
                continue
            xs = [p["width_true_deg"] for p in sub_pts]
            ys = [p["psl_worst_true_db"] for p in sub_pts]
            ax.scatter(
                xs,
                ys,
                s=11,
                alpha=0.22,
                color=R_COLORS[r_cm],
                edgecolors="none",
                zorder=2,
            )

        # Her R sınıfı için 2B Pareto cephesi çizgisi
        for r_cm in (6, 7, 8, 9, 10):
            front = pareto_b[cam]["by_r"][str(r_cm)]["pareto_2d"]
            if not front:
                continue
            front_sorted = sorted(front, key=lambda x: x["width_true_deg"])
            # Çok geniş dejenere kuyruğu (w > 24°) çizimde kırp (okunabilirlik)
            front_vis = [p for p in front_sorted if p["width_true_deg"] <= 24.5]
            if not front_vis:
                front_vis = front_sorted
            fx = [p["width_true_deg"] for p in front_vis]
            fy = [p["psl_worst_true_db"] for p in front_vis]
            ax.plot(
                fx,
                fy,
                "-o",
                color=R_COLORS[r_cm],
                linewidth=2.0,
                markersize=4.5,
                label=f"R ≤ {r_cm} cm Pareto (n={pareto_b[cam]['by_r'][str(r_cm)]['n_valid']})",
                zorder=4,
            )

        # Referans işaretleri (pent10_perfboard & tur1_pareto_perfboard + pent6/pent8)
        ax.scatter(
            [pent10_ref["mainlobe_width_true_deg"]],
            [pent10_ref["psl_worst_true_db"]],
            marker="*",
            s=230,
            color="#000000",
            edgecolors="#ffffff",
            linewidths=0.9,
            zorder=8,
            label=(
                f"pent10_perfboard ({pent10_ref['mainlobe_width_true_deg']:.2f}°, "
                f"{pent10_ref['psl_worst_true_db']:.2f} dB)"
            ),
        )
        ax.scatter(
            [tur1_ref["mainlobe_width_true_deg"]],
            [tur1_ref["psl_worst_true_db"]],
            marker="D",
            s=95,
            color="#e377c2",
            edgecolors="#000000",
            linewidths=0.9,
            zorder=8,
            label=(
                f"tur1_pareto_perfboard ({tur1_ref['mainlobe_width_true_deg']:.2f}°, "
                f"{tur1_ref['psl_worst_true_db']:.2f} dB)"
            ),
        )
        # pent10 kesikli kılavuz çizgileri
        ax.axvline(
            pent10_ref["mainlobe_width_true_deg"],
            color="#444444",
            linestyle=":",
            linewidth=1.0,
            alpha=0.75,
            zorder=1,
        )
        ax.axhline(
            pent10_ref["psl_worst_true_db"],
            color="#444444",
            linestyle=":",
            linewidth=1.0,
            alpha=0.75,
            zorder=1,
        )

        # 3-14 kHz bandında pent10 3-10 kHz hedef genişliğini de dikey referans olarak göster
        if band == "band_3_14":
            ax.axvline(
                pent10_310_w,
                color="#8c564b",
                linestyle="--",
                linewidth=1.2,
                alpha=0.8,
                zorder=1,
                label=f"pent10 @ 3–10 kHz genişlik ({pent10_310_w:.2f}°)",
            )

        # pent8 ve pent6 referans noktaları (sadece top modunda geçerli, bilgi amaçlı her iki panelde küçük üçgen)
        for rname, rcm_ref in (("pent8_perfboard", 8), ("pent6_perfboard", 6)):
            if rname in refs and cam == "top":
                rb = refs[rname]["psf"]["bands"][band]
                ax.scatter(
                    [rb["mainlobe_width_true_deg"]],
                    [rb["psl_worst_true_db"]],
                    marker="^",
                    s=70,
                    color=R_COLORS[rcm_ref],
                    edgecolors="#000000",
                    linewidths=0.8,
                    zorder=7,
                )
                ax.annotate(
                    f"pent{rcm_ref}",
                    (rb["mainlobe_width_true_deg"], rb["psl_worst_true_db"]),
                    textcoords="offset points",
                    xytext=(5, 5),
                    fontsize=7.5,
                    fontweight="bold",
                    color="#222222",
                )

        # Seçilen en iyi M=6 adayları vurgula
        for cand in summary["selected_candidates"]:
            if cand["m_count"] != 6 or cand["camera_mode"] != cam:
                continue
            cb = cand["psf"]["bands"][band]
            cx = cb["mainlobe_width_true_deg"]
            cy = cb["psl_worst_true_db"]
            ax.scatter(
                [cx],
                [cy],
                marker="P",
                s=115,
                color=R_COLORS[cand["r_class_cm"]],
                edgecolors="#000000",
                linewidths=1.0,
                zorder=9,
            )
            short_lbl = cand["save_name"].replace("_yuksek_yapim", "_YY").replace("_3_14khz", "")
            ax.annotate(
                short_lbl,
                (cx, cy),
                textcoords="offset points",
                xytext=(5, -10),
                fontsize=7.0,
                color="#111111",
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#cccccc", alpha=0.82),
                zorder=10,
            )

        ax.set_title(cam_titles[cam], fontsize=11.5, fontweight="bold")
        ax.set_xlabel("Ana Lob Genişliği — −3 dB Gerçek Ölçek (°)  [← daha dar / daha keskin]", fontsize=10)
        ax.grid(True, linestyle="--", alpha=0.35)
        if band == "band_3_10":
            ax.set_xlim(10.5, 24.0)
            ax.set_ylim(-8.2, -3.5)
        else:
            ax.set_xlim(8.0, 20.5)
            ax.set_ylim(-7.8, -3.5)
        ax.legend(loc="lower right", fontsize=8.0, framealpha=0.92)

    axes[0].set_ylabel("En Kötü Gerçek Ölçek Yan Lob — PSL (dB)  [↓ daha temiz]", fontsize=10)
    fig.suptitle(
        f"Parametrik Geometri Aileleri Pareto Cepheleri (M=6, 2,54 mm Delikli Kart, d_min ≥ 18 mm)\n"
        f"{band_title} — Sol-Alt Köşe Daha İyi",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_top_layouts(summary: dict, out_path: Path) -> None:
    """4 başarı tanımındaki en iyi 12 parametrik yerleşimin delikli kart + kamera + I2S şemaları."""
    cands = summary["selected_candidates"]
    n = len(cands)
    ncols = 3
    nrows = max(1, (n + ncols - 1) // ncols)

    fig, axes = plt.subplots(nrows, ncols, figsize=(15.5, 4.7 * nrows), dpi=160)
    axes_flat = np.atleast_1d(axes).ravel()

    crit_titles = {
        "3.1_R10_daha_iyi": "3.1 (R≤10 cm Daha İyi)",
        "3.2_R8_kompakt": "3.2 (R≤8 cm Kompakt)",
        "3.3_R7_yuksek_bant": "3.3 (R≤7 cm 3–14 kHz)",
        "3.4_M4_R8_yedek": "3.4 (M=4 R≤8 cm Yedek)",
    }

    for idx, ax in enumerate(axes_flat):
        if idx >= n:
            ax.axis("off")
            continue
        c = cands[idx]
        r_mm = c["r_class_cm"] * 10.0
        holes = np.asarray(c["holes_col_row"], dtype=np.int64)
        xy_mm = holes.astype(np.float64) * (PITCH_M * 1e3)

        lim = r_mm + 16.0
        # 2,54 mm delik ızgarası (hafif noktalar)
        nh = int(np.ceil(lim / 2.54))
        g_vals = np.arange(-nh, nh + 1) * 2.54
        gx, gy = np.meshgrid(g_vals, g_vals)
        mask_g = np.hypot(gx, gy) <= r_mm + 8.0
        ax.scatter(gx[mask_g], gy[mask_g], s=2.2, color="#d8d8d8", zorder=1)

        # R_max sınır çemberi
        circ_r = patches.Circle((0, 0), r_mm, fill=False, edgecolor="#555555", linestyle="--", linewidth=1.2, zorder=2)
        ax.add_patch(circ_r)

        # Kamera 30×30 mm kutusu + 7 mm modül güvenlik payı (44×44 yuvarlatılmış yaklaşık çerçeve)
        cam_c = c["camera_center_m"]
        if cam_c is not None:
            cx_mm, cy_mm = cam_c[0] * 1e3, cam_c[1] * 1e3
            cam_box = patches.Rectangle(
                (cx_mm - 15.0, cy_mm - 15.0),
                30.0,
                30.0,
                facecolor="#ff9896",
                edgecolor="#d62728",
                alpha=0.45,
                linewidth=1.4,
                zorder=3,
            )
            ax.add_patch(cam_box)
            keepout = patches.Rectangle(
                (cx_mm - 22.0, cy_mm - 22.0),
                44.0,
                44.0,
                fill=False,
                edgecolor="#d62728",
                linestyle=":",
                linewidth=0.9,
                alpha=0.75,
                zorder=3,
            )
            ax.add_patch(keepout)
            ax.text(
                cx_mm,
                cy_mm,
                "KAM",
                ha="center",
                va="center",
                fontsize=7.0,
                fontweight="bold",
                color="#8b0000",
                zorder=6,
            )

        # Geometrik en kısa I2S çiftleri
        pairs = c["yapim_kolayligi"]["i2s_pairs_geom"]
        for p_i, (a, b) in enumerate(pairs):
            ax.plot(
                [xy_mm[a, 0], xy_mm[b, 0]],
                [xy_mm[a, 1], xy_mm[b, 1]],
                linestyle="--",
                linewidth=1.5,
                color=PAIR_COLORS[p_i % len(PAIR_COLORS)],
                alpha=0.75,
                zorder=4,
            )

        # Fiziksel 14 mm çaplı (r=7 mm) INMP441 modülleri ve delik merkezleri
        for mi, ((mx, my), (hc, hr)) in enumerate(zip(xy_mm, holes)):
            m_circ = patches.Circle(
                (mx, my),
                7.0,
                facecolor="#aec7e8",
                edgecolor="#1f77b4",
                alpha=0.72,
                linewidth=1.2,
                zorder=5,
            )
            ax.add_patch(m_circ)
            ax.plot(mx, my, "o", color="#0b3c6d", markersize=3.5, zorder=6)
            ax.annotate(
                f"M{mi}({hc},{hr})",
                (mx, my),
                textcoords="offset points",
                xytext=(4, 5),
                fontsize=6.5,
                fontweight="bold",
                color="#111111",
                bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.72),
                zorder=7,
            )

        b10 = c["psf"]["bands"]["band_3_10"]
        b14 = c["psf"]["bands"]["band_3_14"]
        is_314 = c["criterion"] == "3.3_R7_yuksek_bant"
        main_b = b14 if is_314 else b10
        b_tag = "3–14k" if is_314 else "3–10k"

        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal", "box")
        ax.axhline(0, color="#aaaaaa", linewidth=0.6, zorder=1)
        ax.axvline(0, color="#aaaaaa", linewidth=0.6, zorder=1)
        ax.set_xlabel("x (mm)", fontsize=8.5)
        ax.set_ylabel("y (mm)", fontsize=8.5)
        ax.tick_params(labelsize=7.5)

        title = (
            f"{crit_titles.get(c['criterion'], c['criterion'])} — {c['save_name']}\n"
            f"{c['subfamily']} | cam={c['camera_mode']} (par={c['parallax_offset_mm']:.0f} mm) | "
            f"Yapım: {c['yapim_kolayligi']['sinif']} ({c['yapim_kolayligi']['puan']}/10)"
        )
        ax.set_title(title, fontsize=8.6, fontweight="bold")

        footer = (
            f"{b_tag}: w={main_b['mainlobe_width_true_deg']:.2f}° | "
            f"PSL(gerçek)={main_b['psl_worst_true_db']:.2f} dB (eski {main_b['psl_worst_legacy_db']:.2f}) | "
            f"Sızıntı={main_b['fov_leak_worst_true_db']:.2f} dB\n"
            f"r_max={c['r_max_actual_mm']:.1f} mm | d_min={c['min_spacing_actual_mm']:.1f} mm | "
            f"Kart≈{c['board_xy_mm'][0]:.0f}×{c['board_xy_mm'][1]:.0f} mm"
        )
        ax.text(
            0.5,
            -0.19,
            footer,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=7.3,
            color="#222222",
            bbox=dict(boxstyle="round,pad=0.25", fc="#f7f7f7", ec="#cccccc"),
        )

    fig.suptitle(
        "Dört Başarı Tanımı İçin En İyi Parametrik Delikli Kart Yerleşimleri (2,54 mm Izgara, d_min ≥ 18 mm)",
        fontsize=13.5,
        fontweight="bold",
        y=0.992,
    )
    fig.tight_layout(rect=(0, 0.02, 1, 0.975), h_pad=2.9, w_pad=1.6)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Parametrik aile Pareto ve yerleşim grafikleri")
    parser.add_argument("--quick", action="store_true", help="quick_check özetinden grafik üret")
    parser.add_argument("--summary", type=str, default=None, help="sweep_summary.json yolu")
    parser.add_argument("--out-dir", type=str, default=None, help="PNG çıktı klasörü")
    args = parser.parse_args()

    base_dir = Path(__file__).resolve().parent
    if args.summary is not None:
        summary_path = Path(args.summary)
    elif args.quick:
        summary_path = base_dir / "logs" / "quick_check" / "sweep_summary.json"
    else:
        summary_path = base_dir / "logs" / "sweep_summary.json"

    if args.out_dir is not None:
        out_dir = Path(args.out_dir)
    elif args.quick:
        out_dir = base_dir / "logs" / "quick_check"
    else:
        out_dir = base_dir

    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    plot_pareto_band(summary, "band_3_10", out_dir / "pareto_r6_r10_3_10.png")
    plot_pareto_band(summary, "band_3_14", out_dir / "pareto_r6_r10_3_14.png")
    plot_top_layouts(summary, out_dir / "family_top_layouts.png")
    print(f"Grafikler kaydedildi: {out_dir}")


if __name__ == "__main__":
    main()
