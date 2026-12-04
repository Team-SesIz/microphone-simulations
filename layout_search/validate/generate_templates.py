"""1:1 Gerçek Ölçekli A4 Yatay (297 × 210 mm) Delikli Kart PDF Şablon Üreteci (`@validate`).

Özellikler:
  - Kesin A4 yatay sayfa: `figsize=(297/25.4, 210/25.4)` (`bbox_inches` KULLANILMAZ, %100 1:1 ölçek).
  - 2,54 mm (0,1 inç) delikli kart ızgarası + fiziksel kart sınırı (`span + 30 mm`).
  - Mikrofon delik merkezleri (`M0..M5` / `M0..M3`) + `14 mm` çaplı (`r = 7 mm`) INMP441 modül çemberleri.
  - `30 × 30 mm` kamera bölgesi (`camera_center_m`) + merkez artısı.
  - En iyi I2S çift eşleştirmesi (`robustness_i2s["best_partition"]`), renk kodlu hatlar,
    UNO Q SAI pinleri ve L (`GND`) / R (`3,3V`) atamaları.
  - Yatay `100 mm` ve dikey `100 mm` kesin 1:1 kalibrasyon kontrol çubukları.
  - Belirgin `"%100 ölçekte yazdırın"` uyarısı ve `(col, row)` + `(x, y) mm` delik tablosu.
  - PDF `/MediaBox` + JSON koordinat karşılaştırmalı doğrulama logu (`logs/template_verification.log`).

Kullanım:
  .venv/bin/python layout_search/validate/generate_templates.py --quick
  .venv/bin/python layout_search/validate/generate_templates.py --cids <cid1> <cid2>
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path
from typing import Any

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_validate")

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from layout_search.harness import (  # noqa: E402
    DEFAULT_BOARD_MARGIN_M,
    DEFAULT_CAMERA_HALF_BOX_M,
    DEFAULT_MIC_RADIUS_M,
    PITCH_M,
    holes_to_pos,
    load_candidate_json,
)
from layout_search.validate.eval_engine import VALIDATE_DIR  # noqa: E402

TEMPLATES_DIR = REPO_ROOT / "layout_search" / "templates"
A4_W_MM = 297.0
A4_H_MM = 210.0
MM_PER_INCH = 25.4
PT_PER_MM = 72.0 / MM_PER_INCH

I2S_COLORS = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd"]
I2S_PINS = [
    "Hat 1: D11 (SAI2_SD_A)",
    "Hat 2: A4 (SAI1_SD_A)",
    "Hat 3: JMISC-P6 (SAI1_SD_B)",
    "Hat 4: Ek SAI",
]


def _parse_pdf_mediabox_mm(pdf_path: Path) -> tuple[float, float] | None:
    """`pypdf` olmadan ham PDF baytlarından `/MediaBox` boyutunu mm cinsinden okur."""
    raw = pdf_path.read_bytes()
    m = re.search(
        rb"/MediaBox\s*\[\s*([0-9.\-]+)\s+([0-9.\-]+)\s+([0-9.\-]+)\s+([0-9.\-]+)\s*\]",
        raw,
    )
    if not m:
        return None
    x0, y0, x1, y1 = (float(m.group(i)) for i in range(1, 5))
    return (round((x1 - x0) / PT_PER_MM, 3), round((y1 - y0) / PT_PER_MM, 3))


def _choose_i2s_pairs(entry: dict[str, Any]) -> tuple[list[list[int]], str]:
    """Önce S-dayanıklılık `best_partition`, yoksa JSON `i2s_pairs`, yoksa sırayla çiftler."""
    sc = entry.get("scenarios_3_10") or {}
    bp = ((sc.get("robustness_i2s") or {}).get("best_partition") or {}).get("i2s_pairs")
    if bp:
        worst_deg = sc["robustness_i2s"]["best_partition"]["worst_pair_median_deg"]
        return [[int(a), int(b)] for a, b in bp], f"I2S 1-örnek en iyi bölme (en kötü çift {worst_deg:.2f}°)"
    stored = entry.get("stored_i2s_pairs")
    if stored:
        return [[int(a), int(b)] for a, b in stored], "JSON geometrik çiftleme"
    m = len(entry["holes_col_row"])
    return [[2 * i, 2 * i + 1] for i in range(m // 2)], "Varsayılan sıralı çiftleme"


def render_template_pdf(
    entry: dict[str, Any],
    pdf_path: Path,
    subtitle_tr: str = "",
) -> dict[str, Any]:
    """Tek bir finalist aday için %100 1:1 ölçekli A4 yatay PDF şablonu üretir ve doğrular."""
    spec = entry["spec"]
    holes = np.asarray(entry["holes_col_row"], dtype=np.int64)
    pos_m = holes_to_pos(holes, pitch_m=PITCH_M)
    xy_mm = pos_m[:, :2] * 1e3
    M = int(holes.shape[0])

    constraints = entry["constraints"]
    cam = constraints["camera"]
    cam_mode = str(spec["camera_mode"])
    cam_xy_mm = (
        np.asarray(cam["camera_center_m"], dtype=np.float64) * 1e3
        if cam.get("camera_center_m") is not None
        else np.array([0.0, 0.0])
    )
    half_box_mm = DEFAULT_CAMERA_HALF_BOX_M * 1e3  # 15.0 mm (30x30 mm)
    mic_r_mm = DEFAULT_MIC_RADIUS_M * 1e3  # 7.0 mm (14 mm çap)
    margin_mm = DEFAULT_BOARD_MARGIN_M * 1e3  # 15.0 mm
    pitch_mm = PITCH_M * 1e3  # 2.54 mm

    i2s_pairs, i2s_source = _choose_i2s_pairs(entry)
    mic_to_pair: dict[int, tuple[int, str]] = {}
    for p_idx, (a, b) in enumerate(i2s_pairs):
        mic_to_pair[a] = (p_idx, "L (GND)")
        mic_to_pair[b] = (p_idx, "R (3,3V)")

    # Sayfa geometrisi (mm): A4 yatay 297 × 210 mm
    fig = plt.figure(figsize=(A4_W_MM / MM_PER_INCH, A4_H_MM / MM_PER_INCH))
    fig.patch.set_facecolor("white")

    # Sol 1:1 çizim ekseni: kesin fiziksel boyut = 204 × 198 mm (x=[4..208], y=[6..204])
    board_left_mm = 4.0
    board_bottom_mm = 6.0
    board_w_mm = 204.0
    board_h_mm = 198.0

    ax = fig.add_axes(
        [
            board_left_mm / A4_W_MM,
            board_bottom_mm / A4_H_MM,
            board_w_mm / A4_W_MM,
            board_h_mm / A4_H_MM,
        ]
    )

    # Veri sınırlarını kesin 1:1 ölçekte ayarla (1 veri birimi == 1,0000 mm)
    x_min_m, x_max_m = float(np.min(xy_mm[:, 0])), float(np.max(xy_mm[:, 0]))
    y_min_m, y_max_m = float(np.min(xy_mm[:, 1])), float(np.max(xy_mm[:, 1]))
    cx_view = 0.5 * (x_min_m + x_max_m)
    cy_view = 0.5 * (y_min_m + y_max_m)
    xlim = (cx_view - 0.5 * board_w_mm, cx_view + 0.5 * board_w_mm)
    ylim = (cy_view - 0.5 * board_h_mm, cy_view + 0.5 * board_h_mm)
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_aspect("equal", adjustable="box")

    # Fiziksel kart çerçevesi (mikrofon açıklığı + her yönde 15 mm pay; 204x198 sınırına sığdır)
    bx0 = max(xlim[0] + 1.0, x_min_m - margin_mm)
    bx1 = min(xlim[1] - 1.0, x_max_m + margin_mm)
    by0 = max(ylim[0] + 1.0, y_min_m - margin_mm)
    by1 = min(ylim[1] - 1.0, y_max_m + margin_mm)
    board_rect = patches.Rectangle(
        (bx0, by0),
        bx1 - bx0,
        by1 - by0,
        linewidth=1.1,
        edgecolor="#222222",
        facecolor="#fcfcfa",
        linestyle="-",
        zorder=1,
    )
    ax.add_patch(board_rect)

    # 2,54 mm delikli kart ızgarası (kart sınırı içinde her tam sayı delik)
    c_lo = int(np.ceil((bx0 + 1.0) / pitch_mm))
    c_hi = int(np.floor((bx1 - 1.0) / pitch_mm))
    r_lo = int(np.ceil((by0 + 1.0) / pitch_mm))
    r_hi = int(np.floor((by1 - 1.0) / pitch_mm))
    cols = np.arange(c_lo, c_hi + 1, dtype=np.float64) * pitch_mm
    rows = np.arange(r_lo, r_hi + 1, dtype=np.float64) * pitch_mm
    gx, gy = np.meshgrid(cols, rows)
    ax.scatter(gx.ravel(), gy.ravel(), s=1.1, c="#b8b8b8", marker=".", linewidths=0, zorder=2)

    # Her 5 delikte (12,7 mm = 0,5 inç) ince kılavuz çizgileri
    for c_idx in range(c_lo, c_hi + 1):
        if c_idx % 5 == 0:
            lw = 0.55 if c_idx == 0 else 0.25
            col = "#555555" if c_idx == 0 else "#d6d6d6"
            ax.plot([c_idx * pitch_mm, c_idx * pitch_mm], [by0, by1], color=col, lw=lw, ls="--" if c_idx == 0 else "-", zorder=2)
    for r_idx in range(r_lo, r_hi + 1):
        if r_idx % 5 == 0:
            lw = 0.55 if r_idx == 0 else 0.25
            col = "#555555" if r_idx == 0 else "#d6d6d6"
            ax.plot([bx0, bx1], [r_idx * pitch_mm, r_idx * pitch_mm], color=col, lw=lw, ls="--" if r_idx == 0 else "-", zorder=2)

    # Dış yarıçap referans çemberi (R_max sınıfı)
    r_class_mm = float(spec["r_max_m"]) * 1e3
    r_circle = patches.Circle(
        (0.0, 0.0),
        r_class_mm,
        fill=False,
        edgecolor="#888888",
        linewidth=0.7,
        linestyle=":",
        zorder=3,
    )
    ax.add_patch(r_circle)

    # Orijin (0, 0) işareti
    ax.plot(0.0, 0.0, marker="+", color="#444444", markersize=7, markeredgewidth=0.9, zorder=4)

    # 30 × 30 mm kamera bölgesi
    cam_rect = patches.Rectangle(
        (cam_xy_mm[0] - half_box_mm, cam_xy_mm[1] - half_box_mm),
        2.0 * half_box_mm,
        2.0 * half_box_mm,
        linewidth=1.2,
        edgecolor="#e67e22",
        facecolor="#fdebd0",
        alpha=0.55,
        hatch="///",
        zorder=4,
    )
    ax.add_patch(cam_rect)
    ax.plot(cam_xy_mm[0], cam_xy_mm[1], marker="+", color="#b95c00", markersize=6, markeredgewidth=1.0, zorder=5)
    ax.text(
        cam_xy_mm[0],
        cam_xy_mm[1] - half_box_mm + 2.2,
        f"KAMERA\n30×30 mm\n({cam_xy_mm[0]:.1f}, {cam_xy_mm[1]:.1f})",
        ha="center",
        va="bottom",
        fontsize=6.2,
        fontweight="bold",
        color="#8a4200",
        zorder=6,
    )

    # I2S çift bağlantı çizgileri (etiket t=0.26 noktasında, merkez kamera kutusundan uzak)
    for p_idx, (a, b) in enumerate(i2s_pairs):
        col = I2S_COLORS[p_idx % len(I2S_COLORS)]
        ax.plot(
            [xy_mm[a, 0], xy_mm[b, 0]],
            [xy_mm[a, 1], xy_mm[b, 1]],
            color=col,
            linewidth=1.45,
            linestyle="-.",
            alpha=0.78,
            zorder=5,
        )
        # Kamera kutusuna çarpmayacak nokta seç (t=0.25 veya t=0.75)
        t_lbl = 0.25
        lx = (1.0 - t_lbl) * xy_mm[a, 0] + t_lbl * xy_mm[b, 0]
        ly = (1.0 - t_lbl) * xy_mm[a, 1] + t_lbl * xy_mm[b, 1]
        if abs(lx - cam_xy_mm[0]) < half_box_mm + 8.0 and abs(ly - cam_xy_mm[1]) < half_box_mm + 8.0:
            t_lbl = 0.75
            lx = (1.0 - t_lbl) * xy_mm[a, 0] + t_lbl * xy_mm[b, 0]
            ly = (1.0 - t_lbl) * xy_mm[a, 1] + t_lbl * xy_mm[b, 1]
        ax.text(
            lx,
            ly,
            f"I2S-{p_idx + 1}",
            ha="center",
            va="center",
            fontsize=6.2,
            fontweight="bold",
            color=col,
            bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "edgecolor": col, "linewidth": 0.7, "alpha": 0.94},
            zorder=8,
        )

    # Mikrofon delik merkezleri + Ø14 mm modül çemberleri
    for i in range(M):
        xm, ym = float(xy_mm[i, 0]), float(xy_mm[i, 1])
        c_h, r_h = int(holes[i, 0]), int(holes[i, 1])
        p_idx, lr_str = mic_to_pair.get(i, (0, "?"))
        col = I2S_COLORS[p_idx % len(I2S_COLORS)]

        # 14 mm çap (r = 7 mm) INMP441 modül dairesi
        mod_circ = patches.Circle(
            (xm, ym),
            mic_r_mm,
            facecolor="white",
            edgecolor=col,
            linewidth=1.35,
            alpha=0.88,
            zorder=6,
        )
        ax.add_patch(mod_circ)

        # Delik merkezi (+ ve iç nokta)
        ax.plot([xm - 2.2, xm + 2.2], [ym, ym], color="#111111", lw=0.8, zorder=7)
        ax.plot([xm, xm], [ym - 2.2, ym + 2.2], color="#111111", lw=0.8, zorder=7)
        ax.scatter([xm], [ym], s=14, c=col, edgecolor="#111111", linewidths=0.6, zorder=8)

        # Sınır-güvenli etiket yerleştirme (çerçeve dışına taşmayı engeller)
        if xm - xlim[0] < 32.0:
            dx_lbl, ha = 9.5, "left"
        elif xlim[1] - xm < 32.0:
            dx_lbl, ha = -9.5, "right"
        elif xm >= 0.0:
            dx_lbl, ha = 9.5, "left"
        else:
            dx_lbl, ha = -9.5, "right"

        if ylim[1] - ym < 24.0:
            dy_lbl = -8.5
        elif ym - ylim[0] < 22.0:
            dy_lbl = 8.5
        elif ym >= 0.0:
            dy_lbl = 7.0
        else:
            dy_lbl = -7.0

        lr_short = lr_str.split()[0]
        ax.text(
            xm + dx_lbl,
            ym + dy_lbl,
            f"M{i} [{lr_short}]\n({c_h:+d},{r_h:+d})",
            ha=ha,
            va="center",
            fontsize=6.4,
            fontweight="bold",
            color="#111111",
            bbox={"boxstyle": "round,pad=0.16", "facecolor": "white", "edgecolor": col, "linewidth": 0.65, "alpha": 0.94},
            zorder=9,
        )

    # Çizim kenar çerçevesi (eksen yazısı gizli, temiz teknik çizim)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor("#cccccc")
        sp.set_linewidth(0.5)
    # Alt bilgi şeridi (üst köşeyi kapatmadan temiz alt not)
    ax.text(
        xlim[0] + 2.0,
        ylim[0] + 1.8,
        f"1:1 DELİKLİ KART (2,54 mm) • {spec['cid']} • Ön görünüş (+x sağ, +y yukarı) • R={r_class_mm:.0f} mm • Modül Ø14 mm • Kart ~{constraints['board']['board_xy_mm'][0]:.1f}×{constraints['board']['board_xy_mm'][1]:.1f} mm",
        ha="left",
        va="bottom",
        fontsize=5.8,
        fontweight="bold",
        color="#222222",
        bbox={"boxstyle": "square,pad=0.18", "facecolor": "white", "edgecolor": "#bbbbbb", "linewidth": 0.4, "alpha": 0.92},
        zorder=10,
    )

    # ---- Kesin 1:1 YATAY 100 mm Kontrol Çubuğu (sağ alt: x=[190..290 mm], y=[4..13 mm]) ----
    ax_rh = fig.add_axes([190.0 / A4_W_MM, 4.0 / A4_H_MM, 100.0 / A4_W_MM, 11.0 / A4_H_MM])
    ax_rh.set_xlim(0.0, 100.0)
    ax_rh.set_ylim(0.0, 11.0)
    ax_rh.set_aspect("equal", adjustable="box")
    ax_rh.axis("off")
    # Siyah/beyaz 10 mm damalı cetvel çubuğu (tam 100,00 mm)
    for k in range(10):
        fc = "#111111" if k % 2 == 0 else "white"
        ax_rh.add_patch(
            patches.Rectangle((k * 10.0, 4.0), 10.0, 2.8, facecolor=fc, edgecolor="#111111", linewidth=0.7)
        )
    for mm_t in range(0, 101, 5):
        h_t = 1.6 if mm_t % 10 == 0 else 0.9
        ax_rh.plot([mm_t, mm_t], [4.0 - h_t, 4.0], color="#111111", lw=0.6)
        if mm_t % 20 == 0:
            ax_rh.text(mm_t, 1.8, f"{mm_t}", ha="center", va="top", fontsize=5.8, color="#111111")
    ax_rh.text(50.0, 7.6, "100 mm KONTROL ÇUBUĞU (YATAY — CETVELLE DOĞRULAYIN)", ha="center", va="bottom", fontsize=6.2, fontweight="bold", color="#111111")

    # ---- Kesin 1:1 DİKEY 100 mm Kontrol Çubuğu (en sağ kenar: x=[286..294 mm], y=[22..122 mm]) ----
    ax_rv = fig.add_axes([285.5 / A4_W_MM, 24.0 / A4_H_MM, 9.0 / A4_W_MM, 100.0 / A4_H_MM])
    ax_rv.set_xlim(0.0, 9.0)
    ax_rv.set_ylim(0.0, 100.0)
    ax_rv.set_aspect("equal", adjustable="box")
    ax_rv.axis("off")
    for k in range(10):
        fc = "#111111" if k % 2 == 0 else "white"
        ax_rv.add_patch(
            patches.Rectangle((3.0, k * 10.0), 2.5, 10.0, facecolor=fc, edgecolor="#111111", linewidth=0.7)
        )
    for mm_t in range(0, 101, 20):
        ax_rv.text(6.2, mm_t, f"{mm_t}", ha="left", va="center", fontsize=5.2, color="#111111")
    ax_rv.text(1.5, 50.0, "100 mm DİKEY", ha="center", va="center", rotation=90, fontsize=5.8, fontweight="bold", color="#111111")

    # ---- Sağ Bilgi Paneli (x=[211..284 mm], y=[20..204 mm]) ----
    ax_info = fig.add_axes([211.0 / A4_W_MM, 20.0 / A4_H_MM, 73.5 / A4_W_MM, 184.0 / A4_H_MM])
    ax_info.set_xlim(0.0, 1.0)
    ax_info.set_ylim(0.0, 1.0)
    ax_info.axis("off")

    # Uyarı kutusu
    warn_box = patches.FancyBboxPatch(
        (0.0, 0.905),
        1.0,
        0.095,
        boxstyle="round,pad=0.012",
        facecolor="#fdecea",
        edgecolor="#c0392b",
        linewidth=1.3,
    )
    ax_info.add_patch(warn_box)
    ax_info.text(
        0.5,
        0.968,
        "UYARI: %100 ÖLÇEKTE YAZDIRIN!",
        ha="center",
        va="center",
        fontsize=8.0,
        fontweight="bold",
        color="#a93226",
    )
    ax_info.text(
        0.5,
        0.928,
        "A4 Yatay (297×210 mm) • Actual Size / Ölçek=%100\nDelmeden önce 100 mm çubukları cetvelle ölçün.",
        ha="center",
        va="center",
        fontsize=6.1,
        color="#641e16",
    )

    # Aday özeti
    psf310 = entry["psf"]["bands"]["band_3_10"]
    psf314 = entry["psf"]["bands"]["band_3_14"]
    sc310 = entry.get("scenarios_3_10") or {}
    yk = entry["yapim_kolayligi"]
    r_act = constraints["r_max_actual_m"] * 1e3
    d_min = constraints["min_spacing_actual_m"] * 1e3
    par_mm = cam["parallax_offset_m"] * 1e3

    summary_txt = (
        f"Aday: {spec['cid']}\n"
        f"{subtitle_tr or spec.get('note', '')}\n"
        f"M={M} mik | R={r_act:.2f} mm (sınıf ≤{r_class_mm:.0f} mm) | d_min={d_min:.1f} mm\n"
        f"Kamera: {cam_mode} ({cam_xy_mm[0]:.1f}, {cam_xy_mm[1]:.1f} mm; paralaks {par_mm:.1f} mm)\n"
        f"Yapım Kolaylığı: {yk['sinif']} ({yk['puan']}/10)\n"
        f"PSF 3–10 kHz: w={psf310['mainlobe_width_true_deg']:.2f}°, PSL={psf310['psl_worst_true_db']:.2f} dB\n"
        f"PSF 3–14 kHz: w={psf314['mainlobe_width_true_deg']:.2f}°, PSL={psf314['psl_worst_true_db']:.2f} dB"
    )
    if sc310:
        summary_txt += (
            f"\nN={sc310['meta']['n_trials']} Oda (3–10k): S1={sc310['S1_snr20']['median_deg']:.2f}°, "
            f"S3=%{sc310['S3_two_src_3d']['hit_rate']*100:.1f}, S4=%{sc310['S4_out_of_fov']['hit_rate']*100:.1f}"
        )
    ax_info.text(
        0.01,
        0.885,
        summary_txt,
        ha="left",
        va="top",
        fontsize=6.2,
        linespacing=1.35,
        color="#1a1a1a",
    )

    # Delik Koordinatları Tablosu
    ax_info.text(0.01, 0.635, "Delik Koordinatları (2,54 mm adım) & I2S Ataması:", ha="left", va="bottom", fontsize=6.8, fontweight="bold", color="#111111")

    table_y = 0.618
    row_h = 0.044
    headers = ["Mik", "(col,row)", "x (mm)", "y (mm)", "I2S", "L/R"]
    col_xs = [0.01, 0.13, 0.35, 0.54, 0.72, 0.85]
    ax_info.add_patch(patches.Rectangle((0.0, table_y - row_h + 0.008), 1.0, row_h, facecolor="#eaecee", edgecolor="#999999", linewidth=0.5))
    for cx, htxt in zip(col_xs, headers):
        ax_info.text(cx, table_y - 0.014, htxt, ha="left", va="center", fontsize=6.0, fontweight="bold", color="#111111")

    for i in range(M):
        ry = table_y - (i + 1) * row_h
        c_h, r_h = int(holes[i, 0]), int(holes[i, 1])
        xm, ym = float(xy_mm[i, 0]), float(xy_mm[i, 1])
        p_idx, lr_str = mic_to_pair.get(i, (0, "?"))
        col = I2S_COLORS[p_idx % len(I2S_COLORS)]
        bg = "#ffffff" if i % 2 == 0 else "#f8f9fa"
        ax_info.add_patch(patches.Rectangle((0.0, ry - row_h + 0.008), 1.0, row_h, facecolor=bg, edgecolor="#cccccc", linewidth=0.4))
        vals = [f"M{i}", f"({c_h:+d},{r_h:+d})", f"{xm:+6.2f}", f"{ym:+6.2f}", f"Hat {p_idx + 1}", lr_str.split()[0]]
        for j_c, (cx, vtxt) in enumerate(zip(col_xs, vals)):
            ax_info.text(
                cx,
                ry - 0.014,
                vtxt,
                ha="left",
                va="center",
                fontsize=6.0,
                fontweight="bold" if j_c in (0, 4) else "normal",
                color=col if j_c in (0, 4) else "#111111",
            )

    # I2S Kablolama & UNO Q Bağlantı Notu
    y_i2s = table_y - (M + 1) * row_h - 0.025
    ax_info.text(0.01, y_i2s, "I2S Çift Eşleştirmesi & UNO Q Pinleri:", ha="left", va="top", fontsize=6.7, fontweight="bold", color="#111111")
    ax_info.text(0.01, y_i2s - 0.032, f"Seçim: {i2s_source}", ha="left", va="top", fontsize=5.8, color="#444444")

    for p_idx, (a, b) in enumerate(i2s_pairs):
        col = I2S_COLORS[p_idx % len(I2S_COLORS)]
        yy = y_i2s - 0.068 - p_idx * 0.042
        ax_info.add_patch(patches.Rectangle((0.01, yy - 0.014), 0.045, 0.024, facecolor=col, edgecolor="#111111", linewidth=0.5))
        pin_lbl = I2S_PINS[p_idx] if p_idx < len(I2S_PINS) else f"Hat {p_idx + 1}"
        ax_info.text(
            0.07,
            yy - 0.002,
            f"{pin_lbl}\n  M{a} = Sol (L/R→GND),  M{b} = Sağ (L/R→3,3V)",
            ha="left",
            va="center",
            fontsize=5.8,
            color="#111111",
        )

    y_bot = y_i2s - 0.075 - len(i2s_pairs) * 0.042 - 0.02
    ax_info.text(
        0.01,
        max(0.02, y_bot),
        "Ortak Saat (yıldız + 33 Ω): SCK=D13(PB13), WS=A5(PC0)\n"
        "Besleme: 3,3V (JMISC 1,8V pinlerine 3,3V VERMEYİN!)\n"
        "Montaj: Sert plaka, Δz ≤ ±1 mm (z sapması hatayı 4× büyütür).\n"
        "Ön/arka bastırma: Kapalı gövde + 25–30 mm akustik sünger.",
        ha="left",
        va="top",
        fontsize=5.7,
        linespacing=1.35,
        color="#333333",
    )

    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    # DİKKAT: bbox_inches='tight' KESİNLİKLE KULLANILMAZ; A4 1:1 ölçek bozulur!
    fig.savefig(pdf_path, format="pdf", dpi=300)

    # ---- Ölçek ve Koordinat Doğrulaması ----
    fig_w_in, fig_h_in = fig.get_size_inches()
    fig_w_mm = fig_w_in * MM_PER_INCH
    fig_h_mm = fig_h_in * MM_PER_INCH
    pos_box = ax.get_position()
    ax_w_mm = pos_box.width * fig_w_mm
    ax_h_mm = pos_box.height * fig_h_mm
    data_w_mm = xlim[1] - xlim[0]
    data_h_mm = ylim[1] - ylim[0]
    scale_x = ax_w_mm / data_w_mm
    scale_y = ax_h_mm / data_h_mm

    rh_box = ax_rh.get_position()
    ruler_h_mm = rh_box.width * fig_w_mm
    rv_box = ax_rv.get_position()
    ruler_v_mm = rv_box.height * fig_h_mm

    plt.close(fig)

    mediabox_mm = _parse_pdf_mediabox_mm(pdf_path)

    # Kaynak JSON ile delik koordinatı karşılaştırması
    json_max_hole_diff = 0
    json_max_mm_diff = 0.0
    source_json = spec.get("json_path")
    if source_json and Path(source_json).exists():
        src = load_candidate_json(source_json)
        src_holes = np.asarray(src["holes_col_row"], dtype=np.int64)
        src_mics_mm = np.asarray(src["mics_m"], dtype=np.float64)[:, :2] * 1e3
        json_max_hole_diff = int(np.max(np.abs(src_holes - holes)))
        json_max_mm_diff = float(np.max(np.abs(src_mics_mm - xy_mm)))

    page_ok = bool(
        mediabox_mm is not None
        and abs(mediabox_mm[0] - A4_W_MM) <= 0.1
        and abs(mediabox_mm[1] - A4_H_MM) <= 0.1
    )
    scale_ok = bool(
        abs(scale_x - 1.0) <= 1e-6
        and abs(scale_y - 1.0) <= 1e-6
        and abs(ruler_h_mm - 100.0) <= 1e-4
        and abs(ruler_v_mm - 100.0) <= 1e-4
    )
    coord_ok = bool(json_max_hole_diff == 0 and json_max_mm_diff <= 1e-3)

    return {
        "cid": spec["cid"],
        "pdf_path": str(pdf_path),
        "source_json": source_json or f"harness_reference:{spec.get('ref_name')}",
        "valid": bool(page_ok and scale_ok and coord_ok),
        "matplotlib_page_mm": [round(fig_w_mm, 3), round(fig_h_mm, 3)],
        "pdf_mediabox_mm": list(mediabox_mm) if mediabox_mm else None,
        "scale_ratio_xy": [round(scale_x, 8), round(scale_y, 8)],
        "ruler_horiz_mm": round(ruler_h_mm, 4),
        "ruler_vert_mm": round(ruler_v_mm, 4),
        "json_max_hole_diff": json_max_hole_diff,
        "json_max_mm_diff": round(json_max_mm_diff, 6),
        "holes_col_row": holes.tolist(),
        "xy_mm": np.round(xy_mm, 3).tolist(),
        "camera_center_mm": np.round(cam_xy_mm, 3).tolist(),
        "i2s_pairs": i2s_pairs,
        "i2s_source": i2s_source,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="1:1 A4 yatay delikli kart PDF şablon üreteci")
    parser.add_argument("--quick", action="store_true", help="Quick sonuçlarından logs/quick_check/ altına test PDF üret")
    parser.add_argument("--results", type=str, default=None, help="Girdi results.json yolu")
    parser.add_argument("--cids", nargs="+", default=None, help="Şablon üretilecek aday ID'leri (en fazla 2)")
    parser.add_argument("--out-dir", type=str, default=None, help="PDF çıktı klasörü")
    args = parser.parse_args()

    if args.quick:
        res_path = Path(args.results) if args.results else VALIDATE_DIR / "logs" / "quick_check" / "results_quick.json"
        out_dir = Path(args.out_dir) if args.out_dir else VALIDATE_DIR / "logs" / "quick_check" / "templates_quick"
        log_path = VALIDATE_DIR / "logs" / "quick_check" / "template_verification.log"
    else:
        res_path = Path(args.results) if args.results else VALIDATE_DIR / "results.json"
        out_dir = Path(args.out_dir) if args.out_dir else TEMPLATES_DIR
        log_path = VALIDATE_DIR / "logs" / "template_verification.log"

    data = json.loads(res_path.read_text(encoding="utf-8"))
    cands = data["candidates"]

    cids = args.cids or ["pent10_perfboard", "pent8_perfboard"]
    lines = [
        "=" * 92,
        f"1:1 DELİKLİ KART PDF ŞABLON DOĞRULAMA LOGU (kaynak={res_path})",
        "=" * 92,
    ]
    reports = []
    for cid in cids:
        if cid not in cands:
            raise KeyError(f"Aday results.json içinde bulunamadı: {cid}")
        pdf_path = out_dir / f"{cid}_A4_1to1.pdf"
        rep = render_template_pdf(cands[cid], pdf_path)
        reports.append(rep)
        status = "PASS" if rep["valid"] else "FAIL"
        lines.append(
            f"[{status}] {cid} -> {pdf_path}\n"
            f"  Kaynak JSON        : {rep['source_json']}\n"
            f"  Sayfa (matplotlib) : {rep['matplotlib_page_mm'][0]:.2f} × {rep['matplotlib_page_mm'][1]:.2f} mm\n"
            f"  Sayfa (PDF Box)    : {rep['pdf_mediabox_mm']}\n"
            f"  1:1 Ölçek Oranı    : x={rep['scale_ratio_xy'][0]:.8f}, y={rep['scale_ratio_xy'][1]:.8f}\n"
            f"  Kontrol Çubukları  : yatay={rep['ruler_horiz_mm']:.3f} mm, dikey={rep['ruler_vert_mm']:.3f} mm\n"
            f"  JSON Farkı         : delik_fark={rep['json_max_hole_diff']}, mm_fark={rep['json_max_mm_diff']:.6f} mm\n"
            f"  Delikler (col,row) : {rep['holes_col_row']}\n"
            f"  Koordinatlar (mm)  : {rep['xy_mm']}\n"
            f"  Kamera (mm)        : {rep['camera_center_mm']}\n"
            f"  I2S Çiftleri       : {rep['i2s_pairs']} ({rep['i2s_source']})"
        )

    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_text = "\n".join(lines) + "\n"
    log_path.write_text(log_text, encoding="utf-8")
    print(log_text, flush=True)


if __name__ == "__main__":
    main()
