"""Optimizasyon sonuçlarından Türkçe yakınsama, Pareto, yerleşim şeması ve duyarlılık grafikleri üretir.

Kullanım:
    .venv/bin/python layout_search/optimizer/make_plots.py
    .venv/bin/python layout_search/optimizer/make_plots.py --quick
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, Rectangle  # noqa: E402
import numpy as np  # noqa: E402

from layout_search.harness import PITCH_M, holes_to_pos  # noqa: E402

OPT_DIR = Path(__file__).resolve().parent
LOGS_DIR = OPT_DIR / "logs"


def _load_summary(summary_path: Path) -> dict:
    return json.loads(summary_path.read_text(encoding="utf-8"))


def plot_convergence(data: dict, out_path: Path) -> None:
    """CMA-ES, DE ve SA yakınsama eğrileri (R=10 cm ve R=8 cm, top)."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), dpi=160)
    targets = [("R10.0cm_top", "R ≤ 10 cm (Üst Kamera, 3–10 kHz)"), ("R8.0cm_top", "R ≤ 8 cm (Üst Kamera, 3–10 kHz)")]
    colors = {"cmaes": "#1f77b4", "de": "#d62728", "sa": "#2ca02c"}
    labels = {"cmaes": "CMA-ES", "de": "Diferansiyel Evrim (DE)", "sa": "Benzetimli Tavlama (SA)"}

    for ax, (key, title) in zip(axes, targets):
        entry = data["m6_band_3_10"].get(key)
        if not entry:
            continue
        for algo, st in entry["algo_stats"].items():
            curves = st.get("curves") or []
            if not curves:
                continue
            # Ortak değerlendirme ekseninde medyan ve en iyi eğriyi çiz
            max_x = max(c["curve"][-1][0] for c in curves if c["curve"])
            xs = np.linspace(1, max_x, 80)
            ys_all = []
            for c in curves:
                pts = c["curve"]
                if len(pts) < 2:
                    continue
                px = np.array([p[0] for p in pts], dtype=float)
                py = np.array([p[1] for p in pts], dtype=float)
                # Tekdüze en-iyi eğrisi
                py = np.minimum.accumulate(py)
                ys_all.append(np.interp(xs, px, py))
            if not ys_all:
                continue
            mat = np.asarray(ys_all)
            med = np.median(mat, axis=0)
            q25 = np.percentile(mat, 25, axis=0)
            q75 = np.percentile(mat, 75, axis=0)
            best = np.min(mat, axis=0)
            col = colors.get(algo, "#555555")
            lbl = labels.get(algo, algo.upper())
            ax.plot(xs, med, color=col, lw=2.0, label=f"{lbl} (medyan, n={len(ys_all)})")
            ax.fill_between(xs, q25, q75, color=col, alpha=0.14)
            ax.plot(xs, best, color=col, lw=1.2, ls="--", alpha=0.85, label=f"{lbl} (en iyi)")

        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_xlabel("Sürekli PSF Değerlendirme Sayısı")
        ax.set_ylabel("Skaler Amaç Skoru (daha düşük = daha iyi)")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8, loc="upper right")

    fig.suptitle("Çoklu-Algoritmalı Yakınsama Karşılaştırması (CMA-ES vs DE vs SA)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _lower_envelope_2d(ws: list[float], ys: list[float]) -> tuple[list[float], list[float]]:
    """2B (genişlik, PSL) alt zarfını (tekdüze Pareto eğrisi) çıkarır."""
    pts = sorted(zip(ws, ys), key=lambda p: (p[0], p[1]))
    out_w, out_y = [], []
    best_y = float("inf")
    for w, y in pts:
        if y < best_y - 1e-9:
            out_w.append(w)
            out_y.append(y)
            best_y = y
    return out_w, out_y


def plot_pareto_3_10(data: dict, out_path: Path) -> None:
    """R = 6..10 cm (top & center) Pareto cepheleri (3–10 kHz, gerçek dB ölçeği)."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.4), dpi=160, sharey=True)
    r_colors = {
        6.0: "#e41a1c",
        6.5: "#f781bf",
        7.0: "#ff7f00",
        7.5: "#a65628",
        8.0: "#984ea3",
        9.0: "#377eb8",
        10.0: "#2ca02c",
    }

    refs = data["references"]
    p10 = refs["pent10_perfboard"]["psf"]["bands"]["band_3_10"]
    tp = refs["tur1_pareto_perfboard"]["psf"]["bands"]["band_3_10"]
    p6 = refs["pent6_perfboard"]["psf"]["bands"]["band_3_10"]
    t8 = refs["tri8_perfboard"]["psf"]["bands"]["band_3_10"]
    floor_db = data["theoretical_bounds"]["M6_R10_3_10"]["asymptotic_1_over_M_db"]

    for ax, cam_mode, title in zip(
        axes,
        ("top", "center"),
        ("Kamera Üstte (camera_mode='top')", "Kamera Merkezde (camera_mode='center', 0 paralaks)"),
    ):
        for key, entry in sorted(data["m6_band_3_10"].items()):
            if not key.endswith(f"_{cam_mode}"):
                continue
            r_val = float(key.split("cm")[0][1:])
            col = r_colors.get(r_val, "#444444")
            front = list(entry["pareto_front"])
            if r_val >= 9.9 and cam_mode in data.get("ceiling_probe_r10", {}):
                front.extend(data["ceiling_probe_r10"][cam_mode]["pareto_front"])
            if not front:
                continue
            ws = [c["psf"]["bands"]["band_3_10"]["mainlobe_width_deg"] for c in front]
            psls = [c["psf"]["bands"]["band_3_10"]["psl_worst_true_db"] for c in front]
            ws_s, psls_s = _lower_envelope_2d(ws, psls)
            ls = "-" if r_val in (6.0, 7.0, 8.0, 9.0, 10.0) else ":"
            ax.scatter(ws, psls, s=14, color=col, alpha=0.28)
            ax.plot(ws_s, psls_s, marker="o", ms=4.5, lw=1.8, ls=ls, color=col, label=f"6-mik R≤{r_val:g} cm")

        # 4-mik R=8 cm de ekle
        m4_key = f"R8.0cm_{cam_mode}"
        if m4_key in data["m4_band_3_10"]:
            f4 = data["m4_band_3_10"][m4_key]["pareto_front"]
            if f4:
                ws4 = [c["psf"]["bands"]["band_3_10"]["mainlobe_width_deg"] for c in f4]
                ps4 = [c["psf"]["bands"]["band_3_10"]["psl_worst_true_db"] for c in f4]
                ws4_s, ps4_s = _lower_envelope_2d(ws4, ps4)
                ax.plot(
                    ws4_s,
                    ps4_s,
                    marker="s",
                    ms=4,
                    lw=1.4,
                    ls="--",
                    color="#555555",
                    label="4-mik R≤8 cm",
                )

        # Referanslar
        ax.scatter([p10["mainlobe_width_deg"]], [p10["psl_worst_true_db"]], marker="*", s=180, color="black", zorder=10, label="pent10_perfboard")
        ax.scatter([tp["mainlobe_width_deg"]], [tp["psl_worst_true_db"]], marker="D", s=70, color="#111111", zorder=10, label="tur1_pareto_perfboard")
        ax.scatter([p6["mainlobe_width_deg"]], [p6["psl_worst_true_db"]], marker="^", s=75, color="#aa0000", zorder=9, label="pent6_perfboard")
        ax.scatter([t8["mainlobe_width_deg"]], [t8["psl_worst_true_db"]], marker="X", s=85, color="#555555", zorder=9, label="tri8_perfboard (4-mik)")

        ax.axvline(16.0, color="#d62728", ls="--", lw=1.2, alpha=0.8, label="Hedef w ≤ 16,0°")
        ax.axhline(floor_db, color="#1f77b4", ls="-.", lw=1.2, alpha=0.8, label=f"1/M=1/6 tabanı ({floor_db:.2f} dB)")
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_xlabel("Ana Lob Genişliği — 3–10 kHz (°)")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.5, loc="lower right", ncol=2)

    axes[0].set_ylabel("En Kötü Yan Lob — Gerçek Ölçek `psl_worst_true_db` (dB)")
    fig.suptitle("2,54 mm Delikli Kart Pareto Cepheleri (3–10 kHz @ 48 kHz, Gerçek dB Ölçeği)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_pareto_3_14(data: dict, out_path: Path) -> None:
    """Kompakt R = 6, 7 cm yüksek bant (3–14 kHz @ 32 kHz) vs pent10_perfboard (3–10 kHz)."""
    fig, ax = plt.subplots(figsize=(8.8, 5.3), dpi=160)
    styles = {
        "R6.0cm_top": ("#e41a1c", "o", "-"),
        "R6.0cm_center": ("#e41a1c", "s", "--"),
        "R7.0cm_top": ("#377eb8", "o", "-"),
        "R7.0cm_center": ("#377eb8", "s", "--"),
    }
    cand_dir = out_path.parent / "candidates"
    for key, (col, mk, ls) in styles.items():
        entry = data["m6_band_3_14"].get(key)
        if not entry:
            continue
        front = entry["pareto_front"]
        ws = [c["psf"]["bands"]["band_3_14"]["mainlobe_width_deg"] for c in front]
        psls = [c["psf"]["bands"]["band_3_14"]["psl_worst_true_db"] for c in front]
        # Ek hedefli sharp adaylarını da dahil et
        if key == "R7.0cm_top" and (cand_dir / "opt_3_3_r7_top_3_14_sharp.json").exists():
            d_s = json.loads((cand_dir / "opt_3_3_r7_top_3_14_sharp.json").read_text(encoding="utf-8"))
            b_s = d_s["metrics"]["psf"]["bands"]["band_3_14"]
            ws.append(b_s["mainlobe_width_deg"])
            psls.append(b_s["psl_worst_true_db"])
        if key == "R7.0cm_center" and (cand_dir / "opt_3_3_r7_center_3_14_sharp.json").exists():
            d_s = json.loads((cand_dir / "opt_3_3_r7_center_3_14_sharp.json").read_text(encoding="utf-8"))
            b_s = d_s["metrics"]["psf"]["bands"]["band_3_14"]
            ws.append(b_s["mainlobe_width_deg"])
            psls.append(b_s["psl_worst_true_db"])
        ws_s, psls_s = _lower_envelope_2d(ws, psls)
        ax.scatter(ws, psls, s=16, color=col, alpha=0.28)
        ax.plot(
            ws_s,
            psls_s,
            color=col,
            marker=mk,
            ls=ls,
            lw=1.9,
            ms=5.2,
            label=f"{key.replace('_', ' ')} (3–14 kHz)",
        )

    p10_10 = data["references"]["pent10_perfboard"]["psf"]["bands"]["band_3_10"]
    p10_14 = data["references"]["pent10_perfboard"]["psf"]["bands"]["band_3_14"]
    p6_14 = data["references"]["pent6_perfboard"]["psf"]["bands"]["band_3_14"]

    ax.scatter([p10_10["mainlobe_width_deg"]], [p10_10["psl_worst_true_db"]], marker="*", s=220, color="black", zorder=10, label="pent10_perfboard (3–10 kHz hedefi)")
    ax.scatter([p10_14["mainlobe_width_deg"]], [p10_14["psl_worst_true_db"]], marker="P", s=110, color="#2ca02c", zorder=10, label="pent10_perfboard (3–14 kHz)")
    ax.scatter([p6_14["mainlobe_width_deg"]], [p6_14["psl_worst_true_db"]], marker="^", s=95, color="#990000", zorder=9, label="pent6_perfboard (3–14 kHz)")

    # pent10 (3-10 kHz) baskınlık bölgesini gölgelendir
    ax.axvline(p10_10["mainlobe_width_deg"], color="black", ls=":", lw=1.1, alpha=0.6)
    ax.axhline(p10_10["psl_worst_true_db"], color="black", ls=":", lw=1.1, alpha=0.6)
    ax.fill_between(
        [8.0, p10_10["mainlobe_width_deg"]],
        [-8.0, -8.0],
        [p10_10["psl_worst_true_db"], p10_10["psl_worst_true_db"]],
        color="#2ca02c",
        alpha=0.08,
        label="pent10 (3–10 kHz)'u geçen bölge",
    )

    ax.set_xlim(8.5, 17.0)
    ax.set_ylim(-7.8, -4.5)
    ax.set_xlabel("Ana Lob Genişliği (°)")
    ax.set_ylabel("En Kötü Yan Lob — Gerçek Ölçek `psl_worst_true_db` (dB)")
    ax.set_title("Başarı Tanımı 3.3: Kompakt Diziler (R ≤ 7 cm) + 3–14 kHz @ 32 kHz", fontsize=11.5, fontweight="bold")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_best_layouts(data: dict, out_path: Path) -> None:
    """Dört başarı tanımı için seçilen en iyi 2,54 mm delikli kart yerleşimlerinin şemaları."""
    saved = list(data.get("saved_candidates") or [])
    # Ek kaydedilmiş sharp adayları varsa diskten ekle
    cand_dir = out_path.parent / "candidates"
    existing_names = {c["name"] for c in saved}
    if cand_dir.exists():
        for jf in sorted(cand_dir.glob("*.json")):
            d = json.loads(jf.read_text(encoding="utf-8"))
            if d["name"] not in existing_names:
                meta = (d.get("metrics") or {}).get("optimizer_meta") or {}
                psf = (d.get("metrics") or {}).get("psf") or {}
                saved.append({
                    "name": d["name"],
                    "holes_col_row": d["holes_col_row"],
                    "r_max_m": float(meta.get("r_max_m", 0.07)),
                    "camera_center_m": d.get("camera_center_m"),
                    "band_3_10": psf["bands"]["band_3_10"],
                    "band_3_14": psf["bands"]["band_3_14"],
                })
                existing_names.add(d["name"])

    # En temsili 6 adayı seç (dört başarı tanımının tamamı dahil)
    wanted_order = [
        "opt_3_1_r10_top_strict_pareto",
        "opt_3_1_r10_center_strict_pareto",
        "opt_3_2_r7_center_w16",
        "opt_3_2_r8_top_w16",
        "opt_3_3_r7_center_3_14_sharp",
        "opt_3_4_m4_r8_top",
    ]
    by_name = {c["name"]: c for c in saved}
    chosen = [by_name[n] for n in wanted_order if n in by_name]
    # Eksik varsa kaydedilmişlerden tamamla
    for c in saved:
        if len(chosen) >= 6:
            break
        if c not in chosen:
            chosen.append(c)

    if not chosen:
        return

    ncols = 3
    nrows = int(np.ceil(len(chosen) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(13.2, 4.5 * nrows), dpi=160)
    axes_flat = np.atleast_1d(axes).ravel()

    for ax, c in zip(axes_flat, chosen):
        holes = np.asarray(c["holes_col_row"], dtype=np.int64)
        pos_mm = holes_to_pos(holes, pitch_m=PITCH_M)[:, :2] * 1e3
        r_mm = c["r_max_m"] * 1e3

        # 2,54 mm arka plan ızgarası (her 5 delikte bir belirgin)
        lim = max(r_mm + 12.0, 75.0)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")

        # R_max çemberi
        ax.add_patch(Circle((0, 0), r_mm, fill=False, ec="#377eb8", ls="--", lw=1.4, label=f"R={r_mm:.0f} mm"))

        # Kamera 30×30 mm kutusu ve 7 mm modül payı
        cam_c = c.get("camera_center_m")
        if cam_c is not None:
            cx, cy = cam_c[0] * 1e3, cam_c[1] * 1e3
            ax.add_patch(Rectangle((cx - 15, cy - 15), 30, 30, fc="#ffdf80", ec="#cc7700", lw=1.4, alpha=0.75))
            ax.add_patch(Rectangle((cx - 22, cy - 22), 44, 44, fill=False, ec="#cc7700", ls=":", lw=1.0))

        # Mikrofonlar (7 mm yarıçaplı INMP441 modül dairesi + delik merkezi)
        for i, (x, y) in enumerate(pos_mm):
            ax.add_patch(Circle((x, y), 7.0, fc="#1f77b4", ec="#0b3c5d", alpha=0.25, lw=1.0))
            ax.scatter([x], [y], color="#0b3c5d", s=38, zorder=6)
            ax.annotate(
                f"M{i}({holes[i,0]},{holes[i,1]})",
                (x, y),
                xytext=(4, 4),
                textcoords="offset points",
                fontsize=7.2,
                fontweight="bold",
            )

        is_14 = "3_14" in c["name"]
        bm = c["band_3_14"] if is_14 else c["band_3_10"]
        b_lbl = "3–14 kHz" if is_14 else "3–10 kHz"
        ax.set_title(
            f"{c['name']}\n"
            f"[{b_lbl}] w={bm['mainlobe_width_deg']:.2f}° | pslT={bm['psl_worst_true_db']:.2f} dB | leakT={bm['fov_leak_worst_true_db']:.2f} dB",
            fontsize=8.5,
            fontweight="bold",
        )
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("y (mm)")
        ax.grid(True, alpha=0.25)

    for ax in axes_flat[len(chosen):]:
        ax.axis("off")

    fig.suptitle("Optimize Edilmiş ve Doğrulanmış 2,54 mm Delikli Kart Yerleşimleri", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_min_spacing_sensitivity(data: dict, out_path: Path) -> None:
    """min_spacing (15..22 mm) duyarlılık grafiği (R = 6, 7 cm; top & center)."""
    sens = data.get("min_spacing_sensitivity") or {}
    if not sens:
        return

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=160)
    combos = [
        (6.0, "top", "#e41a1c", "o", "-"),
        (6.0, "center", "#e41a1c", "s", "--"),
        (7.0, "top", "#377eb8", "o", "-"),
        (7.0, "center", "#377eb8", "s", "--"),
    ]
    for r_cm, cam, col, mk, ls in combos:
        pts = [
            v for v in sens.values() if abs(v["r_cm"] - r_cm) < 1e-6 and v["camera_mode"] == cam
        ]
        if not pts:
            continue
        pts.sort(key=lambda x: x["min_spacing_mm"])
        xs = [p["min_spacing_mm"] for p in pts]
        psls = [p["best_psl_worst_true_db"] for p in pts]
        ws = [p["min_width_deg"] for p in pts]
        lbl = f"R≤{r_cm:.0f} cm ({cam})"
        axes[0].plot(xs, psls, color=col, marker=mk, ls=ls, lw=1.8, ms=6, label=lbl)
        axes[1].plot(xs, ws, color=col, marker=mk, ls=ls, lw=1.8, ms=6, label=lbl)

    axes[0].axvline(18.0, color="gray", ls=":", lw=1.2)
    axes[0].set_title("En İyi Gerçek Yan Lob (`psl_worst_true_db`)")
    axes[0].set_xlabel("Minimum Mikrofon Aralığı `min_spacing` (mm)")
    axes[0].set_ylabel("psl_worst_true_db (dB)")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(fontsize=8)

    axes[1].axvline(18.0, color="gray", ls=":", lw=1.2)
    axes[1].axhline(16.0, color="#d62728", ls="--", lw=1.1, label="Hedef w ≤ 16,0°")
    axes[1].set_title("Erişilebilir En Dar Ana Lob Genişliği (°)")
    axes[1].set_xlabel("Minimum Mikrofon Aralığı `min_spacing` (mm)")
    axes[1].set_ylabel("En küçük mainlobe_width_deg (°)")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=8)

    fig.suptitle("Kompakt Dizilerde `min_spacing` (15–22 mm) Duyarlılık Analizi (3–10 kHz)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Optimizasyon grafiklerini üret")
    parser.add_argument("--quick", action="store_true", help="Uyumluluk bayrağı (aynı özet JSON'dan çizer)")
    parser.add_argument("--summary", type=str, default=str(LOGS_DIR / "optimization_summary.json"))
    parser.add_argument("--out-dir", type=str, default=str(OPT_DIR))
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    data = _load_summary(Path(args.summary))

    plot_convergence(data, out_dir / "convergence_algorithms.png")
    plot_pareto_3_10(data, out_dir / "pareto_band_3_10.png")
    plot_pareto_3_14(data, out_dir / "pareto_band_3_14.png")
    plot_best_layouts(data, out_dir / "best_layouts_grid.png")
    plot_min_spacing_sensitivity(data, out_dir / "min_spacing_sensitivity.png")
    print("Grafikler üretildi:", out_dir)


if __name__ == "__main__":
    main()
