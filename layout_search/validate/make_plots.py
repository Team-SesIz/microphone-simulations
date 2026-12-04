"""Tur 2 Finalist Doğrulama Grafikleri (`@validate`).

Üretilen PNG'ler:
  1. `validate_s3_s4_forest.png`: S3 (3B 12–20°) ve S4 (FOV dışı) başarı oranları + Wilson %95 GA
     (3–10 kHz @ 48 kHz + 3–14 kHz @ 32 kHz karşılaştırması).
  2. `validate_errors_and_robustness.png`: S1, S2, S5 (uzak/odaklı), S8 (bozuk mik),
     z ±1/±2 mm ve I2S 1-örnek (en iyi vs en kötü bölme) karşılaştırması.

Kullanım:
  .venv/bin/python layout_search/validate/make_plots.py --quick
  .venv/bin/python layout_search/validate/make_plots.py
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_validate")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

VALIDATE_DIR = Path(__file__).resolve().parent


def _short_label(cid: str, entry: dict) -> str:
    m = entry["constraints"]["M"]
    r_mm = entry["constraints"]["r_max_actual_m"] * 1e3
    cam = entry["spec"]["camera_mode"]
    tag = "0mm" if cam == "center" else "top"
    name = cid.replace("fam_", "F:").replace("opt_", "O:").replace("_perfboard", "")
    return f"{name} (M{m},R{r_mm:.0f},{tag})"


def plot_s3_s4_forest(data: dict, out_path: Path) -> None:
    order = data["meta"]["candidate_order"]
    cands = data["candidates"]
    n_trials = data["meta"]["n_trials"]

    rows: list[tuple[str, float, float, float, float, float, float, str]] = []
    for cid in order:
        e = cands[cid]
        sc = e["scenarios_3_10"]
        s3 = sc["S3_two_src_3d"]
        s4 = sc["S4_out_of_fov"]
        color = (
            "#2c3e50"
            if e["spec"]["source"] == "reference"
            else ("#2980b9" if e["spec"]["source"] == "families" else "#27ae60")
        )
        rows.append(
            (
                _short_label(cid, e) + " [3–10k]",
                s3["hit_rate"] * 100.0,
                s3["wilson_ci95"][0] * 100.0,
                s3["wilson_ci95"][1] * 100.0,
                s4["hit_rate"] * 100.0,
                s4["wilson_ci95"][0] * 100.0,
                s4["wilson_ci95"][1] * 100.0,
                color,
            )
        )
        if e.get("scenarios_3_14") is not None:
            sc14 = e["scenarios_3_14"]
            s3b = sc14["S3_two_src_3d"]
            s4b = sc14["S4_out_of_fov"]
            rows.append(
                (
                    _short_label(cid, e) + " [3–14k@32k]",
                    s3b["hit_rate"] * 100.0,
                    s3b["wilson_ci95"][0] * 100.0,
                    s3b["wilson_ci95"][1] * 100.0,
                    s4b["hit_rate"] * 100.0,
                    s4b["wilson_ci95"][0] * 100.0,
                    s4b["wilson_ci95"][1] * 100.0,
                    "#d35400",
                )
            )

    n_rows = len(rows)
    fig, (ax3, ax4) = plt.subplots(1, 2, figsize=(14.5, max(5.8, 0.42 * n_rows + 1.6)), sharey=True)
    ys = np.arange(n_rows)[::-1]

    p10_s3 = cands["pent10_perfboard"]["scenarios_3_10"]["S3_two_src_3d"]
    p10_s4 = cands["pent10_perfboard"]["scenarios_3_10"]["S4_out_of_fov"]
    ax3.axvspan(p10_s3["wilson_ci95"][0] * 100.0, p10_s3["wilson_ci95"][1] * 100.0, color="#bdc3c7", alpha=0.35, label="pent10 3–10k %95 GA")
    ax3.axvline(p10_s3["hit_rate"] * 100.0, color="#2c3e50", ls="--", lw=1.0)
    ax4.axvspan(p10_s4["wilson_ci95"][0] * 100.0, p10_s4["wilson_ci95"][1] * 100.0, color="#bdc3c7", alpha=0.35, label="pent10 3–10k %95 GA")
    ax4.axvline(p10_s4["hit_rate"] * 100.0, color="#2c3e50", ls="--", lw=1.0)

    for y, (lbl, r3, lo3, hi3, r4, lo4, hi4, col) in zip(ys, rows):
        ax3.errorbar(r3, y, xerr=[[r3 - lo3], [hi3 - r3]], fmt="o", color=col, capsize=3, lw=1.5, markersize=5.5)
        ax3.text(hi3 + 1.2, y, f"%{r3:.1f}", va="center", fontsize=8.0, color=col)
        ax4.errorbar(r4, y, xerr=[[r4 - lo4], [hi4 - r4]], fmt="s", color=col, capsize=3, lw=1.5, markersize=5.5)
        ax4.text(min(hi4 + 1.2, 102.0), y, f"%{r4:.1f}", va="center", fontsize=8.0, color=col)

    ax3.set_yticks(ys)
    ax3.set_yticklabels([r[0] for r in rows], fontsize=8.5)
    ax3.set_xlim(-2.0, 108.0)
    ax4.set_xlim(-2.0, 112.0)
    ax3.set_xlabel("S3 İki Kaynak (3B 12–20°, −6 dB) Başarı Oranı (%)")
    ax4.set_xlabel("S4 FOV Dışı Güçlü + İçeride −6 dB Başarı Oranı (%)")
    ax3.set_title(f"S3 İki Kaynak Ayrımı (N={n_trials}, Wilson %95 GA)")
    ax4.set_title(f"S4 FOV Dışı Bozucu Bastırma (N={n_trials}, Wilson %95 GA)")
    ax3.grid(axis="x", alpha=0.3)
    ax4.grid(axis="x", alpha=0.3)
    ax3.legend(loc="lower right", fontsize=8)
    ax4.legend(loc="lower left", fontsize=8)

    fig.suptitle(
        f"Tur 2 Finalist Dizi Doğrulaması — S3 & S4 Eşleştirilmiş Oda Başarı Oranları (STFT-PHAT, RT60=0,4 s, N={n_trials})",
        fontsize=11.5,
        fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def plot_errors_and_robustness(data: dict, out_path: Path) -> None:
    order = data["meta"]["candidate_order"]
    cands = data["candidates"]
    n_trials = data["meta"]["n_trials"]

    labels = [_short_label(cid, cands[cid]) for cid in order]
    x = np.arange(len(order))

    s1 = [cands[c]["scenarios_3_10"]["S1_snr20"]["median_deg"] for c in order]
    s2 = [cands[c]["scenarios_3_10"]["S2_snr0"]["median_deg"] for c in order]
    s5_far = [cands[c]["scenarios_3_10"]["S5_near_0p6m"]["far_field"]["median_deg"] for c in order]
    s8 = [cands[c]["scenarios_3_10"]["S8_dead_mic"]["worst"]["median_deg"] for c in order]

    z1 = [cands[c]["scenarios_3_10"]["robustness_z"]["z_pm_1mm"]["median_deg"] for c in order]
    z2 = [cands[c]["scenarios_3_10"]["robustness_z"]["z_pm_2mm"]["median_deg"] for c in order]
    i2s_best = [cands[c]["scenarios_3_10"]["robustness_i2s"]["best_partition"]["worst_pair_median_deg"] for c in order]
    i2s_worst = [cands[c]["scenarios_3_10"]["robustness_i2s"]["worst_partition"]["worst_pair_median_deg"] for c in order]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(max(12.0, 0.95 * len(order)), 9.2), sharex=True)

    w = 0.20
    ax1.bar(x - 1.5 * w, s1, width=w, label="S1 (SNR 20 dB)", color="#2980b9")
    ax1.bar(x - 0.5 * w, s2, width=w, label="S2 (SNR 0 dB)", color="#3498db")
    ax1.bar(x + 0.5 * w, s5_far, width=w, label="S5 (0,6 m uzak-alan)", color="#f39c12")
    ax1.bar(x + 1.5 * w, s8, width=w, label="S8 (en kötü bozuk kanal)", color="#e74c3c")
    ax1.axhline(1.0, color="#2c3e50", ls="--", lw=0.9, label="1,0° eşiği (3.2 S1)")
    ax1.set_ylim(0.0, max(max(s8), max(s5_far), max(s2), 1.2) * 1.22)
    ax1.set_ylabel("Medyan Açı Hatası (°)")
    ax1.set_title(f"Tek Kaynak, Yakın Alan ve Bozuk Kanal Hataları (3–10 kHz @ 48 kHz, N={n_trials})")
    ax1.grid(axis="y", alpha=0.3)
    ax1.legend(ncol=5, fontsize=8.5, loc="upper left")

    ax2.bar(x - 1.5 * w, z1, width=w, label="z ±1 mm montaj", color="#16a085")
    ax2.bar(x - 0.5 * w, z2, width=w, label="z ±2 mm montaj", color="#1abc9c")
    ax2.bar(x + 0.5 * w, i2s_best, width=w, label="I2S 1-örnek (EN İYİ bölme)", color="#8e44ad")
    ax2.bar(x + 1.5 * w, i2s_worst, width=w, label="I2S 1-örnek (EN KÖTÜ bölme)", color="#c0392b")
    ax2.set_ylim(0.0, max(i2s_worst) * 1.22)
    ax2.set_ylabel("Medyan Açı Hatası (°)")
    ax2.set_title("Fiziksel Montaj (z ±1/±2 mm) ve I2S 1-Örnek Gecikme Dayanıklılığı (En İyi vs En Kötü Çift Bölmesi)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, rotation=28, ha="right", fontsize=8.2)
    ax2.grid(axis="y", alpha=0.3)
    ax2.legend(ncol=4, fontsize=8.5, loc="upper left")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Tur 2 doğrulama grafikleri")
    parser.add_argument("--quick", action="store_true", help="Quick sonuçlarından grafik üret")
    parser.add_argument("--results", type=str, default=None, help="results.json yolu")
    args = parser.parse_args()

    if args.quick:
        res_path = Path(args.results) if args.results else VALIDATE_DIR / "logs" / "quick_check" / "results_quick.json"
        out_dir = VALIDATE_DIR / "logs" / "quick_check"
    else:
        res_path = Path(args.results) if args.results else VALIDATE_DIR / "results.json"
        out_dir = VALIDATE_DIR

    data = json.loads(res_path.read_text(encoding="utf-8"))
    p1 = out_dir / "validate_s3_s4_forest.png"
    p2 = out_dir / "validate_errors_and_robustness.png"
    plot_s3_s4_forest(data, p1)
    plot_errors_and_robustness(data, p2)
    print(f">>> Grafikler üretildi:\n  - {p1}\n  - {p2}", flush=True)


if __name__ == "__main__":
    main()
