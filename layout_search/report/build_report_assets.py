"""Tur 2 rapor paketi için layout_search/configs/*.json ve layout_search/candidates.json üreticisi.

Salt-okunur kuralı: yalnızca layout_search/configs/, layout_search/candidates.json ve
layout_search/report/logs/build_check.log dosyalarına yazar.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam import geometry as acam_geometry
from layout_search.harness import (
    PITCH_M,
    evaluate_psf,
    holes_to_pos,
    verify_candidate_json,
)

RESULTS_PATH = REPO_ROOT / "layout_search" / "validate" / "results.json"
CONFIGS_DIR = REPO_ROOT / "layout_search" / "configs"
CANDIDATES_OUT = REPO_ROOT / "layout_search" / "candidates.json"
LOG_PATH = REPO_ROOT / "layout_search" / "report" / "logs" / "build_check.log"

CONFIG_SPECS: list[tuple[str, str, str]] = [
    (
        "geometry_opt_r10_center_pareto.json",
        "opt_3_1_r10_center_strict_pareto",
        "Birincil tam-boyut (R≤10 cm, 3–10 kHz, 0 mm sıfır paralaks, 3.1 kesin Pareto + S3 4,7×)",
    ),
    (
        "geometry_opt_r10_top_pareto.json",
        "opt_3_1_r10_top_strict_pareto",
        "Maksimum S3 ayrımı (R≤10 cm, 3–10 kHz, üst kamera 15 mm paralaks, 3.1 kesin Pareto + S3 5,7×)",
    ),
    (
        "geometry_opt_r7_top_3_14.json",
        "opt_3_3_r7_top_3_14_sharp",
        "Birincil kompakt kazanan (R≤7 cm, %43 küçük kart, 3–14 kHz @ 32 kHz, 3.3 EVET, S3 %46,5, S4 %98,0)",
    ),
    (
        "geometry_fam_r7_center_3_14.json",
        "fam_33_r7_center_3_14khz",
        "Sıfır paralaks kompakt (R≤7 cm, 0 mm paralaks, 3–14 kHz @ 32 kHz, 3.3 EVET, S4 %100,0)",
    ),
    (
        "geometry_pent8_perfboard.json",
        "pent8_perfboard",
        "Kompakt kolay yapım (R≤8 cm, 3–10 kHz, Yüksek 8/10 yapım, 3.2 EVET, S4 %98,5)",
    ),
    (
        "geometry_pent10_perfboard.json",
        "pent10_perfboard",
        "Standart 6-mikrofonlu delikli kart referansı (188×180 mm açıklık, R≤10 cm, Yüksek 8/10 yapım)",
    ),
    (
        "geometry_tri8_perfboard.json",
        "tri8_perfboard",
        "4-mikrofonlu yedek plan referansı (R≤8 cm, 2 SAI hattı üst header, Yüksek 8/10 yapım)",
    ),
    (
        "geometry_fam_r10_center_yuksek_yapim.json",
        "fam_31_r10_center_yuksek_yapim",
        "Yüksek yapım kolaylıklı sıfır paralaks (R≤10 cm, 0 mm paralaks, Yüksek 7/10, 3–14 kHz S3 %74,0, I2S 0,51°)",
    ),
]

TEMPLATE_MAP: dict[str, str] = {
    "opt_3_1_r10_center_strict_pareto": "layout_search/templates/opt_3_1_r10_center_strict_pareto_A4_1to1.pdf",
    "opt_3_3_r7_top_3_14_sharp": "layout_search/templates/opt_3_3_r7_top_3_14_sharp_A4_1to1.pdf",
}


def main() -> int:
    raw = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
    candidates_raw: dict[str, Any] = raw["candidates"]
    order: list[str] = raw["meta"]["candidate_order"]

    CONFIGS_DIR.mkdir(parents=True, exist_ok=True)
    LOG_PATH.parent.mkdir(parents=True, exist_ok=True)

    log_lines: list[str] = [
        "=" * 96,
        "TUR 2 CONFIG & CANDIDATES.JSON ÜRETİM VE DOĞRULAMA LOGU",
        "=" * 96,
        f"Kaynak: {RESULTS_PATH.relative_to(REPO_ROOT)} (n_candidates={len(candidates_raw)}, n_trials={raw['meta']['n_trials']}, seed={raw['meta']['seed']})",
        "",
        "[1] layout_search/configs/*.json ÜRETİMİ VE DOĞRULAMASI",
        "-" * 96,
    ]

    cid_to_config: dict[str, str] = {}
    all_ok = True

    for fname, cid, role in CONFIG_SPECS:
        if cid not in candidates_raw:
            raise KeyError(f"results.json içinde {cid} bulunamadı")
        c = candidates_raw[cid]
        holes = [[int(col), int(row)] for col, row in c["holes_col_row"]]
        pos_exact = holes_to_pos(holes, pitch_m=PITCH_M)
        mics_m = np.round(pos_exact, 6).tolist()

        cam = c["constraints"]["camera"]
        board = c["constraints"]["board"]
        best_i2s = c["scenarios_3_10"]["robustness_i2s"]["best_partition"]
        r_max_m = float(c["spec"]["r_max_m"])
        expected_m = int(c["spec"]["expected_m"])
        cam_mode = str(cam["camera_mode"])

        # PSF'i deliklerden kesin olarak tazele (verify_candidate_json ile 0 fark garantisi)
        fresh_psf = evaluate_psf(pos_exact)

        payload = {
            "name": f"{cid} — {role}",
            "candidate_id": cid,
            "role": role,
            "mics_m": mics_m,
            "holes_col_row": holes,
            "pitch_m": PITCH_M,
            "r_max_m": r_max_m,
            "expected_m": expected_m,
            "camera_mode": cam_mode,
            "camera_center_m": [float(v) for v in cam["camera_center_m"]],
            "parallax_offset_mm": round(float(cam["parallax_offset_m"]) * 1000.0, 2),
            "board_xy_mm": [round(float(v), 2) for v in board["board_xy_mm"]],
            "span_xy_mm": [round(float(board["span_x_mm"]), 2), round(float(board["span_y_mm"]), 2)],
            "r_max_actual_mm": round(float(c["constraints"]["r_max_actual_m"]) * 1000.0, 2),
            "min_spacing_actual_mm": round(float(c["constraints"]["min_spacing_actual_m"]) * 1000.0, 2),
            "i2s_pairs": [[int(a), int(b)] for a, b in best_i2s["i2s_pairs"]],
            "i2s_best_partition_worst_pair_deg": round(float(best_i2s["worst_pair_median_deg"]), 4),
            "yapim_kolayligi": c["yapim_kolayligi"],
            "template_pdf": TEMPLATE_MAP.get(cid),
            "metrics": {
                "psf": fresh_psf,
            },
        }

        out_path = CONFIGS_DIR / fname
        out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        cid_to_config[cid] = f"layout_search/configs/{fname}"

        # Doğrulama 1: acam.geometry.from_json()
        loaded = acam_geometry.from_json(out_path)
        assert loaded.shape == (expected_m, 3), f"{fname}: şekil hatası {loaded.shape}"
        acam_diff = float(np.max(np.abs(loaded - pos_exact)))

        # Doğrulama 2: harness.verify_candidate_json()
        ver = verify_candidate_json(
            out_path,
            r_max_m=r_max_m,
            expected_m=expected_m,
            camera_mode=cam_mode,
        )
        max_metric_diff = max(ver["metric_diffs"].values()) if ver["metric_diffs"] else 0.0

        ok = bool(ver["valid"] and acam_diff <= 1e-12 and ver["max_pos_diff_from_holes_m"] <= 1e-12 and max_metric_diff <= 1e-12)
        all_ok = all_ok and ok
        status = "PASS" if ok else "FAIL"

        pos_mm = [[round(float(x) * 1000.0, 2), round(float(y) * 1000.0, 2)] for x, y, _ in pos_exact]
        log_lines.append(
            f"[{status}] {fname:<42s} | cid={cid} | M={expected_m} R<={r_max_m*100:.0f}cm cam={cam_mode} "
            f"| acam_diff={acam_diff:.2e}m | holes_diff={ver['max_pos_diff_from_holes_m']:.2e}m | metric_diff={max_metric_diff:.2e}"
        )
        log_lines.append(
            f"       holes={holes} | i2s={payload['i2s_pairs']} (worst={payload['i2s_best_partition_worst_pair_deg']:.2f}°) "
            f"| cam_mm={[round(v*1000,1) for v in payload['camera_center_m']]} (par={payload['parallax_offset_mm']}mm) "
            f"| board={payload['board_xy_mm'][0]:.0f}x{payload['board_xy_mm'][1]:.0f}mm (span {payload['span_xy_mm'][0]:.1f}x{payload['span_xy_mm'][1]:.1f}mm)"
        )
        log_lines.append(f"       pos_mm={pos_mm}")

    # [2] layout_search/candidates.json oluşturma (tüm 21 aday + referanslar)
    log_lines.extend([
        "",
        "[2] layout_search/candidates.json ÜRETİMİ VE BÜTÜNLÜK KONTROLÜ",
        "-" * 96,
    ])

    merged_candidates: dict[str, Any] = {}
    max_cand_pos_diff = 0.0

    for cid in order:
        c = candidates_raw[cid]
        holes = [[int(col), int(row)] for col, row in c["holes_col_row"]]
        pos_exact = holes_to_pos(holes, pitch_m=PITCH_M)
        stored_pos = np.asarray(c["mics_m"], dtype=np.float64)
        diff = float(np.max(np.abs(pos_exact - stored_pos)))
        max_cand_pos_diff = max(max_cand_pos_diff, diff)
        assert diff <= 1e-12, f"{cid}: mics_m ile holes_to_pos farkı {diff}"

        cam = c["constraints"]["camera"]
        board = c["constraints"]["board"]
        best_i2s = c["scenarios_3_10"]["robustness_i2s"]["best_partition"]

        merged_candidates[cid] = {
            "cid": cid,
            "label": c["spec"]["label"],
            "source": c["spec"]["source"],
            "target": c["spec"]["target"],
            "note": c["spec"].get("note"),
            "r_max_limit_m": float(c["spec"]["r_max_m"]),
            "expected_m": int(c["spec"]["expected_m"]),
            "config_file": cid_to_config.get(cid),
            "template_pdf": TEMPLATE_MAP.get(cid),
            "holes_col_row": holes,
            "mics_m": np.round(pos_exact, 6).tolist(),
            "camera_mode": str(cam["camera_mode"]),
            "camera_center_m": [float(v) for v in cam["camera_center_m"]],
            "parallax_offset_mm": round(float(cam["parallax_offset_m"]) * 1000.0, 2),
            "geometry": {
                "r_max_actual_mm": round(float(c["constraints"]["r_max_actual_m"]) * 1000.0, 2),
                "min_spacing_actual_mm": round(float(c["constraints"]["min_spacing_actual_m"]) * 1000.0, 2),
                "aperture_mm": round(float(c["constraints"]["aperture_m"]) * 1000.0, 2),
                "span_xy_mm": [round(float(board["span_x_mm"]), 2), round(float(board["span_y_mm"]), 2)],
                "board_xy_mm": [round(float(v), 2) for v in board["board_xy_mm"]],
            },
            "i2s_pairs": [[int(a), int(b)] for a, b in best_i2s["i2s_pairs"]],
            "i2s_best_partition_worst_pair_deg": round(float(best_i2s["worst_pair_median_deg"]), 4),
            "yapim_kolayligi": c["yapim_kolayligi"],
            "verify": c["verify"],
            "constraints": c["constraints"],
            "psf": c["psf"],
            "scenarios_3_10": c["scenarios_3_10"],
            "scenarios_3_14": c.get("scenarios_3_14"),
            "paired_vs_pent10_3_10": c.get("paired_vs_pent10_3_10"),
            "paired_vs_tri8_3_10": c.get("paired_vs_tri8_3_10"),
            "cross_3_14_vs_pent10_3_10": c.get("cross_3_14_vs_pent10_3_10"),
            "paired_vs_pent10_3_14": c.get("paired_vs_pent10_3_14"),
            "success_criteria": c.get("success_criteria", {}),
        }

    out_bundle = {
        "meta": {
            "schema_version": "tur2_candidates_v1",
            "source_results": "layout_search/validate/results.json",
            "n_candidates": len(merged_candidates),
            "candidate_order": order,
            "n_trials": raw["meta"]["n_trials"],
            "seed": raw["meta"]["seed"],
            "pitch_m": PITCH_M,
            "primary_band_hz": [3000, 10000],
            "primary_fs_hz": 48000,
            "high_band_hz": [3000, 14000],
            "high_fs_hz": 32000,
            "psf_decision_scale": "true_db (remove_diag=False)",
            "psf_legacy_scale": "legacy_db (remove_diag=True, Tur 1 uyumlu)",
            "config_files": cid_to_config,
            "template_files": TEMPLATE_MAP,
            "verdicts": {
                "3.1_same_size_better": "BULUNDU",
                "3.2_compact_acceptable": "BULUNDU",
                "3.3_compact_high_band": "BULUNDU",
                "3.4_4mic_fallback": "BULUNAMADI",
            },
        },
        "candidates": merged_candidates,
    }

    CANDIDATES_OUT.write_text(json.dumps(out_bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Tekrar okuyup doğrula
    reloaded = json.loads(CANDIDATES_OUT.read_text(encoding="utf-8"))
    assert len(reloaded["candidates"]) == len(order) == 21
    size_kb = CANDIDATES_OUT.stat().st_size / 1024.0
    log_lines.append(
        f"[PASS] layout_search/candidates.json | n={len(reloaded['candidates'])} aday | boyut={size_kb:.1f} KB | max_pos_diff={max_cand_pos_diff:.2e} m"
    )
    log_lines.append("")
    log_lines.append(f"GENEL SONUÇ: {'ALL PASS (8/8 config + 21/21 candidates.json)' if all_ok else 'FAIL'}")

    LOG_PATH.write_text("\n".join(log_lines) + "\n", encoding="utf-8")
    print("\n".join(log_lines))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
