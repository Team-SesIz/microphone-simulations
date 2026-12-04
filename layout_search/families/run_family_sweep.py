"""Tur 2 Parametrik Geometri Aileleri Sistematik PSF Taraması, Pareto Cepheleri,
`min_spacing` Duyarlılık Analizi, 7. Arka Mikrofon Kontrolü ve Aday JSON Kaydı.

Kullanım:
    Tam tarama : .venv/bin/python layout_search/families/run_family_sweep.py
    Hızlı test : .venv/bin/python layout_search/families/run_family_sweep.py --quick
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

# BLAS/OMP thread çakışmasını işçi süreçlerde önle
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np  # noqa: E402

from layout_search.families.generators import (  # noqa: E402
    FAMILY_LABELS_TR,
    ParametricCandidate,
    collect_unique_candidates,
    compute_buildability,
    translation_invariant_key,
)
from layout_search.harness import (  # noqa: E402
    IN_DIRS,
    PITCH_M,
    PRIMARY_GRID,
    PSFEvaluator,
    check_constraints,
    evaluate_psf,
    get_reference,
    holes_to_pos,
    pent_perfboard,
    save_candidate_json,
    standard_band_freqs,
    verify_candidate_json,
)

MIN_SPACING_GRID_MM: tuple[int, ...] = (15, 16, 18, 20, 22)
R_CLASSES_M6_CM: tuple[int, ...] = (6, 7, 8, 9, 10)
R_CLASSES_M4_CM: tuple[int, ...] = (6, 7, 8)
BANDS: tuple[str, ...] = ("band_3_10", "band_3_14")
CAM_MODES: tuple[str, ...] = ("top", "center")

# Worker süreçleri için yerel tekil PSF değerlendirici
_WORKER_PSF: PSFEvaluator | None = None


def _get_worker_psf() -> PSFEvaluator:
    global _WORKER_PSF
    if _WORKER_PSF is None:
        _WORKER_PSF = PSFEvaluator()
    return _WORKER_PSF


def _worker_check_constraints_chunk(
    chunk: list[tuple[int, tuple[tuple[int, int], ...], float, int]],
) -> list[tuple[int, dict]]:
    """Aday bloğu için 15 mm tabanında hem 'top' hem 'center' kısıtlarını denetler."""
    results: list[tuple[int, dict]] = []
    for idx, hkey, r_m, m_count in chunk:
        pos = holes_to_pos(hkey, pitch_m=PITCH_M)
        c_top = check_constraints(
            pos,
            r_max_m=r_m,
            min_spacing_m=0.015,
            camera_mode="top",
            expected_m=m_count,
            require_grid=True,
        )
        c_ctr = check_constraints(
            pos,
            r_max_m=r_m,
            min_spacing_m=0.015,
            camera_mode="center",
            expected_m=m_count,
            require_grid=True,
        )
        if not (c_top["valid"] or c_ctr["valid"]):
            continue
        results.append(
            (
                idx,
                {
                    "valid_top_15": bool(c_top["valid"]),
                    "valid_center_15": bool(c_ctr["valid"]),
                    "r_max_actual_mm": float(c_top["board"]["r_max_actual_mm"]),
                    "min_spacing_actual_mm": float(c_top["board"]["min_spacing_actual_mm"]),
                    "aperture_mm": float(c_top["board"]["aperture_mm"]),
                    "board_xy_mm": list(c_top["board"]["board_xy_mm"]),
                    "span_xy_mm": [
                        float(c_top["board"]["span_x_mm"]),
                        float(c_top["board"]["span_y_mm"]),
                    ],
                    "cam_top_center_m": c_top["camera"]["camera_center_m"],
                    "cam_top_parallax_mm": (
                        round(float(c_top["camera"]["parallax_offset_m"]) * 1e3, 2)
                        if c_top["camera"]["parallax_offset_m"] is not None
                        else None
                    ),
                    "cam_top_clearance_mm": round(float(c_top["camera"]["min_clearance_m"]) * 1e3, 2),
                    "cam_center_clearance_mm": round(float(c_ctr["camera"]["min_clearance_m"]) * 1e3, 2),
                },
            )
        )
    return results


def _worker_eval_psf_chunk(
    keys: list[tuple[tuple[int, int], ...]],
) -> list[tuple[tuple[tuple[int, int], ...], dict]]:
    """Ötelemeden bağımsız benzersiz delik anahtarları için PSF hesaplar."""
    ev = _get_worker_psf()
    out: list[tuple[tuple[tuple[int, int], ...], dict]] = []
    for tkey in keys:
        pos = holes_to_pos(tkey, pitch_m=PITCH_M)
        out.append((tkey, ev.evaluate(pos)))
    return out


def pareto_2d_indices(items: list[dict], band: str) -> list[int]:
    """(mainlobe_width_true_deg, psl_worst_true_db) minimize eden 2B Pareto cephesi indeksleri."""
    if not items:
        return []
    pts = [
        (
            float(it["psf"]["bands"][band]["mainlobe_width_true_deg"]),
            float(it["psf"]["bands"][band]["psl_worst_true_db"]),
            float(it["psf"]["bands"][band]["fov_leak_worst_true_db"]),
            i,
        )
        for i, it in enumerate(items)
    ]
    pts.sort(key=lambda x: (x[0], x[1], x[2]))
    front: list[int] = []
    best_psl = float("inf")
    for w, psl, _leak, idx in pts:
        if psl < best_psl - 1e-6:
            front.append(idx)
            best_psl = psl
    return front


def pareto_3d_indices(items: list[dict], band: str) -> list[int]:
    """(width_true, psl_worst_true, fov_leak_worst_true) 3B baskın olmayan (Pareto) küme."""
    if not items:
        return []
    arr = np.array(
        [
            [
                it["psf"]["bands"][band]["mainlobe_width_true_deg"],
                it["psf"]["bands"][band]["psl_worst_true_db"],
                it["psf"]["bands"][band]["fov_leak_worst_true_db"],
            ]
            for it in items
        ],
        dtype=np.float64,
    )
    n = arr.shape[0]
    order = np.argsort(arr[:, 0])
    sorted_arr = arr[order]
    kept: list[int] = []
    kept_vals: list[np.ndarray] = []
    for k in range(n):
        v = sorted_arr[k]
        dominated = False
        for kv in kept_vals:
            if kv[0] <= v[0] + 1e-9 and kv[1] <= v[1] + 1e-9 and kv[2] <= v[2] + 1e-9:
                if kv[0] < v[0] - 1e-9 or kv[1] < v[1] - 1e-9 or kv[2] < v[2] - 1e-9:
                    dominated = True
                    break
        if not dominated:
            kept.append(int(order[k]))
            kept_vals.append(v)
    return kept


def composite_rank_score(item: dict, band: str, w_target: float) -> float:
    """Seçim için dengeli birleşik skor (düşük = daha iyi): gerçek PSL + sızıntı + genişlik.

    Not: `psl_mean_true_db`, yerel maksimum bulunmayan yönlerde `psf.py`'nin -60 dB
    bekçi değeriyle yapay düşmesini önlemek için `max(psl_m, psl - 1.5)` ile sınırlanır.
    """
    b = item["psf"]["bands"][band]
    w = float(b["mainlobe_width_true_deg"])
    psl = float(b["psl_worst_true_db"])
    psl_m = max(float(b["psl_mean_true_db"]), psl - 1.5)
    leak = float(b["fov_leak_worst_true_db"])
    w_term = 0.22 * (w - w_target)
    return 1.00 * psl + 0.35 * psl_m + 0.55 * leak + w_term


def evaluate_references() -> dict[str, dict]:
    """Standart referansları + pent{6..10}_perfboard taban çizgilerini değerlendirir."""
    refs_out: dict[str, dict] = {}
    for name in ("pent10_perfboard", "tur1_pareto_perfboard", "tri8_perfboard", "pent6_perfboard"):
        ref = get_reference(name)
        m_cnt = ref.mics_m.shape[0]
        c_top = check_constraints(
            ref.mics_m,
            r_max_m=ref.r_max_class_m,
            min_spacing_m=0.018,
            camera_mode="top",
            expected_m=m_cnt,
            require_grid=True,
        )
        c_ctr = check_constraints(
            ref.mics_m,
            r_max_m=ref.r_max_class_m,
            min_spacing_m=0.018,
            camera_mode="center",
            expected_m=m_cnt,
            require_grid=True,
        )
        psf = evaluate_psf(ref.mics_m)
        bld = compute_buildability(ref.holes_col_row)
        refs_out[name] = {
            "name": name,
            "m_count": int(m_cnt),
            "r_class_cm": int(round(ref.r_max_class_m * 100)),
            "holes_col_row": ref.holes_col_row.tolist(),
            "r_max_actual_mm": c_top["board"]["r_max_actual_mm"],
            "min_spacing_actual_mm": c_top["board"]["min_spacing_actual_mm"],
            "board_xy_mm": c_top["board"]["board_xy_mm"],
            "valid_top": bool(c_top["valid"]),
            "valid_center": bool(c_ctr["valid"]),
            "cam_top_center_m": c_top["camera"]["camera_center_m"],
            "yapim_kolayligi": bld,
            "psf": psf,
        }
    for r_cm in (7, 8, 9):
        pos, holes = pent_perfboard(r_cm / 100.0)
        name = f"pent{r_cm}_perfboard"
        c_top = check_constraints(pos, r_max_m=r_cm / 100.0, min_spacing_m=0.018, camera_mode="top", expected_m=6, require_grid=True)
        psf = evaluate_psf(pos)
        bld = compute_buildability(holes)
        refs_out[name] = {
            "name": name,
            "m_count": 6,
            "r_class_cm": r_cm,
            "holes_col_row": holes.tolist(),
            "r_max_actual_mm": c_top["board"]["r_max_actual_mm"],
            "min_spacing_actual_mm": c_top["board"]["min_spacing_actual_mm"],
            "board_xy_mm": c_top["board"]["board_xy_mm"],
            "valid_top": bool(c_top["valid"]),
            "valid_center": False,
            "cam_top_center_m": c_top["camera"]["camera_center_m"],
            "yapim_kolayligi": bld,
            "psf": psf,
        }
    return refs_out


def evaluate_7th_rear_mic_check(candidates_to_test: list[dict]) -> list[dict]:
    """Seçilen 6'lı adaylara arkaya (z = -30 mm) 7. mikrofon eklenmesinin PSF ve ön/arka etkisini ölçer."""
    ev = PSFEvaluator(grid=PRIMARY_GRID, bands=standard_band_freqs(), use_lut=False)
    back_dirs = IN_DIRS.copy()
    back_dirs[:, 2] = -back_dirs[:, 2]  # z ekseninde ayna: arka yarımküre kaynakları
    ev_fb = PSFEvaluator(
        grid=PRIMARY_GRID,
        bands=standard_band_freqs(),
        in_dirs=IN_DIRS,
        out_dirs=back_dirs,
        use_lut=False,
    )

    results: list[dict] = []
    for item in candidates_to_test:
        holes6 = [list(pt) for pt in item["holes_col_row"]]
        cam_mode = item["camera_mode"]
        r_m = item["r_class_cm"] / 100.0
        # 7. mikrofon (x, y) deliği: top modunda (0, 0), center modunda kamera kutusu dışında (0, -9)
        if cam_mode == "top":
            rear_hole = [0, 0]
        else:
            # Kamera 30x30 + 7 mm dışında en yakın delik: (0, -9) -> -22,86 mm
            rear_hole = [0, -9]
        holes7 = holes6 + [rear_hole]
        z7 = [0.0] * 6 + [-0.030]
        pos7 = holes_to_pos(holes7, z_m=z7, pitch_m=PITCH_M)
        c7 = check_constraints(
            pos7,
            r_max_m=r_m,
            min_spacing_m=0.018,
            camera_mode=cam_mode,
            expected_m=7,
            allow_nonplanar=True,
            require_grid=True,
        )
        psf7 = ev.evaluate(pos7)
        # Ön/arka ayrımı (aynı (az, el) için ön yöndeki P=1,0 ile arka kaynağın ön yönde verdiği P_back oranı)
        fb_metrics: dict[str, dict] = {}
        for bname in BANDS:
            # out_dirs = back_dirs; her arka kaynağın ön ızgaradaki pik gücü (ve özellikle aynalı ön yöndeki değeri)
            out_true, out_legacy = ev_fb.psf_maps(pos7, bname, which="out")
            # Ön ızgaradaki en yüksek hayalet (arka kaynaktan sızan)
            max_back_true = np.max(out_true, axis=(1, 2))
            max_back_leg = np.max(out_legacy, axis=(1, 2))
            # Ön/arka baskılama (dB): -10 log10(max_back) -> pozitif dB = ön üstünlüğü
            fbr_true_db = [-10.0 * float(np.log10(max(float(v), 1e-6))) for v in max_back_true]
            fbr_leg_db = [-10.0 * float(np.log10(max(float(v), 1e-6))) for v in max_back_leg]
            fb_metrics[bname] = {
                "fbr_true_min_db": round(min(fbr_true_db), 3),
                "fbr_true_mean_db": round(float(np.mean(fbr_true_db)), 3),
                "fbr_legacy_min_db": round(min(fbr_leg_db), 3),
                "fbr_legacy_mean_db": round(float(np.mean(fbr_leg_db)), 3),
                "psf6_psl_true_db": round(item["psf"]["bands"][bname]["psl_worst_true_db"], 3),
                "psf7_psl_true_db": round(psf7["bands"][bname]["psl_worst_true_db"], 3),
                "psf6_width_deg": round(item["psf"]["bands"][bname]["mainlobe_width_true_deg"], 2),
                "psf7_width_deg": round(psf7["bands"][bname]["mainlobe_width_true_deg"], 2),
                "psf6_leak_true_db": round(item["psf"]["bands"][bname]["fov_leak_worst_true_db"], 3),
                "psf7_leak_true_db": round(psf7["bands"][bname]["fov_leak_worst_true_db"], 3),
            }
        results.append(
            {
                "base_name": item["save_name"],
                "camera_mode": cam_mode,
                "r_class_cm": item["r_class_cm"],
                "rear_hole_col_row": rear_hole,
                "rear_z_mm": -30.0,
                "valid_7mic": bool(c7["valid"]),
                "violations": c7["violations"],
                "front_back": fb_metrics,
            }
        )
    return results


def _distance_signature(holes_col_row: tuple[tuple[int, int], ...]) -> tuple[int, ...]:
    """Döndürme/yansıma/ötelemeden bağımsız tam-sayı kare mesafe imzası (eş-geometri tekilleştirme)."""
    h = np.asarray(holes_col_row, dtype=np.int64)
    M = h.shape[0]
    d2s: list[int] = []
    for i in range(M):
        for j in range(i + 1, M):
            dc = int(h[i, 0] - h[j, 0])
            dr = int(h[i, 1] - h[j, 1])
            d2s.append(dc * dc + dr * dr)
    return tuple(sorted(d2s))


def select_and_save_top_candidates(
    records: list[dict],
    refs: dict[str, dict],
    cand_dir: Path,
) -> tuple[list[dict], list[dict]]:
    """Dört başarı tanımının (3.1, 3.2, 3.3, 3.4) her biri için en iyi 2–3 parametrik adayı seçer,
    JSON olarak kaydeder ve `verify_candidate_json` ile doğrular.
    """
    cand_dir.mkdir(parents=True, exist_ok=True)
    for old_f in cand_dir.glob("*.json"):
        old_f.unlink()

    valid18 = [r for r in records if r["min_spacing_actual_mm"] >= 18.0 - 1e-6]

    def _pool(m_count: int, r_max_cm: int, cam_mode: str, min_build_score: int = 0) -> list[dict]:
        flag = "valid_top_15" if cam_mode == "top" else "valid_center_15"
        return [
            r
            for r in valid18
            if r["m_count"] == m_count
            and r["r_class_cm"] <= r_max_cm
            and r[flag]
            and r["yapim_kolayligi"]["puan"] >= min_build_score
        ]

    def _pick_best(
        pool: list[dict],
        band: str,
        w_target: float,
        exclude_sigs: set[tuple[int, ...]],
        max_w: float | None = None,
        prefer_family_not_in: set[str] | None = None,
    ) -> dict | None:
        sub = [r for r in pool if _distance_signature(r["holes_col_row"]) not in exclude_sigs]
        if max_w is not None:
            narrow = [r for r in sub if r["psf"]["bands"][band]["mainlobe_width_true_deg"] <= max_w]
            if narrow:
                sub = narrow
        if prefer_family_not_in:
            diverse = [r for r in sub if r["family"] not in prefer_family_not_in]
            if diverse:
                sub = diverse
        if not sub:
            return None
        return min(sub, key=lambda r: composite_rank_score(r, band, w_target))

    pent10_w310 = refs["pent10_perfboard"]["psf"]["bands"]["band_3_10"]["mainlobe_width_true_deg"]
    selected: list[dict] = []
    used_sigs: set[tuple[int, ...]] = set()

    def _register(
        item: dict | None,
        criterion: str,
        save_name: str,
        cam_mode: str,
        r_limit_cm: int,
        role_tr: str,
    ) -> None:
        if item is None:
            return
        used_sigs.add(_distance_signature(item["holes_col_row"]))
        entry = dict(item)
        entry["criterion"] = criterion
        entry["save_name"] = save_name
        entry["camera_mode"] = cam_mode
        entry["criterion_r_limit_cm"] = r_limit_cm
        entry["role_tr"] = role_tr
        selected.append(entry)

    # --- 3.1: R <= 10 cm, pent10_perfboard'dan daha iyi (3-10 kHz odak) ---
    p31_top = _pool(6, 10, "top")
    best_31_top = _pick_best(p31_top, "band_3_10", pent10_w310, used_sigs, max_w=pent10_w310 + 0.35)
    _register(best_31_top, "3.1_R10_daha_iyi", "31_r10_top_en_iyi", "top", 10, "R<=10 cm kamera üstte en iyi genel aday")

    p31_ctr = _pool(6, 10, "center")
    best_31_ctr = _pick_best(p31_ctr, "band_3_10", pent10_w310 + 0.5, used_sigs, max_w=14.6)
    _register(best_31_ctr, "3.1_R10_daha_iyi", "31_r10_center_en_iyi", "center", 10, "R<=10 cm kamera merkezde (0 paralaks) en iyi aday")

    p31_hi = _pool(6, 10, "center", min_build_score=7) + _pool(6, 10, "top", min_build_score=7)
    best_31_hi = _pick_best(
        p31_hi,
        "band_3_10",
        pent10_w310,
        used_sigs,
        max_w=14.2,
        prefer_family_not_in={best_31_top["family"]} if best_31_top else None,
    )
    if best_31_hi is not None:
        cm_hi = "center" if best_31_hi["valid_center_15"] else "top"
        _register(best_31_hi, "3.1_R10_daha_iyi", f"31_r10_{cm_hi}_yuksek_yapim", cm_hi, 10, "R<=10 cm Yüksek yapım kolaylığı Pareto adayı")

    # --- 3.2: R <= 8 cm kompakt (3-10 kHz odak) ---
    pent8_w310 = refs["pent8_perfboard"]["psf"]["bands"]["band_3_10"]["mainlobe_width_true_deg"]
    p32_top = _pool(6, 8, "top")
    best_32_top = _pick_best(p32_top, "band_3_10", pent8_w310, used_sigs, max_w=16.5)
    _register(best_32_top, "3.2_R8_kompakt", "32_r8_top_kompakt", "top", 8, "R<=8 cm kamera üstte en iyi kompakt aday")

    p32_ctr = _pool(6, 8, "center")
    best_32_ctr = _pick_best(p32_ctr, "band_3_10", pent8_w310 + 0.5, used_sigs, max_w=17.5)
    _register(best_32_ctr, "3.2_R8_kompakt", "32_r8_center_kompakt", "center", 8, "R<=8 cm kamera merkezde (0 paralaks) en iyi kompakt aday")

    p32_hi = _pool(6, 8, "center", min_build_score=7) + _pool(6, 8, "top", min_build_score=7)
    best_32_hi = _pick_best(
        p32_hi,
        "band_3_10",
        pent8_w310,
        used_sigs,
        max_w=17.5,
        prefer_family_not_in={best_32_top["family"], best_32_ctr["family"]} if (best_32_top and best_32_ctr) else None,
    )
    if best_32_hi is not None:
        cm_hi = "center" if best_32_hi["valid_center_15"] else "top"
        _register(best_32_hi, "3.2_R8_kompakt", f"32_r8_{cm_hi}_yuksek_yapim", cm_hi, 8, "R<=8 cm Yüksek yapım kolaylığı kompakt aday")

    # --- 3.3: R <= 7 cm yüksek bant 3-14 kHz @ 32 kHz ---
    pent7_w314 = refs["pent7_perfboard"]["psf"]["bands"]["band_3_14"]["mainlobe_width_true_deg"]
    p33_top = _pool(6, 7, "top")
    best_33_top = _pick_best(p33_top, "band_3_14", pent7_w314, used_sigs, max_w=14.0)
    _register(best_33_top, "3.3_R7_yuksek_bant", "33_r7_top_3_14khz", "top", 7, "R<=7 cm 3-14 kHz kamera üstte en iyi aday")

    p33_ctr = _pool(6, 7, "center")
    best_33_ctr = _pick_best(
        p33_ctr,
        "band_3_14",
        pent7_w314,
        used_sigs,
        max_w=14.0,
        prefer_family_not_in={best_33_top["family"]} if best_33_top else None,
    )
    _register(best_33_ctr, "3.3_R7_yuksek_bant", "33_r7_center_3_14khz", "center", 7, "R<=7 cm 3-14 kHz kamera merkezde (0 paralaks) en iyi aday")

    p33_r6 = _pool(6, 6, "center") + _pool(6, 6, "top")
    best_33_r6 = _pick_best(p33_r6, "band_3_14", 15.2, used_sigs, max_w=15.9)
    if best_33_r6 is not None:
        cm_r6 = "center" if best_33_r6["valid_center_15"] else "top"
        _register(best_33_r6, "3.3_R7_yuksek_bant", f"33_r6_{cm_r6}_3_14khz", cm_r6, 6, "R<=6 cm ultra-kompakt 3-14 kHz en iyi aday")

    # --- 3.4: M = 4, R <= 8 cm yedek plan ---
    tri8_w310 = refs["tri8_perfboard"]["psf"]["bands"]["band_3_10"]["mainlobe_width_true_deg"]
    p34_top = _pool(4, 8, "top")
    best_34_top = _pick_best(p34_top, "band_3_10", tri8_w310, used_sigs, max_w=16.8)
    _register(best_34_top, "3.4_M4_R8_yedek", "34_m4_r8_top_yedek", "top", 8, "M=4 R<=8 cm kamera üstte en iyi yedek aday")

    p34_ctr = _pool(4, 8, "center")
    best_34_ctr = _pick_best(
        p34_ctr,
        "band_3_10",
        tri8_w310,
        used_sigs,
        max_w=17.2,
        prefer_family_not_in={best_34_top["family"]} if best_34_top else None,
    )
    _register(best_34_ctr, "3.4_M4_R8_yedek", "34_m4_r8_center_yedek", "center", 8, "M=4 R<=8 cm kamera merkezde (0 paralaks) en iyi yedek aday")

    p34_r7 = _pool(4, 7, "center") + _pool(4, 7, "top")
    best_34_r7 = _pick_best(p34_r7, "band_3_10", 17.0, used_sigs, max_w=18.5)
    if best_34_r7 is not None:
        cm_r7 = "center" if best_34_r7["valid_center_15"] else "top"
        _register(best_34_r7, "3.4_M4_R8_yedek", f"34_m4_r7_{cm_r7}_yedek", cm_r7, 7, "M=4 R<=7 cm kompakt yedek aday")

    # Kaydet ve her birini `verify_candidate_json` ile doğrula!
    verifications: list[dict] = []
    for entry in selected:
        holes_arr = np.asarray(entry["holes_col_row"], dtype=np.int64)
        pos_exact = holes_to_pos(holes_arr, pitch_m=PITCH_M)
        cam_mode = entry["camera_mode"]
        r_lim_m = entry["r_class_cm"] / 100.0
        # Altın kural: kayıttan hemen önce kesin delik konumlarından kısıt + PSF yeniden hesapla
        c_final = check_constraints(
            pos_exact,
            r_max_m=r_lim_m,
            min_spacing_m=0.018,
            camera_mode=cam_mode,
            expected_m=entry["m_count"],
            require_grid=True,
        )
        psf_final = evaluate_psf(pos_exact)
        entry["psf"] = psf_final
        entry["constraints_final"] = c_final
        json_path = cand_dir / f"{entry['save_name']}.json"
        save_candidate_json(
            json_path,
            name=entry["save_name"],
            holes_col_row=holes_arr,
            camera_mode=cam_mode,
            camera_center_m=c_final["camera"]["camera_center_m"],
            i2s_pairs=entry["yapim_kolayligi"]["i2s_pairs_geom"],
            metrics={
                "psf": psf_final,
                "family": entry["family"],
                "subfamily": entry["subfamily"],
                "params_desc": entry["params_desc"],
                "criterion": entry["criterion"],
                "role_tr": entry["role_tr"],
                "r_class_cm": entry["r_class_cm"],
                "yapim_kolayligi": entry["yapim_kolayligi"],
                "board_xy_mm": c_final["board"]["board_xy_mm"],
                "r_max_actual_mm": c_final["board"]["r_max_actual_mm"],
                "min_spacing_actual_mm": c_final["board"]["min_spacing_actual_mm"],
            },
        )
        ver = verify_candidate_json(
            json_path,
            r_max_m=r_lim_m,
            min_spacing_m=0.018,
            camera_mode=cam_mode,
            expected_m=entry["m_count"],
        )
        if not ver["valid"]:
            raise RuntimeError(
                f"Doğrulama BAŞARISIZ: {json_path} -> violations={ver['violations']} "
                f"pos_ok={ver['pos_matches_holes']} metrics_match={ver['metrics_match']}"
            )
        rp = json_path.resolve()
        rel_path = str(rp.relative_to(REPO_ROOT)) if rp.is_relative_to(REPO_ROOT) else str(rp)
        verifications.append(
            {
                "path": rel_path,
                "name": entry["save_name"],
                "criterion": entry["criterion"],
                "family": entry["family"],
                "subfamily": entry["subfamily"],
                "m_count": entry["m_count"],
                "r_class_cm": entry["r_class_cm"],
                "camera_mode": cam_mode,
                "valid": ver["valid"],
                "max_pos_diff_from_holes_m": ver["max_pos_diff_from_holes_m"],
                "max_metric_diff": max(ver["metric_diffs"].values()) if ver["metric_diffs"] else 0.0,
            }
        )
    return selected, verifications


def compute_min_spacing_sensitivity(records: list[dict]) -> list[dict]:
    """min_spacing in {15, 16, 18, 20, 22} mm için uygun aday sayısı ve en iyi gerçek yan lob analizi."""
    rows: list[dict] = []
    for m_cnt, r_list in ((6, R_CLASSES_M6_CM), (4, R_CLASSES_M4_CM)):
        for r_cm in r_list:
            sub_mr = [r for r in records if r["m_count"] == m_cnt and r["r_class_cm"] == r_cm]
            for cam_mode in CAM_MODES:
                flag = "valid_top_15" if cam_mode == "top" else "valid_center_15"
                sub_cam = [r for r in sub_mr if r[flag]]
                for sp_mm in MIN_SPACING_GRID_MM:
                    valid_sp = [r for r in sub_cam if r["min_spacing_actual_mm"] >= sp_mm - 1e-6]
                    n_val = len(valid_sp)
                    if n_val == 0:
                        rows.append(
                            {
                                "m_count": m_cnt,
                                "r_class_cm": r_cm,
                                "camera_mode": cam_mode,
                                "min_spacing_mm": sp_mm,
                                "n_valid": 0,
                                "best_psl_310_true_db": None,
                                "best_psl_310_w_deg": None,
                                "best_psl_310_fam": None,
                                "best_psl_314_true_db": None,
                                "best_psl_314_w_deg": None,
                                "best_psl_314_fam": None,
                            }
                        )
                    else:
                        b310 = min(valid_sp, key=lambda x: x["psf"]["bands"]["band_3_10"]["psl_worst_true_db"])
                        b314 = min(valid_sp, key=lambda x: x["psf"]["bands"]["band_3_14"]["psl_worst_true_db"])
                        rows.append(
                            {
                                "m_count": m_cnt,
                                "r_class_cm": r_cm,
                                "camera_mode": cam_mode,
                                "min_spacing_mm": sp_mm,
                                "n_valid": n_val,
                                "best_psl_310_true_db": round(b310["psf"]["bands"]["band_3_10"]["psl_worst_true_db"], 3),
                                "best_psl_310_w_deg": round(b310["psf"]["bands"]["band_3_10"]["mainlobe_width_true_deg"], 2),
                                "best_psl_310_fam": b310["family"],
                                "best_psl_314_true_db": round(b314["psf"]["bands"]["band_3_14"]["psl_worst_true_db"], 3),
                                "best_psl_314_w_deg": round(b314["psf"]["bands"]["band_3_14"]["mainlobe_width_true_deg"], 2),
                                "best_psl_314_fam": b314["family"],
                            }
                        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description="Tur 2 parametrik geometri aileleri taraması")
    parser.add_argument("--quick", action="store_true", help="Hızlı doğrulama taraması (~5-10 sn)")
    parser.add_argument("--workers", type=int, default=min(10, os.cpu_count() or 4), help="Paralel işçi sayısı")
    parser.add_argument("--out-dir", type=str, default=None, help="Çıktı kök klasörü")
    args = parser.parse_args()

    base_dir = Path(__file__).resolve().parent
    if args.out_dir is not None:
        out_dir = Path(args.out_dir)
    elif args.quick:
        # --quick çalıştırıldığında tam tarama çıktılarını ezmemek için ayrı alt klasör
        out_dir = base_dir / "logs" / "quick_check"
    else:
        out_dir = base_dir

    logs_dir = out_dir / "logs" if not (args.quick and args.out_dir is None) else out_dir
    cand_dir = out_dir / "candidates"
    logs_dir.mkdir(parents=True, exist_ok=True)
    cand_dir.mkdir(parents=True, exist_ok=True)

    t_start = time.perf_counter()
    print(f"[1/6] Parametrik adaylar üretiliyor (quick={args.quick}, workers={args.workers})...")
    candidates: list[ParametricCandidate] = collect_unique_candidates(
        r_classes_m6=tuple(r / 100.0 for r in R_CLASSES_M6_CM),
        r_classes_m4=tuple(r / 100.0 for r in R_CLASSES_M4_CM),
        quick=args.quick,
        min_spacing_floor_m=0.015,
    )
    t_gen = time.perf_counter()
    print(f"      Üretilen benzersiz delik-oturtulmuş aday: {len(candidates)} ({t_gen - t_start:.2f} s)")

    print("[2/6] Kısıt denetimi (2,54 mm ızgara + R_max + 15 mm taban + kamera top/center)...")
    raw_items = [(i, c.holes_col_row, c.r_class_m, c.m_count) for i, c in enumerate(candidates)]
    chunk_size = max(100, len(raw_items) // (args.workers * 4 + 1))
    chunks = [raw_items[i : i + chunk_size] for i in range(0, len(raw_items), chunk_size)]

    constraint_map: dict[int, dict] = {}
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for res_chunk in ex.map(_worker_check_constraints_chunk, chunks):
            for idx, info in res_chunk:
                constraint_map[idx] = info

    feasible_indices = sorted(constraint_map.keys())
    t_con = time.perf_counter()
    print(
        f"      En az bir kamera modunda (min_spacing>=15 mm) geçerli: {len(feasible_indices)} / {len(candidates)} "
        f"({t_con - t_gen:.2f} s)"
    )

    print("[3/6] Benzersiz öteleme-değişmez geometriler için paralel PSF değerlendirmesi...")
    tkey_set: set[tuple[tuple[int, int], ...]] = set()
    idx_to_tkey: dict[int, tuple[tuple[int, int], ...]] = {}
    for idx in feasible_indices:
        tk = translation_invariant_key(candidates[idx].holes_col_row)
        idx_to_tkey[idx] = tk
        tkey_set.add(tk)

    unique_tkeys = sorted(tkey_set)
    psf_chunk_size = max(40, len(unique_tkeys) // (args.workers * 6 + 1))
    psf_chunks = [unique_tkeys[i : i + psf_chunk_size] for i in range(0, len(unique_tkeys), psf_chunk_size)]

    psf_cache: dict[tuple[tuple[int, int], ...], dict] = {}
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for res_chunk in ex.map(_worker_eval_psf_chunk, psf_chunks):
            for tk, psf_dict in res_chunk:
                psf_cache[tk] = psf_dict

    t_psf = time.perf_counter()
    rate = len(unique_tkeys) / max(t_psf - t_con, 1e-6)
    print(f"      Değerlendirilen benzersiz PSF: {len(unique_tkeys)} ({t_psf - t_con:.2f} s, {rate:.1f} yerleşim/s)")

    print("[4/6] Kayıtlar birleştiriliyor, yapım kolaylığı ve referanslar hesaplanıyor...")
    records: list[dict] = []
    for idx in feasible_indices:
        c = candidates[idx]
        ci = constraint_map[idx]
        psf_d = psf_cache[idx_to_tkey[idx]]
        bld = compute_buildability(c.holes_col_row, c.subfamily)
        records.append(
            {
                "family": c.family,
                "subfamily": c.subfamily,
                "params_desc": c.params_desc,
                "m_count": c.m_count,
                "r_class_cm": int(round(c.r_class_m * 100)),
                "holes_col_row": c.holes_col_row,
                "yapim_kolayligi": bld,
                "psf": psf_d,
                **ci,
            }
        )

    refs = evaluate_references()

    print("[5/6] Pareto cepheleri, aile özetleri, min_spacing duyarlılığı ve en iyi aday JSON'ları üretiliyor...")
    valid18 = [r for r in records if r["min_spacing_actual_mm"] >= 18.0 - 1e-6]

    # Aile × R × kamera modu özet tablosu (standart min_spacing = 18 mm)
    family_summary_rows: list[dict] = []
    grouped: dict[tuple[int, int, str, str], list[dict]] = defaultdict(list)
    for r in valid18:
        for cam in CAM_MODES:
            flag = "valid_top_15" if cam == "top" else "valid_center_15"
            if r[flag]:
                grouped[(r["m_count"], r["r_class_cm"], cam, r["family"])].append(r)

    for (m_cnt, r_cm, cam, fam), grp in sorted(grouped.items()):
        for band in BANDS:
            best_psl = min(grp, key=lambda x: x["psf"]["bands"][band]["psl_worst_true_db"])
            best_w = min(grp, key=lambda x: x["psf"]["bands"][band]["mainlobe_width_true_deg"])
            # Dengeli en iyi (hedef genişlik: o sınıftaki medyan-altı)
            w_ref = float(np.percentile([x["psf"]["bands"][band]["mainlobe_width_true_deg"] for x in grp], 30))
            best_bal = min(grp, key=lambda x: composite_rank_score(x, band, w_ref))
            bm = best_bal["psf"]["bands"][band]
            bp = best_psl["psf"]["bands"][band]
            family_summary_rows.append(
                {
                    "m_count": m_cnt,
                    "r_class_cm": r_cm,
                    "camera_mode": cam,
                    "band": band,
                    "family": fam,
                    "n_valid_18mm": len(grp),
                    "best_bal_subfamily": best_bal["subfamily"],
                    "best_bal_width_true_deg": round(bm["mainlobe_width_true_deg"], 2),
                    "best_bal_psl_worst_true_db": round(bm["psl_worst_true_db"], 3),
                    "best_bal_psl_mean_true_db": round(bm["psl_mean_true_db"], 3),
                    "best_bal_leak_worst_true_db": round(bm["fov_leak_worst_true_db"], 3),
                    "best_bal_psl_worst_legacy_db": round(bm["psl_worst_legacy_db"], 3),
                    "best_bal_leak_worst_legacy_db": round(bm["fov_leak_worst_legacy_db"], 3),
                    "best_bal_yapim_sinif": best_bal["yapim_kolayligi"]["sinif"],
                    "best_bal_yapim_puan": best_bal["yapim_kolayligi"]["puan"],
                    "best_bal_r_actual_mm": best_bal["r_max_actual_mm"],
                    "best_bal_dmin_mm": best_bal["min_spacing_actual_mm"],
                    "best_psl_only_true_db": round(bp["psl_worst_true_db"], 3),
                    "best_psl_only_width_deg": round(bp["mainlobe_width_true_deg"], 2),
                    "min_width_deg": round(best_w["psf"]["bands"][band]["mainlobe_width_true_deg"], 2),
                }
            )

    # Pareto cepheleri (grafikler ve rapor için)
    pareto_data: dict[str, Any] = {}
    for band in BANDS:
        pareto_data[band] = {}
        for cam in CAM_MODES:
            flag = "valid_top_15" if cam == "top" else "valid_center_15"
            m6_cam = [r for r in valid18 if r["m_count"] == 6 and r[flag]]
            pareto_data[band][cam] = {"by_r": {}, "global_m6": []}
            for r_cm in R_CLASSES_M6_CM:
                sub = [r for r in m6_cam if r["r_class_cm"] == r_cm]
                p2 = pareto_2d_indices(sub, band)
                p3 = pareto_3d_indices(sub, band)
                pareto_data[band][cam]["by_r"][str(r_cm)] = {
                    "n_valid": len(sub),
                    "n_pareto_2d": len(p2),
                    "n_pareto_3d": len(p3),
                    "pareto_2d": [_compact_record(sub[i], band, cam) for i in p2],
                }
            p2_all = pareto_2d_indices(m6_cam, band)
            pareto_data[band][cam]["global_m6"] = [_compact_record(m6_cam[i], band, cam) for i in p2_all]

            # M=4 için de R=6..8 Pareto
            m4_cam = [r for r in valid18 if r["m_count"] == 4 and r[flag]]
            p2_m4 = pareto_2d_indices(m4_cam, band)
            pareto_data[band][cam]["global_m4"] = [_compact_record(m4_cam[i], band, cam) for i in p2_m4]

    # Grafik için seyreltilmiş arka plan noktaları (her R ve aile için en iyi 60 nokta)
    scatter_sample: dict[str, dict[str, list[dict]]] = {}
    for band in BANDS:
        scatter_sample[band] = {}
        for cam in CAM_MODES:
            flag = "valid_top_15" if cam == "top" else "valid_center_15"
            pts_out: list[dict] = []
            for r_cm in R_CLASSES_M6_CM:
                sub_r = [r for r in valid18 if r["m_count"] == 6 and r["r_class_cm"] == r_cm and r[flag]]
                # Aile başına en iyi 40 aday (width ve PSL açısından)
                by_fam: dict[str, list[dict]] = defaultdict(list)
                for r in sub_r:
                    by_fam[r["family"]].append(r)
                for fam, flist in by_fam.items():
                    flist_sorted = sorted(flist, key=lambda x: x["psf"]["bands"][band]["psl_worst_true_db"])
                    keep = flist_sorted[:30]
                    # Ayrıca en dar 10 taneyi ekle
                    flist_w = sorted(flist, key=lambda x: x["psf"]["bands"][band]["mainlobe_width_true_deg"])
                    seen_h = {x["holes_col_row"] for x in keep}
                    for x in flist_w[:10]:
                        if x["holes_col_row"] not in seen_h:
                            keep.append(x)
                            seen_h.add(x["holes_col_row"])
                    for x in keep:
                        pts_out.append(_compact_record(x, band, cam))
            scatter_sample[band][cam] = pts_out

    # min_spacing duyarlılığı
    sens_rows = compute_min_spacing_sensitivity(records)

    # 4 başarı tanımı için en iyi adayları seç, kaydet ve doğrula
    selected, verifications = select_and_save_top_candidates(records, refs, cand_dir)

    # İsteğe bağlı 7. arka mikrofon kontrolü (en iyi R<=10 top, R<=8 top, R<=8 center üzerinde)
    cand_for_7th = [
        c for c in selected if c["save_name"] in ("31_r10_top_en_iyi", "32_r8_top_kompakt", "32_r8_center_kompakt")
    ]
    rear_mic_check = evaluate_7th_rear_mic_check(cand_for_7th)

    print("[6/6] Log dosyaları ve CSV/JSON özetleri yazılıyor...")
    # CSV 1: family_comparison.csv
    csv_fam = logs_dir / "family_comparison.csv"
    if family_summary_rows:
        with csv_fam.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(family_summary_rows[0].keys()))
            w.writeheader()
            w.writerows(family_summary_rows)

    # CSV 2: min_spacing_sensitivity.csv
    csv_sens = logs_dir / "min_spacing_sensitivity.csv"
    if sens_rows:
        with csv_sens.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(sens_rows[0].keys()))
            w.writeheader()
            w.writerows(sens_rows)

    # JSON: sweep_summary.json
    selected_serializable = []
    for s in selected:
        selected_serializable.append(
            {
                "save_name": s["save_name"],
                "criterion": s["criterion"],
                "role_tr": s["role_tr"],
                "family": s["family"],
                "subfamily": s["subfamily"],
                "params_desc": s["params_desc"],
                "m_count": s["m_count"],
                "r_class_cm": s["r_class_cm"],
                "camera_mode": s["camera_mode"],
                "holes_col_row": [list(pt) for pt in s["holes_col_row"]],
                "r_max_actual_mm": s["r_max_actual_mm"],
                "min_spacing_actual_mm": s["min_spacing_actual_mm"],
                "aperture_mm": s["aperture_mm"],
                "board_xy_mm": s["board_xy_mm"],
                "camera_center_m": s["constraints_final"]["camera"]["camera_center_m"],
                "parallax_offset_mm": round(
                    float(s["constraints_final"]["camera"]["parallax_offset_m"]) * 1e3, 2
                ),
                "yapim_kolayligi": s["yapim_kolayligi"],
                "psf": s["psf"],
            }
        )

    t_end = time.perf_counter()
    summary_payload = {
        "meta": {
            "quick": args.quick,
            "workers": args.workers,
            "elapsed_sec": round(t_end - t_start, 2),
            "n_generated_unique": len(candidates),
            "n_feasible_15mm": len(feasible_indices),
            "n_feasible_18mm": len(valid18),
            "n_unique_psf_evaluated": len(unique_tkeys),
            "psf_eval_rate_per_sec": round(rate, 1),
        },
        "references": refs,
        "selected_candidates": selected_serializable,
        "verifications": verifications,
        "pareto": pareto_data,
        "scatter_sample": scatter_sample,
        "min_spacing_sensitivity": sens_rows,
        "rear_mic_7th_check": rear_mic_check,
        "family_summary": family_summary_rows,
    }
    (logs_dir / "sweep_summary.json").write_text(
        json.dumps(summary_payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # İnsan-okunur loglar
    _write_human_logs(logs_dir, summary_payload)
    print(f"TAMAMLANDI ({t_end - t_start:.2f} s). Tüm {len(verifications)} aday JSON doğrulandı!")
    print(f"Özet: {logs_dir / 'sweep_summary.json'}")


def _compact_record(r: dict, band: str, cam_mode: str) -> dict:
    b = r["psf"]["bands"][band]
    return {
        "family": r["family"],
        "subfamily": r["subfamily"],
        "params_desc": r["params_desc"],
        "m_count": r["m_count"],
        "r_class_cm": r["r_class_cm"],
        "camera_mode": cam_mode,
        "r_max_actual_mm": r["r_max_actual_mm"],
        "min_spacing_actual_mm": r["min_spacing_actual_mm"],
        "board_xy_mm": r["board_xy_mm"],
        "width_true_deg": round(b["mainlobe_width_true_deg"], 3),
        "width_legacy_deg": round(b["mainlobe_width_legacy_deg"], 3),
        "psl_worst_true_db": round(b["psl_worst_true_db"], 3),
        "psl_mean_true_db": round(b["psl_mean_true_db"], 3),
        "leak_worst_true_db": round(b["fov_leak_worst_true_db"], 3),
        "psl_worst_legacy_db": round(b["psl_worst_legacy_db"], 3),
        "leak_worst_legacy_db": round(b["fov_leak_worst_legacy_db"], 3),
        "yapim_sinif": r["yapim_kolayligi"]["sinif"],
        "yapim_puan": r["yapim_kolayligi"]["puan"],
        "holes_col_row": [list(pt) for pt in r["holes_col_row"]],
    }


def _write_human_logs(logs_dir: Path, payload: dict) -> None:
    lines: list[str] = []
    m = payload["meta"]
    lines.append("=" * 96)
    lines.append(f"TUR 2 PARAMETRİK GEOMETRİ AİLELERİ TARAMA LOGU (quick={m['quick']})")
    lines.append("=" * 96)
    lines.append(
        f"Süre: {m['elapsed_sec']} s | Üretilen: {m['n_generated_unique']} | "
        f"15mm Geçerli: {m['n_feasible_15mm']} | 18mm Geçerli: {m['n_feasible_18mm']} | "
        f"Benzersiz PSF: {m['n_unique_psf_evaluated']} ({m['psf_eval_rate_per_sec']} yerleşim/s)"
    )
    lines.append("")
    lines.append("--- STANDART REFERANSLAR (2,54 mm Delikli Kart) ---")
    for rname, rd in payload["references"].items():
        b10 = rd["psf"]["bands"]["band_3_10"]
        b14 = rd["psf"]["bands"]["band_3_14"]
        lines.append(
            f"  {rname:22s} | M={rd['m_count']} R<={rd['r_class_cm']:2d}cm | r={rd['r_max_actual_mm']:5.2f}mm "
            f"dmin={rd['min_spacing_actual_mm']:5.2f}mm | yapim={rd['yapim_kolayligi']['sinif']:6s}({rd['yapim_kolayligi']['puan']:2d}) | "
            f"3-10k: w={b10['mainlobe_width_true_deg']:5.2f}° pslT={b10['psl_worst_true_db']:6.2f}dB "
            f"pslL={b10['psl_worst_legacy_db']:6.2f}dB leakT={b10['fov_leak_worst_true_db']:6.2f}dB | "
            f"3-14k: w={b14['mainlobe_width_true_deg']:5.2f}° pslT={b14['psl_worst_true_db']:6.2f}dB"
        )

    lines.append("")
    lines.append("--- SEÇİLEN EN İYİ PARAMETRİK ADAYLAR (4 BAŞARI TANIMI, verify_candidate_json GEÇTİ) ---")
    for s in payload["selected_candidates"]:
        b10 = s["psf"]["bands"]["band_3_10"]
        b14 = s["psf"]["bands"]["band_3_14"]
        lines.append(
            f"  [{s['criterion']:18s}] {s['save_name']:28s} | {s['family']}/{s['subfamily']:20s} | "
            f"M={s['m_count']} R<={s['r_class_cm']:2d}cm cam={s['camera_mode']:6s} (par={s['parallax_offset_mm']:4.1f}mm) | "
            f"yapim={s['yapim_kolayligi']['sinif']:6s}({s['yapim_kolayligi']['puan']:2d}) | "
            f"3-10k: w={b10['mainlobe_width_true_deg']:5.2f}° pslT={b10['psl_worst_true_db']:6.2f}dB "
            f"pslL={b10['psl_worst_legacy_db']:6.2f}dB leakT={b10['fov_leak_worst_true_db']:6.2f}dB | "
            f"3-14k: w={b14['mainlobe_width_true_deg']:5.2f}° pslT={b14['psl_worst_true_db']:6.2f}dB "
            f"pslL={b14['psl_worst_legacy_db']:6.2f}dB"
        )

    lines.append("")
    lines.append("--- min_spacing DUYARLILIK ANALİZİ (M=6, R=6..10 cm) ---")
    for row in payload["min_spacing_sensitivity"]:
        if row["m_count"] == 6:
            lines.append(
                f"  R<={row['r_class_cm']:2d}cm cam={row['camera_mode']:6s} d_min>={row['min_spacing_mm']:2d}mm | "
                f"n={row['n_valid']:5d} | 3-10k best_pslT={str(row['best_psl_310_true_db']):>7s}dB "
                f"(w={str(row['best_psl_310_w_deg']):>5s}°, {str(row['best_psl_310_fam']):18s}) | "
                f"3-14k best_pslT={str(row['best_psl_314_true_db']):>7s}dB "
                f"(w={str(row['best_psl_314_w_deg']):>5s}°, {str(row['best_psl_314_fam']):18s})"
            )

    lines.append("")
    lines.append("--- 7. ARKA MİKROFON (z = -30 mm) EK KONTROLÜ ---")
    for rc in payload["rear_mic_7th_check"]:
        fb10 = rc["front_back"]["band_3_10"]
        fb14 = rc["front_back"]["band_3_14"]
        lines.append(
            f"  {rc['base_name']:24s} (cam={rc['camera_mode']:6s}, rear={rc['rear_hole_col_row']}, valid={rc['valid_7mic']}) | "
            f"3-10k FBR true={fb10['fbr_true_mean_db']:+.2f}dB (min {fb10['fbr_true_min_db']:+.2f}), "
            f"leg={fb10['fbr_legacy_mean_db']:+.2f}dB, PSL {fb10['psf6_psl_true_db']:.2f}->{fb10['psf7_psl_true_db']:.2f}dB | "
            f"3-14k FBR true={fb14['fbr_true_mean_db']:+.2f}dB, PSL {fb14['psf6_psl_true_db']:.2f}->{fb14['psf7_psl_true_db']:.2f}dB"
        )

    (logs_dir / "sweep_report.log").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Doğrulama logu
    vlines = ["CANDIDATE JSON DOĞRULAMA LOGU (verify_candidate_json)", "=" * 72]
    for v in payload["verifications"]:
        vlines.append(
            f"  PASS={v['valid']} | {v['path']:56s} | M={v['m_count']} R<={v['r_class_cm']:2d}cm "
            f"cam={v['camera_mode']:6s} | pos_diff={v['max_pos_diff_from_holes_m']:.2e}m | "
            f"metric_diff={v['max_metric_diff']:.2e}"
        )
    (logs_dir / "candidates_verification.log").write_text("\n".join(vlines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
