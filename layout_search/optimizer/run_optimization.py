"""Çoklu-algoritmalı (CMA-ES, DE, SA) 2,54 mm delikli kart mikrofon yerleşimi optimizasyonu.

Kullanım:
    .venv/bin/python layout_search/optimizer/run_optimization.py          # Tam üretim koşusu
    .venv/bin/python layout_search/optimizer/run_optimization.py --quick  # Hızlı doğrulama koşusu (<30 s)

Çıktılar (yalnızca `layout_search/optimizer/` altına yazılır):
    - `logs/optimization_summary.json` : Tüm sınıfların Pareto cepheleri, yakınsama ve duyarlılık verileri
    - `logs/run.log`                   : İnsan-okunur Türkçe özet log
    - `candidates/*.json`              : Dört başarı tanımı için `verify_candidate_json` ile doğrulanmış adaylar
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

# Çok-süreçli işlerde OpenBLAS/OMP iş parçacığı çekişmesini önle
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np  # noqa: E402

from layout_search.harness import (  # noqa: E402
    DEFAULT_MIN_SPACING_M,
    PITCH_M,
    CameraMode,
    check_constraints,
    evaluate_psf,
    evaluate_psf_legacy_compat,
    get_reference,
    holes_to_pos,
    save_candidate_json,
    verify_candidate_json,
)
from layout_search.optimizer.algorithms import (  # noqa: E402
    AlgoName,
    OptimizationResult,
    run_multistart_suite,
)
from layout_search.optimizer.core import (  # noqa: E402
    BandName,
    ObjectiveSpec,
    canonical_holes,
    deduplicate_candidates,
    discrete_grid_local_search,
    extract_pareto_front,
    make_single_band_evaluator,
    score_psf_band,
    theoretical_planar_sidelobe_bounds,
)

OPT_DIR = Path(__file__).resolve().parent
LOGS_DIR = OPT_DIR / "logs"
CANDS_DIR = OPT_DIR / "candidates"


def _specs_for_class(M: int, r_cm: float, band: BandName) -> list[ObjectiveSpec]:
    """Çoklu amaç / Pareto cephesi için ağırlık ve genişlik üst sınırı kümesi."""
    if M == 6 and band == "band_3_10":
        if r_cm >= 9.9:
            return [
                ObjectiveSpec(band=band, w_max_deg=12.71, alpha_leak=0.50, alpha_psl_mean=0.25, label="strict_pent10_bal"),
                ObjectiveSpec(band=band, w_max_deg=12.71, alpha_leak=0.15, alpha_psl_mean=0.15, label="strict_pent10_psl"),
                ObjectiveSpec(band=band, w_max_deg=12.71, alpha_leak=0.85, alpha_psl_mean=0.20, label="strict_pent10_leak"),
                ObjectiveSpec(band=band, w_max_deg=12.00, alpha_leak=0.45, alpha_psl_mean=0.20, label="narrow_w12"),
                ObjectiveSpec(band=band, w_max_deg=13.50, alpha_leak=0.45, alpha_psl_mean=0.25, label="relaxed_w135"),
                ObjectiveSpec(band=band, w_max_deg=15.00, alpha_leak=0.30, alpha_psl_mean=0.20, label="relaxed_w15"),
                ObjectiveSpec(band=band, w_max_deg=16.50, alpha_leak=0.10, alpha_psl_mean=0.10, label="pure_psl_w165"),
            ]
        if r_cm >= 8.9:
            return [
                ObjectiveSpec(band=band, w_max_deg=13.20, alpha_leak=0.45, alpha_psl_mean=0.20, label="w132_bal"),
                ObjectiveSpec(band=band, w_max_deg=14.20, alpha_leak=0.45, alpha_psl_mean=0.25, label="w142_bal"),
                ObjectiveSpec(band=band, w_max_deg=15.50, alpha_leak=0.50, alpha_psl_mean=0.20, label="w155_bal"),
                ObjectiveSpec(band=band, w_max_deg=16.00, alpha_leak=0.25, alpha_psl_mean=0.15, label="w160_psl"),
                ObjectiveSpec(band=band, w_max_deg=18.00, alpha_leak=0.35, alpha_psl_mean=0.20, label="w180_psl"),
            ]
        if r_cm >= 7.9:
            return [
                ObjectiveSpec(band=band, w_max_deg=15.00, alpha_leak=0.45, alpha_psl_mean=0.20, label="w150_bal"),
                ObjectiveSpec(band=band, w_max_deg=16.00, alpha_leak=0.50, alpha_psl_mean=0.25, label="w160_bal"),
                ObjectiveSpec(band=band, w_max_deg=16.00, alpha_leak=0.15, alpha_psl_mean=0.15, label="w160_psl"),
                ObjectiveSpec(band=band, w_max_deg=16.00, alpha_leak=0.85, alpha_psl_mean=0.20, label="w160_leak"),
                ObjectiveSpec(band=band, w_max_deg=17.50, alpha_leak=0.45, alpha_psl_mean=0.20, label="w175_bal"),
                ObjectiveSpec(band=band, w_max_deg=19.50, alpha_leak=0.10, alpha_psl_mean=0.10, alpha_width=2.0, label="min_width"),
            ]
        # R = 6.0, 6.5, 7.0, 7.5 cm: 16.0° sınırını zorla + minimum genişliği kanıtla
        return [
            ObjectiveSpec(band=band, w_max_deg=16.00, alpha_leak=0.45, alpha_psl_mean=0.20, width_penalty_slope=6.0, label="w160_bal"),
            ObjectiveSpec(band=band, w_max_deg=16.00, alpha_leak=0.15, alpha_psl_mean=0.15, width_penalty_slope=6.0, label="w160_psl"),
            ObjectiveSpec(band=band, w_max_deg=16.00, alpha_leak=0.80, alpha_psl_mean=0.20, width_penalty_slope=6.0, label="w160_leak"),
            ObjectiveSpec(band=band, w_max_deg=17.50, alpha_leak=0.45, alpha_psl_mean=0.25, label="w175_bal"),
            ObjectiveSpec(band=band, w_max_deg=19.50, alpha_leak=0.45, alpha_psl_mean=0.25, label="w195_bal"),
            ObjectiveSpec(band=band, w_max_deg=21.00, alpha_leak=0.05, alpha_psl_mean=0.05, alpha_width=3.0, label="min_width"),
        ]

    if M == 6 and band == "band_3_14":
        return [
            ObjectiveSpec(band=band, w_max_deg=12.71, alpha_leak=0.50, alpha_psl_mean=0.25, width_penalty_slope=5.0, label="match_pent10_bal"),
            ObjectiveSpec(band=band, w_max_deg=12.71, alpha_leak=0.15, alpha_psl_mean=0.15, width_penalty_slope=5.0, label="match_pent10_psl"),
            ObjectiveSpec(band=band, w_max_deg=12.71, alpha_leak=0.85, alpha_psl_mean=0.20, width_penalty_slope=5.0, label="match_pent10_leak"),
            ObjectiveSpec(band=band, w_max_deg=11.80, alpha_leak=0.45, alpha_psl_mean=0.20, label="narrow_w118"),
            ObjectiveSpec(band=band, w_max_deg=14.00, alpha_leak=0.45, alpha_psl_mean=0.25, label="relaxed_w140"),
            ObjectiveSpec(band=band, w_max_deg=15.50, alpha_leak=0.40, alpha_psl_mean=0.20, label="relaxed_w155"),
            ObjectiveSpec(band=band, w_max_deg=17.00, alpha_leak=0.10, alpha_psl_mean=0.10, alpha_width=2.5, label="min_width"),
        ]

    # M = 4 yedek plan (tri8_perfboard: w=16.35°, pslT=-3.86 dB, leakT=-3.34 dB)
    return [
        ObjectiveSpec(band=band, w_max_deg=16.00, alpha_leak=0.50, alpha_psl_mean=0.25, width_penalty_slope=5.0, label="m4_w160_bal"),
        ObjectiveSpec(band=band, w_max_deg=16.35, alpha_leak=0.50, alpha_psl_mean=0.25, label="m4_tri8_bal"),
        ObjectiveSpec(band=band, w_max_deg=16.35, alpha_leak=0.15, alpha_psl_mean=0.15, label="m4_tri8_psl"),
        ObjectiveSpec(band=band, w_max_deg=16.35, alpha_leak=0.85, alpha_psl_mean=0.20, label="m4_tri8_leak"),
        ObjectiveSpec(band=band, w_max_deg=18.50, alpha_leak=0.45, alpha_psl_mean=0.25, label="m4_w185_bal"),
        ObjectiveSpec(band=band, w_max_deg=21.00, alpha_leak=0.10, alpha_psl_mean=0.10, alpha_width=2.0, label="m4_min_width"),
    ]


def _serialize_candidate(
    holes: np.ndarray,
    r_max_m: float,
    min_spacing_m: float,
    camera_mode: CameraMode,
    M: int,
    band: BandName,
    source_meta: dict[str, Any],
) -> dict[str, Any]:
    """ALTIN KURAL: Deliklerden yeniden kurup kesin kısıt + tam 2-bant PSF hesaplar."""
    pos = holes_to_pos(holes, pitch_m=PITCH_M)
    chk = check_constraints(
        pos,
        r_max_m=r_max_m,
        min_spacing_m=min_spacing_m,
        camera_mode=camera_mode,
        expected_m=M,
        require_grid=True,
        pitch_m=PITCH_M,
    )
    psf_full = evaluate_psf(pos)
    b = psf_full["bands"][band]
    bal_score = score_psf_band(b, ObjectiveSpec(band=band, w_max_deg=None, alpha_leak=0.45))
    return {
        "holes_col_row": np.rint(holes).astype(int).tolist(),
        "canonical_key": [list(pt) for pt in canonical_holes(holes, camera_mode=camera_mode)],
        "M": int(M),
        "r_max_m": float(r_max_m),
        "min_spacing_m": float(min_spacing_m),
        "camera_mode": camera_mode,
        "target_band": band,
        "valid": bool(chk["valid"]),
        "camera_center_m": chk["camera"]["camera_center_m"],
        "parallax_offset_m": chk["camera"]["parallax_offset_m"],
        "r_max_actual_mm": chk["board"]["r_max_actual_mm"],
        "min_spacing_actual_mm": chk["board"]["min_spacing_actual_mm"],
        "aperture_mm": chk["board"]["aperture_mm"],
        "board_xy_mm": chk["board"]["board_xy_mm"],
        "psf": psf_full,
        "score": float(bal_score),
        "meta": source_meta,
    }


def _polish_worker(job: dict[str, Any]) -> dict[str, Any] | None:
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    ev_exact = make_single_band_evaluator(job["band"], coarse=False)
    ev_coarse = make_single_band_evaluator(job["band"], coarse=True)
    ls = discrete_grid_local_search(
        np.asarray(job["holes_col_row"], dtype=np.int64),
        r_max_m=float(job["r_max_m"]),
        spec=job["spec"],
        min_spacing_m=float(job["min_spacing_m"]),
        camera_mode=job["camera_mode"],
        neighborhood_radius=2,
        max_sweeps=int(job["max_sweeps"]),
        tabu_restarts=int(job["tabu_restarts"]),
        is_holes=True,
        evaluator=ev_exact,
        prescreen_evaluator=ev_coarse,
        prescreen_top_k=2,
        rng=np.random.default_rng(int(job["seed"])),
        pitch_m=PITCH_M,
    )
    if not ls["valid"]:
        return None
    return _serialize_candidate(
        ls["holes_col_row"],
        r_max_m=float(job["r_max_m"]),
        min_spacing_m=float(job["min_spacing_m"]),
        camera_mode=job["camera_mode"],
        M=int(job["M"]),
        band=job["band"],
        source_meta={
            "algorithm": f"{job['orig_algo']}+deep_ls",
            "seed_label": job["seed_label"],
            "spec_label": job["spec"].label,
            "stage": "deep_grid_polish",
        },
    )


def _polish_top_candidates(
    results: list[OptimizationResult],
    M: int,
    r_max_m: float,
    min_spacing_m: float,
    camera_mode: CameraMode,
    band: BandName,
    polish_specs: list[ObjectiveSpec],
    top_k: int = 8,
    tabu_restarts: int = 2,
    n_workers: int = 12,
    max_sweeps: int = 12,
    executor: ProcessPoolExecutor | None = None,
) -> list[dict[str, Any]]:
    """Tekilleştirilmiş en iyi adaylar üzerinde paralel derin ayrık 2,54 mm parlatma + kesin yeniden değerlendirme."""
    valid_res = [r for r in results if r.valid]
    raw_items = [
        {
            "holes_col_row": r.holes_col_row.tolist(),
            "score": float(r.final_score),
            "res": r,
        }
        for r in valid_res
    ]
    dedup_raw = deduplicate_candidates(raw_items, camera_mode=camera_mode, score_key="score")

    # Hem en düşük skorluları hem en dar ana loblu / en düşük (dejenere olmayan) PSL'li adayları seç
    non_deg = [d for d in dedup_raw if d["res"].final_band_metrics["psl_worst_true_db"] > -20.0]
    pool_sel = non_deg if non_deg else dedup_raw
    by_score = pool_sel[:top_k]
    by_psl = sorted(pool_sel, key=lambda d: d["res"].final_band_metrics["psl_worst_true_db"])[: max(1, top_k // 2)]
    by_width = sorted(pool_sel, key=lambda d: d["res"].final_band_metrics["mainlobe_width_deg"])[: max(1, top_k // 2)]
    by_leak = sorted(pool_sel, key=lambda d: d["res"].final_band_metrics["fov_leak_worst_true_db"])[:1]

    selected_map: dict[tuple[tuple[int, int], ...], OptimizationResult] = {}
    for item in by_score + by_psl + by_width + by_leak:
        k = canonical_holes(item["holes_col_row"], camera_mode=camera_mode)
        if k not in selected_map:
            selected_map[k] = item["res"]

    rng = np.random.default_rng(int(r_max_m * 1e5) + (17 if camera_mode == "center" else 3) + 100 * M)

    polished: list[dict[str, Any]] = []
    # Önce tüm geçerli başlangıç sonuçlarını ekle
    for item in dedup_raw:
        r: OptimizationResult = item["res"]
        polished.append(
            _serialize_candidate(
                r.holes_col_row,
                r_max_m=r_max_m,
                min_spacing_m=min_spacing_m,
                camera_mode=camera_mode,
                M=M,
                band=band,
                source_meta={
                    "algorithm": r.algorithm,
                    "seed_label": r.seed_label,
                    "spec_label": r.spec_label,
                    "stage": "multistart+local",
                    "cont_psl_worst_true_db": r.cont_band_metrics["psl_worst_true_db"],
                    "snapped_psl_worst_true_db": r.snapped_band_metrics["psl_worst_true_db"],
                    "final_psl_worst_true_db": r.final_band_metrics["psl_worst_true_db"],
                },
            )
        )

    jobs: list[dict[str, Any]] = []
    for idx_sel, r in enumerate(selected_map.values()):
        for pspec in polish_specs:
            jobs.append({
                "holes_col_row": r.holes_col_row.tolist(),
                "r_max_m": r_max_m,
                "min_spacing_m": min_spacing_m,
                "camera_mode": camera_mode,
                "M": M,
                "band": band,
                "spec": pspec,
                "max_sweeps": max_sweeps,
                "tabu_restarts": tabu_restarts,
                "seed": int(rng.integers(0, 1_000_000)) + idx_sel,
                "orig_algo": r.algorithm,
                "seed_label": r.seed_label,
            })

    workers = max(1, min(n_workers, len(jobs)))
    if executor is not None:
        futs = [executor.submit(_polish_worker, j) for j in jobs]
        for f in as_completed(futs):
            out = f.result()
            if out is not None:
                polished.append(out)
    elif workers <= 1 or len(jobs) <= 1:
        for j in jobs:
            out = _polish_worker(j)
            if out is not None:
                polished.append(out)
    else:
        with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn")) as ex:
            futs = [ex.submit(_polish_worker, j) for j in jobs]
            for f in as_completed(futs):
                out = f.result()
                if out is not None:
                    polished.append(out)

    # Kesin tekilleştirme ve yalnızca geçerli olanlar
    valid_pol = [c for c in polished if c["valid"]]
    return deduplicate_candidates(valid_pol, camera_mode=camera_mode, score_key="score")


def _summarize_config_run(
    results: list[OptimizationResult],
    polished_unique: list[dict[str, Any]],
    band: BandName,
    save_curves: bool = False,
) -> dict[str, Any]:
    """Algoritma kıyaslaması, oturtma->yerel arama geri kazanımı ve Pareto cephesi özeti."""
    algo_stats: dict[str, Any] = {}
    for algo in sorted({r.algorithm for r in results}):
        sub = [r for r in results if r.algorithm == algo and r.valid]
        if not sub:
            continue
        psls = [r.final_band_metrics["psl_worst_true_db"] for r in sub]
        scores = [r.final_score for r in sub]
        snap_losses = [
            r.snapped_band_metrics["psl_worst_true_db"] - r.cont_band_metrics["psl_worst_true_db"]
            for r in sub
        ]
        ls_gains = [
            r.snapped_band_metrics["psl_worst_true_db"] - r.final_band_metrics["psl_worst_true_db"]
            for r in sub
        ]
        score_gains = [r.snapped_score - r.final_score for r in sub]
        entry: dict[str, Any] = {
            "n_starts": len(sub),
            "best_score": float(min(scores)),
            "median_score": float(np.median(scores)),
            "best_psl_worst_true_db": float(min(psls)),
            "median_psl_worst_true_db": float(np.median(psls)),
            "mean_snap_psl_delta_db": float(np.mean(snap_losses)),
            "mean_local_psl_recovery_db": float(np.mean(ls_gains)),
            "mean_local_score_improvement": float(np.mean(score_gains)),
            "mean_evals_cont": float(np.mean([r.n_evals_cont for r in sub])),
            "mean_evals_local": float(np.mean([r.n_evals_local for r in sub])),
            "total_time_s": float(np.sum([r.elapsed_s for r in sub])),
        }
        if save_curves:
            entry["curves"] = [
                {"start_id": r.start_id, "seed_label": r.seed_label, "spec": r.spec_label, "curve": r.convergence_curve}
                for r in sub
            ]
        algo_stats[algo] = entry

    non_deg = [
        c for c in polished_unique
        if c["psf"]["bands"][band]["psl_worst_true_db"] > -20.0
        and c["psf"]["bands"][band]["psl_mean_true_db"] > -20.0
    ]
    n_degenerate = len(polished_unique) - len(non_deg)
    active_pool = non_deg if non_deg else polished_unique

    pareto = extract_pareto_front(
        active_pool,
        objectives=(
            ("mainlobe_width_deg", 1.0),
            ("psl_worst_true_db", 1.0),
            ("fov_leak_worst_true_db", 1.0),
        ),
        metrics_getter=lambda c: c["psf"]["bands"][band],
    )

    n_raw_valid = sum(1 for r in results if r.valid)
    min_width_cand = min(active_pool, key=lambda c: c["psf"]["bands"][band]["mainlobe_width_deg"])
    best_psl_cand = min(active_pool, key=lambda c: c["psf"]["bands"][band]["psl_worst_true_db"])
    w16_cands = [c for c in active_pool if c["psf"]["bands"][band]["mainlobe_width_deg"] <= 16.0]
    best_w16_cand = (
        min(
            w16_cands,
            key=lambda c: score_psf_band(
                c["psf"]["bands"][band], ObjectiveSpec(band=band, alpha_leak=0.50)
            ),
        )
        if w16_cands
        else None
    )

    return {
        "n_raw_valid": n_raw_valid,
        "n_unique_dedup": len(polished_unique),
        "n_degenerate_collapsed": n_degenerate,
        "algo_stats": algo_stats,
        "pareto_front": pareto,
        "min_width_cand": min_width_cand,
        "best_psl_cand": best_psl_cand,
        "best_w16_cand": best_w16_cand,
        "n_w16_unique": len(w16_cands),
    }


def _save_verified_candidate(
    filename: str,
    name: str,
    cand: dict[str, Any],
    goal_tag: str,
    notes: str,
) -> dict[str, Any]:
    """Adayı `candidates/<filename>` olarak kaydeder ve `verify_candidate_json` ile doğrular."""
    holes = np.asarray(cand["holes_col_row"], dtype=np.int64)
    pos = holes_to_pos(holes, pitch_m=PITCH_M)
    r_max_m = float(cand["r_max_m"])
    min_sp_m = float(cand["min_spacing_m"])
    cam_mode: CameraMode = cand["camera_mode"]
    M = int(cand["M"])

    # ALTIN KURAL: Kayıttan hemen önce sıfırdan hesapla
    chk = check_constraints(
        pos,
        r_max_m=r_max_m,
        min_spacing_m=min_sp_m,
        camera_mode=cam_mode,
        expected_m=M,
        require_grid=True,
        pitch_m=PITCH_M,
    )
    assert chk["valid"], f"Geçersiz aday kaydedilmeye çalışıldı ({name}): {chk['violations']}"
    psf_full = evaluate_psf(pos)
    psf_legacy = evaluate_psf_legacy_compat(pos)

    out_path = CANDS_DIR / filename
    save_candidate_json(
        out_path,
        name=name,
        holes_col_row=holes,
        camera_mode=cam_mode,
        camera_center_m=chk["camera"]["camera_center_m"],
        metrics={
            "psf": psf_full,
            "psf_legacy_compat": {
                "genislik": psf_legacy["genislik"],
                "yan_lob": psf_legacy["yan_lob"],
                "yan_lob_ort": psf_legacy["yan_lob_ort"],
                "sizinti": psf_legacy["sizinti"],
            },
            "optimizer_meta": {
                "goal_tag": goal_tag,
                "M": M,
                "r_max_m": r_max_m,
                "min_spacing_m": min_sp_m,
                "camera_mode": cam_mode,
                "r_max_actual_mm": chk["board"]["r_max_actual_mm"],
                "min_spacing_actual_mm": chk["board"]["min_spacing_actual_mm"],
                "aperture_mm": chk["board"]["aperture_mm"],
                "board_xy_mm": chk["board"]["board_xy_mm"],
                "source": cand.get("meta", {}),
                "notes": notes,
            },
        },
    )

    ver = verify_candidate_json(
        out_path,
        r_max_m=r_max_m,
        min_spacing_m=min_sp_m,
        camera_mode=cam_mode,
        expected_m=M,
    )
    if not ver["valid"]:
        raise RuntimeError(f"verify_candidate_json BAŞARISIZ ({out_path}): {ver}")
    return {
        "file": (
            str(out_path.resolve().relative_to(REPO_ROOT))
            if out_path.resolve().is_relative_to(REPO_ROOT)
            else str(out_path.resolve())
        ),
        "name": name,
        "goal_tag": goal_tag,
        "M": M,
        "r_max_m": r_max_m,
        "min_spacing_m": min_sp_m,
        "camera_mode": cam_mode,
        "holes_col_row": holes.tolist(),
        "camera_center_m": chk["camera"]["camera_center_m"],
        "board_xy_mm": chk["board"]["board_xy_mm"],
        "r_max_actual_mm": chk["board"]["r_max_actual_mm"],
        "min_spacing_actual_mm": chk["board"]["min_spacing_actual_mm"],
        "aperture_mm": chk["board"]["aperture_mm"],
        "band_3_10": psf_full["bands"]["band_3_10"],
        "band_3_14": psf_full["bands"]["band_3_14"],
        "legacy_compat": {
            "genislik": psf_legacy["genislik"],
            "yan_lob": psf_legacy["yan_lob"],
            "sizinti": psf_legacy["sizinti"],
        },
        "verified": True,
        "max_pos_diff_m": ver["max_pos_diff_from_holes_m"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Tur 2 çoklu-algoritmalı dizi optimizasyonu")
    parser.add_argument("--quick", action="store_true", help="Hızlı doğrulama koşusu (<30 s)")
    parser.add_argument("--workers", type=int, default=min(6, os.cpu_count() or 4))
    parser.add_argument("--out-dir", type=str, default=None, help="İsteğe bağlı çıktı kökü (test/doğrulama için)")
    args = parser.parse_args()

    global LOGS_DIR, CANDS_DIR
    if args.out_dir:
        base_out = Path(args.out_dir)
        LOGS_DIR = base_out / "logs"
        CANDS_DIR = base_out / "candidates"
    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    CANDS_DIR.mkdir(parents=True, exist_ok=True)

    t_global = time.perf_counter()
    log_lines: list[str] = []

    def log(msg: str) -> None:
        print(msg, flush=True)
        log_lines.append(msg)

    quick = bool(args.quick)
    n_workers = int(args.workers)

    # Bütçe ayarları
    if quick:
        n_rand_main = 2
        max_evals_main = 45
        max_evals_ceiling = 60
        local_sweeps = 1
        polish_sweeps = 2
        polish_tabu = 0
        polish_topk = 2
        algos_main: tuple[AlgoName, ...] = ("cmaes", "de")
        algos_all3: tuple[AlgoName, ...] = ("cmaes", "de", "sa")
        radii_6_main = [6.0, 7.0, 8.0, 9.0, 10.0]
        radii_6_inter = [7.5]
        radii_4_main = [6.0, 8.0]
        sens_spacings_mm = [15.0, 18.0, 22.0]
        sens_radii_cm = [6.0, 7.0]
    else:
        n_rand_main = 16
        max_evals_main = 220
        max_evals_ceiling = 420
        local_sweeps = 2
        polish_sweeps = 4
        polish_tabu = 1
        polish_topk = 3
        algos_main = ("cmaes", "de")
        algos_all3 = ("cmaes", "de", "sa")
        radii_6_main = [6.0, 7.0, 8.0, 9.0, 10.0]
        radii_6_inter = [6.5, 7.5]
        radii_4_main = [6.0, 7.0, 8.0]
        sens_spacings_mm = [15.0, 16.0, 18.0, 20.0, 22.0]
        sens_radii_cm = [6.0, 7.0]

    log(f"=== Tur 2 Çoklu-Algoritmalı Optimizasyon Başladı (quick={quick}, workers={n_workers}) ===")

    # Referans metrikleri kaydet
    ref_names = ["pent10_perfboard", "tur1_pareto_perfboard", "tri8_perfboard", "pent6_perfboard"]
    references: dict[str, Any] = {}
    for rname in ref_names:
        ref = get_reference(rname)
        psf_r = evaluate_psf(ref.mics_m)
        leg_r = evaluate_psf_legacy_compat(ref.mics_m)
        chk_r = check_constraints(
            ref.mics_m,
            r_max_m=ref.r_max_class_m,
            camera_mode="top",
            expected_m=ref.mics_m.shape[0],
            require_grid=ref.is_perfboard,
        )
        references[rname] = {
            "r_max_class_m": ref.r_max_class_m,
            "M": int(ref.mics_m.shape[0]),
            "holes_col_row": ref.holes_col_row.tolist() if ref.holes_col_row is not None else None,
            "board_xy_mm": chk_r["board"]["board_xy_mm"],
            "r_max_actual_mm": chk_r["board"]["r_max_actual_mm"],
            "min_spacing_actual_mm": chk_r["board"]["min_spacing_actual_mm"],
            "psf": psf_r,
            "legacy_compat": {
                "genislik": leg_r["genislik"],
                "yan_lob": leg_r["yan_lob"],
                "sizinti": leg_r["sizinti"],
            },
        }
        b10 = psf_r["bands"]["band_3_10"]
        b14 = psf_r["bands"]["band_3_14"]
        log(
            f"REF {rname:22s}: 3-10(w={b10['mainlobe_width_deg']:.2f}°, pslT={b10['psl_worst_true_db']:.2f} dB, "
            f"pslL={b10['psl_worst_legacy_db']:.2f}, leakT={b10['fov_leak_worst_true_db']:.2f}) | "
            f"3-14(w={b14['mainlobe_width_deg']:.2f}°, pslT={b14['psl_worst_true_db']:.2f} dB)"
        )

    pent10_b10 = references["pent10_perfboard"]["psf"]["bands"]["band_3_10"]
    tri8_b10 = references["tri8_perfboard"]["psf"]["bands"]["band_3_10"]

    summary_data: dict[str, Any] = {
        "quick": quick,
        "references": references,
        "theoretical_bounds": {
            "M6_R10_3_10": theoretical_planar_sidelobe_bounds(
                M=6, r_max_m=0.10, band="band_3_10", sample_pos_m=get_reference("pent10_perfboard").mics_m
            ),
            "M6_R7_3_14": theoretical_planar_sidelobe_bounds(
                M=6, r_max_m=0.07, band="band_3_14", sample_pos_m=get_reference("pent6_perfboard").mics_m
            ),
            "M4_R8_3_10": theoretical_planar_sidelobe_bounds(
                M=4, r_max_m=0.08, band="band_3_10", sample_pos_m=get_reference("tri8_perfboard").mics_m
            ),
        },
        "m6_band_3_10": {},
        "m6_band_3_14": {},
        "m4_band_3_10": {},
        "ceiling_probe_r10": {},
        "min_spacing_sensitivity": {},
        "saved_candidates": [],
    }

    ckpt_path = LOGS_DIR / "checkpoint.json"
    if not quick and ckpt_path.exists():
        try:
            loaded_ckpt = json.loads(ckpt_path.read_text(encoding="utf-8"))
            if loaded_ckpt.get("quick") is False:
                for sec in (
                    "m6_band_3_10",
                    "m6_band_3_14",
                    "m4_band_3_10",
                    "ceiling_probe_r10",
                    "min_spacing_sensitivity",
                ):
                    if isinstance(loaded_ckpt.get(sec), dict):
                        summary_data[sec].update(loaded_ckpt[sec])
                log(f"Önbellek yüklendi: {ckpt_path} (mevcut sınıflar atlanacak)")
        except Exception as exc:
            log(f"Önbellek okunamadı, sıfırdan başlanıyor: {exc}")

    def _save_ckpt() -> None:
        if quick:
            return
        tmp = ckpt_path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(summary_data, ensure_ascii=False), encoding="utf-8")
        tmp.replace(ckpt_path)

    # Tek kalıcı süreç havuzu (`spawn` bağlamı OpenBLAS fork kilitlenmesini tamamen önler)
    with ProcessPoolExecutor(max_workers=n_workers, mp_context=mp.get_context("spawn")) as pool:
        # ------------------------------------------------------------------
        # FAZ A: 6-mikrofon, band_3_10, R = 6, 7, 8, 9, 10 cm + ara R = 6.5, 7.5 cm
        # ------------------------------------------------------------------
        log("\n--- FAZ A: 6-Mikrofon, 3–10 kHz (R = 6..10 cm + ara yarıçaplar), top & center ---")
        all_r_6 = sorted(set(radii_6_main + radii_6_inter))
        for r_cm in all_r_6:
            r_m = r_cm / 100.0
            is_main = r_cm in radii_6_main
            for cam_mode in ("top", "center"):
                algos = algos_all3 if (is_main and r_cm in (8.0, 10.0) and cam_mode == "top") else algos_main
                key = f"R{r_cm:.1f}cm_{cam_mode}"
                if key in summary_data["m6_band_3_10"]:
                    log(f"  [{key:14s}] önbellekten atlandı")
                    continue
                t0 = time.perf_counter()
                specs = _specs_for_class(6, r_cm, "band_3_10")
                res = run_multistart_suite(
                    M=6,
                    r_max_m=r_m,
                    camera_mode=cam_mode,
                    specs=specs,
                    algorithms=algos,
                    n_random_starts=n_rand_main,
                    min_spacing_m=DEFAULT_MIN_SPACING_M,
                    max_evals_per_start=max_evals_main,
                    local_sweeps=local_sweeps,
                    tabu_restarts=0,
                    base_seed=2026 + int(r_cm * 100) + (0 if cam_mode == "top" else 50),
                    n_workers=n_workers,
                    executor=pool,
                )
                polish_specs = [
                    ObjectiveSpec(band="band_3_10", w_max_deg=12.71 if r_cm >= 9.9 else 16.0, alpha_leak=0.50, alpha_psl_mean=0.25, label="pol_target_bal"),
                    ObjectiveSpec(band="band_3_10", w_max_deg=12.71 if r_cm >= 9.9 else 16.0, alpha_leak=0.15, alpha_psl_mean=0.15, label="pol_target_psl"),
                    ObjectiveSpec(band="band_3_10", w_max_deg=16.5 if r_cm >= 9.9 else 20.0, alpha_leak=0.25, alpha_psl_mean=0.15, label="pol_free_psl"),
                ]
                if r_cm <= 8.0:
                    polish_specs.append(
                        ObjectiveSpec(band="band_3_10", w_max_deg=21.0, alpha_leak=0.05, alpha_psl_mean=0.05, alpha_width=3.0, label="pol_min_w")
                    )
                pol = _polish_top_candidates(
                    res,
                    M=6,
                    r_max_m=r_m,
                    min_spacing_m=DEFAULT_MIN_SPACING_M,
                    camera_mode=cam_mode,
                    band="band_3_10",
                    polish_specs=polish_specs,
                    top_k=polish_topk,
                    tabu_restarts=polish_tabu,
                    n_workers=n_workers,
                    max_sweeps=polish_sweeps,
                    executor=pool,
                )
                save_curves = (r_cm in (8.0, 10.0) and cam_mode == "top")
                summ = _summarize_config_run(res, pol, band="band_3_10", save_curves=save_curves)
                summary_data["m6_band_3_10"][key] = summ
                _save_ckpt()

                bp = summ["best_psl_cand"]["psf"]["bands"]["band_3_10"]
                mw = summ["min_width_cand"]["psf"]["bands"]["band_3_10"]
                w16 = summ["best_w16_cand"]["psf"]["bands"]["band_3_10"] if summ["best_w16_cand"] else None
                w16_str = (
                    f"w16_best(w={w16['mainlobe_width_deg']:.2f}°, pslT={w16['psl_worst_true_db']:.2f}, leakT={w16['fov_leak_worst_true_db']:.2f})"
                    if w16
                    else "w16=YOK"
                )
                log(
                    f"  [{key:14s}] {time.perf_counter()-t0:5.1f}s | raw={summ['n_raw_valid']} uniq={summ['n_unique_dedup']} "
                    f"| min_w={mw['mainlobe_width_deg']:.2f}° | best_pslT={bp['psl_worst_true_db']:.2f} dB (w={bp['mainlobe_width_deg']:.2f}°) "
                    f"| {w16_str}"
                )

        # ------------------------------------------------------------------
        # FAZ B: 3.1 Tavan ve Kesin Pareto Sondajı (R = 10 cm, band_3_10)
        # ------------------------------------------------------------------
        log("\n--- FAZ B: R = 10 cm Tavan & Kesin Pareto Sondajı (top, center, none) ---")
        for cam_mode in ("top", "center", "none"):
            if cam_mode in summary_data["ceiling_probe_r10"]:
                log(f"  [R10_{cam_mode:6s}] önbellekten atlandı")
                continue
            t0 = time.perf_counter()
            ceil_specs = [
                # 1) Kullanılabilir genişlik (<=16°) altında saf psl_worst_true_db alt sınırı
                ObjectiveSpec(band="band_3_10", w_max_deg=16.0, alpha_leak=0.0, alpha_psl_mean=0.02, alpha_leak_mean=0.0, label="pure_psl_w16"),
                # 2) w <= 14° altında saf PSL
                ObjectiveSpec(band="band_3_10", w_max_deg=14.0, alpha_leak=0.05, alpha_psl_mean=0.05, width_penalty_slope=6.0, label="pure_psl_w14"),
                # 3) pent10_perfboard genişlik sınırı altında saf PSL
                ObjectiveSpec(band="band_3_10", w_max_deg=pent10_b10["mainlobe_width_deg"], alpha_leak=0.05, alpha_psl_mean=0.05, width_penalty_slope=8.0, label="pent10_w_pure_psl"),
                # 4) pent10_perfboard tüm ölçütlerde kesin baskınlık hedefi
                ObjectiveSpec(band="band_3_10", w_max_deg=pent10_b10["mainlobe_width_deg"], alpha_leak=0.65, alpha_psl_mean=0.25, alpha_leak_mean=0.15, width_penalty_slope=8.0, label="pent10_strict_dom"),
            ]
            res_c = run_multistart_suite(
                M=6,
                r_max_m=0.10,
                camera_mode=cam_mode,
                specs=ceil_specs,
                algorithms=("cmaes", "de") if (quick or cam_mode == "none") else ("cmaes", "de", "sa"),
                n_random_starts=2 if quick else 16,
                min_spacing_m=DEFAULT_MIN_SPACING_M,
                max_evals_per_start=max_evals_ceiling,
                local_sweeps=local_sweeps + 1,
                tabu_restarts=0,
                base_seed=9100 + (0 if cam_mode == "top" else (100 if cam_mode == "center" else 200)),
                n_workers=n_workers,
                executor=pool,
            )
            pol_c = _polish_top_candidates(
                res_c,
                M=6,
                r_max_m=0.10,
                min_spacing_m=DEFAULT_MIN_SPACING_M,
                camera_mode=cam_mode,
                band="band_3_10",
                polish_specs=ceil_specs,
                top_k=polish_topk,
                tabu_restarts=polish_tabu + (0 if quick else 1),
                n_workers=n_workers,
                max_sweeps=polish_sweeps,
                executor=pool,
            )
            # Faz A adaylarını da havuza kat (top/center için)
            if cam_mode in ("top", "center"):
                prev_front = summary_data["m6_band_3_10"][f"R10.0cm_{cam_mode}"]["pareto_front"]
                pol_c = deduplicate_candidates(pol_c + prev_front, camera_mode=cam_mode, score_key="score")

            non_deg_c = [
                c for c in pol_c
                if c["psf"]["bands"]["band_3_10"]["psl_worst_true_db"] > -20.0
                and c["psf"]["bands"]["band_3_10"]["mainlobe_width_deg"] <= 16.5
            ]
            pool_c = non_deg_c if non_deg_c else pol_c

            # pent10_perfboard'u tüm ana PSF ölçütlerinde kesin geçenler
            strict_dom = [
                c
                for c in pool_c
                if (
                    c["psf"]["bands"]["band_3_10"]["mainlobe_width_deg"] <= pent10_b10["mainlobe_width_deg"] + 1e-6
                    and c["psf"]["bands"]["band_3_10"]["psl_worst_true_db"] < pent10_b10["psl_worst_true_db"] - 1e-4
                    and c["psf"]["bands"]["band_3_10"]["psl_mean_true_db"] < pent10_b10["psl_mean_true_db"] - 1e-4
                    and c["psf"]["bands"]["band_3_10"]["fov_leak_worst_true_db"] < pent10_b10["fov_leak_worst_true_db"] - 1e-4
                )
            ]
            strict_dom.sort(key=lambda c: c["psf"]["bands"]["band_3_10"]["psl_worst_true_db"])
            best_pure_psl = min(pool_c, key=lambda c: c["psf"]["bands"]["band_3_10"]["psl_worst_true_db"])
            best_w_pent10 = [
                c for c in pool_c if c["psf"]["bands"]["band_3_10"]["mainlobe_width_deg"] <= pent10_b10["mainlobe_width_deg"] + 0.05
            ]
            best_w_pent10_psl = (
                min(best_w_pent10, key=lambda c: c["psf"]["bands"]["band_3_10"]["psl_worst_true_db"])
                if best_w_pent10
                else None
            )
            summary_data["ceiling_probe_r10"][cam_mode] = {
                "n_unique": len(pool_c),
                "n_strict_dom_pent10": len(strict_dom),
                "best_strict_dom_pent10": strict_dom[0] if strict_dom else None,
                "best_w_pent10_psl": best_w_pent10_psl,
                "best_pure_psl": best_pure_psl,
                "pareto_front": extract_pareto_front(
                    pool_c,
                    objectives=(
                        ("mainlobe_width_deg", 1.0),
                        ("psl_worst_true_db", 1.0),
                        ("fov_leak_worst_true_db", 1.0),
                    ),
                    metrics_getter=lambda c: c["psf"]["bands"]["band_3_10"],
                ),
            }
            _save_ckpt()
            bp = best_pure_psl["psf"]["bands"]["band_3_10"]
            sd_str = (
                f"strict_dom={len(strict_dom)} en iyi(w={strict_dom[0]['psf']['bands']['band_3_10']['mainlobe_width_deg']:.2f}°, "
                f"pslT={strict_dom[0]['psf']['bands']['band_3_10']['psl_worst_true_db']:.2f}, "
                f"leakT={strict_dom[0]['psf']['bands']['band_3_10']['fov_leak_worst_true_db']:.2f})"
                if strict_dom
                else "strict_dom=0"
            )
            log(
                f"  [R10_{cam_mode:6s}] {time.perf_counter()-t0:5.1f}s | pure_pslT={bp['psl_worst_true_db']:.2f} dB "
                f"(w={bp['mainlobe_width_deg']:.2f}°, leakT={bp['fov_leak_worst_true_db']:.2f}) | {sd_str}"
            )

        # ------------------------------------------------------------------
        # FAZ C: 3.3 Kompakt + Yüksek Bant (M = 6, R = 6, 7 cm, band_3_14)
        # ------------------------------------------------------------------
        log("\n--- FAZ C: 6-Mikrofon, Yüksek Bant 3–14 kHz @ 32 kHz (R = 6, 7 cm) ---")
        for r_cm in (6.0, 7.0):
            r_m = r_cm / 100.0
            for cam_mode in ("top", "center"):
                key = f"R{r_cm:.1f}cm_{cam_mode}"
                if key in summary_data["m6_band_3_14"]:
                    log(f"  [{key:14s}] önbellekten atlandı")
                    continue
                t0 = time.perf_counter()
                specs14 = _specs_for_class(6, r_cm, "band_3_14")
                res14 = run_multistart_suite(
                    M=6,
                    r_max_m=r_m,
                    camera_mode=cam_mode,
                    specs=specs14,
                    algorithms=algos_main,
                    n_random_starts=n_rand_main,
                    min_spacing_m=DEFAULT_MIN_SPACING_M,
                    max_evals_per_start=max_evals_main,
                    local_sweeps=local_sweeps,
                    tabu_restarts=0,
                    base_seed=4026 + int(r_cm * 100) + (0 if cam_mode == "top" else 50),
                    n_workers=n_workers,
                    executor=pool,
                )
                pol14 = _polish_top_candidates(
                    res14,
                    M=6,
                    r_max_m=r_m,
                    min_spacing_m=DEFAULT_MIN_SPACING_M,
                    camera_mode=cam_mode,
                    band="band_3_14",
                    polish_specs=[
                        ObjectiveSpec(band="band_3_14", w_max_deg=pent10_b10["mainlobe_width_deg"], alpha_leak=0.50, alpha_psl_mean=0.25, label="pol14_pent10"),
                        ObjectiveSpec(band="band_3_14", w_max_deg=14.0, alpha_leak=0.45, alpha_psl_mean=0.25, label="pol14_w14"),
                        ObjectiveSpec(band="band_3_14", w_max_deg=16.5, alpha_leak=0.25, alpha_psl_mean=0.15, label="pol14_psl"),
                    ],
                    top_k=polish_topk,
                    tabu_restarts=polish_tabu,
                    n_workers=n_workers,
                    max_sweeps=polish_sweeps,
                    executor=pool,
                )
                summ14 = _summarize_config_run(res14, pol14, band="band_3_14")
                # pent10_perfboard (band_3_10)'u tüm ölçütlerde geçenler
                beat_p10 = [
                    c
                    for c in pol14
                    if (
                        c["psf"]["bands"]["band_3_14"]["psl_worst_true_db"] > -20.0
                        and c["psf"]["bands"]["band_3_14"]["mainlobe_width_deg"] <= pent10_b10["mainlobe_width_deg"]
                        and c["psf"]["bands"]["band_3_14"]["psl_worst_true_db"] <= pent10_b10["psl_worst_true_db"]
                        and c["psf"]["bands"]["band_3_14"]["fov_leak_worst_true_db"] <= pent10_b10["fov_leak_worst_true_db"]
                    )
                ]
                beat_p10.sort(
                    key=lambda c: score_psf_band(
                        c["psf"]["bands"]["band_3_14"], ObjectiveSpec(band="band_3_14", alpha_leak=0.50)
                    )
                )
                summ14["n_beat_pent10_b310"] = len(beat_p10)
                summ14["best_beat_pent10_b310"] = beat_p10[0] if beat_p10 else None
                summary_data["m6_band_3_14"][key] = summ14
                _save_ckpt()

                bp = summ14["best_psl_cand"]["psf"]["bands"]["band_3_14"]
                mw = summ14["min_width_cand"]["psf"]["bands"]["band_3_14"]
                bstr = (
                    f"beat_pent10={len(beat_p10)} (w={beat_p10[0]['psf']['bands']['band_3_14']['mainlobe_width_deg']:.2f}°, "
                    f"pslT={beat_p10[0]['psf']['bands']['band_3_14']['psl_worst_true_db']:.2f}, "
                    f"leakT={beat_p10[0]['psf']['bands']['band_3_14']['fov_leak_worst_true_db']:.2f})"
                    if beat_p10
                    else "beat_pent10=0"
                )
                log(
                    f"  [{key:14s}] {time.perf_counter()-t0:5.1f}s | min_w={mw['mainlobe_width_deg']:.2f}° "
                    f"| best_pslT={bp['psl_worst_true_db']:.2f} dB (w={bp['mainlobe_width_deg']:.2f}°) | {bstr}"
                )

        # ------------------------------------------------------------------
        # FAZ D: 3.4 4-Mikrofonlu Yedek Plan (M = 4, R = 6, 7, 8 cm, band_3_10)
        # ------------------------------------------------------------------
        log("\n--- FAZ D: 4-Mikrofon Yedek Plan, 3–10 kHz (R = 6, 7, 8 cm, top & center) ---")
        for r_cm in radii_4_main:
            r_m = r_cm / 100.0
            for cam_mode in ("top", "center"):
                key = f"R{r_cm:.1f}cm_{cam_mode}"
                if key in summary_data["m4_band_3_10"]:
                    log(f"  [{key:14s}] önbellekten atlandı")
                    continue
                t0 = time.perf_counter()
                specs4 = _specs_for_class(4, r_cm, "band_3_10")
                res4 = run_multistart_suite(
                    M=4,
                    r_max_m=r_m,
                    camera_mode=cam_mode,
                    specs=specs4,
                    algorithms=algos_all3,
                    n_random_starts=n_rand_main,
                    min_spacing_m=DEFAULT_MIN_SPACING_M,
                    max_evals_per_start=max_evals_main,
                    local_sweeps=local_sweeps,
                    tabu_restarts=0,
                    base_seed=6026 + int(r_cm * 100) + (0 if cam_mode == "top" else 50),
                    n_workers=n_workers,
                    executor=pool,
                )
                pol4 = _polish_top_candidates(
                    res4,
                    M=4,
                    r_max_m=r_m,
                    min_spacing_m=DEFAULT_MIN_SPACING_M,
                    camera_mode=cam_mode,
                    band="band_3_10",
                    polish_specs=[
                        ObjectiveSpec(band="band_3_10", w_max_deg=tri8_b10["mainlobe_width_deg"], alpha_leak=0.50, alpha_psl_mean=0.25, label="pol4_tri8"),
                        ObjectiveSpec(band="band_3_10", w_max_deg=16.0, alpha_leak=0.45, alpha_psl_mean=0.20, label="pol4_w16"),
                        ObjectiveSpec(band="band_3_10", w_max_deg=19.5, alpha_leak=0.30, alpha_psl_mean=0.20, label="pol4_free"),
                    ],
                    top_k=polish_topk,
                    tabu_restarts=polish_tabu,
                    n_workers=n_workers,
                    max_sweeps=polish_sweeps,
                    executor=pool,
                )
                summ4 = _summarize_config_run(res4, pol4, band="band_3_10")
                beat_tri8 = [
                    c
                    for c in pol4
                    if (
                        c["psf"]["bands"]["band_3_10"]["psl_worst_true_db"] > -20.0
                        and c["psf"]["bands"]["band_3_10"]["mainlobe_width_deg"] <= tri8_b10["mainlobe_width_deg"] + 1e-6
                        and c["psf"]["bands"]["band_3_10"]["psl_worst_true_db"] <= tri8_b10["psl_worst_true_db"]
                        and c["psf"]["bands"]["band_3_10"]["fov_leak_worst_true_db"] <= tri8_b10["fov_leak_worst_true_db"]
                    )
                ]
                beat_tri8.sort(
                    key=lambda c: score_psf_band(
                        c["psf"]["bands"]["band_3_10"], ObjectiveSpec(band="band_3_10", alpha_leak=0.50)
                    )
                )
                summ4["n_beat_tri8"] = len(beat_tri8)
                summ4["best_beat_tri8"] = beat_tri8[0] if beat_tri8 else None
                summary_data["m4_band_3_10"][key] = summ4
                _save_ckpt()

                bp = summ4["best_psl_cand"]["psf"]["bands"]["band_3_10"]
                mw = summ4["min_width_cand"]["psf"]["bands"]["band_3_10"]
                log(
                    f"  [{key:14s}] {time.perf_counter()-t0:5.1f}s | min_w={mw['mainlobe_width_deg']:.2f}° "
                    f"| best_pslT={bp['psl_worst_true_db']:.2f} dB (w={bp['mainlobe_width_deg']:.2f}°, leakT={bp['fov_leak_worst_true_db']:.2f}) "
                    f"| beat_tri8={len(beat_tri8)}"
                )

        # ------------------------------------------------------------------
        # FAZ E: min_spacing Duyarlılığı (15, 16, 18, 20, 22 mm @ R = 6, 7 cm)
        # ------------------------------------------------------------------
        log("\n--- FAZ E: min_spacing Duyarlılığı (15–22 mm, R = 6 & 7 cm, top & center) ---")
        for r_cm in sens_radii_cm:
            r_m = r_cm / 100.0
            for cam_mode in ("top", "center"):
                for sp_mm in sens_spacings_mm:
                    sp_m = sp_mm / 1000.0
                    skey = f"R{r_cm:.0f}cm_{cam_mode}_sp{sp_mm:.0f}mm"
                    if skey in summary_data["min_spacing_sensitivity"]:
                        log(f"  [{skey:22s}] önbellekten atlandı")
                        continue
                    t0 = time.perf_counter()
                    if abs(sp_mm - 18.0) < 1e-6:
                        ref_s = summary_data["m6_band_3_10"][f"R{r_cm:.1f}cm_{cam_mode}"]
                        bp = ref_s["best_psl_cand"]
                        mw = ref_s["min_width_cand"]
                        bw16 = ref_s["best_w16_cand"]
                    else:
                        specs_s = _specs_for_class(6, r_cm, "band_3_10")
                        res_s = run_multistart_suite(
                            M=6,
                            r_max_m=r_m,
                            camera_mode=cam_mode,
                            specs=specs_s,
                            algorithms=algos_main,
                            n_random_starts=2 if quick else 16,
                            min_spacing_m=sp_m,
                            max_evals_per_start=45 if quick else 180,
                            local_sweeps=1 if quick else 2,
                            tabu_restarts=0,
                            base_seed=8000 + int(r_cm * 100) + int(sp_mm * 10) + (0 if cam_mode == "top" else 1),
                            n_workers=n_workers,
                            executor=pool,
                        )
                        pol_s = _polish_top_candidates(
                            res_s,
                            M=6,
                            r_max_m=r_m,
                            min_spacing_m=sp_m,
                            camera_mode=cam_mode,
                            band="band_3_10",
                            polish_specs=[
                                ObjectiveSpec(band="band_3_10", w_max_deg=16.0, alpha_leak=0.45, alpha_psl_mean=0.20, label="sens_w16"),
                                ObjectiveSpec(band="band_3_10", w_max_deg=19.5, alpha_leak=0.25, alpha_psl_mean=0.15, label="sens_psl"),
                            ],
                            top_k=2 if quick else 3,
                            tabu_restarts=0,
                            n_workers=n_workers,
                            max_sweeps=polish_sweeps,
                            executor=pool,
                        )
                        summ_s = _summarize_config_run(res_s, pol_s, band="band_3_10")
                        bp = summ_s["best_psl_cand"]
                        mw = summ_s["min_width_cand"]
                        bw16 = summ_s["best_w16_cand"]

                    summary_data["min_spacing_sensitivity"][skey] = {
                        "r_cm": r_cm,
                        "camera_mode": cam_mode,
                        "min_spacing_mm": sp_mm,
                        "best_psl_worst_true_db": bp["psf"]["bands"]["band_3_10"]["psl_worst_true_db"],
                        "best_psl_width_deg": bp["psf"]["bands"]["band_3_10"]["mainlobe_width_deg"],
                        "best_psl_leak_true_db": bp["psf"]["bands"]["band_3_10"]["fov_leak_worst_true_db"],
                        "min_width_deg": mw["psf"]["bands"]["band_3_10"]["mainlobe_width_deg"],
                        "w16_best_psl_true_db": (
                            bw16["psf"]["bands"]["band_3_10"]["psl_worst_true_db"] if bw16 else None
                        ),
                        "w16_best_leak_true_db": (
                            bw16["psf"]["bands"]["band_3_10"]["fov_leak_worst_true_db"] if bw16 else None
                        ),
                    }
                    _save_ckpt()
                    log(
                        f"  [{skey:22s}] {time.perf_counter()-t0:4.1f}s | best_pslT={bp['psf']['bands']['band_3_10']['psl_worst_true_db']:.2f} dB "
                        f"(w={bp['psf']['bands']['band_3_10']['mainlobe_width_deg']:.2f}°) | min_w={mw['psf']['bands']['band_3_10']['mainlobe_width_deg']:.2f}°"
                    )

    # ------------------------------------------------------------------
    # FAZ F: Dört Başarı Tanımı İçin En İyi Doğrulanmış Aday JSON'larını Kaydet
    # ------------------------------------------------------------------
    log("\n--- FAZ F: Doğrulanmış Aday JSON'larının Kaydı ve `verify_candidate_json` Kontrolü ---")
    saved: list[dict[str, Any]] = []

    # 3.1: R <= 10 cm, band_3_10 (top & center — kesin baskın + en iyi PSL)
    for cam_mode in ("top", "center"):
        cp = summary_data["ceiling_probe_r10"][cam_mode]
        if cp["best_strict_dom_pent10"] is not None:
            saved.append(
                _save_verified_candidate(
                    f"opt_3_1_r10_{cam_mode}_strict_pareto.json",
                    f"opt_3_1_r10_{cam_mode}_strict_pareto",
                    cp["best_strict_dom_pent10"],
                    goal_tag="3.1_same_size_better",
                    notes=f"R<=10cm {cam_mode} pent10_perfboard'u tüm 3-10 kHz PSF ölçütlerinde geçen aday",
                )
            )
        saved.append(
            _save_verified_candidate(
                f"opt_3_1_r10_{cam_mode}_best_psl.json",
                f"opt_3_1_r10_{cam_mode}_best_psl",
                cp["best_pure_psl"],
                goal_tag="3.1_same_size_better_ceiling",
                notes=f"R<=10cm {cam_mode} en düşük gerçek ölçek psl_worst_true_db tavan adayı",
            )
        )

    # 3.2: Kompakt, w <= 16.0° (en küçük geçerli R + R = 7, 7.5, 8 cm)
    for r_cm in sorted(set([6.0, 6.5, 7.0, 7.5, 8.0]).intersection(all_r_6)):
        for cam_mode in ("top", "center"):
            s = summary_data["m6_band_3_10"][f"R{r_cm:.1f}cm_{cam_mode}"]
            if s["best_w16_cand"] is not None:
                r_tag = f"r{str(r_cm).replace('.0', '').replace('.', 'p')}"
                saved.append(
                    _save_verified_candidate(
                        f"opt_3_2_{r_tag}_{cam_mode}_w16.json",
                        f"opt_3_2_{r_tag}_{cam_mode}_w16",
                        s["best_w16_cand"],
                        goal_tag="3.2_compact_w16",
                        notes=f"R<={r_cm}cm {cam_mode} band_3_10 mainlobe_width_deg <= 16.0° en iyi aday",
                    )
                )

    # 3.3: Kompakt + Yüksek Bant (R <= 7 cm, band_3_14)
    for r_cm in (6.0, 7.0):
        for cam_mode in ("top", "center"):
            s14 = summary_data["m6_band_3_14"][f"R{r_cm:.1f}cm_{cam_mode}"]
            cand14 = s14["best_beat_pent10_b310"] or s14["best_psl_cand"]
            tag = "beats_pent10" if s14["best_beat_pent10_b310"] else "best_psl"
            saved.append(
                _save_verified_candidate(
                    f"opt_3_3_r{int(r_cm)}_{cam_mode}_3_14_{tag}.json",
                    f"opt_3_3_r{int(r_cm)}_{cam_mode}_3_14_{tag}",
                    cand14,
                    goal_tag="3.3_compact_highband",
                    notes=f"R<={int(r_cm)}cm {cam_mode} band_3_14 (3-14 kHz @ 32 kHz) en iyi aday",
                )
            )

    # 3.4: 4-Mikrofonlu Yedek Plan (M = 4, R <= 8 cm)
    for r_cm in radii_4_main:
        for cam_mode in ("top", "center"):
            s4 = summary_data["m4_band_3_10"][f"R{r_cm:.1f}cm_{cam_mode}"]
            cand4 = s4["best_beat_tri8"] or s4["best_psl_cand"]
            saved.append(
                _save_verified_candidate(
                    f"opt_3_4_m4_r{int(r_cm)}_{cam_mode}.json",
                    f"opt_3_4_m4_r{int(r_cm)}_{cam_mode}",
                    cand4,
                    goal_tag="3.4_backup_4mic",
                    notes=f"M=4 R<={int(r_cm)}cm {cam_mode} yedek plan en iyi delikli kart yerleşimi",
                )
            )

    summary_data["saved_candidates"] = saved
    summary_data["total_elapsed_s"] = float(time.perf_counter() - t_global)

    for sc in saved:
        b10 = sc["band_3_10"]
        b14 = sc["band_3_14"]
        log(
            f"  [VERIFIED] {sc['name']:36s} | 3-10(w={b10['mainlobe_width_deg']:.2f}°, pslT={b10['psl_worst_true_db']:.2f}, "
            f"pslL={b10['psl_worst_legacy_db']:.2f}, leakT={b10['fov_leak_worst_true_db']:.2f}) | "
            f"3-14(w={b14['mainlobe_width_deg']:.2f}°, pslT={b14['psl_worst_true_db']:.2f})"
        )

    summary_path = LOGS_DIR / "optimization_summary.json"
    summary_path.write_text(json.dumps(summary_data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    log(f"\nToplam süre: {summary_data['total_elapsed_s']:.1f} s | {len(saved)} aday JSON doğrulandı.")
    (LOGS_DIR / "run.log").write_text("\n".join(log_lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
