"""Standart aday yerleşim JSON şeması, kayıt, yükleme ve yeniden değerlendirme doğrulaması.

Altın kural:
    Merkezleme, ızgaraya oturtma, döndürme veya izdüşümden sonra metrikler HER ZAMAN
    oturtulmuş son konumlardan (`holes_col_row -> mics_m`) yeniden hesaplanır.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from .constraints import (
    DEFAULT_MIN_SPACING_M,
    PITCH_M,
    CameraMode,
    check_constraints,
    holes_to_pos,
)
from .psf import PSFEvaluator, evaluate_psf
from .scenarios import SceneSuite, evaluate_scenarios


def _to_jsonable(obj: Any) -> Any:
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, dict):
        return {str(k): _to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_jsonable(v) for v in obj]
    return obj


def save_candidate_json(
    path: str | Path,
    name: str,
    holes_col_row: Sequence[Sequence[int]] | np.ndarray | None = None,
    mics_m: Sequence[Sequence[float]] | np.ndarray | None = None,
    camera_mode: CameraMode = "top",
    camera_center_m: Sequence[float] | None = None,
    i2s_pairs: Sequence[Sequence[int]] | None = None,
    metrics: dict | None = None,
    z_m: Sequence[float] | np.ndarray | None = None,
    pitch_m: float = PITCH_M,
) -> Path:
    """Aday yerleşimi standart JSON şemasıyla diske yazar.

    Eğer `holes_col_row` verildiyse, `mics_m` her zaman `holes_to_pos(holes_col_row, z_m)`
    ile kesin delik koordinatlarından üretilir (kayma/yuvarlama tutarsızlığını önler).
    """
    if holes_col_row is not None:
        holes_arr = np.rint(np.asarray(holes_col_row)).astype(np.int64)
        pos = holes_to_pos(holes_arr, z_m=z_m, pitch_m=pitch_m)
        holes_out: list[list[int]] | None = holes_arr.tolist()
    elif mics_m is not None:
        pos = np.asarray(mics_m, dtype=np.float64)
        if pos.shape[1] == 2:
            pos = np.column_stack([pos, np.zeros(pos.shape[0], dtype=np.float64)])
        holes_out = None
    else:
        raise ValueError("holes_col_row veya mics_m değerlerinden en az biri verilmelidir")

    payload = {
        "name": str(name),
        "mics_m": np.round(pos, 6).tolist(),
        "holes_col_row": holes_out,
        "camera_mode": camera_mode,
        "camera_center_m": list(camera_center_m) if camera_center_m is not None else None,
        "i2s_pairs": [[int(a), int(b)] for a, b in i2s_pairs] if i2s_pairs is not None else None,
        "metrics": _to_jsonable(metrics) if metrics is not None else {},
    }
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return p


def load_candidate_json(path: str | Path) -> dict:
    """Standart aday JSON dosyasını diskten okur."""
    return json.loads(Path(path).read_text(encoding="utf-8"))


def evaluate_json(
    path: str | Path,
    r_max_m: float = 0.10,
    min_spacing_m: float = DEFAULT_MIN_SPACING_M,
    camera_mode: CameraMode | None = None,
    expected_m: int | None = 6,
    allow_nonplanar: bool = False,
    eval_scenarios: bool = False,
    suite: SceneSuite | None = None,
    quick_scenarios: bool = True,
    psf_evaluator: PSFEvaluator | None = None,
    pitch_m: float = PITCH_M,
) -> dict:
    """JSON'daki yerleşimi diskten okuyup deliklerden yeniden kurarak kısıt ve PSF'i doğrular.

    Eğer `holes_col_row` varsa `mics_m` doğrudan deliklerden yeniden kurulur (z sütunu
    dosyadaki `mics_m` değerinden alınır) ve dosyadaki `mics_m` ile farkı raporlanır.
    """
    data = load_candidate_json(path)
    stored_pos = np.asarray(data["mics_m"], dtype=np.float64)
    if stored_pos.ndim == 2 and stored_pos.shape[1] == 2:
        stored_pos = np.column_stack([stored_pos, np.zeros(stored_pos.shape[0], dtype=np.float64)])

    holes = data.get("holes_col_row")
    if holes is not None:
        rebuilt_pos = holes_to_pos(holes, z_m=stored_pos[:, 2], pitch_m=pitch_m)
        max_pos_diff_m = float(np.max(np.abs(rebuilt_pos - stored_pos)))
        eval_pos = rebuilt_pos
        require_grid = True
    else:
        max_pos_diff_m = 0.0
        eval_pos = stored_pos
        require_grid = False

    cam_mode: CameraMode = camera_mode if camera_mode is not None else data.get("camera_mode", "top")
    constraints = check_constraints(
        eval_pos,
        r_max_m=r_max_m,
        min_spacing_m=min_spacing_m,
        camera_mode=cam_mode,
        expected_m=expected_m,
        allow_nonplanar=allow_nonplanar,
        require_grid=require_grid,
        pitch_m=pitch_m,
    )
    psf = evaluate_psf(eval_pos, evaluator=psf_evaluator)

    result: dict[str, Any] = {
        "path": str(Path(path)),
        "name": data.get("name", ""),
        "mics_m_rebuilt": eval_pos.tolist(),
        "holes_col_row": holes,
        "max_pos_diff_from_holes_m": max_pos_diff_m,
        "constraints": constraints,
        "psf": psf,
        "stored_metrics": data.get("metrics", {}),
    }
    if eval_scenarios:
        result["scenarios"] = evaluate_scenarios(
            eval_pos, suite=suite, quick=quick_scenarios
        )
    return result


def verify_candidate_json(
    path: str | Path,
    r_max_m: float = 0.10,
    min_spacing_m: float = DEFAULT_MIN_SPACING_M,
    camera_mode: CameraMode | None = None,
    expected_m: int | None = 6,
    allow_nonplanar: bool = False,
    atol_pos_m: float = 1e-5,
    atol_metric: float = 1e-2,
) -> dict:
    """Kaydedilmiş aday JSON'unu bağımsız biçimde yeniden kurar ve kayıtlı metriklerle kıyaslar."""
    ev = evaluate_json(
        path,
        r_max_m=r_max_m,
        min_spacing_m=min_spacing_m,
        camera_mode=camera_mode,
        expected_m=expected_m,
        allow_nonplanar=allow_nonplanar,
        eval_scenarios=False,
    )
    pos_ok = bool(ev["max_pos_diff_from_holes_m"] <= atol_pos_m)

    # Eğer stored_metrics içinde psf.bands veya psf.summary varsa karşılaştır
    stored = ev["stored_metrics"] or {}
    diffs: dict[str, float] = {}
    metrics_match = True

    stored_psf = stored.get("psf") if isinstance(stored, dict) else None
    if isinstance(stored_psf, dict):
        for section in ("summary",):
            if section in stored_psf and isinstance(stored_psf[section], dict):
                fresh_sec = ev["psf"][section]
                for k, v in stored_psf[section].items():
                    if k in fresh_sec and isinstance(v, (int, float)):
                        d = abs(float(v) - float(fresh_sec[k]))
                        diffs[f"psf.summary.{k}"] = d
                        if d > atol_metric:
                            metrics_match = False
        if "bands" in stored_psf and isinstance(stored_psf["bands"], dict):
            for bname, bdict in stored_psf["bands"].items():
                if bname in ev["psf"]["bands"] and isinstance(bdict, dict):
                    fresh_b = ev["psf"]["bands"][bname]
                    for k, v in bdict.items():
                        if k in fresh_b and isinstance(v, (int, float)):
                            d = abs(float(v) - float(fresh_b[k]))
                            diffs[f"psf.bands.{bname}.{k}"] = d
                            if d > atol_metric:
                                metrics_match = False

    return {
        "valid": bool(ev["constraints"]["valid"] and pos_ok and metrics_match),
        "constraints_valid": bool(ev["constraints"]["valid"]),
        "violations": ev["constraints"]["violations"],
        "pos_matches_holes": pos_ok,
        "max_pos_diff_from_holes_m": ev["max_pos_diff_from_holes_m"],
        "metrics_match": metrics_match,
        "metric_diffs": diffs,
        "recomputed_psf": ev["psf"],
        "constraints": ev["constraints"],
    }
