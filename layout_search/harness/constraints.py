"""Delikli kart (perfboard) ızgara oturtma, geometri kısıtları ve kamera bölgesi denetimi.

Koordinat sistemi:
    x: sağ (m), y: yukarı (m), z: kameranın baktığı ileri yön (m).
    Delikli kart adımı: PITCH_M = 0.00254 m (2,54 mm = 0,1 inç).
"""
from __future__ import annotations

from typing import Literal, Sequence

import numpy as np

PITCH_M: float = 0.00254
DEFAULT_MIN_SPACING_M: float = 0.018
DEFAULT_MIC_RADIUS_M: float = 0.007
DEFAULT_CAMERA_HALF_BOX_M: float = 0.015
DEFAULT_BOARD_MARGIN_M: float = 0.015
R_MAX_CLASSES_M: tuple[float, ...] = (0.06, 0.07, 0.08, 0.09, 0.10)

CameraMode = Literal["top", "center", "none"]


def _as_pos3(pos_m: np.ndarray | Sequence[Sequence[float]]) -> np.ndarray:
    """[M, 2] veya [M, 3] konum dizisini float64 [M, 3] biçimine çevirir."""
    arr = np.asarray(pos_m, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[1] not in (2, 3):
        raise ValueError(f"pos_m şekli [M, 2] veya [M, 3] olmalı, gelen: {arr.shape}")
    if arr.shape[1] == 2:
        arr = np.column_stack([arr, np.zeros(arr.shape[0], dtype=np.float64)])
    return arr.copy()


def holes_to_pos(
    holes_col_row: Sequence[Sequence[int]] | np.ndarray,
    z_m: Sequence[float] | np.ndarray | None = None,
    pitch_m: float = PITCH_M,
) -> np.ndarray:
    """Tam sayı delik koordinatlarını [(col, row), ...] -> [M, 3] metre dizisine çevirir.

    Not: 7. arka mikrofon gibi düzlem-dışı varyantlar için isteğe bağlı `z_m`
    (uzunluk M, metre) verilebilir; verilmezse z = 0.0 olur.
    """
    h = np.asarray(holes_col_row)
    if h.ndim != 2 or h.shape[1] != 2:
        raise ValueError(f"holes_col_row şekli [M, 2] olmalı, gelen: {h.shape}")
    if not np.all(np.isfinite(h)):
        raise ValueError("holes_col_row sonlu değerler içermeli")
    h_int = np.rint(h).astype(np.int64)
    if not np.allclose(h, h_int, atol=1e-9):
        raise ValueError("holes_col_row tam sayı delik koordinatları olmalı")
    M = h_int.shape[0]
    if z_m is None:
        z = np.zeros(M, dtype=np.float64)
    else:
        z = np.asarray(z_m, dtype=np.float64).reshape(-1)
        if z.shape[0] != M:
            raise ValueError(f"z_m uzunluğu {M} olmalı, gelen: {z.shape[0]}")
    xy = h_int.astype(np.float64) * float(pitch_m)
    return np.column_stack([xy, z])


def pos_to_holes(
    pos_m: np.ndarray | Sequence[Sequence[float]],
    pitch_m: float = PITCH_M,
) -> np.ndarray:
    """Metre cinsinden [M, 2/3] konumları en yakın tam sayı (col, row) deliklerine yuvarlar."""
    pos = _as_pos3(pos_m)
    return np.rint(pos[:, :2] / float(pitch_m)).astype(np.int64)


def snap_to_grid(
    pos_m: np.ndarray | Sequence[Sequence[float]],
    pitch_m: float = PITCH_M,
    keep_z: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Konumları 2,54 mm delikli kart ızgarasına oturtur.

    Dönüş:
        (snapped_pos_m [M, 3], holes_col_row [M, 2] int64)
    """
    pos = _as_pos3(pos_m)
    holes = np.rint(pos[:, :2] / float(pitch_m)).astype(np.int64)
    z = pos[:, 2] if keep_z else np.zeros(pos.shape[0], dtype=np.float64)
    snapped = holes_to_pos(holes, z_m=z, pitch_m=pitch_m)
    return snapped, holes


def snap_to_grid_within_radius(
    pos_m: np.ndarray | Sequence[Sequence[float]],
    r_max_m: float,
    pitch_m: float = PITCH_M,
    keep_z: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Her mikrofonu `hypot(x, y) <= r_max_m` koşulunu koruyarak en yakın 2,54 mm deliğine oturtur.

    Saf `round` işlemi sınırda yarıçapı taşırabileceğinden (ör. pent10 `(-23, -32)` =
    100,097 mm > 100 mm), taşan noktalar için 3×3 komşuluktan `r <= r_max_m` sağlayan
    en yakın delik seçilir.
    """
    pos = _as_pos3(pos_m)
    M = pos.shape[0]
    holes = np.empty((M, 2), dtype=np.int64)
    tol = 1e-9
    for i in range(M):
        x, y = pos[i, 0], pos[i, 1]
        c0 = int(np.rint(x / pitch_m))
        r0 = int(np.rint(y / pitch_m))
        if np.hypot(c0 * pitch_m, r0 * pitch_m) <= r_max_m + tol:
            holes[i] = (c0, r0)
            continue
        # Yarıçap içinde kalan en yakın delik (gerekirse içeri doğru daraltarak ara)
        best_hole = None
        best_d2 = np.inf
        # Hedef noktayı önce daire içine izdüşür ve etrafında 5x5 delik tara
        rad = float(np.hypot(x, y))
        scale = min(1.0, r_max_m / max(rad, 1e-12))
        cx_in = int(np.rint((x * scale) / pitch_m))
        cy_in = int(np.rint((y * scale) / pitch_m))
        for dc in range(-2, 3):
            for dr in range(-2, 3):
                c = cx_in + dc
                r = cy_in + dr
                px, py = c * pitch_m, r * pitch_m
                if np.hypot(px, py) <= r_max_m + tol:
                    d2 = (px - x) ** 2 + (py - y) ** 2
                    if d2 < best_d2:
                        best_d2 = d2
                        best_hole = (c, r)
        if best_hole is None:
            best_hole = (0, 0)
        holes[i] = best_hole
    z = pos[:, 2] if keep_z else np.zeros(M, dtype=np.float64)
    return holes_to_pos(holes, z_m=z, pitch_m=pitch_m), holes


def is_on_grid(
    pos_m: np.ndarray | Sequence[Sequence[float]],
    pitch_m: float = PITCH_M,
    tol_m: float = 1e-6,
) -> bool:
    """Tüm mikrofon (x, y) konumlarının `pitch_m` tam katlarında olup olmadığını denetler."""
    pos = _as_pos3(pos_m)
    snapped, _ = snap_to_grid(pos, pitch_m=pitch_m, keep_z=True)
    return bool(np.max(np.abs(pos[:, :2] - snapped[:, :2])) <= tol_m)


def pairwise_distances(pos_m: np.ndarray | Sequence[Sequence[float]], use_3d: bool = True) -> np.ndarray:
    """Üst üçgen çiftler arası Öklid mesafeleri (metre)."""
    pos = _as_pos3(pos_m)
    pts = pos if use_3d else pos[:, :2]
    d = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
    i, j = np.triu_indices(pos.shape[0], k=1)
    return d[i, j]


def board_size_estimate(
    pos_m: np.ndarray | Sequence[Sequence[float]],
    r_max_m: float | None = None,
    margin_m: float = DEFAULT_BOARD_MARGIN_M,
) -> dict:
    """Kart boyut tahminleri ve temel geometrik ölçüler (metre ve mm)."""
    pos = _as_pos3(pos_m)
    span_x = float(np.max(pos[:, 0]) - np.min(pos[:, 0]))
    span_y = float(np.max(pos[:, 1]) - np.min(pos[:, 1]))
    radii = np.hypot(pos[:, 0], pos[:, 1])
    r_actual = float(np.max(radii))
    dists = pairwise_distances(pos, use_3d=True)
    d_min = float(np.min(dists)) if dists.size > 0 else float("inf")
    aperture = float(np.max(dists)) if dists.size > 0 else 0.0
    board_x = span_x + 2.0 * margin_m
    board_y = span_y + 2.0 * margin_m
    r_ref = float(r_max_m) if r_max_m is not None else r_actual
    board_from_rmax = 2.0 * r_ref + 2.0 * margin_m
    return {
        "span_x_m": span_x,
        "span_y_m": span_y,
        "span_x_mm": round(span_x * 1e3, 2),
        "span_y_mm": round(span_y * 1e3, 2),
        "aperture_m": aperture,
        "aperture_mm": round(aperture * 1e3, 2),
        "r_max_actual_m": r_actual,
        "r_max_actual_mm": round(r_actual * 1e3, 2),
        "min_spacing_actual_m": d_min,
        "min_spacing_actual_mm": round(d_min * 1e3, 2),
        "board_xy_m": [board_x, board_y],
        "board_xy_mm": [round(board_x * 1e3, 2), round(board_y * 1e3, 2)],
        "board_from_rmax_m": board_from_rmax,
        "board_from_rmax_mm": round(board_from_rmax * 1e3, 2),
    }


def _signed_dist_to_box(
    xy: np.ndarray,
    centers_xy: np.ndarray,
    half_box_m: float,
) -> np.ndarray:
    """Her (kamera merkezi c, mikrofon m) için eksene hizalı kareye işaretli Öklid uzaklık.

    xy: [M, 2], centers_xy: [C, 2] -> dönüş: [C, M] (metre).
    > 0: nokta kutu dışında; == 0: kenarda; < 0: kutu içinde.
    """
    qx = np.abs(xy[None, :, 0] - centers_xy[:, None, 0]) - half_box_m
    qy = np.abs(xy[None, :, 1] - centers_xy[:, None, 1]) - half_box_m
    out_d = np.hypot(np.maximum(qx, 0.0), np.maximum(qy, 0.0))
    in_d = np.minimum(np.maximum(qx, qy), 0.0)
    return out_d + in_d


def check_camera_region(
    pos_m: np.ndarray | Sequence[Sequence[float]],
    camera_mode: CameraMode = "top",
    half_box_m: float = DEFAULT_CAMERA_HALF_BOX_M,
    mic_radius_m: float = DEFAULT_MIC_RADIUS_M,
    max_top_radius_m: float = 0.040,
    min_top_y_m: float = 0.015,
    search_step_m: float = 0.0005,
    tol_m: float = 1e-9,
) -> dict:
    """Kamera modülü yerleşim boşluğu kontrolü.

    Varsayılan fiziksel ölçüler:
        - Kamera boş alanı: 30 × 30 mm (`half_box_m = 0.015 m`)
        - INMP441 modül yarıçapı: 7 mm (`mic_radius_m = 0.007 m`, 14 mm çap, delik merkezde)

    Modlar:
        - "center": kamera `(0, 0)` merkezli; paralaks = 0.
        - "top"   : üst yarıda (`cy >= min_top_y_m`, `hypot(cx, cy) <= max_top_radius_m`)
                    tüm mikrofonlara `>= mic_radius_m` pay bırakan merkeze en yakın `(cx, cy)` bulunur.
        - "none"  : kamera kısıtı kapalı.
    """
    pos = _as_pos3(pos_m)
    xy = pos[:, :2]

    if camera_mode == "none":
        return {
            "camera_mode": "none",
            "valid": True,
            "hole_only_valid": True,
            "camera_center_m": None,
            "parallax_offset_m": 0.0,
            "min_hole_dist_m": float("inf"),
            "min_clearance_m": float("inf"),
            "mic_radius_m": float(mic_radius_m),
            "half_box_m": float(half_box_m),
        }

    if camera_mode == "center":
        c_xy = np.array([[0.0, 0.0]], dtype=np.float64)
        sdist = _signed_dist_to_box(xy, c_xy, half_box_m)[0]
        min_hole_dist = float(np.min(sdist))
        min_clearance = min_hole_dist - float(mic_radius_m)
        valid = bool(min_clearance >= -tol_m)
        hole_only_valid = bool(min_hole_dist >= -tol_m)
        return {
            "camera_mode": "center",
            "valid": valid,
            "hole_only_valid": hole_only_valid,
            "camera_center_m": [0.0, 0.0],
            "parallax_offset_m": 0.0,
            "min_hole_dist_m": min_hole_dist,
            "min_clearance_m": min_clearance,
            "mic_radius_m": float(mic_radius_m),
            "half_box_m": float(half_box_m),
        }

    if camera_mode != "top":
        raise ValueError(f"Bilinmeyen camera_mode: {camera_mode!r} ('top', 'center', 'none' olmalı)")

    # Üst bölge arama ızgarası: hypot(cx, cy) <= max_top_radius_m, cy >= min_top_y_m
    xs = np.arange(-max_top_radius_m, max_top_radius_m + 0.5 * search_step_m, search_step_m)
    ys = np.arange(min_top_y_m, max_top_radius_m + 0.5 * search_step_m, search_step_m)
    gx, gy = np.meshgrid(xs, ys)
    rad = np.hypot(gx, gy)
    mask = rad <= max_top_radius_m + tol_m
    cand_xy = np.column_stack([gx[mask], gy[mask]])
    cand_rad = rad[mask]

    if cand_xy.shape[0] == 0:
        return {
            "camera_mode": "top",
            "valid": False,
            "hole_only_valid": False,
            "camera_center_m": None,
            "parallax_offset_m": None,
            "min_hole_dist_m": float("-inf"),
            "min_clearance_m": float("-inf"),
            "mic_radius_m": float(mic_radius_m),
            "half_box_m": float(half_box_m),
        }

    sdist = _signed_dist_to_box(xy, cand_xy, half_box_m)  # [C, M]
    min_per_cand = np.min(sdist, axis=1)  # [C]

    valid_mask = min_per_cand >= (mic_radius_m - tol_m)
    hole_mask = min_per_cand >= -tol_m
    hole_only_valid = bool(np.any(hole_mask))

    if np.any(valid_mask):
        idx_valid = np.where(valid_mask)[0]
        # Merkeze en yakın (en küçük yarıçap), eşitlikte en küçük |cx|, sonra en büyük pay
        order = np.lexsort((
            -min_per_cand[idx_valid],
            np.round(np.abs(cand_xy[idx_valid, 0]), 6),
            np.round(cand_rad[idx_valid], 6),
        ))
        best = idx_valid[order[0]]
        cx, cy = float(cand_xy[best, 0]), float(cand_xy[best, 1])
        min_hd = float(min_per_cand[best])
        return {
            "camera_mode": "top",
            "valid": True,
            "hole_only_valid": hole_only_valid,
            "camera_center_m": [round(cx, 6), round(cy, 6)],
            "parallax_offset_m": float(np.hypot(cx, cy)),
            "min_hole_dist_m": min_hd,
            "min_clearance_m": min_hd - float(mic_radius_m),
            "mic_radius_m": float(mic_radius_m),
            "half_box_m": float(half_box_m),
        }

    # Geçerli konum yoksa en yüksek paya sahip en iyi adayı tanı amaçlı döndür
    best = int(np.argmax(min_per_cand))
    cx, cy = float(cand_xy[best, 0]), float(cand_xy[best, 1])
    min_hd = float(min_per_cand[best])
    return {
        "camera_mode": "top",
        "valid": False,
        "hole_only_valid": hole_only_valid,
        "camera_center_m": None,
        "best_attempted_center_m": [round(cx, 6), round(cy, 6)],
        "parallax_offset_m": None,
        "min_hole_dist_m": min_hd,
        "min_clearance_m": min_hd - float(mic_radius_m),
        "mic_radius_m": float(mic_radius_m),
        "half_box_m": float(half_box_m),
    }


def check_constraints(
    pos_m: np.ndarray | Sequence[Sequence[float]],
    r_max_m: float = 0.10,
    min_spacing_m: float = DEFAULT_MIN_SPACING_M,
    camera_mode: CameraMode = "top",
    expected_m: int | None = 6,
    allow_nonplanar: bool = False,
    require_grid: bool = False,
    mic_radius_m: float = DEFAULT_MIC_RADIUS_M,
    half_box_m: float = DEFAULT_CAMERA_HALF_BOX_M,
    pitch_m: float = PITCH_M,
    tol_m: float = 1e-9,
) -> dict:
    """Tüm fiziksel ve geometrik kısıtları tek çağrıda denetler."""
    pos = _as_pos3(pos_m)
    M = pos.shape[0]
    violations: list[str] = []

    if expected_m is not None and M != expected_m:
        violations.append(f"kanal_sayisi: beklenen {expected_m}, gelen {M}")

    max_abs_z = float(np.max(np.abs(pos[:, 2])))
    planar = bool(max_abs_z <= 1e-6)
    if not allow_nonplanar and not planar:
        violations.append(f"duzlemsellik: max(|z|)={max_abs_z*1e3:.3f} mm > 0")

    binfo = board_size_estimate(pos, r_max_m=r_max_m)
    r_actual = binfo["r_max_actual_m"]
    if r_actual > r_max_m + tol_m:
        violations.append(
            f"dis_yaricap: {r_actual*1e3:.3f} mm > R_max={r_max_m*1e3:.1f} mm"
        )

    d_min = binfo["min_spacing_actual_m"]
    if d_min < min_spacing_m - tol_m:
        violations.append(
            f"min_aralik: {d_min*1e3:.3f} mm < {min_spacing_m*1e3:.1f} mm"
        )

    on_grid = is_on_grid(pos, pitch_m=pitch_m)
    if require_grid and not on_grid:
        violations.append(f"izgara: konumlar {pitch_m*1e3:.2f} mm delikli kart katı değil")

    cam = check_camera_region(
        pos,
        camera_mode=camera_mode,
        half_box_m=half_box_m,
        mic_radius_m=mic_radius_m,
    )
    if not cam["valid"]:
        violations.append(
            f"kamera_{camera_mode}: geçerli 30×30 mm + {mic_radius_m*1e3:.0f} mm pay bölgesi yok "
            f"(en iyi pay={cam['min_clearance_m']*1e3:.2f} mm)"
        )

    return {
        "valid": len(violations) == 0,
        "violations": violations,
        "M": M,
        "r_max_limit_m": float(r_max_m),
        "min_spacing_limit_m": float(min_spacing_m),
        "r_max_actual_m": r_actual,
        "min_spacing_actual_m": d_min,
        "aperture_m": binfo["aperture_m"],
        "is_planar": planar,
        "max_abs_z_m": max_abs_z,
        "is_on_grid": on_grid,
        "board": binfo,
        "camera": cam,
    }
