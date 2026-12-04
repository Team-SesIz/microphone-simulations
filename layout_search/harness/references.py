"""Tur 2 araştırması için standart referans mikrofon yerleşimleri.

Repo içindeki `configs/` klasörü salt-okunurdur ve diskte yalnızca sürekli
`geometry_pent10.json` ile `geometry_tri8.json` bulunur. Bu modül hem sürekli
hem de 2,54 mm delikli kart (perfboard) ızgarasına oturtulmuş tüm standart
referansları tek merkezden sunar.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .constraints import PITCH_M, holes_to_pos, snap_to_grid, snap_to_grid_within_radius

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIGS_DIR = REPO_ROOT / "configs"

# pent10 sürekli geometrinin R <= 100 mm kalarak 2,54 mm ızgaraya oturtulmuş delikleri:
# Açıklık: x in [-37, +37] -> 74 * 2,54 = 187,96 mm (~188 mm)
#          y in [-32, +39] -> 71 * 2,54 = 180,34 mm (~180 mm)
# En dış yarıçap: (0, 39) -> 99,06 mm; (±37, 12) -> 98,80 mm; (±22, -32) -> 98,64 mm (<= 100 mm).
PENT10_PERFBOARD_HOLES: tuple[tuple[int, int], ...] = (
    (0, 0),
    (0, 39),
    (-37, 12),
    (-22, -32),
    (22, -32),
    (37, 12),
)

# Bilgi amaçlı: saf round(pos / 2.54mm) sonucu (±23, -32) yarıçapı 100,097 mm (> 100 mm!) olur.
PENT10_PERFBOARD_NAIVE_ROUND_HOLES: tuple[tuple[int, int], ...] = (
    (0, 0),
    (0, 39),
    (-37, 12),
    (-23, -32),
    (23, -32),
    (37, 12),
)

# Tur 1 verify_c2_strict_pareto.log (satır 6) kesin Pareto kazananı (cm -> m)
TUR1_PARETO_CM: tuple[tuple[float, float], ...] = (
    (1.032, 0.773),
    (-0.020, 10.000),
    (-9.500, 3.122),
    (-5.209, -8.536),
    (7.543, -6.566),
    (9.160, 4.011),
)


@dataclass(frozen=True)
class ReferenceLayout:
    name: str
    description: str
    mics_m: np.ndarray
    holes_col_row: np.ndarray | None
    r_max_class_m: float
    is_perfboard: bool
    recommended_camera_mode: str


def _load_config_json(filename: str) -> np.ndarray:
    data = json.loads((CONFIGS_DIR / filename).read_text(encoding="utf-8"))
    return np.asarray(data["mics_m"], dtype=np.float64)


def pent_continuous(r_m: float = 0.10) -> np.ndarray:
    """Merkez + düzenli beşgen sürekli yerleşimi (sıra: merkez, üst, saat yönü tersi)."""
    ang = np.pi / 2.0 + 2.0 * np.pi * np.arange(5) / 5.0
    outer = np.column_stack([r_m * np.cos(ang), r_m * np.sin(ang), np.zeros(5)])
    return np.vstack([np.zeros((1, 3)), outer])


def pent_perfboard(r_max_m: float = 0.10) -> tuple[np.ndarray, np.ndarray]:
    """Merkez + beşgen yerleşiminin `R <= r_max_m` kalarak 2,54 mm ızgaraya oturtulmuş hali."""
    if abs(r_max_m - 0.10) < 1e-9:
        holes = np.asarray(PENT10_PERFBOARD_HOLES, dtype=np.int64)
        return holes_to_pos(holes, pitch_m=PITCH_M), holes
    return snap_to_grid_within_radius(pent_continuous(r_max_m), r_max_m=r_max_m, pitch_m=PITCH_M)


def build_references() -> dict[str, ReferenceLayout]:
    """Tüm standart referans yerleşimleri sözlük olarak döndürür."""
    pent10_cont = _load_config_json("geometry_pent10.json")
    pent10_pf_holes = np.asarray(PENT10_PERFBOARD_HOLES, dtype=np.int64)
    pent10_pf = holes_to_pos(pent10_pf_holes, pitch_m=PITCH_M)

    pent10_naive_holes = np.asarray(PENT10_PERFBOARD_NAIVE_ROUND_HOLES, dtype=np.int64)
    pent10_naive = holes_to_pos(pent10_naive_holes, pitch_m=PITCH_M)

    pareto_xy = np.asarray(TUR1_PARETO_CM, dtype=np.float64) / 100.0
    pareto_cont = np.column_stack([pareto_xy, np.zeros(6, dtype=np.float64)])
    pareto_pf, pareto_pf_holes = snap_to_grid_within_radius(
        pareto_cont, r_max_m=0.10, pitch_m=PITCH_M
    )

    tri8_cont = _load_config_json("geometry_tri8.json")
    tri8_pf, tri8_pf_holes = snap_to_grid_within_radius(
        tri8_cont, r_max_m=0.08, pitch_m=PITCH_M
    )

    pent6_pf, pent6_pf_holes = pent_perfboard(0.06)

    return {
        "pent10_continuous": ReferenceLayout(
            name="pent10_continuous",
            description="Sürekli beşgen+merkez r=10 cm (configs/geometry_pent10.json)",
            mics_m=pent10_cont,
            holes_col_row=None,
            r_max_class_m=0.10,
            is_perfboard=False,
            recommended_camera_mode="top",
        ),
        "pent10_perfboard": ReferenceLayout(
            name="pent10_perfboard",
            description="Beşgen+merkez 2,54 mm delikli kart (187,96×180,34 mm, r_max=99,06 mm <= 100 mm)",
            mics_m=pent10_pf,
            holes_col_row=pent10_pf_holes,
            r_max_class_m=0.10,
            is_perfboard=True,
            recommended_camera_mode="top",
        ),
        "pent10_perfboard_naive_round": ReferenceLayout(
            name="pent10_perfboard_naive_round",
            description="Tanı amaçlı saf round pent10 ((±23,-32) -> r_max=100,097 mm > 100 mm!)",
            mics_m=pent10_naive,
            holes_col_row=pent10_naive_holes,
            r_max_class_m=0.10,
            is_perfboard=True,
            recommended_camera_mode="top",
        ),
        "tur1_pareto_continuous": ReferenceLayout(
            name="tur1_pareto_continuous",
            description="Tur 1 kesin Pareto kazananı (verify_c2_strict_pareto.log, sürekli R<=100 mm)",
            mics_m=pareto_cont,
            holes_col_row=None,
            r_max_class_m=0.10,
            is_perfboard=False,
            recommended_camera_mode="top",
        ),
        "tur1_pareto_perfboard": ReferenceLayout(
            name="tur1_pareto_perfboard",
            description="Tur 1 kesin Pareto kazananının R<=100 mm 2,54 mm ızgaraya oturtulmuş hali",
            mics_m=pareto_pf,
            holes_col_row=pareto_pf_holes,
            r_max_class_m=0.10,
            is_perfboard=True,
            recommended_camera_mode="top",
        ),
        "tri8_continuous": ReferenceLayout(
            name="tri8_continuous",
            description="4-mikrofon yedek planı sürekli üçgen+merkez r=8 cm (configs/geometry_tri8.json)",
            mics_m=tri8_cont,
            holes_col_row=None,
            r_max_class_m=0.08,
            is_perfboard=False,
            recommended_camera_mode="top",
        ),
        "tri8_perfboard": ReferenceLayout(
            name="tri8_perfboard",
            description="4-mikrofon yedek planı 2,54 mm delikli kart (R<=80 mm)",
            mics_m=tri8_pf,
            holes_col_row=tri8_pf_holes,
            r_max_class_m=0.08,
            is_perfboard=True,
            recommended_camera_mode="top",
        ),
        "pent6_perfboard": ReferenceLayout(
            name="pent6_perfboard",
            description="Kompakt beşgen+merkez 2,54 mm delikli kart (R<=60 mm)",
            mics_m=pent6_pf,
            holes_col_row=pent6_pf_holes,
            r_max_class_m=0.06,
            is_perfboard=True,
            recommended_camera_mode="top",
        ),
    }


REFERENCES: dict[str, ReferenceLayout] = build_references()


def get_reference(name: str) -> ReferenceLayout:
    if name not in REFERENCES:
        raise KeyError(f"Bilinmeyen referans: {name!r}. Mevcutlar: {sorted(REFERENCES)}")
    return REFERENCES[name]


def list_references() -> list[str]:
    return list(REFERENCES.keys())
