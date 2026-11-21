"""Mikrofon dizisi geometrileri.

Koordinat sistemi (tüm modülde aynı):
    x: sağ, y: yukarı, z: kameranın baktığı yön (ileri).
    Dizi z = 0 düzleminde, merkezi orijinde, kamera da orijinde kabul edilir.
    Birim: metre.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np


def square(side: float) -> np.ndarray:
    """2x2 kare dizi. side: kenar uzunluğu (m). Sıra: sol-üst, sağ-üst, sağ-alt, sol-alt."""
    h = side / 2
    return np.array([[-h, h, 0], [h, h, 0], [h, -h, 0], [-h, -h, 0]], dtype=float)


def circle(n: int, radius: float, center_mic: bool = False) -> np.ndarray:
    """n mikrofonlu dairesel dizi; center_mic=True ise ortaya bir mikrofon daha eklenir."""
    ang = np.pi / 2 + 2 * np.pi * np.arange(n) / n
    pos = np.stack([radius * np.cos(ang), radius * np.sin(ang), np.zeros(n)], axis=1)
    if center_mic:
        pos = np.vstack([np.zeros((1, 3)), pos])
    return pos


def two_rings(n_inner: int, r_inner: float, n_outer: int, r_outer: float, center_mic: bool = False) -> np.ndarray:
    """İç ve dış halka; dış halka iç halkaya göre yarım adım döndürülür (aralıklar düzensizleşir)."""
    a_in = np.pi / 2 + 2 * np.pi * np.arange(n_inner) / n_inner
    a_out = np.pi / 2 + 2 * np.pi * (np.arange(n_outer) + 0.5) / n_outer
    pos = [np.stack([r * np.cos(a), r * np.sin(a), np.zeros_like(a)], axis=1)
           for r, a in ((r_inner, a_in), (r_outer, a_out))]
    pos = np.vstack(pos)
    if center_mic:
        pos = np.vstack([np.zeros((1, 3)), pos])
    return pos


def spiral(n: int, r_min: float, r_max: float, turns: float = 1.0) -> np.ndarray:
    """Logaritmik spiral (ticari akustik kameralarda yaygın): aralıklar tekrar etmez, hayalet loblar dağılır."""
    t = np.arange(n) / (n - 1)
    r = r_min * (r_max / r_min) ** t
    a = np.pi / 2 + 2 * np.pi * turns * t
    return np.stack([r * np.cos(a), r * np.sin(a), np.zeros(n)], axis=1)


def from_json(path: str | Path) -> np.ndarray:
    """{"mics_m": [[x, y, z], ...]} biçimindeki dosyadan okur."""
    data = json.loads(Path(path).read_text())
    return np.asarray(data["mics_m"], dtype=float)


def to_json(pos: np.ndarray, path: str | Path, name: str = "") -> None:
    Path(path).write_text(json.dumps({"name": name, "mics_m": np.round(pos, 5).tolist()}, indent=2, ensure_ascii=False))


def aliasing_freq(pos: np.ndarray, c: float = 343.0) -> float:
    """En kısa mikrofon aralığına göre uzamsal örtüşmenin başladığı yaklaşık frekans (Hz)."""
    d = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=-1)
    dmin = d[d > 0].min()
    return c / (2 * dmin)


def aperture(pos: np.ndarray) -> float:
    """Dizinin en büyük açıklığı (m)."""
    d = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=-1)
    return float(d.max())
