"""Frekans uzayında delay-and-sum beamforming (isteğe bağlı PHAT ağırlıklandırma).

Akış:
    çok kanallı ses karesi [M, N]
      -> bloklara böl, Hann penceresi, FFT            (STFT)
      -> çapraz spektral matris R[f] = E{X X^H}       (CSM, [F, M, M])
      -> her yön g için P(g) = sum_f a^H R a           (steered response power)
      -> ısı haritası [H, W]

Izgara kameranın görüntü düzleminde tanımlıdır (pinhole modeli): haritanın
(satır, sütun) hücresi doğrudan görüntünün aynı oranlı bölgesine denk gelir.
Web panelinde bindirme için sadece yeniden boyutlandırma yeterlidir.
Satır 0 görüntünün üstü, sütun 0 solu.

Bu dosya hem notebook'larda hem UNO Q'da aynen kullanılır; sadece numpy gerekir.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal, Optional

import numpy as np

C_SOUND = 343.0


@dataclass
class GridConfig:
    hfov_deg: float = 60.0   # kameranın yatay görüş açısı
    vfov_deg: float = 45.0   # dikey görüş açısı
    width: int = 48          # ısı haritası sütun sayısı
    height: int = 36         # satır sayısı

    def directions(self) -> np.ndarray:
        """[H, W, 3] birim yön vektörleri (x sağ, y yukarı, z ileri)."""
        tx = np.tan(np.radians(self.hfov_deg) / 2) * np.linspace(-1, 1, self.width)
        ty = np.tan(np.radians(self.vfov_deg) / 2) * np.linspace(1, -1, self.height)
        gx, gy = np.meshgrid(tx, ty)
        v = np.stack([gx, gy, np.ones_like(gx)], axis=-1)
        return v / np.linalg.norm(v, axis=-1, keepdims=True)


@dataclass
class BeamformerConfig:
    mic_pos: np.ndarray                      # [M, 3] metre
    fs: int = 48000
    nfft: int = 512
    f_lo: float = 500.0
    f_hi: float = 6000.0
    weighting: Literal["none", "phat"] = "phat"
    remove_diag: bool = True                 # otospektrumları at (mikrofon öz gürültüsünü bastırır)
    focus_distance: Optional[float] = None   # None: uzak alan; metre verilirse o mesafeye odaklanır
    grid: GridConfig = field(default_factory=GridConfig)
    c: float = C_SOUND


class Beamformer:
    def __init__(self, cfg: BeamformerConfig):
        self.cfg = cfg
        self.mic_pos = np.asarray(cfg.mic_pos, dtype=float)
        self.M = self.mic_pos.shape[0]
        freqs = np.fft.rfftfreq(cfg.nfft, 1 / cfg.fs)
        self.bins = np.where((freqs >= cfg.f_lo) & (freqs <= cfg.f_hi))[0]
        if self.bins.size == 0:
            raise ValueError("Seçilen frekans bandında hiç FFT bini yok")
        self.freqs = freqs[self.bins]
        self.window = np.hanning(cfg.nfft).astype(np.float32)
        self.dirs = cfg.grid.directions().reshape(-1, 3)      # [G, 3]
        self.A = self._steering()                              # [G, F, M]

    # ---------------------------------------------------------------- kurulum
    def _steering(self) -> np.ndarray:
        """Her yön ve frekans için dizi yanıt vektörü a. Bir kez hesaplanır."""
        cfg = self.cfg
        if cfg.focus_distance is None:
            # uzak alan: mikrofon m, kaynağa p_m·u kadar daha yakın -> sinyal o kadar erken gelir
            tau = -(self.dirs @ self.mic_pos.T) / cfg.c                     # [G, M]
        else:
            src = self.dirs * cfg.focus_distance                            # [G, 3]
            dist = np.linalg.norm(src[:, None, :] - self.mic_pos[None], axis=-1)
            tau = (dist - cfg.focus_distance) / cfg.c
        phase = -2j * np.pi * self.freqs[None, :, None] * tau[:, None, :]  # [G, F, M]
        A = np.exp(phase) / np.sqrt(self.M)
        return A.astype(np.complex64)

    # ---------------------------------------------------------------- işleme
    def csm(self, frame: np.ndarray) -> np.ndarray:
        """Çapraz spektral matris. frame: [M, N], N >= nfft. Dönüş: [F, M, M]."""
        nfft, hop = self.cfg.nfft, self.cfg.nfft // 2
        frame = np.asarray(frame, dtype=np.float32)
        if frame.shape[0] != self.M:
            raise ValueError(f"{self.M} kanal bekleniyordu, {frame.shape[0]} geldi")
        n_blocks = 1 + (frame.shape[1] - nfft) // hop
        if n_blocks < 1:
            raise ValueError(f"Kare en az {nfft} örnek olmalı")
        idx = np.arange(nfft)[None, :] + hop * np.arange(n_blocks)[:, None]   # [B, nfft]
        blocks = frame[:, idx] * self.window                                   # [M, B, nfft]
        X = np.fft.rfft(blocks, axis=-1)[..., self.bins]                       # [M, B, F]
        R = np.einsum("mbf,nbf->fmn", X, X.conj()) / n_blocks
        return R.astype(np.complex64)

    def from_csm(self, R: np.ndarray) -> np.ndarray:
        """CSM'den ısı haritası. Dönüş: [H, W] doğrusal güç (negatif değerler 0'a kırpılır)."""
        R = R.copy()
        if self.cfg.weighting == "phat":
            R /= np.abs(R) + 1e-12
        if self.cfg.remove_diag:
            idx = np.arange(self.M)
            R[:, idx, idx] = 0
        P = np.einsum("gfm,fmn,gfn->g", self.A.conj(), R, self.A, optimize=True).real
        g = self.cfg.grid
        return np.maximum(P, 0).reshape(g.height, g.width)

    def process(self, frame: np.ndarray) -> np.ndarray:
        return self.from_csm(self.csm(frame))

    # ---------------------------------------------------------------- yardımcılar
    def peak(self, heatmap: np.ndarray) -> dict:
        """Tepe noktası: ızgara hücresi + parabolik alt-hücre iyileştirmesi."""
        H, W = heatmap.shape
        r, c = np.unravel_index(np.argmax(heatmap), heatmap.shape)

        def refine(a, b, cc):
            den = (float(a) - float(b)) + (float(cc) - float(b))
            if den >= 0:
                return 0.0
            return float(np.clip(0.5 * (float(a) - float(cc)) / den, -0.5, 0.5))

        dc = refine(heatmap[r, c - 1], heatmap[r, c], heatmap[r, c + 1]) if 0 < c < W - 1 else 0.0
        dr = refine(heatmap[r - 1, c], heatmap[r, c], heatmap[r + 1, c]) if 0 < r < H - 1 else 0.0
        g = self.cfg.grid
        tx = np.tan(np.radians(g.hfov_deg) / 2) * (-1 + 2 * (c + dc) / (W - 1)) if W > 1 else 0.0
        ty = np.tan(np.radians(g.vfov_deg) / 2) * (1 - 2 * (r + dr) / (H - 1)) if H > 1 else 0.0
        u = np.array([tx, ty, 1.0])
        u /= np.linalg.norm(u)
        return {"row": r + dr, "col": c + dc, "dir": u,
                "az_deg": float(np.degrees(np.arctan2(u[0], u[2]))),
                "el_deg": float(np.degrees(np.arcsin(u[1])))}


def to_display(heatmap: np.ndarray, dynamic_range_db: float = 4.0) -> np.ndarray:
    """Paneldeki gösterim için 0..1 arası değer; tepeden dynamic_range_db aşağısı 0 olur.

    4 mikrofonla yan loblar tepeden yalnızca ~6 dB aşağıda; aralığı 6 dB'den büyük
    seçerseniz hayalet kaynaklar haritada görünür.
    """
    p = heatmap / (heatmap.max() + 1e-12)
    db = 10 * np.log10(p + 1e-12)
    return np.clip(1 + db / dynamic_range_db, 0, 1)


def direction(az_deg: float, el_deg: float) -> np.ndarray:
    """Azimut (sağ +) ve yükseliş (yukarı +) açılarından birim yön vektörü."""
    az, el = np.radians(az_deg), np.radians(el_deg)
    return np.array([np.sin(az) * np.cos(el), np.sin(el), np.cos(az) * np.cos(el)])


def angle_between_deg(u: np.ndarray, v: np.ndarray) -> float:
    cosv = np.clip(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)), -1, 1)
    return float(np.degrees(np.arccos(cosv)))
