"""Mikrofon dizisi simülatörü.

İki mod:
    simulate_free_field  : yankısız ortam, nokta kaynak(lar), kesirli gecikme FFT ile.
    simulate_room        : pyroomacoustics ile dikdörtgen oda ve yankı (RT60).

İkisi de gerçek donanımdan gelecek veriyle aynı biçimde [M, N] float32 dizi döndürür,
böylece Beamformer kartsız, simülasyonla ve gerçek kayıtla aynı kodla çalışır.

Gerçek dünyadaki kusurları denemek için ayarlar:
    snr_db               mikrofon öz gürültüsü
    gain_mismatch_db     mikrofonlar arası kazanç farkı (rastgele, ± bu değer)
    sync_offset_samples  kanal başına örnek kayması (senkron hatası)
    pos_error_m          çerçevedeki montaj hatası (mikrofon konumları bu kadar sapar)
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence

import numpy as np

from .beamformer import C_SOUND


# ------------------------------------------------------------------ kaynak sinyaller
def band_noise(n: int, fs: int, f_lo: float, f_hi: float, rng=None) -> np.ndarray:
    """Belirli bantta beyaz gürültü (ör. kaçak tıslaması için 3-10 kHz)."""
    rng = np.random.default_rng(rng)
    spec = np.fft.rfft(rng.standard_normal(n))
    f = np.fft.rfftfreq(n, 1 / fs)
    spec[(f < f_lo) | (f > f_hi)] = 0
    x = np.fft.irfft(spec, n)
    return (x / (np.std(x) + 1e-12)).astype(np.float32)


def tone(n: int, fs: int, freq: float, phase: float = 0.0) -> np.ndarray:
    t = np.arange(n) / fs
    return (np.sqrt(2) * np.sin(2 * np.pi * freq * t + phase)).astype(np.float32)


def chirp(n: int, fs: int, f0: float, f1: float) -> np.ndarray:
    t = np.arange(n) / fs
    k = (f1 - f0) / t[-1]
    return (np.sqrt(2) * np.sin(2 * np.pi * (f0 * t + 0.5 * k * t ** 2))).astype(np.float32)


# ------------------------------------------------------------------ kusurlar
@dataclass
class Impairments:
    snr_db: Optional[float] = 30.0
    gain_mismatch_db: float = 0.0
    sync_offset_samples: Optional[Sequence[int]] = None
    pos_error_m: float = 0.0


def _apply_impairments(x: np.ndarray, imp: Impairments, rng) -> np.ndarray:
    M = x.shape[0]
    if imp.gain_mismatch_db:
        g_db = rng.uniform(-imp.gain_mismatch_db, imp.gain_mismatch_db, M)
        x = x * (10 ** (g_db / 20))[:, None]
    if imp.sync_offset_samples is not None:
        x = np.stack([np.roll(x[m], int(s)) for m, s in enumerate(imp.sync_offset_samples)])
    if imp.snr_db is not None:
        p = np.mean(x ** 2)
        x = x + rng.standard_normal(x.shape) * np.sqrt(p / 10 ** (imp.snr_db / 10))
    return x.astype(np.float32)


def _perturb(mic_pos: np.ndarray, err: float, rng) -> np.ndarray:
    if not err:
        return mic_pos
    d = rng.standard_normal(mic_pos.shape)
    d[:, 2] = 0  # çerçeve düzlem, hata düzlem içinde
    return mic_pos + err * d / np.sqrt(2)


# ------------------------------------------------------------------ serbest alan
def simulate_free_field(
    signals: Sequence[np.ndarray] | np.ndarray,
    src_pos: Sequence[np.ndarray] | np.ndarray,
    mic_pos: np.ndarray,
    fs: int,
    imp: Impairments = Impairments(),
    c: float = C_SOUND,
    rng=None,
) -> np.ndarray:
    """Bir ya da birden fazla nokta kaynağı yankısız ortamda simüle eder.

    signals: tek sinyal [N] ya da liste; src_pos: [3] ya da [[3], ...] (metre, dizi koordinatı)
    Dönüş: [M, N]
    """
    rng = np.random.default_rng(rng)
    if isinstance(signals, np.ndarray) and signals.ndim == 1:
        signals, src_pos = [signals], [src_pos]
    true_pos = _perturb(np.asarray(mic_pos, float), imp.pos_error_m, rng)
    n = len(signals[0])
    pad = 1 << int(np.ceil(np.log2(2 * n)))
    f = np.fft.rfftfreq(pad, 1 / fs)
    out = np.zeros((true_pos.shape[0], n))
    for s, p in zip(signals, src_pos):
        p = np.asarray(p, float)
        dist = np.linalg.norm(p[None] - true_pos, axis=1)       # [M]
        tau = (dist - np.linalg.norm(p)) / c                     # orijine göre gecikme
        S = np.fft.rfft(s, pad)
        Xm = S[None] * np.exp(-2j * np.pi * f[None] * tau[:, None])
        x = np.fft.irfft(Xm, pad)[:, :n]
        out += x * (np.linalg.norm(p) / dist)[:, None]          # 1/r zayıflama (orijine göre)
    return _apply_impairments(out, imp, rng)


# ------------------------------------------------------------------ oda (yankılı)
def _to_room(p: np.ndarray, center: np.ndarray) -> np.ndarray:
    """Dizi koordinatı (x sağ, y yukarı, z ileri) -> pyroomacoustics (x, y zemin, z yükseklik)."""
    p = np.atleast_2d(p)
    return np.stack([center[0] + p[:, 0], center[1] + p[:, 2], center[2] + p[:, 1]], axis=1)


def simulate_room(
    signal: np.ndarray,
    src_pos: np.ndarray,
    mic_pos: np.ndarray,
    fs: int,
    room_dim=(6.0, 5.0, 3.0),
    rt60: float = 0.4,
    array_center=(3.0, 1.0, 1.2),
    imp: Impairments = Impairments(),
    rng=None,
) -> np.ndarray:
    """pyroomacoustics ile yankılı oda. Dizi array_center'da, odanın +y yönüne bakar.

    src_pos dizi koordinatında verilir (ör. [0, 0, 2] = dizinin 2 m önü).
    """
    import pyroomacoustics as pra

    rng = np.random.default_rng(rng)
    center = np.asarray(array_center, float)
    true_pos = _perturb(np.asarray(mic_pos, float), imp.pos_error_m, rng)
    e_abs, max_order = pra.inverse_sabine(rt60, room_dim)
    room = pra.ShoeBox(room_dim, fs=fs, materials=pra.Material(e_abs), max_order=max_order)
    src_room = _to_room(np.asarray(src_pos, float), center)[0]
    if np.any(src_room <= 0) or np.any(src_room >= np.asarray(room_dim)):
        raise ValueError(f"Kaynak oda dışında: {src_room}")
    room.add_source(src_room, signal=signal)
    room.add_microphone_array(_to_room(true_pos, center).T)
    room.simulate()
    x = room.mic_array.signals[:, : len(signal)]
    x = x / (np.std(x) + 1e-12)
    return _apply_impairments(x, imp, rng)
