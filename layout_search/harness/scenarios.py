"""Eşleştirilmiş (paired) oda senaryoları (S1–S8), dayanıklılık ve maliyet ölçüm modülü.

Tüm aday yerleşimler birebir aynı sahne kümesi (`SceneSuite`) üzerinde test edilir:
    - Oda: `6,0 × 5,0 × 3,0 m`, `RT60 = 0,4 s`, dizi merkezi `(3,0, 1,5, 1,5)` (tüm kaynaklar
      duvar/zemin/tavandan >= 0,95 m içeride, `front_back` duvar çarpma bug'ı yok).
    - Birincil beamformer: `HarnessBeamformer(weighting="stft_phat", remove_diag=False, method="gcc_ifft")`.
    - Varsayılan deneme sayısı: `n_trials = 200` (hızlı test için `quick=True` veya özel `n_trials`).
    - İstatistikler: Wilson %95 güven aralığı (`wilson_ci`) ve bootstrap %95 GA (`bootstrap_median_ci`).
"""
from __future__ import annotations

import itertools
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Sequence

import numpy as np
import pyroomacoustics as pra

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam.beamformer import GridConfig, angle_between_deg, direction  # noqa: E402
from acam.sim import Impairments, band_noise  # noqa: E402

from .beamforming import HarnessBeamformer, HarnessBeamformerConfig, MethodType, WeightingType
from .psf import PRIMARY_GRID

# Tur 1 unoq_projection_and_plots.py ölçekleme katsayıları (Ryzen 1T -> UNO Q QRB2210 Cortex-A53 1T)
UNOQ_SCALE_STFT_CSM = (10.0, 14.0, 20.0)   # (iyimser, beklenen, kötümser)
UNOQ_SCALE_GCC_EVAL = (10.0, 15.0, 22.0)   # (iyimser, beklenen, kötümser)
UNOQ_SYS_OVERHEAD_MS = {"iyimser": 20.0, "beklenen": 35.0, "kotumser": 50.0}


# ------------------------------------------------------------------ İstatistik & GA
def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float, float]:
    """Binom oran `k/n` için (oran, alt_sınır, üst_sınır) %95 Wilson güven aralığı."""
    if n <= 0:
        return (float("nan"), float("nan"), float("nan"))
    p = k / n
    denom = 1.0 + (z * z) / n
    center = (p + (z * z) / (2.0 * n)) / denom
    half = (z / denom) * np.sqrt((p * (1.0 - p) + (z * z) / (4.0 * n)) / n)
    return (float(p), float(max(0.0, center - half)), float(min(1.0, center + half)))


def bootstrap_ci(
    data: Sequence[float],
    stat_fn: Callable[[np.ndarray], float],
    n_boot: int = 2000,
    alpha: float = 0.05,
    seed: int = 2026,
) -> tuple[float, float, float]:
    """Nokta tahmini ve %95 yüzdelik bootstrap güven aralığı."""
    arr = np.asarray(data, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return (float("nan"), float("nan"), float("nan"))
    pt = float(stat_fn(arr))
    if arr.size < 2:
        return (pt, pt, pt)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, arr.size, size=(n_boot, arr.size))
    samples = arr[idx]
    if stat_fn is np.median:
        boots = np.median(samples, axis=1)
    elif stat_fn is np.mean:
        boots = np.mean(samples, axis=1)
    else:
        boots = np.apply_along_axis(stat_fn, 1, samples)
    lo, hi = np.percentile(boots, [100.0 * alpha / 2.0, 100.0 * (1.0 - alpha / 2.0)])
    return (pt, float(lo), float(hi))


def bootstrap_median_ci(
    data: Sequence[float],
    n_boot: int = 2000,
    alpha: float = 0.05,
    seed: int = 2026,
) -> tuple[float, float, float]:
    """Medyan için nokta tahmini ve %95 bootstrap güven aralığı."""
    return bootstrap_ci(data, np.median, n_boot=n_boot, alpha=alpha, seed=seed)


def summarize_errors(errs: Sequence[float], n_boot: int = 2000, seed: int = 2026) -> dict:
    """Açı hatası dizisinden medyan, p90, ortalama ve >5° hata oranı (+ %95 GA) üretir."""
    arr = np.asarray(errs, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    med, med_lo, med_hi = bootstrap_median_ci(arr, n_boot=n_boot, seed=seed)
    p90, p90_lo, p90_hi = bootstrap_ci(
        arr, lambda a: float(np.percentile(a, 90)), n_boot=n_boot, seed=seed + 1
    )
    mean, mean_lo, mean_hi = bootstrap_ci(arr, np.mean, n_boot=n_boot, seed=seed + 2)
    fail_k = int(np.sum(arr > 5.0))
    f_p, f_lo, f_hi = wilson_ci(fail_k, int(arr.size))
    return {
        "n": int(arr.size),
        "median_deg": round(med, 4),
        "median_ci95_deg": [round(med_lo, 4), round(med_hi, 4)],
        "p90_deg": round(p90, 4),
        "p90_ci95_deg": [round(p90_lo, 4), round(p90_hi, 4)],
        "mean_deg": round(mean, 4),
        "mean_ci95_deg": [round(mean_lo, 4), round(mean_hi, 4)],
        "fail_gt5_k": fail_k,
        "fail_gt5_rate": round(f_p, 4),
        "fail_gt5_ci95": [round(f_lo, 4), round(f_hi, 4)],
    }


# ------------------------------------------------------------------ Oda simülatörü
def _to_room(p: np.ndarray, center: np.ndarray) -> np.ndarray:
    p2 = np.atleast_2d(p)
    return np.stack([center[0] + p2[:, 0], center[1] + p2[:, 2], center[2] + p2[:, 1]], axis=1)


def _simulate_room_raw(
    signal: np.ndarray,
    src_pos: np.ndarray,
    mic_pos: np.ndarray,
    fs: int,
    room_dim: tuple[float, float, float],
    array_center: tuple[float, float, float],
    e_abs: float,
    max_order: int,
) -> np.ndarray:
    """Sabit oda malzemesiyle gürültüsüz, RMS-normalize [M, N] oda kaydı üretir."""
    center = np.asarray(array_center, dtype=np.float64)
    src_room = _to_room(np.asarray(src_pos, dtype=np.float64), center)[0]
    if np.any(src_room <= 0.05) or np.any(src_room >= np.asarray(room_dim) - 0.05):
        raise ValueError(f"Kaynak oda sınırına çok yakın/dışında: {src_room} (oda={room_dim})")
    room = pra.ShoeBox(
        room_dim, fs=fs, materials=pra.Material(e_abs), max_order=max_order
    )
    room.add_source(src_room, signal=signal)
    room.add_microphone_array(_to_room(np.asarray(mic_pos, dtype=np.float64), center).T)
    room.simulate()
    x = room.mic_array.signals[:, : len(signal)]
    x = x / (np.std(x) + 1e-12)
    return x.astype(np.float32)


def _add_noise_and_gain(
    x: np.ndarray,
    snr_db: float | None,
    gain_mismatch_db: float,
    rng: np.random.Generator,
    sync_offset_samples: Sequence[int] | None = None,
) -> np.ndarray:
    y = x.astype(np.float64, copy=True)
    M = y.shape[0]
    if gain_mismatch_db > 0.0:
        g_db = rng.uniform(-gain_mismatch_db, gain_mismatch_db, M)
        y *= (10.0 ** (g_db / 20.0))[:, None]
    if sync_offset_samples is not None:
        y = np.stack([np.roll(y[m], int(s)) for m, s in enumerate(sync_offset_samples)])
    if snr_db is not None:
        p = float(np.mean(y ** 2))
        y += rng.standard_normal(y.shape) * np.sqrt(p / (10.0 ** (snr_db / 10.0)))
    return y.astype(np.float32)


# ------------------------------------------------------------------ Eşleştirilmiş sahne kümesi
@dataclass
class SceneSuite:
    """Tüm aday yerleşimlerin birebir aynı sahnelerde kıyaslanması için ön-üretilmiş sahne seti."""

    n_trials: int = 200
    fs: int = 48000
    frame_s: float = 0.1
    band: tuple[float, float] = (3000.0, 10000.0)
    room_dim: tuple[float, float, float] = (6.0, 5.0, 3.0)
    rt60: float = 0.4
    array_center: tuple[float, float, float] = (3.0, 1.5, 1.5)
    seed: int = 2026

    def __post_init__(self) -> None:
        self.frame_n = int(round(self.frame_s * self.fs))
        e_abs, max_order = pra.inverse_sabine(self.rt60, self.room_dim)
        self.e_abs = float(e_abs)
        self.max_order = int(max_order)

        rng = np.random.default_rng(self.seed)

        # S1, S2, S8, I2S için ortak tek-kaynak (2.0 m) sahneleri
        self.s1_dirs: list[np.ndarray] = []
        self.s1_sigs: list[np.ndarray] = []
        self.s1_seeds: list[int] = []
        for _ in range(self.n_trials):
            u = direction(float(rng.uniform(-24.0, 24.0)), float(rng.uniform(-16.0, 16.0)))
            s = band_noise(self.frame_n, self.fs, self.band[0], self.band[1], rng)
            self.s1_dirs.append(u)
            self.s1_sigs.append(s)
            self.s1_seeds.append(int(rng.integers(0, 2**31 - 1)))

        # S3 (gerçek 3B ayrım 12-20°) ve S3 (azimut ayrımı 12-20°)
        self.s3_3d: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, int]] = []
        for _ in range(self.n_trials):
            while True:
                u1 = direction(float(rng.uniform(-22.0, 22.0)), float(rng.uniform(-12.0, 12.0)))
                u2 = direction(float(rng.uniform(-22.0, 22.0)), float(rng.uniform(-12.0, 12.0)))
                sep = angle_between_deg(u1, u2)
                if 12.0 <= sep <= 20.0:
                    break
            s1 = band_noise(self.frame_n, self.fs, self.band[0], self.band[1], rng)
            s2 = band_noise(self.frame_n, self.fs, self.band[0], self.band[1], rng)
            self.s3_3d.append((u1, u2, s1, s2, float(sep), int(rng.integers(0, 2**31 - 1))))

        self.s3_az: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, int]] = []
        for _ in range(self.n_trials):
            while True:
                a1, a2 = rng.uniform(-22.0, 22.0, 2)
                if 12.0 <= abs(a1 - a2) <= 20.0:
                    break
            u1 = direction(float(a1), float(rng.uniform(-12.0, 12.0)))
            u2 = direction(float(a2), float(rng.uniform(-12.0, 12.0)))
            sep = angle_between_deg(u1, u2)
            s1 = band_noise(self.frame_n, self.fs, self.band[0], self.band[1], rng)
            s2 = band_noise(self.frame_n, self.fs, self.band[0], self.band[1], rng)
            self.s3_az.append((u1, u2, s1, s2, float(sep), int(rng.integers(0, 2**31 - 1))))

        # S4: FOV dışı güçlü (az +-45..70°, el +-10°) + FOV içi -6 dB zayıf (az +-18°, el +-12°)
        self.s4: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, int]] = []
        for _ in range(self.n_trials):
            sign = float(rng.choice([-1.0, 1.0]))
            u_out = direction(sign * float(rng.uniform(45.0, 70.0)), float(rng.uniform(-10.0, 10.0)))
            u_in = direction(float(rng.uniform(-18.0, 18.0)), float(rng.uniform(-12.0, 12.0)))
            s_out = band_noise(self.frame_n, self.fs, self.band[0], self.band[1], rng)
            s_in = band_noise(self.frame_n, self.fs, self.band[0], self.band[1], rng)
            self.s4.append((u_out, u_in, s_out, s_in, int(rng.integers(0, 2**31 - 1))))

        # S5: 0,6 m yakın alan sahneleri
        self.s5_dirs: list[np.ndarray] = []
        self.s5_sigs: list[np.ndarray] = []
        self.s5_seeds: list[int] = []
        for _ in range(self.n_trials):
            u = direction(float(rng.uniform(-24.0, 24.0)), float(rng.uniform(-16.0, 16.0)))
            s = band_noise(self.frame_n, self.fs, self.band[0], self.band[1], rng)
            self.s5_dirs.append(u)
            self.s5_sigs.append(s)
            self.s5_seeds.append(int(rng.integers(0, 2**31 - 1)))

        # Dayanıklılık (z-ekseni) için birim [-1, 1] rastgele örüntüleri (en fazla 16 kanal destekli)
        self.rob_z_unit = rng.uniform(-1.0, 1.0, size=(self.n_trials, 16))


def _make_bf(
    pos_m: np.ndarray,
    suite: SceneSuite,
    weighting: WeightingType = "stft_phat",
    remove_diag: bool = False,
    focus_distance: float | None = None,
    grid: GridConfig = PRIMARY_GRID,
    method: MethodType = "gcc_ifft",
) -> HarnessBeamformer:
    return HarnessBeamformer(
        HarnessBeamformerConfig(
            mic_pos=pos_m,
            fs=suite.fs,
            nfft=512,
            f_lo=suite.band[0],
            f_hi=suite.band[1],
            weighting=weighting,
            remove_diag=remove_diag,
            focus_distance=focus_distance,
            grid=grid,
        ),
        method=method,
        ifft_oversample=8,
    )


def _match_two_peaks(
    peaks: list[dict],
    u1: np.ndarray,
    u2: np.ndarray,
    thresh_deg: float = 5.0,
) -> tuple[bool, float]:
    """İki kaynak için adil birebir (1-to-1) yerel tepe eşleştirme.

    İki kaynağın da `thresh_deg` içinde bulunması için:
        - En az 2 ayrı yerel tepe bulunmalı (`top_peaks(..., k=2, min_sep_deg=6.0)`),
        - İki olası birebir eşleştirmeden en az birinde her iki kaynak hatası < `thresh_deg` olmalı.
    """
    if len(peaks) < 2:
        return False, float("inf")
    p0, p1 = peaks[0]["dir"], peaks[1]["dir"]
    err_a = max(angle_between_deg(p0, u1), angle_between_deg(p1, u2))
    err_b = max(angle_between_deg(p0, u2), angle_between_deg(p1, u1))
    best_max_err = min(err_a, err_b)
    return bool(best_max_err < thresh_deg), float(best_max_err)


def _all_pair_partitions(indices: list[int]) -> list[list[tuple[int, int]]]:
    """Çift sayıda elemanı ayrık 2'li çiftlere bölmenin tüm yollarını döndürür (M=6 için 15)."""
    if not indices:
        return [[]]
    first = indices[0]
    out: list[list[tuple[int, int]]] = []
    for k in range(1, len(indices)):
        pair = (first, indices[k])
        rest = indices[1:k] + indices[k + 1 :]
        for sub in _all_pair_partitions(rest):
            out.append([pair] + sub)
    return out


# ------------------------------------------------------------------ Tekil senaryolar
def evaluate_s1_s2_s8(
    pos_m: np.ndarray,
    suite: SceneSuite,
    weighting: WeightingType = "stft_phat",
    remove_diag: bool = False,
    gain_mismatch_db: float = 1.0,
    pos_error_m: float = 0.001,
    grid: GridConfig = PRIMARY_GRID,
) -> dict:
    """S1 (SNR 20 dB), S2 (SNR 0 dB) ve S8 (en kötü bozuk mikrofon) tek oda geçişiyle."""
    pos = np.asarray(pos_m, dtype=np.float64)
    M = pos.shape[0]
    bf = _make_bf(pos, suite, weighting=weighting, remove_diag=remove_diag, grid=grid)
    bfs_dead = [
        _make_bf(np.delete(pos, m, axis=0), suite, weighting=weighting, remove_diag=remove_diag, grid=grid)
        for m in range(M)
    ]

    e1: list[float] = []
    e2: list[float] = []
    e8_per_ch: list[list[float]] = [[] for _ in range(M)]

    for u, sig, seed in zip(suite.s1_dirs, suite.s1_sigs, suite.s1_seeds):
        rng = np.random.default_rng(seed)
        if pos_error_m > 0.0:
            d = rng.standard_normal(pos.shape)
            d[:, 2] = 0.0
            true_pos = pos + (pos_error_m / np.sqrt(2.0)) * d
        else:
            true_pos = pos

        x_raw = _simulate_room_raw(
            sig, 2.0 * u, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        # S1: SNR 20 dB
        x1 = _add_noise_and_gain(x_raw, snr_db=20.0, gain_mismatch_db=gain_mismatch_db, rng=np.random.default_rng(seed + 1))
        e1.append(angle_between_deg(bf.peak(bf.process(x1))["dir"], u))

        # S2: SNR 0 dB
        x2 = _add_noise_and_gain(x_raw, snr_db=0.0, gain_mismatch_db=gain_mismatch_db, rng=np.random.default_rng(seed + 2))
        e2.append(angle_between_deg(bf.peak(bf.process(x2))["dir"], u))

        # S8: aynı S1 karesinden bir kanalı çıkar
        for m in range(M):
            xm = np.delete(x1, m, axis=0)
            e8_per_ch[m].append(angle_between_deg(bfs_dead[m].peak(bfs_dead[m].process(xm))["dir"], u))

    per_ch_summary = {f"ch{m}": summarize_errors(e8_per_ch[m]) for m in range(M)}
    worst_m = max(range(M), key=lambda m: per_ch_summary[f"ch{m}"]["median_deg"])
    worst_summary = per_ch_summary[f"ch{worst_m}"]

    return {
        "S1_snr20": summarize_errors(e1),
        "S2_snr0": summarize_errors(e2),
        "S8_dead_mic": {
            "worst_channel": int(worst_m),
            "worst": worst_summary,
            "per_channel": per_ch_summary,
        },
    }


def evaluate_s3(
    pos_m: np.ndarray,
    suite: SceneSuite,
    sep_mode: str = "true_3d",
    weighting: WeightingType = "stft_phat",
    remove_diag: bool = False,
    gain_mismatch_db: float = 1.0,
    pos_error_m: float = 0.001,
    snr_db: float | None = 20.0,
    min_peak_sep_deg: float = 6.0,
    thresh_deg: float = 5.0,
    grid: GridConfig = PRIMARY_GRID,
) -> dict:
    """S3: İki kaynak (12–20° arayla, ikincisi -6 dB) -> ikisinin de 5° içinde bulunma oranı."""
    pos = np.asarray(pos_m, dtype=np.float64)
    bf = _make_bf(pos, suite, weighting=weighting, remove_diag=remove_diag, grid=grid)
    items = suite.s3_3d if sep_mode == "true_3d" else suite.s3_az

    hits: list[bool] = []
    max_errs: list[float] = []
    seps: list[float] = []

    for u1, u2, s1, s2, sep, seed in items:
        rng = np.random.default_rng(seed)
        if pos_error_m > 0.0:
            d = rng.standard_normal(pos.shape)
            d[:, 2] = 0.0
            true_pos = pos + (pos_error_m / np.sqrt(2.0)) * d
        else:
            true_pos = pos

        x1 = _simulate_room_raw(
            s1, 2.0 * u1, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        x2 = _simulate_room_raw(
            s2, 2.5 * u2, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        # İkinci kaynak tam -6 dB (0.5 genlik)
        x_mix = x1 + np.float32(0.5) * x2
        x = _add_noise_and_gain(x_mix, snr_db=snr_db, gain_mismatch_db=gain_mismatch_db, rng=np.random.default_rng(seed + 11))

        h = bf.process(x)
        pks = bf.top_peaks(h, k=2, min_sep_deg=min_peak_sep_deg)
        hit, max_err = _match_two_peaks(pks, u1, u2, thresh_deg=thresh_deg)
        hits.append(hit)
        if np.isfinite(max_err):
            max_errs.append(max_err)
        seps.append(sep)

    k = int(sum(hits))
    n = len(hits)
    rate, lo, hi = wilson_ci(k, n)
    return {
        "sep_mode": sep_mode,
        "k": k,
        "n": n,
        "hit_rate": round(rate, 4),
        "wilson_ci95": [round(lo, 4), round(hi, 4)],
        "mean_sep3d_deg": round(float(np.mean(seps)), 2),
        "matched_pair_max_err": summarize_errors(max_errs) if max_errs else None,
    }


def evaluate_s4(
    pos_m: np.ndarray,
    suite: SceneSuite,
    weighting: WeightingType = "stft_phat",
    remove_diag: bool = False,
    gain_mismatch_db: float = 1.0,
    pos_error_m: float = 0.001,
    snr_db: float | None = 20.0,
    thresh_deg: float = 5.0,
    grid: GridConfig = PRIMARY_GRID,
) -> dict:
    """S4: FOV dışında güçlü kaynak (45–70°) + içeride -6 dB zayıf kaynak -> 5° içinde bulunma oranı."""
    pos = np.asarray(pos_m, dtype=np.float64)
    bf = _make_bf(pos, suite, weighting=weighting, remove_diag=remove_diag, grid=grid)

    hits: list[bool] = []
    errs: list[float] = []

    for u_out, u_in, s_out, s_in, seed in suite.s4:
        rng = np.random.default_rng(seed)
        if pos_error_m > 0.0:
            d = rng.standard_normal(pos.shape)
            d[:, 2] = 0.0
            true_pos = pos + (pos_error_m / np.sqrt(2.0)) * d
        else:
            true_pos = pos

        x_out = _simulate_room_raw(
            s_out, 2.0 * u_out, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        x_in = _simulate_room_raw(
            s_in, 2.0 * u_in, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        x_mix = x_out + np.float32(0.5) * x_in
        x = _add_noise_and_gain(x_mix, snr_db=snr_db, gain_mismatch_db=gain_mismatch_db, rng=np.random.default_rng(seed + 17))
        err = angle_between_deg(bf.peak(bf.process(x))["dir"], u_in)
        errs.append(err)
        hits.append(bool(err < thresh_deg))

    k = int(sum(hits))
    n = len(hits)
    rate, lo, hi = wilson_ci(k, n)
    return {
        "k": k,
        "n": n,
        "hit_rate": round(rate, 4),
        "wilson_ci95": [round(lo, 4), round(hi, 4)],
        "error": summarize_errors(errs),
    }


def evaluate_s5(
    pos_m: np.ndarray,
    suite: SceneSuite,
    weighting: WeightingType = "stft_phat",
    remove_diag: bool = False,
    gain_mismatch_db: float = 1.0,
    pos_error_m: float = 0.001,
    grid: GridConfig = PRIMARY_GRID,
) -> dict:
    """S5: 0,6 m yakın kaynak — uzak alan (focus=None) vs 0,6 m odaklı model."""
    pos = np.asarray(pos_m, dtype=np.float64)
    bf_far = _make_bf(pos, suite, weighting=weighting, remove_diag=remove_diag, focus_distance=None, grid=grid)
    bf_near = _make_bf(pos, suite, weighting=weighting, remove_diag=remove_diag, focus_distance=0.6, grid=grid)

    e_far: list[float] = []
    e_near: list[float] = []

    for u, sig, seed in zip(suite.s5_dirs, suite.s5_sigs, suite.s5_seeds):
        rng = np.random.default_rng(seed)
        if pos_error_m > 0.0:
            d = rng.standard_normal(pos.shape)
            d[:, 2] = 0.0
            true_pos = pos + (pos_error_m / np.sqrt(2.0)) * d
        else:
            true_pos = pos

        x_raw = _simulate_room_raw(
            sig, 0.6 * u, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        x = _add_noise_and_gain(x_raw, snr_db=20.0, gain_mismatch_db=gain_mismatch_db, rng=np.random.default_rng(seed + 23))
        e_far.append(angle_between_deg(bf_far.peak(bf_far.process(x))["dir"], u))
        e_near.append(angle_between_deg(bf_near.peak(bf_near.process(x))["dir"], u))

    return {
        "far_field": summarize_errors(e_far),
        "focused_0p6m": summarize_errors(e_near),
    }


# ------------------------------------------------------------------ Dayanıklılık
def evaluate_z_robustness(
    pos_m: np.ndarray,
    suite: SceneSuite,
    dz_mm_list: Sequence[float] = (1.0, 2.0),
    weighting: WeightingType = "stft_phat",
    remove_diag: bool = False,
    grid: GridConfig = PRIMARY_GRID,
) -> dict:
    """Düzlem dışı `z` ekseninde `±1 mm` ve `±2 mm` montaj hatası dayanıklılığı."""
    pos = np.asarray(pos_m, dtype=np.float64)
    M = pos.shape[0]
    bf = _make_bf(pos, suite, weighting=weighting, remove_diag=remove_diag, grid=grid)
    out: dict[str, dict] = {}

    for dz_mm in dz_mm_list:
        dz_m = float(dz_mm) / 1000.0
        errs: list[float] = []
        for idx, (u, sig, seed) in enumerate(zip(suite.s1_dirs, suite.s1_sigs, suite.s1_seeds)):
            z_err = suite.rob_z_unit[idx, :M] * dz_m
            true_pos = pos.copy()
            true_pos[:, 2] += z_err
            x_raw = _simulate_room_raw(
                sig, 2.0 * u, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
            )
            x = _add_noise_and_gain(x_raw, snr_db=20.0, gain_mismatch_db=0.0, rng=np.random.default_rng(seed + 31))
            errs.append(angle_between_deg(bf.peak(bf.process(x))["dir"], u))
        out[f"z_pm_{dz_mm:g}mm"] = summarize_errors(errs)
    return out


def evaluate_i2s_pairings(
    pos_m: np.ndarray,
    suite: SceneSuite,
    k_samples: int = 1,
    weighting: WeightingType = "stft_phat",
    remove_diag: bool = False,
    grid: GridConfig = PRIMARY_GRID,
) -> dict:
    """1 I2S stereo hattının (2 mikrofonluk çift) `k_samples` (varsayılan 1 örnek) gecikmesi.

    Tüm `C(M, 2)` çiftler aynı oda kayıtları üzerinde test edilir:
        - En iyi ve en kötü tekil çift (`best_pair`, `worst_pair`),
        - Çift `M` (ör. M=6 için 15 bölme, M=4 için 3 bölme) için en kötü çift hatasını
          en küçükleyen ideal tam I2S kablolama eşleştirmesi (`best_partition`) ve en kötüsü
          (`worst_partition`) döndürülür.
    """
    pos = np.asarray(pos_m, dtype=np.float64)
    M = pos.shape[0]
    bf = _make_bf(pos, suite, weighting=weighting, remove_diag=remove_diag, grid=grid)
    pairs = list(itertools.combinations(range(M), 2))
    pair_errs: dict[tuple[int, int], list[float]] = {p: [] for p in pairs}

    for u, sig, seed in zip(suite.s1_dirs, suite.s1_sigs, suite.s1_seeds):
        x_raw = _simulate_room_raw(
            sig, 2.0 * u, pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        # Temel 20 dB sensör gürültüsü
        x_base = _add_noise_and_gain(x_raw, snr_db=20.0, gain_mismatch_db=0.0, rng=np.random.default_rng(seed + 41))
        for i, j in pairs:
            x_shift = x_base.copy()
            x_shift[i] = np.roll(x_shift[i], k_samples)
            x_shift[j] = np.roll(x_shift[j], k_samples)
            pair_errs[(i, j)].append(angle_between_deg(bf.peak(bf.process(x_shift))["dir"], u))

    per_pair: dict[str, dict] = {}
    pair_med: dict[tuple[int, int], float] = {}
    for p in pairs:
        s = summarize_errors(pair_errs[p])
        per_pair[f"{p[0]}-{p[1]}"] = s
        pair_med[p] = s["median_deg"]

    best_p = min(pairs, key=lambda p: pair_med[p])
    worst_p = max(pairs, key=lambda p: pair_med[p])

    res: dict = {
        "k_samples": int(k_samples),
        "delay_us": round(k_samples / suite.fs * 1e6, 2),
        "best_pair": {
            "pair": [best_p[0], best_p[1]],
            "error": per_pair[f"{best_p[0]}-{best_p[1]}"],
        },
        "worst_pair": {
            "pair": [worst_p[0], worst_p[1]],
            "error": per_pair[f"{worst_p[0]}-{worst_p[1]}"],
        },
        "per_pair": per_pair,
    }

    if M % 2 == 0 and M <= 8:
        partitions = _all_pair_partitions(list(range(M)))

        def _part_key(part: list[tuple[int, int]]) -> tuple[float, float]:
            meds = [pair_med[p] for p in part]
            return (max(meds), float(np.mean(meds)))

        best_part = min(partitions, key=_part_key)
        worst_part = max(partitions, key=_part_key)
        res["best_partition"] = {
            "i2s_pairs": [[a, b] for a, b in best_part],
            "worst_pair_median_deg": round(max(pair_med[p] for p in best_part), 4),
            "mean_pair_median_deg": round(float(np.mean([pair_med[p] for p in best_part])), 4),
        }
        res["worst_partition"] = {
            "i2s_pairs": [[a, b] for a, b in worst_part],
            "worst_pair_median_deg": round(max(pair_med[p] for p in worst_part), 4),
            "mean_pair_median_deg": round(float(np.mean([pair_med[p] for p in worst_part])), 4),
        }

    return res


# ------------------------------------------------------------------ Maliyet & UNO Q tahmini
def benchmark_cost(
    pos_m: np.ndarray,
    fs: int = 48000,
    nfft: int = 512,
    band: tuple[float, float] = (3000.0, 10000.0),
    frame_ms: float = 100.0,
    weighting: WeightingType = "stft_phat",
    remove_diag: bool = False,
    grid: GridConfig = PRIMARY_GRID,
    n_warmup: int = 8,
    n_runs: int = 40,
) -> dict:
    """`gcc_ifft` (L=8) ve `hermitian_gemv` kare başına süre + UNO Q Cortex-A53 tahmini (`(tahmin)`)."""
    pos = np.asarray(pos_m, dtype=np.float64)
    M = pos.shape[0]
    n_samples = int(round(fs * frame_ms / 1000.0))
    rng = np.random.default_rng(1234)
    frame = rng.standard_normal((M, n_samples)).astype(np.float32)

    cfg = HarnessBeamformerConfig(
        mic_pos=pos,
        fs=fs,
        nfft=nfft,
        f_lo=band[0],
        f_hi=band[1],
        weighting=weighting,
        remove_diag=remove_diag,
        grid=grid,
    )

    out: dict = {
        "M": M,
        "fs": fs,
        "nfft": nfft,
        "band_hz": [band[0], band[1]],
        "frame_ms": frame_ms,
        "grid": f"{grid.width}x{grid.height}",
        "weighting": weighting,
        "unoq_note": "(tahmin) — Tur 1 QRB2210 Cortex-A53 @ 2,0 GHz tek çekirdek ölçekleme modeli; fiziksel UNO Q ölçümü değildir.",
        "methods": {},
    }

    for method in ("gcc_ifft", "hermitian_gemv"):
        bf = HarnessBeamformer(cfg, method=method, ifft_oversample=8)
        for _ in range(n_warmup):
            bf.process(frame)
        times_ms = []
        for _ in range(n_runs):
            t0 = time.perf_counter()
            bf.process(frame)
            times_ms.append((time.perf_counter() - t0) * 1e3)
        med_ms = float(np.median(times_ms))
        p95_ms = float(np.percentile(times_ms, 95))
        mem_kb = bf.precomputed_memory_bytes() / 1024.0

        # Ön-uç (STFT + çift CSM) süresi
        t_front_list = []
        for _ in range(min(n_runs, 20)):
            t0 = time.perf_counter()
            X, nb = bf._stft_band(frame)
            if weighting == "stft_phat":
                X = X / (np.abs(X) + bf._eps)
            bf._pairs_from_stft(X, nb, need_diag=not remove_diag)
            t_front_list.append((time.perf_counter() - t0) * 1e3)
        front_ms = float(np.median(t_front_list))
        eval_ms = max(med_ms - front_ms, 0.02)

        # UNO Q tahmini (tahmin)
        unoq_opt = front_ms * UNOQ_SCALE_STFT_CSM[0] + eval_ms * UNOQ_SCALE_GCC_EVAL[0]
        unoq_exp = front_ms * UNOQ_SCALE_STFT_CSM[1] + eval_ms * UNOQ_SCALE_GCC_EVAL[1]
        unoq_pess = front_ms * UNOQ_SCALE_STFT_CSM[2] + eval_ms * UNOQ_SCALE_GCC_EVAL[2]

        out["methods"][method] = {
            "host_median_ms": round(med_ms, 3),
            "host_p95_ms": round(p95_ms, 3),
            "precomp_kb": round(mem_kb, 1),
            "unoq_1c_ms_est": {
                "iyimser_tahmin": round(unoq_opt, 1),
                "beklenen_tahmin": round(unoq_exp, 1),
                "kotumser_tahmin": round(unoq_pess, 1),
            },
            "unoq_sys_fps_est": {
                "iyimser_tahmin": round(1000.0 / (unoq_opt + UNOQ_SYS_OVERHEAD_MS["iyimser"]), 1),
                "beklenen_tahmin": round(1000.0 / (unoq_exp + UNOQ_SYS_OVERHEAD_MS["beklenen"]), 1),
                "kotumser_tahmin": round(1000.0 / (unoq_pess + UNOQ_SYS_OVERHEAD_MS["kotumser"]), 1),
            },
            "meets_10fps_expected_tahmin": bool(unoq_exp + UNOQ_SYS_OVERHEAD_MS["beklenen"] <= 100.0),
            "meets_10fps_pessimistic_tahmin": bool(unoq_pess + UNOQ_SYS_OVERHEAD_MS["kotumser"] <= 100.0),
        }

    return out


# ------------------------------------------------------------------ Tam paket değerlendirici
def evaluate_scenarios(
    pos_m: np.ndarray,
    suite: SceneSuite | None = None,
    n_trials: int = 200,
    quick: bool = False,
    weighting: WeightingType = "stft_phat",
    remove_diag: bool = False,
    include_s3_az: bool = False,
    include_robustness: bool = True,
    include_cost: bool = True,
    grid: GridConfig = PRIMARY_GRID,
) -> dict:
    """Tüm S1–S8 senaryolarını, dayanıklılığı ve maliyeti tek çağrıda değerlendirir."""
    if suite is None:
        suite = SceneSuite(n_trials=24 if quick else n_trials)

    t0 = time.perf_counter()
    res_128 = evaluate_s1_s2_s8(pos_m, suite, weighting=weighting, remove_diag=remove_diag, grid=grid)
    res_s3_3d = evaluate_s3(pos_m, suite, sep_mode="true_3d", weighting=weighting, remove_diag=remove_diag, grid=grid)
    res_s4 = evaluate_s4(pos_m, suite, weighting=weighting, remove_diag=remove_diag, grid=grid)
    res_s5 = evaluate_s5(pos_m, suite, weighting=weighting, remove_diag=remove_diag, grid=grid)

    out: dict = {
        "meta": {
            "n_trials": suite.n_trials,
            "fs": suite.fs,
            "band_hz": list(suite.band),
            "rt60_s": suite.rt60,
            "room_dim_m": list(suite.room_dim),
            "array_center_m": list(suite.array_center),
            "weighting": weighting,
            "remove_diag": remove_diag,
            "seed": suite.seed,
        },
        "S1_snr20": res_128["S1_snr20"],
        "S2_snr0": res_128["S2_snr0"],
        "S3_two_src_3d": res_s3_3d,
        "S4_out_of_fov": res_s4,
        "S5_near_0p6m": res_s5,
        "S8_dead_mic": res_128["S8_dead_mic"],
    }
    if include_s3_az:
        out["S3_two_src_az"] = evaluate_s3(
            pos_m, suite, sep_mode="az_only", weighting=weighting, remove_diag=remove_diag, grid=grid
        )
    if include_robustness:
        out["robustness_z"] = evaluate_z_robustness(
            pos_m, suite, dz_mm_list=(1.0, 2.0), weighting=weighting, remove_diag=remove_diag, grid=grid
        )
        out["robustness_i2s"] = evaluate_i2s_pairings(
            pos_m, suite, k_samples=1, weighting=weighting, remove_diag=remove_diag, grid=grid
        )
    if include_cost:
        out["cost"] = benchmark_cost(
            pos_m, fs=suite.fs, band=suite.band, weighting=weighting, remove_diag=remove_diag, grid=grid
        )
    out["meta"]["elapsed_s"] = round(time.perf_counter() - t0, 2)
    return out
