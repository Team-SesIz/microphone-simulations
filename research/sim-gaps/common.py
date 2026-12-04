"""Ortak yardımcı fonksiyonlar: simülasyon boşlukları ve iddia doğrulama deneyleri.

Sadece `research/sim-gaps/` içinde kullanılır; `acam` paketi sys.path üzerinden
salt-okunur olarak içe aktarılır.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Callable, Iterable, Sequence

import numpy as np
from scipy import signal as sp_signal
from scipy.ndimage import maximum_filter

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from acam import (  # noqa: E402
    Beamformer,
    BeamformerConfig,
    GridConfig,
    angle_between_deg,
    direction,
    geometry,
    to_display,
)
from acam.beamformer import C_SOUND  # noqa: E402
from acam.sim import Impairments, band_noise, simulate_free_field, simulate_room, tone  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent
LOG_DIR = OUT_DIR / "logs"
LOG_DIR.mkdir(parents=True, exist_ok=True)


def load_geometries() -> dict[str, np.ndarray]:
    """Ana karşılaştırma geometrilerini yükler."""
    return {
        "pent10": geometry.from_json(ROOT / "configs" / "geometry_pent10.json"),
        "opt_r12_w110": geometry.from_json(ROOT / "configs" / "geometry_opt_r12_w110.json"),
    }


def load_all_geometries() -> dict[str, np.ndarray]:
    """Doğrulama deneyleri için ek geometrileri de yükler."""
    g = load_geometries()
    g["tri8"] = geometry.from_json(ROOT / "configs" / "geometry_tri8.json")
    g["pent12"] = geometry.circle(5, 0.12, center_mic=True)
    g["circle10"] = geometry.circle(6, 0.10, center_mic=False)
    return g


def make_bf(
    pos: np.ndarray,
    fs: int = 48000,
    band: tuple[float, float] = (3000.0, 10000.0),
    nfft: int = 512,
    weighting: str = "phat",
    focus_distance: float | None = None,
    grid: GridConfig | None = None,
) -> Beamformer:
    return Beamformer(
        BeamformerConfig(
            mic_pos=pos,
            fs=fs,
            nfft=nfft,
            f_lo=band[0],
            f_hi=band[1],
            weighting=weighting,
            focus_distance=focus_distance,
            grid=grid or GridConfig(),
        )
    )


# ------------------------------------------------------------------ istatistik & GA
def bootstrap_ci(
    data: Sequence[float],
    stat_fn: Callable[[np.ndarray], float],
    n_boot: int = 4000,
    alpha: float = 0.05,
    seed: int = 2026,
) -> tuple[float, float, float]:
    """Nokta tahmini ve %95 yüzdelik bootstrap güven aralığı döndürür."""
    arr = np.asarray(data, dtype=float)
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
    lo, hi = np.percentile(boots, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return (pt, float(lo), float(hi))


def summarize_errors(errs: Sequence[float], n_boot: int = 4000, seed: int = 2026) -> dict:
    """Hata dizisinden medyan, p90, ortalama ve %95 bootstrap GA'ları çıkarır."""
    arr = np.asarray(errs, dtype=float)
    arr = arr[np.isfinite(arr)]
    med, med_lo, med_hi = bootstrap_ci(arr, np.median, n_boot=n_boot, seed=seed)
    p90_fn = lambda a: float(np.percentile(a, 90))
    p90, p90_lo, p90_hi = bootstrap_ci(arr, p90_fn, n_boot=n_boot, seed=seed + 1)
    mean, mean_lo, mean_hi = bootstrap_ci(arr, np.mean, n_boot=n_boot, seed=seed + 2)
    fail5 = float(np.mean(arr > 5.0)) if arr.size else float("nan")
    fail5_k = int(np.sum(arr > 5.0))
    f_p, f_lo, f_hi = wilson_ci(fail5_k, int(arr.size))
    return {
        "n": int(arr.size),
        "median": round(med, 4),
        "median_ci95": [round(med_lo, 4), round(med_hi, 4)],
        "p90": round(p90, 4),
        "p90_ci95": [round(p90_lo, 4), round(p90_hi, 4)],
        "mean": round(mean, 4),
        "mean_ci95": [round(mean_lo, 4), round(mean_hi, 4)],
        "iqr": [round(float(np.percentile(arr, 25)), 4), round(float(np.percentile(arr, 75)), 4)] if arr.size else [None, None],
        "fail_gt5_rate": round(f_p, 4),
        "fail_gt5_ci95": [round(f_lo, 4), round(f_hi, 4)],
        "fail_gt5_k": fail5_k,
    }


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float, float]:
    """Binom oran için %95 Wilson güven aralığı."""
    if n <= 0:
        return (float("nan"), float("nan"), float("nan"))
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = (z / denom) * np.sqrt((p * (1 - p) + z * z / (4 * n)) / n)
    return (float(p), float(max(0.0, center - half)), float(min(1.0, center + half)))


# ------------------------------------------------------------------ harita metrikleri
def spot_metrics(bf: Beamformer, h: np.ndarray, display_range_db: float = 4.0) -> dict:
    """Isı haritasından -3 dB eşdeğer çap, yatay/dikey genişlik, alan oranı ve PSL hesaplar."""
    g = bf.cfg.grid
    p = h / (h.max() + 1e-12)
    pk = bf.peak(h)
    r0 = int(np.clip(round(pk["row"]), 0, h.shape[0] - 1))
    c0 = int(np.clip(round(pk["col"]), 0, h.shape[1] - 1))

    # Yatay kesit (-3 dB = 0.5)
    row = p[r0]
    lo = c0
    while lo > 0 and row[lo - 1] >= 0.5:
        lo -= 1
    hi = c0
    while hi < len(row) - 1 and row[hi + 1] >= 0.5:
        hi += 1
    deg_per_col = g.hfov_deg / (g.width - 1)
    h_width_deg = (hi - lo + 1) * deg_per_col
    h_full = (lo == 0) and (hi == len(row) - 1)

    # Dikey kesit (-3 dB = 0.5)
    col = p[:, c0]
    vlo = r0
    while vlo > 0 and col[vlo - 1] >= 0.5:
        vlo -= 1
    vhi = r0
    while vhi < len(col) - 1 and col[vhi + 1] >= 0.5:
        vhi += 1
    deg_per_row = g.vfov_deg / (g.height - 1)
    v_width_deg = (vhi - vlo + 1) * deg_per_row

    # Eşdeğer -3 dB dairesel çap (scenarios_6mic.py tanımıyla aynı)
    area_frac_3db = float(np.mean(p >= 0.5))
    eq_diam_3db = float(2.0 * np.sqrt(np.count_nonzero(p >= 0.5) * deg_per_col * deg_per_row / np.pi))

    # Gösterim alanı (-display_range_db eşiği, ör. to_display 4 dB)
    disp = to_display(h, dynamic_range_db=display_range_db)
    area_frac_disp = float(np.mean(disp > 0.0))

    # Yan lob (PSL): ana tepeden > 8° uzaktaki en yüksek yerel tepe
    ang = np.degrees(np.arccos(np.clip(bf.dirs @ pk["dir"], -1.0, 1.0))).reshape(h.shape)
    lm = (p == maximum_filter(p, size=3, mode="nearest")) & (ang > 8.0) & (p > 1e-12)
    psl = float(10.0 * np.log10(p[lm].max())) if lm.any() else -30.0

    return {
        "h_width_deg": float(h_width_deg),
        "h_full": bool(h_full),
        "h_fov_frac": float(min(1.0, h_width_deg / g.hfov_deg)),
        "v_width_deg": float(v_width_deg),
        "v_fov_frac": float(min(1.0, v_width_deg / g.vfov_deg)),
        "eq_diam_3db_deg": eq_diam_3db,
        "area_frac_3db": area_frac_3db,
        "area_frac_disp4db": area_frac_disp,
        "psl_db": psl,
    }


def top_peaks(h: np.ndarray, bf: Beamformer, k: int = 2) -> list[np.ndarray]:
    lm = (h == maximum_filter(h, size=3, mode="nearest")) & (h > 0)
    if not lm.any():
        return []
    idx = np.argsort(h[lm])[::-1][:k]
    W = h.shape[1]
    return [bf.dirs[r * W + c] for r, c in np.argwhere(lm)[idx]]


def rand_dir(rng: np.random.Generator, az: float = 24.0, el: float = 16.0) -> np.ndarray:
    return direction(float(rng.uniform(-az, az)), float(rng.uniform(-el, el)))


# ------------------------------------------------------------------ sinyal işleme kusurları
def apply_fractional_delays(x: np.ndarray, delays_s: np.ndarray, fs: int) -> np.ndarray:
    """Kanal başına kesirli zaman gecikmesi uygular (FFT faz kaydırması)."""
    M, N = x.shape
    pad = 1 << int(np.ceil(np.log2(2 * N)))
    f = np.fft.rfftfreq(pad, 1.0 / fs)
    X = np.fft.rfft(x, n=pad, axis=-1)
    phase = np.exp(-2j * np.pi * f[None, :] * np.asarray(delays_s, float)[:, None])
    y = np.fft.irfft(X * phase, n=pad, axis=-1)[:, :N]
    return y.astype(np.float32)


def apply_per_mic_hpf(x: np.ndarray, cutoffs_hz: np.ndarray, fs: int, order: int = 1) -> np.ndarray:
    """Her kanala farklı kesim frekanslı Butterworth HPF uygular (nedensel -> faz farkı üretir)."""
    y = np.empty_like(x, dtype=np.float64)
    for m, fc in enumerate(cutoffs_hz):
        if fc <= 0:
            y[m] = x[m]
        else:
            sos = sp_signal.butter(order, fc / (fs / 2.0), btype="highpass", output="sos")
            y[m] = sp_signal.sosfilt(sos, x[m])
    return y.astype(np.float32)


def apply_per_mic_lpf_or_tilt(
    x: np.ndarray,
    fs: int,
    tilt_db_per_oct: np.ndarray | None = None,
    lpf_cutoffs_hz: np.ndarray | None = None,
    f_ref: float = 1000.0,
) -> np.ndarray:
    """Mikrofon başına yüksek frekans eğimi (sıfır-faz) veya 1. derece LPF (minimum-faz) uygular."""
    y = x.astype(np.float64, copy=True)
    M, N = y.shape
    if tilt_db_per_oct is not None:
        pad = 1 << int(np.ceil(np.log2(2 * N)))
        f = np.fft.rfftfreq(pad, 1.0 / fs)
        octaves = np.log2(np.maximum(f, 100.0) / f_ref)
        X = np.fft.rfft(y, n=pad, axis=-1)
        mag = 10.0 ** ((np.asarray(tilt_db_per_oct)[:, None] * octaves[None, :]) / 20.0)
        y = np.fft.irfft(X * mag, n=pad, axis=-1)[:, :N]
    if lpf_cutoffs_hz is not None:
        for m, fc in enumerate(lpf_cutoffs_hz):
            if fc > 0 and fc < fs / 2.0 * 0.99:
                sos = sp_signal.butter(1, fc / (fs / 2.0), btype="lowpass", output="sos")
                y[m] = sp_signal.sosfilt(sos, y[m])
    return y.astype(np.float32)


def quantize_pcm(
    x: np.ndarray,
    bits: int,
    rms_dbfs: float = -20.0,
    dc_offsets_fs: np.ndarray | None = None,
) -> np.ndarray:
    """Sinyali hedef RMS dBFS'e ölçekler, isteğe bağlı DC ofset ekler ve N-bit işaretli PCM'e nicemler."""
    y = x.astype(np.float64, copy=True)
    rms = float(np.sqrt(np.mean(y ** 2))) + 1e-15
    target_rms = 10.0 ** (rms_dbfs / 20.0)
    y = y * (target_rms / rms)
    if dc_offsets_fs is not None:
        y = y + np.asarray(dc_offsets_fs, dtype=np.float64)[:, None]
    y = np.clip(y, -1.0, 1.0 - 2.0 ** (-(bits - 1)))
    scale = float(2 ** (bits - 1))
    q = np.round(y * scale) / scale
    return q.astype(np.float32)


# ------------------------------------------------------------------ renkli & yayılı gürültü
def shaped_noise(n: int, fs: int, kind: str, rng: np.random.Generator) -> np.ndarray:
    """Tek kanallı renkli gürültü üretir: 'white', 'pink', 'fan'."""
    w = rng.standard_normal(n)
    if kind == "white":
        return (w / (np.std(w) + 1e-12)).astype(np.float32)
    W = np.fft.rfft(w)
    f = np.fft.rfftfreq(n, 1.0 / fs)
    f_safe = np.maximum(f, 20.0)
    if kind == "pink":
        gain = 1.0 / np.sqrt(f_safe)
        gain[0] = 0.0
    elif kind == "fan":
        # Fabrika/havalandırma spektrumu: güçlü alçak frekans (1/f^1.5) + fan harmonikleri + yüksek frekans türbülans
        gain = (1.0 / (f_safe ** 1.25)) + 0.0008 / np.sqrt(f_safe)
        # 120, 240, 360, 480 Hz civarı fan kanat geçiş tepeleri
        for fh, amp in ((120.0, 4.0), (240.0, 2.5), (360.0, 1.5), (480.0, 1.0)):
            gain += amp * np.exp(-0.5 * ((f - fh) / 12.0) ** 2) * (1.0 / (fh ** 1.25))
        gain[0] = 0.0
    else:
        raise ValueError(f"Bilinmeyen gürültü türü: {kind}")
    y = np.fft.irfft(W * gain, n=n)
    return (y / (np.std(y) + 1e-12)).astype(np.float32)


def fibonacci_sphere(k: int) -> np.ndarray:
    """Birim küre üzerinde yaklaşık eşdağılımlı k yön vektörü."""
    i = np.arange(k, dtype=float)
    phi = np.pi * (3.0 - np.sqrt(5.0))
    y = 1.0 - 2.0 * (i + 0.5) / k
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = phi * i
    return np.stack([r * np.cos(theta), y, r * np.sin(theta)], axis=1)


def generate_diffuse_noise(
    mic_pos: np.ndarray,
    n: int,
    fs: int,
    kind: str,
    rng: np.random.Generator,
    n_waves: int = 64,
    c: float = C_SOUND,
) -> np.ndarray:
    """Küresel izotropik yayılı gürültü alanı (n_waves bağımsız düzlem dalga toplamı)."""
    M = mic_pos.shape[0]
    pad = 1 << int(np.ceil(np.log2(2 * n)))
    f = np.fft.rfftfreq(pad, 1.0 / fs)
    dirs = fibonacci_sphere(n_waves)  # [K, 3]
    # Rastgele küresel döndürme (her denemede farklı yönelim)
    q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    dirs = dirs @ q.T
    tau = -(dirs @ mic_pos.T) / c  # [K, M]
    # Her dalga için bağımsız renkli gürültü üret ve frekans uzayında topla
    X_acc = np.zeros((M, f.size), dtype=np.complex128)
    for k in range(n_waves):
        s_k = shaped_noise(n, fs, kind, rng)
        S_k = np.fft.rfft(s_k, n=pad)
        X_acc += S_k[None, :] * np.exp(-2j * np.pi * f[None, :] * tau[k, :, None])
    out = np.fft.irfft(X_acc, n=pad, axis=-1)[:, :n] / np.sqrt(n_waves)
    return out.astype(np.float32)


def band_rms(x: np.ndarray, fs: int, f_lo: float, f_hi: float) -> float:
    """Çok kanallı sinyalin belirli frekans bandındaki RMS genliği."""
    N = x.shape[-1]
    X = np.fft.rfft(x.astype(np.float64), axis=-1)
    f = np.fft.rfftfreq(N, 1.0 / fs)
    mask = (f >= f_lo) & (f <= f_hi)
    # Parseval: mean(x^2) = (sum |X[0]|^2 + 2 sum |X[1:-1]|^2 + |X[-1]|^2) / N^2
    pwr = np.abs(X[..., mask]) ** 2
    # İç binler 2 ile çarpılır (DC ve Nyquist bant dışı kabul)
    band_pwr = 2.0 * np.sum(pwr, axis=-1) / (N * N)
    return float(np.sqrt(np.mean(band_pwr) + 1e-30))


# ------------------------------------------------------------------ hareket eden kaynak
def simulate_moving_source(
    sig_oversampled: np.ndarray,
    os_factor: int,
    fs: int,
    n_samples: int,
    mic_pos: np.ndarray,
    pos_fn: Callable[[np.ndarray], np.ndarray],
    snr_db: float = 20.0,
    c: float = C_SOUND,
    rng: np.random.Generator | None = None,
) -> np.ndarray:
    """Zamanla değişen gecikme ve 1/r zayıflamayla hareket eden nokta kaynak simülatörü.

    sig_oversampled: os_factor * fs hızında üretilmiş yeterince uzun kaynak sinyali
    pos_fn(t): t [N] -> kaynak konumu [N, 3] (metre)
    """
    rng = np.random.default_rng(rng)
    t = np.arange(n_samples, dtype=np.float64) / fs
    src_traj = pos_fn(t)  # [N, 3]
    M = mic_pos.shape[0]
    fs_os = fs * os_factor
    # Pozitif referans ofseti: max propagation delay'den büyük güvenlik payı
    d0_ref = np.linalg.norm(src_traj, axis=-1)  # [N]
    max_tau = float(np.max(d0_ref) / c) + 0.005
    t_offset = max_tau
    out = np.zeros((M, n_samples), dtype=np.float64)
    n_os = sig_oversampled.size
    for m in range(M):
        dist = np.linalg.norm(src_traj - mic_pos[m][None, :], axis=-1)  # [N]
        tau = dist / c
        t_emit = t + t_offset - tau
        idx_f = t_emit * fs_os
        # Doğrusal interpolasyon (8x aşırı örneklemede 3-10 kHz için faz hatası < 0.05°)
        idx0 = np.floor(idx_f).astype(np.int64)
        frac = idx_f - idx0
        idx0 = np.clip(idx0, 0, n_os - 2)
        s_m = (1.0 - frac) * sig_oversampled[idx0] + frac * sig_oversampled[idx0 + 1]
        out[m] = s_m * (d0_ref / dist)
    if snr_db is not None:
        p = float(np.mean(out ** 2))
        out += rng.standard_normal(out.shape) * np.sqrt(p / (10.0 ** (snr_db / 10.0)))
    return out.astype(np.float32)


def save_json_log(name: str, payload: dict) -> Path:
    path = LOG_DIR / name
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    return path
