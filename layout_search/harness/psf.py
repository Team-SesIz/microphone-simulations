"""Hızlı ve vektörize PSF değerlendiricisi — gerçek ölçek (`true_db`) ve eski ölçek (`legacy_db`).

Özellikler:
    - Eşit aralıklı frekans bantları için kapalı form Dirichlet çekirdeği kullanarak
      frekans ekseni F'ten bağımsız O(S·G·P) hızında tam (makine duyarlılığında) PSF hesabı.
    - Hem gerçek ölçek (diyagonal ATILMADAN, P_true in [0, 1], karar ölçütü) hem eski ölçek
      (diyagonal atılmış `optimize_layout.py` ölçeği, karşılaştırma için) tek geçişte döner.
    - Pinhole projeksiyonundaki gerçek piksel katı-açı alanı (dOmega_deg2) ile ana lob genişliği.
    - Tur 1 `experiments/optimize_layout.py` ile birebir sayısal uyumluluk için
      `evaluate_psf_legacy_compat(...)` fonksiyonu.
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np
from scipy.ndimage import maximum_filter

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam.beamformer import C_SOUND, GridConfig, direction  # noqa: E402

PRIMARY_GRID = GridConfig(width=48, height=36, hfov_deg=60.0, vfov_deg=45.0)
LEGACY_GRID = GridConfig(width=32, height=24, hfov_deg=60.0, vfov_deg=45.0)

# Standart 9 FOV-içi yön (3x3)
IN_DIR_ANGLES_DEG: tuple[tuple[float, float], ...] = tuple(
    (float(az), float(el)) for az in (-22, 0, 22) for el in (-16, 0, 16)
)

# Tur 1 optimize_layout.py'deki 6 FOV-dışı yön
OUT_DIR_ANGLES_LEGACY_DEG: tuple[tuple[float, float], ...] = (
    (50.0, 0.0),
    (-50.0, 0.0),
    (70.0, 10.0),
    (0.0, 40.0),
    (0.0, -40.0),
    (45.0, 30.0),
)

# Tur 2 simetrik FOV-dışı yön kümesi (45–70° yan, ±40° dikey, çaprazlar — 12 yön)
OUT_DIR_ANGLES_STANDARD_DEG: tuple[tuple[float, float], ...] = (
    (50.0, 0.0),
    (-50.0, 0.0),
    (70.0, 10.0),
    (-70.0, 10.0),
    (70.0, -10.0),
    (-70.0, -10.0),
    (0.0, 40.0),
    (0.0, -40.0),
    (45.0, 30.0),
    (-45.0, 30.0),
    (45.0, -30.0),
    (-45.0, -30.0),
)

IN_DIRS = np.asarray([direction(a, e) for a, e in IN_DIR_ANGLES_DEG], dtype=np.float64)
OUT_DIRS_LEGACY = np.asarray(
    [direction(a, e) for a, e in OUT_DIR_ANGLES_LEGACY_DEG], dtype=np.float64
)
OUT_DIRS_STANDARD = np.asarray(
    [direction(a, e) for a, e in OUT_DIR_ANGLES_STANDARD_DEG], dtype=np.float64
)

# Standart Tur 2 bantları: (f_lo, f_hi, fs, nfft)
STANDARD_BAND_SPECS: dict[str, tuple[float, float, int, int]] = {
    "band_3_10": (3000.0, 10000.0, 48000, 512),
    "band_3_14": (3000.0, 14000.0, 32000, 512),
}


def fft_band_freqs(f_lo: float, f_hi: float, fs: int, nfft: int = 512) -> np.ndarray:
    """`Beamformer` ile birebir aynı FFT bin frekanslarını (Hz) döndürür."""
    freqs = np.fft.rfftfreq(nfft, 1.0 / fs)
    return freqs[(freqs >= f_lo) & (freqs <= f_hi)].astype(np.float64)


def standard_band_freqs() -> dict[str, np.ndarray]:
    return {
        name: fft_band_freqs(f_lo, f_hi, fs, nfft)
        for name, (f_lo, f_hi, fs, nfft) in STANDARD_BAND_SPECS.items()
    }


def pixel_solid_angle_deg2(grid: GridConfig) -> np.ndarray:
    """Pinhole ızgaradaki her pikselin gerçek katı açı alanı [H, W] (derece^2).

    Pinhole görüntü düzleminde:
        dOmega = (dtx * dty) / (1 + tx^2 + ty^2)^(3/2)  [sr]
        dOmega_deg2 = dOmega * (180 / pi)^2
    """
    tx = np.tan(np.radians(grid.hfov_deg) / 2.0) * np.linspace(-1.0, 1.0, grid.width)
    ty = np.tan(np.radians(grid.vfov_deg) / 2.0) * np.linspace(1.0, -1.0, grid.height)
    dtx = (2.0 * np.tan(np.radians(grid.hfov_deg) / 2.0)) / max(grid.width - 1, 1)
    dty = (2.0 * np.tan(np.radians(grid.vfov_deg) / 2.0)) / max(grid.height - 1, 1)
    gx, gy = np.meshgrid(tx, ty)
    r2 = 1.0 + gx * gx + gy * gy
    d_omega_sr = (dtx * dty) / (r2 * np.sqrt(r2))
    sr_to_deg2 = (180.0 / np.pi) ** 2
    return (d_omega_sr * sr_to_deg2).astype(np.float64)


def _uniform_freq_params(freqs: np.ndarray) -> tuple[bool, float, float, int]:
    """Frekans dizisinin eşit aralıklı olup olmadığını denetler."""
    f = np.asarray(freqs, dtype=np.float64)
    F = int(f.size)
    if F == 1:
        return True, float(f[0]), 0.0, 1
    diffs = np.diff(f)
    df = float(diffs[0])
    is_uni = bool(np.allclose(diffs, df, rtol=1e-7, atol=1e-9))
    f_mid = 0.5 * float(f[0] + f[-1])
    return is_uni, f_mid, df, F


def _dirichlet_cos_mean(tau: np.ndarray, f_mid: float, df: float, F: int) -> np.ndarray:
    """(1/F) * sum_{k=0}^{F-1} cos(2*pi*(f_0 + k*df)*tau) için tam kapalı form."""
    if F == 1 or df == 0.0:
        return np.cos((2.0 * np.pi * f_mid) * tau)
    x = (np.pi * df) * tau
    sin_x = np.sin(x)
    # sin_x == 0 yakınında limit: (-1)^((F-1)*m) = cos((F-1)*x) -> lim sin(Fx)/(F sin x) = cos((F-1)*x)
    small = np.abs(sin_x) < 1e-9
    safe_sin = np.where(small, 1.0, sin_x)
    ratio = np.where(small, np.cos((F - 1) * x), np.sin(F * x) / (F * safe_sin))
    return np.cos((2.0 * np.pi * f_mid) * tau) * ratio


class PSFEvaluator:
    """Ön-hesaplanmış yön farklarıyla çok hızlı tekil/toplu PSF değerlendiricisi.

    `use_lut=True` (varsayılan): Çift fonksiyonlu (f(-tau)=f(tau)) Dirichlet çekirdeği
    32768-noktalı float32 arama tablosu + doğrusal interpolasyon ile hesaplanır
    (<= 1e-4 dB hata ile 5-10× daha hızlı). `use_lut=False` ise tam float64 kapalı form
    Dirichlet kullanır.
    """

    def __init__(
        self,
        grid: GridConfig = PRIMARY_GRID,
        bands: Mapping[str, np.ndarray] | None = None,
        in_dirs: np.ndarray = IN_DIRS,
        out_dirs: np.ndarray = OUT_DIRS_STANDARD,
        use_exact_solid_angle: bool = True,
        use_lut: bool = True,
        lut_max_tau_s: float = 0.0025,
        lut_size: int = 32768,
        c: float = C_SOUND,
    ):
        self.grid = grid
        self.H = int(grid.height)
        self.W = int(grid.width)
        self.G = self.H * self.W
        self.c = float(c)
        self.use_exact_solid_angle = bool(use_exact_solid_angle)
        self.use_lut = bool(use_lut)
        self._lut_max_tau = float(lut_max_tau_s)
        self._lut_size = int(lut_size)
        self._lut_inv_dt = float((self._lut_size - 1) / self._lut_max_tau)

        self.bands: dict[str, np.ndarray] = (
            {k: np.asarray(v, dtype=np.float64) for k, v in bands.items()}
            if bands is not None
            else standard_band_freqs()
        )
        self._band_uni = {k: _uniform_freq_params(v) for k, v in self.bands.items()}
        self._band_luts: dict[str, np.ndarray] = {}
        if self.use_lut:
            tau_grid = np.linspace(0.0, self._lut_max_tau, self._lut_size, dtype=np.float64)
            for bname, freqs in self.bands.items():
                is_uni, f_mid, df, F = self._band_uni[bname]
                if is_uni:
                    lut = _dirichlet_cos_mean(tau_grid, f_mid, df, F)
                else:
                    lut = np.mean(np.cos((2.0 * np.pi) * tau_grid[:, None] * freqs[None, :]), axis=1)
                self._band_luts[bname] = np.ascontiguousarray(lut, dtype=np.float32)

        self.in_dirs = np.asarray(in_dirs, dtype=np.float64)
        self.out_dirs = np.asarray(out_dirs, dtype=np.float64)
        self.S_in = int(self.in_dirs.shape[0])
        self.S_out = int(self.out_dirs.shape[0])

        self.dirs = grid.directions().reshape(-1, 3).astype(np.float64)  # [G, 3]
        # [S*G, 3] birim yön fark vektörleri: (u_g - u_s) / c
        self._du_in = np.ascontiguousarray(
            ((self.dirs[None, :, :] - self.in_dirs[:, None, :]) / self.c).reshape(-1, 3),
            dtype=np.float64,
        )
        self._du_out = np.ascontiguousarray(
            ((self.dirs[None, :, :] - self.out_dirs[:, None, :]) / self.c).reshape(-1, 3),
            dtype=np.float64,
        )
        self._du_in_f32 = np.ascontiguousarray(self._du_in, dtype=np.float32)
        self._du_out_f32 = np.ascontiguousarray(self._du_out, dtype=np.float32)

        # Her FOV-içi kaynak için açı haritası [S_in, H, W] (derece)
        dots = np.clip(self.in_dirs @ self.dirs.T, -1.0, 1.0)
        self._ang_in = np.degrees(np.arccos(dots)).reshape(self.S_in, self.H, self.W)

        # Piksel alanı [H, W] (derece^2)
        if use_exact_solid_angle:
            self.cell_area_deg2 = pixel_solid_angle_deg2(grid)
        else:
            const_area = (grid.hfov_deg / max(grid.width - 1, 1)) * (
                grid.vfov_deg / max(grid.height - 1, 1)
            )
            self.cell_area_deg2 = np.full((self.H, self.W), const_area, dtype=np.float64)

        self._triu_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}

    def _triu(self, M: int) -> tuple[np.ndarray, np.ndarray]:
        if M not in self._triu_cache:
            self._triu_cache[M] = np.triu_indices(M, k=1)
        return self._triu_cache[M]

    def _pair_avg_cos_from_tau(self, tau: np.ndarray, band_name: str) -> np.ndarray:
        """Ön-hesaplanmış `tau` ([S*G, P]) üzerinden sum_{m<n} mean_f cos(2*pi*f*tau_p)."""
        if self.use_lut and band_name in self._band_luts:
            abs_tau = np.abs(tau)
            if float(abs_tau.max()) < self._lut_max_tau:
                lut = self._band_luts[band_name]
                u = abs_tau * np.float32(self._lut_inv_dt)
                i0 = u.astype(np.int32)
                frac = u - i0
                vals = lut[i0] + frac * (lut[i0 + 1] - lut[i0])
                return vals.sum(axis=-1, dtype=np.float64)
        tau64 = np.asarray(tau, dtype=np.float64)
        is_uni, f_mid, df, F = self._band_uni[band_name]
        if is_uni:
            return _dirichlet_cos_mean(tau64, f_mid, df, F).sum(axis=-1)
        freqs = self.bands[band_name]
        acc = np.zeros(tau64.shape[0], dtype=np.float64)
        for fk in freqs:
            acc += np.cos((2.0 * np.pi * float(fk)) * tau64).sum(axis=-1)
        return acc / float(F)

    def _compute_tau_pairs(self, pos_m: np.ndarray, which: str) -> tuple[np.ndarray, int]:
        pos = np.asarray(pos_m, dtype=np.float64)
        if pos.shape[1] == 2:
            pos = np.column_stack([pos, np.zeros(pos.shape[0], dtype=np.float64)])
        M = pos.shape[0]
        ti, tj = self._triu(M)
        dp = pos[ti] - pos[tj]  # [P, 3]
        if self.use_lut:
            du = self._du_in_f32 if which == "in" else self._du_out_f32
            return du @ dp.astype(np.float32).T, M
        du = self._du_in if which == "in" else self._du_out
        return du @ dp.T, M

    def _maps_from_tau(
        self, tau: np.ndarray, M: int, band_name: str, S: int
    ) -> tuple[np.ndarray, np.ndarray]:
        sum_c = self._pair_avg_cos_from_tau(tau, band_name)
        p_legacy = (2.0 / (M * (M - 1))) * sum_c
        p_true = (1.0 / M) + (2.0 / (M * M)) * sum_c
        return (
            p_true.reshape(S, self.H, self.W),
            p_legacy.reshape(S, self.H, self.W),
        )

    def psf_maps(
        self,
        pos_m: np.ndarray,
        band_name: str,
        which: str = "in",
    ) -> tuple[np.ndarray, np.ndarray]:
        """Hem gerçek (`P_true`) hem eski (`P_legacy`) PSF haritalarını [S, H, W] döndürür."""
        tau, M = self._compute_tau_pairs(pos_m, which)
        S = self.S_in if which == "in" else self.S_out
        return self._maps_from_tau(tau, M, band_name, S)

    def _evaluate_band_from_maps(
        self,
        in_true: np.ndarray,
        in_legacy: np.ndarray,
        out_true: np.ndarray,
        out_legacy: np.ndarray,
    ) -> dict:
        widths_true: list[float] = []
        widths_legacy: list[float] = []
        psls_true: list[float] = []
        psls_legacy: list[float] = []

        area_map = self.cell_area_deg2

        for s in range(self.S_in):
            ang = self._ang_in[s]
            pt = in_true[s]
            pl = in_legacy[s]

            area_t = float(np.sum(area_map[(pt >= 0.5) & (ang < 35.0)]))
            wt = float(2.0 * np.sqrt(area_t / np.pi))
            widths_true.append(wt)

            area_l = float(np.sum(area_map[(pl >= 0.5) & (ang < 35.0)]))
            wl = float(2.0 * np.sqrt(area_l / np.pi))
            widths_legacy.append(wl)

            lmt = (pt == maximum_filter(pt, size=3, mode="nearest")) & (ang > max(wt, 6.0))
            psls_true.append(
                float(10.0 * np.log10(max(float(pt[lmt].max()), 1e-6))) if lmt.any() else -60.0
            )

            lml = (pl == maximum_filter(pl, size=3, mode="nearest")) & (ang > max(wl, 6.0))
            psls_legacy.append(
                float(10.0 * np.log10(max(float(pl[lml].max()), 1e-3))) if lml.any() else -30.0
            )

        out_true_max_per_dir = np.max(out_true, axis=(1, 2))
        out_legacy_max_per_dir = np.max(out_legacy, axis=(1, 2))
        leaks_true_db = [float(10.0 * np.log10(max(float(v), 1e-6))) for v in out_true_max_per_dir]
        leaks_legacy_db = [float(10.0 * np.log10(max(float(v), 1e-3))) for v in out_legacy_max_per_dir]

        return {
            "mainlobe_width_deg": float(np.mean(widths_true)),
            "mainlobe_width_true_deg": float(np.mean(widths_true)),
            "mainlobe_width_legacy_deg": float(np.mean(widths_legacy)),
            "psl_worst_true_db": float(np.max(psls_true)),
            "psl_mean_true_db": float(np.mean(psls_true)),
            "psl_worst_legacy_db": float(np.max(psls_legacy)),
            "psl_mean_legacy_db": float(np.mean(psls_legacy)),
            "fov_leak_worst_true_db": float(np.max(leaks_true_db)),
            "fov_leak_mean_true_db": float(np.mean(leaks_true_db)),
            "fov_leak_worst_legacy_db": float(np.max(leaks_legacy_db)),
            "fov_leak_mean_legacy_db": float(np.mean(leaks_legacy_db)),
        }

    def evaluate_band(self, pos_m: np.ndarray, band_name: str) -> dict:
        """Tek bir frekans bandı için tüm gerçek ve eski ölçek PSF metriklerini hesaplar."""
        in_true, in_legacy = self.psf_maps(pos_m, band_name, which="in")
        out_true, out_legacy = self.psf_maps(pos_m, band_name, which="out")
        return self._evaluate_band_from_maps(in_true, in_legacy, out_true, out_legacy)

    def evaluate(self, pos_m: np.ndarray) -> dict:
        """Tüm bantları tek `tau` hesabıyla değerlendirir (hem bant-bazlı hem özet)."""
        tau_in, M = self._compute_tau_pairs(pos_m, "in")
        tau_out, _ = self._compute_tau_pairs(pos_m, "out")
        per_band = {}
        for b in self.bands:
            in_t, in_l = self._maps_from_tau(tau_in, M, b, self.S_in)
            out_t, out_l = self._maps_from_tau(tau_out, M, b, self.S_out)
            per_band[b] = self._evaluate_band_from_maps(in_t, in_l, out_t, out_l)
        bnames = list(self.bands.keys())
        summary = {
            "mainlobe_width_true_mean_deg": float(
                np.mean([per_band[b]["mainlobe_width_true_deg"] for b in bnames])
            ),
            "mainlobe_width_legacy_mean_deg": float(
                np.mean([per_band[b]["mainlobe_width_legacy_deg"] for b in bnames])
            ),
            "psl_worst_true_db": float(
                np.max([per_band[b]["psl_worst_true_db"] for b in bnames])
            ),
            "psl_mean_true_db": float(
                np.mean([per_band[b]["psl_mean_true_db"] for b in bnames])
            ),
            "psl_worst_legacy_db": float(
                np.max([per_band[b]["psl_worst_legacy_db"] for b in bnames])
            ),
            "psl_mean_legacy_db": float(
                np.mean([per_band[b]["psl_mean_legacy_db"] for b in bnames])
            ),
            "fov_leak_worst_true_db": float(
                np.max([per_band[b]["fov_leak_worst_true_db"] for b in bnames])
            ),
            "fov_leak_mean_true_db": float(
                np.mean([per_band[b]["fov_leak_mean_true_db"] for b in bnames])
            ),
            "fov_leak_worst_legacy_db": float(
                np.max([per_band[b]["fov_leak_worst_legacy_db"] for b in bnames])
            ),
        }
        return {"bands": per_band, "summary": summary}

    def evaluate_batch(self, positions_list: Sequence[np.ndarray]) -> list[dict]:
        """Çok sayıda yerleşimi ön-hesaplanmış yön tablolarıyla değerlendirir."""
        return [self.evaluate(pos) for pos in positions_list]


# Tekil önbellekli varsayılan değerlendiriciler
_DEFAULT_EVALUATOR: PSFEvaluator | None = None
_LEGACY_EVALUATOR: PSFEvaluator | None = None


def get_default_psf_evaluator() -> PSFEvaluator:
    global _DEFAULT_EVALUATOR
    if _DEFAULT_EVALUATOR is None:
        _DEFAULT_EVALUATOR = PSFEvaluator(
            grid=PRIMARY_GRID,
            bands=standard_band_freqs(),
            in_dirs=IN_DIRS,
            out_dirs=OUT_DIRS_STANDARD,
            use_exact_solid_angle=True,
            use_lut=True,
        )
    return _DEFAULT_EVALUATOR


def get_legacy_compat_evaluator() -> PSFEvaluator:
    """Tur 1 `experiments/optimize_layout.py` ile birebir uyumlu değerlendirici."""
    global _LEGACY_EVALUATOR
    if _LEGACY_EVALUATOR is None:
        legacy_bands = {
            "3-10 kHz": np.linspace(3000.0, 10000.0, 24),
            "2-7.5 kHz": np.linspace(2000.0, 7500.0, 24),
        }
        _LEGACY_EVALUATOR = PSFEvaluator(
            grid=LEGACY_GRID,
            bands=legacy_bands,
            in_dirs=IN_DIRS,
            out_dirs=OUT_DIRS_LEGACY,
            use_exact_solid_angle=False,
            use_lut=False,
        )
    return _LEGACY_EVALUATOR


def evaluate_psf(
    pos_m: np.ndarray,
    evaluator: PSFEvaluator | None = None,
) -> dict:
    """Tek yerleşim için standart Tur 2 PSF ölçütlerini (48×36, band_3_10 & band_3_14) döndürür."""
    ev = evaluator if evaluator is not None else get_default_psf_evaluator()
    return ev.evaluate(pos_m)


def evaluate_psf_batch(
    positions_list: Sequence[np.ndarray],
    evaluator: PSFEvaluator | None = None,
) -> list[dict]:
    """Yerleşim listesini toplu değerlendirir (`@families` ve `@optimizer` için)."""
    ev = evaluator if evaluator is not None else get_default_psf_evaluator()
    return ev.evaluate_batch(positions_list)


def evaluate_psf_legacy_compat(pos_m: np.ndarray) -> dict:
    """Tur 1 `experiments/optimize_layout.py` ölçeğini (32×24, 3–10 + 2–7,5 kHz) birebir üretir."""
    ev = get_legacy_compat_evaluator()
    res = ev.evaluate(pos_m)
    s = res["summary"]
    b310 = res["bands"]["3-10 kHz"]
    return {
        "genislik": s["mainlobe_width_legacy_mean_deg"],
        "yan_lob": s["psl_worst_legacy_db"],
        "yan_lob_ort": s["psl_mean_legacy_db"],
        "sizinti": s["fov_leak_worst_legacy_db"],
        "band_3_10_psl_worst_true_db": b310["psl_worst_true_db"],
        "band_3_10_psl_worst_legacy_db": b310["psl_worst_legacy_db"],
        "detail": res,
    }
