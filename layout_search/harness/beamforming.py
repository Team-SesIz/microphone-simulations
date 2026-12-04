"""STFT-PHAT + CSM-PHAT + DAS hızlı frekans-uzayı beamformer (`gcc_ifft` L=8 & `hermitian_gemv`).

`research/perf/fast_beamformer.py` motorunu ve `research/patches/dsp-audit-fixes.diff`
içindeki `peak()` düzeltmelerini tek bir temiz sınıfta birleştirir; `acam/` klasörüne
dokunmaz.

Kritik matematiksel fark:
    - CSM-PHAT (`weighting="csm_phat"` veya `"phat"`):
        Önce bloklar üzerinden R_f = (1/B) sum_b X_{b,f} X_{b,f}^H ortalanır,
        sonra eleman bazında |R_{f,mn}|'ye bölünür. Kısmi bantta gürültüyü büyütür
        ve iki kaynakta pozitif yarı-belirliliği (PSD) bozar (min_eig < 0).
    - STFT-PHAT (`weighting="stft_phat"`, Tur 2 birincil):
        Her STFT bloğunda her kanal birim faz vektörüne bölünür:
            X~_{b,f,m} = X_{b,f,m} / (|X_{b,f,m}| + eps)
        Böylece blok-başına çapraz spektrum:
            X~_{b,f,m} X~^*_{b,f,n} = (X_{b,f,m} X^*_{b,f,n}) / ((|X_{b,f,m}|+eps)(|X_{b,f,n}|+eps))
        tam GCC-PHAT'tır ve R^{STFT-PHAT}_f = (1/B) sum_b X~_{b,f} X~_{b,f}^H
        O(B·F·M) sürede garantili Hermitian pozitif yarı-belirli (min_eig >= 0) matris üretir.
"""
from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal, Optional

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy import fft as sp_fft
from scipy.ndimage import maximum_filter

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam.beamformer import C_SOUND, GridConfig, angle_between_deg  # noqa: E402

WeightingType = Literal["stft_phat", "csm_phat", "phat", "none"]
MethodType = Literal["gcc_ifft", "hermitian_gemv", "blas_complex"]


@dataclass
class HarnessBeamformerConfig:
    mic_pos: np.ndarray                          # [M, 3] metre
    fs: int = 48000
    nfft: int = 512
    f_lo: float = 3000.0
    f_hi: float = 10000.0
    weighting: WeightingType = "stft_phat"       # Tur 2 birincil: STFT-PHAT
    remove_diag: bool = False                    # False: gerçek ölçek (>= 0, PSD); True: eski ölçek
    focus_distance: Optional[float] = None
    grid: GridConfig = field(
        default_factory=lambda: GridConfig(width=48, height=36, hfov_deg=60.0, vfov_deg=45.0)
    )
    c: float = C_SOUND
    remove_dc: bool = False
    eps: float = 1e-12


def _refine_parabolic(a: float, b: float, cc: float) -> float:
    """`dsp-audit-fixes.diff` yamalı parabolik alt-hücre tepe iyileştirmesi."""
    fa, fb, fc = float(a), float(b), float(cc)
    den = (fa - fb) + (fc - fb)
    if den >= 0.0:
        return 0.0
    return float(np.clip(0.5 * (fa - fc) / den, -0.5, 0.5))


class HarnessBeamformer:
    """STFT-PHAT destekli, `gcc_ifft` / `hermitian_gemv` hızlandırılmış beamformer."""

    def __init__(
        self,
        cfg: HarnessBeamformerConfig,
        method: MethodType = "gcc_ifft",
        fft_backend: Literal["scipy", "numpy"] = "scipy",
        ifft_oversample: int = 8,
    ):
        self.cfg = cfg
        self.method: MethodType = method
        self.fft_backend = fft_backend
        self.ifft_oversample = int(ifft_oversample)
        self._eps = np.float32(cfg.eps)

        pos = np.asarray(cfg.mic_pos, dtype=np.float64)
        if pos.ndim != 2 or pos.shape[1] not in (2, 3):
            raise ValueError(f"mic_pos şekli [M, 2] veya [M, 3] olmalı, gelen: {pos.shape}")
        if pos.shape[1] == 2:
            pos = np.column_stack([pos, np.zeros(pos.shape[0], dtype=np.float64)])
        self.mic_pos = pos
        self.M = int(pos.shape[0])

        freqs = np.fft.rfftfreq(cfg.nfft, 1.0 / cfg.fs)
        self.bins = np.where((freqs >= cfg.f_lo) & (freqs <= cfg.f_hi))[0]
        if self.bins.size == 0:
            raise ValueError("Seçilen frekans bandında hiç FFT bini yok")
        self.freqs = freqs[self.bins]
        self.F = int(self.bins.size)

        if self.F == 1 or np.all(np.diff(self.bins) == 1):
            self._bin_slice: slice | np.ndarray = slice(int(self.bins[0]), int(self.bins[-1]) + 1)
        else:
            self._bin_slice = self.bins

        self.window = np.hanning(cfg.nfft).astype(np.float32)
        self.dirs = cfg.grid.directions().reshape(-1, 3)  # [G, 3]
        self.G = int(self.dirs.shape[0])

        self._tau = self._compute_tau()  # [G, M] float64
        self._triu_i, self._triu_j = np.triu_indices(self.M, k=1)
        self.n_pairs = int(self._triu_i.size)

        self.A: np.ndarray | None = None
        self._W: np.ndarray | None = None
        self._z_buf: np.ndarray | None = None
        self._gcc_pad: np.ndarray | None = None

        if method == "blas_complex":
            phase = -2j * np.pi * self.freqs[None, :, None] * self._tau[:, None, :]
            A = (np.exp(phase) / np.sqrt(self.M)).astype(np.complex64)
            self.A = A
            self._A_fgm = np.ascontiguousarray(np.transpose(A, (1, 0, 2)))
            self._A_conj_fgm = np.ascontiguousarray(self._A_fgm.conj())
        elif method == "hermitian_gemv":
            self._init_hermitian_gemv()
        elif method == "gcc_ifft":
            self._init_gcc_ifft()
            self._z_buf = np.zeros((self.n_pairs, self._n_pad // 2 + 1), dtype=np.complex64)
            self._gcc_pad = np.empty((self.n_pairs, self._n_pad + 3), dtype=np.float32)
        else:
            raise ValueError(f"Bilinmeyen method: {method!r}")

    def _compute_tau(self) -> np.ndarray:
        cfg = self.cfg
        if cfg.focus_distance is None:
            return -(self.dirs @ self.mic_pos.T) / cfg.c
        src = self.dirs * float(cfg.focus_distance)
        dist = np.linalg.norm(src[:, None, :] - self.mic_pos[None], axis=-1)
        return (dist - float(cfg.focus_distance)) / cfg.c

    def _init_hermitian_gemv(self) -> None:
        dtau = self._tau[:, self._triu_i] - self._tau[:, self._triu_j]  # [G, P]
        phi = (2.0 * np.pi) * dtau[:, :, None] * self.freqs[None, None, :]
        scale = 2.0 / self.M
        pf = self.n_pairs * self.F
        W = np.empty((self.G, 2 * pf), dtype=np.float32)
        W[:, :pf] = (scale * np.cos(phi)).reshape(self.G, pf).astype(np.float32)
        W[:, pf:] = (-scale * np.sin(phi)).reshape(self.G, pf).astype(np.float32)
        self._W = np.ascontiguousarray(W)

    def _init_gcc_ifft(self) -> None:
        L = self.ifft_oversample
        nfft = self.cfg.nfft
        self._n_pad = L * nfft

        self._has_dc = bool(self.bins[0] == 0)
        self._has_nyq_exact = bool(L == 1 and self.bins[-1] == nfft // 2)

        dtau = self._tau[:, self._triu_i] - self._tau[:, self._triu_j]  # [G, P]
        u = np.mod((dtau.T * (self.cfg.fs * L)), self._n_pad)  # [P, G]
        i0 = np.floor(u).astype(np.int64)
        t = (u - i0).astype(np.float32)

        tm1 = t - 1.0
        tm2 = t - 2.0
        tp1 = t + 1.0
        self._w0 = np.ascontiguousarray((-t * tm1 * tm2) * (1.0 / 6.0))
        self._w1 = np.ascontiguousarray((tp1 * tm1 * tm2) * 0.5)
        self._w2 = np.ascontiguousarray((-tp1 * t * tm2) * 0.5)
        self._w3 = np.ascontiguousarray((tp1 * t * tm1) * (1.0 / 6.0))

        stride = self._n_pad + 3
        base = (np.arange(self.n_pairs, dtype=np.int32) * stride)[:, None]
        self._idx = np.ascontiguousarray(base + i0.astype(np.int32))
        self._gcc_scale = np.float32(self._n_pad / self.M)

    def precomputed_memory_bytes(self) -> int:
        """Ön-hesaplanmış yönlendirme/interpolasyon tablolarının bellek boyutu (bayt)."""
        if self.method == "gcc_ifft":
            arrs = [self._w0, self._w1, self._w2, self._w3, self._idx, self._z_buf, self._gcc_pad]
            return int(sum(a.nbytes for a in arrs if a is not None))
        if self.method == "hermitian_gemv":
            return int(self._W.nbytes) if self._W is not None else 0
        return int(self._A_fgm.nbytes + self._A_conj_fgm.nbytes)

    # ---------------------------------------------------------------- STFT & CSM
    def _stft_band(self, frame: np.ndarray) -> tuple[np.ndarray, int]:
        nfft = self.cfg.nfft
        hop = nfft // 2
        x = np.asarray(frame, dtype=np.float32)
        if x.ndim != 2 or x.shape[0] != self.M:
            raise ValueError(f"[{self.M}, N] bekleniyordu, {x.shape} geldi")
        if x.shape[1] < nfft:
            raise ValueError(f"Kare en az {nfft} örnek olmalı")
        if self.cfg.remove_dc:
            x = x - np.mean(x, axis=1, keepdims=True)
        views = sliding_window_view(x, nfft, axis=1)[:, ::hop, :]
        n_blocks = int(views.shape[1])
        blocks = views * self.window
        if self.fft_backend == "scipy":
            X = sp_fft.rfft(blocks, axis=-1)[..., self._bin_slice]
        else:
            X = np.fft.rfft(blocks, axis=-1)[..., self._bin_slice].astype(np.complex64, copy=False)
        return X, n_blocks

    def _csm_from_stft(self, X: np.ndarray, n_blocks: int) -> np.ndarray:
        X_fmb = np.ascontiguousarray(np.transpose(X, (2, 0, 1)))  # [F, M, B]
        inv_b = np.float32(1.0 / n_blocks)
        R = np.matmul(X_fmb, X_fmb.conj().swapaxes(-1, -2))
        R *= inv_b
        return R.astype(np.complex64, copy=False)

    def csm(self, frame: np.ndarray) -> np.ndarray:
        """Ham çapraz spektral matris [F, M, M] (complex64)."""
        X, n_blocks = self._stft_band(frame)
        return self._csm_from_stft(X, n_blocks)

    def stft_phat_csm(self, frame: np.ndarray) -> np.ndarray:
        """Blok bazlı STFT-PHAT CSM [F, M, M] (garantili Hermitian PSD, min_eig >= 0)."""
        X, n_blocks = self._stft_band(frame)
        Xn = X / (np.abs(X) + self._eps)
        return self._csm_from_stft(Xn, n_blocks)

    def csm_phat_csm(self, frame: np.ndarray) -> np.ndarray:
        """Eski CSM-PHAT matrisi [F, M, M] (ortalama sonrası |R|'ye bölünmüş, PSD bozulabilir)."""
        R = self.csm(frame)
        return (R / (np.abs(R) + self._eps)).astype(np.complex64, copy=False)

    def effective_csm(self, frame: np.ndarray) -> np.ndarray:
        """`cfg.weighting` ayarına karşılık gelen ağırlıklandırılmış CSM [F, M, M]."""
        w = self.cfg.weighting
        if w == "stft_phat":
            return self.stft_phat_csm(frame)
        if w in ("csm_phat", "phat"):
            return self.csm_phat_csm(frame)
        if w == "none":
            return self.csm(frame)
        raise ValueError(f"Bilinmeyen weighting: {w!r}")

    def _pairs_from_stft(
        self, X: np.ndarray, n_blocks: int, need_diag: bool
    ) -> tuple[np.ndarray, np.ndarray | None]:
        inv_b = np.float32(1.0 / n_blocks)
        Xi = X[self._triu_i]
        Xj = X[self._triu_j]
        xr_i, xi_i = Xi.real, Xi.imag
        xr_j, xi_j = Xj.real, Xj.imag
        re = np.einsum("pbf,pbf->pf", xr_i, xr_j) + np.einsum("pbf,pbf->pf", xi_i, xi_j)
        im = np.einsum("pbf,pbf->pf", xi_i, xr_j) - np.einsum("pbf,pbf->pf", xr_i, xi_j)
        R_pairs = (re + 1j * im).astype(np.complex64)
        R_pairs *= inv_b
        if not need_diag:
            return R_pairs, None
        diag = (
            np.einsum("mbf,mbf->mf", X.real, X.real) + np.einsum("mbf,mbf->mf", X.imag, X.imag)
        ) * inv_b
        return R_pairs, diag.astype(np.float32, copy=False)

    # ---------------------------------------------------------------- Değerlendirme
    def _eval_from_pairs(self, R_pairs: np.ndarray, diag_sum: float) -> np.ndarray:
        if self.method == "hermitian_gemv":
            pf = self.n_pairs * self.F
            r_vec = np.empty(2 * pf, dtype=np.float32)
            r_vec[:pf] = R_pairs.real.ravel()
            r_vec[pf:] = R_pairs.imag.ravel()
            P = self._W @ r_vec
        elif self.method == "gcc_ifft":
            Z = self._z_buf
            Z.fill(0)
            Z[:, self._bin_slice] = R_pairs
            if self._has_dc:
                Z[:, 0] *= np.float32(2.0)
            if self._has_nyq_exact:
                Z[:, self.cfg.nfft // 2] *= np.float32(2.0)
            gcc = sp_fft.irfft(Z, n=self._n_pad, axis=-1)
            pad = self._gcc_pad
            pad[:, 1:-2] = gcc
            pad[:, 0] = gcc[:, -1]
            pad[:, -2:] = gcc[:, :2]
            gcc_flat = pad.ravel()
            idx = self._idx
            vals = (
                self._w0 * gcc_flat[idx]
                + self._w1 * gcc_flat[idx + 1]
                + self._w2 * gcc_flat[idx + 2]
                + self._w3 * gcc_flat[idx + 3]
            )
            P = vals.sum(axis=0) * self._gcc_scale
        else:
            raise RuntimeError(f"_eval_from_pairs desteklenmiyor: {self.method}")

        if diag_sum != 0.0:
            P = P + np.float32(diag_sum)
        g = self.cfg.grid
        np.maximum(P, 0.0, out=P)
        return P.reshape(g.height, g.width)

    def process_from_csm(
        self,
        R: np.ndarray,
        apply_weighting: bool = False,
        remove_diag: bool | None = None,
    ) -> np.ndarray:
        """`@algo` kancası: dışarıda işlenmiş herhangi bir [F, M, M] CSM'den hızlı ısı haritası.

        Parametreler:
            R               : [F, M, M] kompleks CSM matrisi.
            apply_weighting : True ise `cfg.weighting in ("csm_phat", "phat")` için CSM-PHAT uygular.
                              Varsayılan False (R zaten STFT-PHAT veya özel yöntemle işlenmiştir).
            remove_diag     : None ise `cfg.remove_diag` kullanılır.
        """
        rm_diag = self.cfg.remove_diag if remove_diag is None else bool(remove_diag)
        do_csm_phat = bool(apply_weighting and self.cfg.weighting in ("csm_phat", "phat"))

        if self.method == "blas_complex":
            R_work = np.array(R, dtype=np.complex64, copy=True)
            if do_csm_phat:
                R_work /= np.abs(R_work) + self._eps
            if rm_diag:
                idx = np.arange(self.M)
                R_work[:, idx, idx] = 0
            Y = np.matmul(self._A_conj_fgm, R_work)
            P = (
                np.einsum("fgm,fgm->g", Y.real, self._A_fgm.real)
                - np.einsum("fgm,fgm->g", Y.imag, self._A_fgm.imag)
            )
            g = self.cfg.grid
            return np.maximum(P, 0.0).reshape(g.height, g.width)

        R_work = np.asarray(R, dtype=np.complex64)
        R_u = R_work[:, self._triu_i, self._triu_j]  # [F, P]
        R_l = R_work[:, self._triu_j, self._triu_i]  # [F, P]
        if do_csm_phat:
            R_u = R_u / (np.abs(R_u) + self._eps)
            R_l = R_l / (np.abs(R_l) + self._eps)
        R_pairs = np.ascontiguousarray((0.5 * (R_u + R_l.conj())).T)  # [P, F]

        diag_sum = 0.0
        if not rm_diag:
            idx = np.arange(self.M)
            d = R_work[:, idx, idx]
            if do_csm_phat:
                d = d / (np.abs(d) + self._eps)
            diag_sum = float(np.sum(d.real)) / self.M

        return self._eval_from_pairs(R_pairs, diag_sum)

    def from_csm(self, R: np.ndarray) -> np.ndarray:
        """CSM matrisinden ısı haritası (`acam.Beamformer.from_csm` uyumlu).

        Not: `weighting="stft_phat"` durumunda `R`'nin `stft_phat_csm(frame)` ile üretilmiş
        olduğu kabul edilir (tekrar CSM-PHAT uygulanmaz).
        """
        apply_w = self.cfg.weighting in ("csm_phat", "phat")
        return self.process_from_csm(R, apply_weighting=apply_w, remove_diag=self.cfg.remove_diag)

    def process(self, frame: np.ndarray) -> np.ndarray:
        """Tek adımda [M, N] ses karesinden [H, W] ısı haritası üretir."""
        w = self.cfg.weighting
        if self.method == "blas_complex":
            return self.process_from_csm(
                self.effective_csm(frame), apply_weighting=False, remove_diag=self.cfg.remove_diag
            )

        X, n_blocks = self._stft_band(frame)
        need_diag = not self.cfg.remove_diag

        if w == "stft_phat":
            Xn = X / (np.abs(X) + self._eps)
            R_pairs, diag = self._pairs_from_stft(Xn, n_blocks, need_diag=need_diag)
            diag_sum = 0.0 if diag is None else float(np.sum(diag)) / self.M
            return self._eval_from_pairs(R_pairs, diag_sum)

        R_pairs, diag = self._pairs_from_stft(X, n_blocks, need_diag=need_diag)
        if w in ("csm_phat", "phat"):
            R_pairs /= np.abs(R_pairs) + self._eps
            diag_sum = 0.0
            if diag is not None:
                diag = diag / (np.abs(diag) + self._eps)
                diag_sum = float(np.sum(diag)) / self.M
            return self._eval_from_pairs(R_pairs, diag_sum)

        if w == "none":
            diag_sum = 0.0 if diag is None else float(np.sum(diag)) / self.M
            return self._eval_from_pairs(R_pairs, diag_sum)

        raise ValueError(f"Bilinmeyen weighting: {w!r}")

    # ---------------------------------------------------------------- Tepe bulma (yamalı)
    def _cell_to_peak_dict(self, heatmap: np.ndarray, r: int, c: int) -> dict:
        H, W = heatmap.shape
        dc = _refine_parabolic(heatmap[r, c - 1], heatmap[r, c], heatmap[r, c + 1]) if 0 < c < W - 1 else 0.0
        dr = _refine_parabolic(heatmap[r - 1, c], heatmap[r, c], heatmap[r + 1, c]) if 0 < r < H - 1 else 0.0
        g = self.cfg.grid
        tx = np.tan(np.radians(g.hfov_deg) / 2.0) * (-1.0 + 2.0 * (c + dc) / (W - 1)) if W > 1 else 0.0
        ty = np.tan(np.radians(g.vfov_deg) / 2.0) * (1.0 - 2.0 * (r + dr) / (H - 1)) if H > 1 else 0.0
        u = np.array([tx, ty, 1.0], dtype=np.float64)
        u /= np.linalg.norm(u)
        val = float(heatmap[r, c])
        return {
            "row": float(r + dr),
            "col": float(c + dc),
            "dir": u,
            "az_deg": float(np.degrees(np.arctan2(u[0], u[2]))),
            "el_deg": float(np.degrees(np.arcsin(np.clip(u[1], -1.0, 1.0)))),
            "value": val,
            "is_zero": bool(val <= 0.0),
        }

    def peak(self, heatmap: np.ndarray) -> dict:
        """`dsp-audit-fixes.diff` düzeltmeli tepe bulucu (1×1 / plato / sıfır güvenli)."""
        hm = np.asarray(heatmap, dtype=np.float64)
        r, c = np.unravel_index(int(np.argmax(hm)), hm.shape)
        return self._cell_to_peak_dict(hm, int(r), int(c))

    def top_peaks(
        self,
        heatmap: np.ndarray,
        k: int = 2,
        min_sep_deg: float = 6.0,
    ) -> list[dict]:
        """En güçlü ve birbirinden en az `min_sep_deg` ayrı `k` yerel tepeyi döndürür.

        Her yerel tepe parabolik alt-hücre iyileştirmesiyle döndürülür.
        """
        hm = np.asarray(heatmap, dtype=np.float64)
        lm = (hm == maximum_filter(hm, size=3, mode="nearest")) & (hm > 0.0)
        if not lm.any():
            return []
        coords = np.argwhere(lm)
        vals = hm[lm]
        order = np.argsort(vals)[::-1]
        selected: list[dict] = []
        for idx in order:
            r, c = int(coords[idx, 0]), int(coords[idx, 1])
            cand = self._cell_to_peak_dict(hm, r, c)
            if all(angle_between_deg(cand["dir"], p["dir"]) >= min_sep_deg for p in selected):
                selected.append(cand)
                if len(selected) >= k:
                    break
        return selected
