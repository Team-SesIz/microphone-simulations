"""Hızlı frekans-uzayı delay-and-sum / SRP-PHAT beamformer implementasyonları.

`acam.Beamformer` ile aynı arayüzü (`csm`, `from_csm`, `process`, `peak`) sunar
ve sayısal olarak denk çıktılar üretir (bağıl fark <= 1e-4).

Desteklenen yöntemler (`method` parametresi):
- "hermitian_gemv" : Üst üçgen (Hermitian simetri) çift CSM + tek gerçek float32
                     BLAS SGEMV (`W @ r`). Tam eşdeğer (float32 yuvarlama ~1e-6).
- "gcc_ifft"       : Üst üçgen çift CSM + aşırı örneklenmiş `scipy.fft.irfft` +
                     4-noktalı kübik Lagrange interpolasyonu. Frekans bin sayısı
                     F'ten neredeyse bağımsız ve L2 önbellek dostu (ARM/UNO Q için ideal).
- "blas_complex"   : `scipy.fft` (complex64) + toplu kompleks BLAS (`@`) ile
                     hem CSM hem beamforming.
- "fft_csm_only"   : Yalnızca sıfır-kopya pencereleme + `scipy.fft` + BLAS CSM
                     optimizasyonu (ablation / adım karşılaştırması için).
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Literal

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy import fft as sp_fft

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from acam.beamformer import Beamformer, BeamformerConfig, GridConfig  # noqa: E402

MethodType = Literal["hermitian_gemv", "gcc_ifft", "blas_complex", "fft_csm_only"]


class FastBeamformer(Beamformer):
    """`acam.Beamformer`'ın hızlandırılmış ve sayısal olarak denk alt sınıfı."""

    def __init__(
        self,
        cfg: BeamformerConfig,
        method: MethodType = "gcc_ifft",
        fft_backend: Literal["scipy", "numpy"] = "scipy",
        ifft_oversample: int = 8,
    ):
        self.cfg = cfg
        self.method: MethodType = method
        self.fft_backend = fft_backend
        self.ifft_oversample = int(ifft_oversample)

        self.mic_pos = np.asarray(cfg.mic_pos, dtype=np.float64)
        self.M = self.mic_pos.shape[0]
        freqs = np.fft.rfftfreq(cfg.nfft, 1.0 / cfg.fs)
        self.bins = np.where((freqs >= cfg.f_lo) & (freqs <= cfg.f_hi))[0]
        if self.bins.size == 0:
            raise ValueError("Seçilen frekans bandında hiç FFT bini yok")
        self.freqs = freqs[self.bins]
        self.F = int(self.bins.size)

        # Bitişik frekans bandı dilimi (kopyasız dilimleme için)
        if self.F == 1 or np.all(np.diff(self.bins) == 1):
            self._bin_slice: slice | np.ndarray = slice(int(self.bins[0]), int(self.bins[-1]) + 1)
        else:
            self._bin_slice = self.bins

        self.window = np.hanning(cfg.nfft).astype(np.float32)
        self.dirs = cfg.grid.directions().reshape(-1, 3)  # [G, 3]
        self.G = int(self.dirs.shape[0])

        # Gecikmeler tau: [G, M] (float64 hassasiyetinde hesaplanır)
        self._tau = self._compute_tau()

        # Üst üçgen mikrofon çiftleri (m < n)
        self._triu_i, self._triu_j = np.triu_indices(self.M, k=1)
        self.n_pairs = int(self._triu_i.size)

        # Yönteme özgü ön-hesaplamalar
        self.A = None  # sadece ihtiyaç duyan yöntemlerde hesaplanır
        if method in ("blas_complex", "fft_csm_only"):
            phase = -2j * np.pi * self.freqs[None, :, None] * self._tau[:, None, :]
            A = (np.exp(phase) / np.sqrt(self.M)).astype(np.complex64)
            self.A = A
            if method == "blas_complex":
                # [F, G, M] bitişik kompleks yönlendirme matrisi (batched CGEMM için)
                self._A_fgm = np.ascontiguousarray(np.transpose(A, (1, 0, 2)))
                self._A_conj_fgm = np.ascontiguousarray(self._A_fgm.conj())
        elif method == "hermitian_gemv":
            self._init_hermitian_gemv()
        elif method == "gcc_ifft":
            self._init_gcc_ifft()
        else:
            raise ValueError(f"Bilinmeyen yöntem: {method}")

        # Çalışma tamponları (gcc_ifft için tekrar ayırmayı önler)
        self._z_buf: np.ndarray | None = None
        self._gcc_pad: np.ndarray | None = None
        if method == "gcc_ifft":
            self._z_buf = np.zeros((self.n_pairs, self._n_pad // 2 + 1), dtype=np.complex64)
            self._gcc_pad = np.empty((self.n_pairs, self._n_pad + 3), dtype=np.float32)

    def _compute_tau(self) -> np.ndarray:
        cfg = self.cfg
        if cfg.focus_distance is None:
            return -(self.dirs @ self.mic_pos.T) / cfg.c  # [G, M]
        src = self.dirs * cfg.focus_distance
        dist = np.linalg.norm(src[:, None, :] - self.mic_pos[None], axis=-1)
        return (dist - cfg.focus_distance) / cfg.c

    def _init_hermitian_gemv(self) -> None:
        """Üst üçgen çiftler için tek gerçek float32 SGEMV matrisi W: [G, 2*P*F].

        P_off(g) = sum_{p, f} (2/M) * Re(exp(+j 2*pi*f*(tau_m - tau_n)) * R_{p, f})
                 = sum_{p, f} [ (2/M) cos(phi) * Re(R) - (2/M) sin(phi) * Im(R) ]
        """
        dtau = self._tau[:, self._triu_i] - self._tau[:, self._triu_j]  # [G, P]
        # phi: [G, P, F]
        phi = (2.0 * np.pi) * dtau[:, :, None] * self.freqs[None, None, :]
        scale = 2.0 / self.M
        pf = self.n_pairs * self.F
        W = np.empty((self.G, 2 * pf), dtype=np.float32)
        W[:, :pf] = (scale * np.cos(phi)).reshape(self.G, pf).astype(np.float32)
        W[:, pf:] = (-scale * np.sin(phi)).reshape(self.G, pf).astype(np.float32)
        self._W = np.ascontiguousarray(W)

    def _init_gcc_ifft(self) -> None:
        """Aşırı örneklenmiş irfft + 4-noktalı kübik Lagrange interpolasyonu tabloları."""
        L = self.ifft_oversample
        nfft = self.cfg.nfft
        self._n_pad = L * nfft

        # DC bin (k=0) irfft'te 1x ağırlık alır; off-diagonal çiftte 2x gereklidir
        self._has_dc = bool(self.bins[0] == 0)
        self._has_nyq_exact = bool(L == 1 and self.bins[-1] == nfft // 2)

        # Çift başına gecikme örneği: delta_s = (tau_i - tau_j) * fs * L  [P, G]
        dtau = self._tau[:, self._triu_i] - self._tau[:, self._triu_j]  # [G, P]
        u = np.mod((dtau.T * (self.cfg.fs * L)), self._n_pad)  # [P, G]
        i0 = np.floor(u).astype(np.int64)
        t = (u - i0).astype(np.float32)  # [P, G] in [0, 1)

        # 4-noktalı kübik Lagrange ağırlıkları (i0-1, i0, i0+1, i0+2)
        tm1 = t - 1.0
        tm2 = t - 2.0
        tp1 = t + 1.0
        self._w0 = np.ascontiguousarray((-t * tm1 * tm2) * (1.0 / 6.0))
        self._w1 = np.ascontiguousarray((tp1 * tm1 * tm2) * 0.5)
        self._w2 = np.ascontiguousarray((-tp1 * t * tm2) * 0.5)
        self._w3 = np.ascontiguousarray((tp1 * t * tm1) * (1.0 / 6.0))

        # Döngüsel halo dolgulu [P, n_pad + 3] düzleştirilmiş tek int32 taban indeksi
        # Sütun i0 -> (i0-1 mod n_pad), i0+1 -> i0, i0+2 -> (i0+1), i0+3 -> (i0+2)
        stride = self._n_pad + 3
        base = (np.arange(self.n_pairs, dtype=np.int32) * stride)[:, None]
        self._idx = np.ascontiguousarray(base + i0.astype(np.int32))
        self._gcc_scale = np.float32(self._n_pad / self.M)

    # ---------------------------------------------------------------- STFT
    def _stft_band(self, frame: np.ndarray) -> tuple[np.ndarray, int]:
        """Sıfır-kopya pencereleme + rfft + sadece f_lo..f_hi bandı.

        Dönüş: (X, n_blocks), X şekli [M, B, F], dtype complex64.
        """
        nfft = self.cfg.nfft
        hop = nfft // 2
        frame = np.asarray(frame, dtype=np.float32)
        if frame.shape[0] != self.M:
            raise ValueError(f"{self.M} kanal bekleniyordu, {frame.shape[0]} geldi")
        if frame.shape[1] < nfft:
            raise ValueError(f"Kare en az {nfft} örnek olmalı")
        # Zero-copy sliding window view: [M, B, nfft]
        views = sliding_window_view(frame, nfft, axis=1)[:, ::hop, :]
        n_blocks = int(views.shape[1])
        blocks = views * self.window  # tek geçişli kopya + pencere, float32
        if self.fft_backend == "scipy":
            X = sp_fft.rfft(blocks, axis=-1)[..., self._bin_slice]
        else:
            X = np.fft.rfft(blocks, axis=-1)[..., self._bin_slice].astype(np.complex64, copy=False)
        return X, n_blocks

    # ---------------------------------------------------------------- CSM
    def csm(self, frame: np.ndarray) -> np.ndarray:
        """Tam çapraz spektral matris [F, M, M] (complex64) - BLAS matmul ile."""
        X, n_blocks = self._stft_band(frame)
        # X: [M, B, F] -> X_fmb: [F, M, B]
        X_fmb = np.ascontiguousarray(np.transpose(X, (2, 0, 1)))
        inv_b = np.float32(1.0 / n_blocks)
        R = np.matmul(X_fmb, X_fmb.conj().swapaxes(-1, -2))
        R *= inv_b
        return R.astype(np.complex64, copy=False)

    def _csm_pairs(self, frame: np.ndarray) -> tuple[np.ndarray, np.ndarray | None]:
        """Yalnızca üst üçgen çiftlerin çapraz spektrumu [P, F] (+ opsiyonel köşegen [M, F])."""
        X, n_blocks = self._stft_band(frame)  # [M, B, F], complex64
        inv_b = np.float32(1.0 / n_blocks)

        # X_mfb: [M, F, B] -> çift çarpımını BLAS veya vektörlü iç çarpım ile hesapla
        # B küçük (8..37) ve M=6 iken X[i] * X[j].conj() eksen-1 toplamı çok hızlı ve önbellek dostudur
        Xi = X[self._triu_i]  # [P, B, F]
        Xj = X[self._triu_j]  # [P, B, F]
        # Real/imag ayrık çarpım complex64 conj kopyasından kaçınır:
        # (a+jb)(c-jd) = (ac+bd) + j(bc-ad)
        xr_i, xi_i = Xi.real, Xi.imag
        xr_j, xi_j = Xj.real, Xj.imag
        re = np.einsum("pbf,pbf->pf", xr_i, xr_j) + np.einsum("pbf,pbf->pf", xi_i, xi_j)
        im = np.einsum("pbf,pbf->pf", xi_i, xr_j) - np.einsum("pbf,pbf->pf", xr_i, xi_j)
        R_pairs = (re + 1j * im).astype(np.complex64)
        R_pairs *= inv_b

        if self.cfg.remove_diag:
            return R_pairs, None
        # Köşegen otospektrumlar: [M, F] (gerçek pozitif)
        diag = (np.einsum("mbf,mbf->mf", X.real, X.real) + np.einsum("mbf,mbf->mf", X.imag, X.imag)) * inv_b
        return R_pairs, diag.astype(np.float32, copy=False)

    # ---------------------------------------------------------------- from_csm
    def _eval_from_pairs(self, R_pairs: np.ndarray, diag_sum: float) -> np.ndarray:
        """Üst üçgen çiftler [P, F] (ve köşegen toplamı) üzerinden ısı haritası [H, W]."""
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
            gcc = sp_fft.irfft(Z, n=self._n_pad, axis=-1)  # [P, n_pad], float32
            pad = self._gcc_pad
            pad[:, 1:-2] = gcc
            pad[:, 0] = gcc[:, -1]
            pad[:, -2:] = gcc[:, :2]
            gcc_flat = pad.ravel()
            idx = self._idx
            # 4-noktalı kübik Lagrange interpolasyonu ve tüm çiftler üzerinden toplama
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

    def from_csm(self, R: np.ndarray) -> np.ndarray:
        """CSM [F, M, M] matrisinden ısı haritası [H, W]."""
        if self.method == "fft_csm_only":
            return super().from_csm(R)

        if self.method == "blas_complex":
            R_work = np.array(R, dtype=np.complex64, copy=True)
            if self.cfg.weighting == "phat":
                R_work /= np.abs(R_work) + np.float32(1e-12)
            if self.cfg.remove_diag:
                idx = np.arange(self.M)
                R_work[:, idx, idx] = 0
            # Y = A^* @ R  ([F, G, M] @ [F, M, M] -> [F, G, M])
            Y = np.matmul(self._A_conj_fgm, R_work)
            # Re(sum_{f,m} Y_{f,g,m} * A_{f,g,m})
            P = (
                np.einsum("fgm,fgm->g", Y.real, self._A_fgm.real)
                - np.einsum("fgm,fgm->g", Y.imag, self._A_fgm.imag)
            )
            g = self.cfg.grid
            return np.maximum(P, 0.0).reshape(g.height, g.width)

        # hermitian_gemv veya gcc_ifft:
        R_work = np.asarray(R, dtype=np.complex64)
        # Genel (non-Hermitian dahil) R için simetrileştirme: 0.5 * (R_mn + R_nm*)
        R_u = R_work[:, self._triu_i, self._triu_j]  # [F, P]
        R_l = R_work[:, self._triu_j, self._triu_i]  # [F, P]
        if self.cfg.weighting == "phat":
            R_u = R_u / (np.abs(R_u) + np.float32(1e-12))
            R_l = R_l / (np.abs(R_l) + np.float32(1e-12))
        R_pairs = np.ascontiguousarray((0.5 * (R_u + R_l.conj())).T)  # [P, F]

        diag_sum = 0.0
        if not self.cfg.remove_diag:
            idx = np.arange(self.M)
            d = R_work[:, idx, idx]
            if self.cfg.weighting == "phat":
                d = d / (np.abs(d) + np.float32(1e-12))
            diag_sum = float(np.sum(d.real)) / self.M

        return self._eval_from_pairs(R_pairs, diag_sum)

    # ---------------------------------------------------------------- process
    def process(self, frame: np.ndarray) -> np.ndarray:
        """Tek adımda ses karesi [M, N] -> ısı haritası [H, W]."""
        if self.method in ("hermitian_gemv", "gcc_ifft"):
            R_pairs, diag = self._csm_pairs(frame)  # [P, F]
            if self.cfg.weighting == "phat":
                R_pairs /= np.abs(R_pairs) + np.float32(1e-12)
            diag_sum = 0.0
            if diag is not None:
                if self.cfg.weighting == "phat":
                    diag = diag / (np.abs(diag) + np.float32(1e-12))
                diag_sum = float(np.sum(diag)) / self.M
            return self._eval_from_pairs(R_pairs, diag_sum)
        return self.from_csm(self.csm(frame))
