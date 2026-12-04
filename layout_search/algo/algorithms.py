"""İleri CSM tabanlı beamforming algoritmaları: Functional BF, CLEAN-SC, Diagonal Loading & DL-MVDR.

Tüm yöntemler `layout_search.harness.HarnessBeamformer` tarafından üretilen
garantili Hermitian pozitif yarı-belirli (PSD, `remove_diag=False`) `[F, M, M]`
STFT-PHAT veya ham (`weighting="none"`) CSM matrisleri üzerinde çalışır.

Matematiksel notlar:
    - Birim yönlendirme vektörü: `w_g(f) = (1 / sqrt(M)) * exp(-j 2 pi f tau_g)`, `||w_g||_2 = 1`.
      Bu tanım `b_f(g) = (1/M) a_g^H R_f^(1/nu) a_g = w_g^H R_f^(1/nu) w_g >= 0` ile birebir özdeştir.
    - Functional Beamforming (Dougherty 2014):
        R_f = U_f Lambda_f U_f^H  (Hermitian özdeğer ayrıştırması)
        R_f^(1/nu) = U_f max(Lambda_f, 0)^(1/nu) U_f^H
        Per-bin (tam): P_FB(g) = (1/F) sum_f [w_g^H(f) R_f^(1/nu) w_g(f)]^nu
        Fast-CSM (yaklaşık): P_FB_fast(g) = [(1/F) sum_f w_g^H(f) R_f^(1/nu) w_g(f)]^nu
        Post-map (harita sonrası keskinleştirme): P_post(g) = [P_DAS(g)]^nu
    - CLEAN-SC (Sijtsma 2007, diyagonal korunmuş PSD formülasyonu):
        D^(k+1)_f = D^(k)_f - phi * (D^(k)_f w_{g*})(D^(k)_f w_{g*})^H / (w_{g*}^H D^(k)_f w_{g*})
        Cauchy-Schwarz gereği phi in (0, 1] için D^(k+1)_f her iterasyonda PSD kalır.
    - Diagonal Loading & DL-MVDR (Capon):
        R_reg,f = R_f + delta * (tr(R_f) / M) * I
        DAS üzerinde: w_g^H R_reg,f w_g = w_g^H R_f w_g + delta * tr(R_f)/M (sabit taban ekler).
        MVDR üzerinde: P_MVDR(g) = (1/F) sum_f (w_g^H(f) R_reg,f^{-1} w_g(f))^{-1} (gerçek yan lob/gürültü düzenlileştirmesi).
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Literal

import numpy as np
from scipy.ndimage import maximum_filter

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam.beamformer import C_SOUND, GridConfig, angle_between_deg, direction  # noqa: E402
from layout_search.harness import (  # noqa: E402
    HarnessBeamformer,
    HarnessBeamformerConfig,
    check_constraints,
    get_reference,
    snap_to_grid_within_radius,
)
from layout_search.harness.psf import (  # noqa: E402
    IN_DIRS,
    OUT_DIRS_STANDARD,
    PRIMARY_GRID,
    pixel_solid_angle_deg2,
)
from layout_search.harness.references import pent_perfboard  # noqa: E402


# ------------------------------------------------------------------ Yardımcı CSM işlevleri
def symmetrize_hermitian(R: np.ndarray) -> np.ndarray:
    """[F, M, M] matris yığınını kesin Hermitian (complex128) biçime getirir."""
    R64 = np.asarray(R, dtype=np.complex128)
    return 0.5 * (R64 + R64.conj().swapaxes(-1, -2))


def csm_min_eigenvalue(R: np.ndarray) -> float:
    """Tüm frekans binleri boyunca en küçük Hermitian özdeğeri döndürür."""
    R64 = symmetrize_hermitian(R)
    evals = np.linalg.eigvalsh(R64)
    return float(np.min(evals))


def diagonal_load_csm(R: np.ndarray, delta: float) -> np.ndarray:
    """R_reg,f = R_f + delta * (tr(R_f) / M) * I (Hermitian PSD korunur)."""
    R64 = symmetrize_hermitian(R)
    if delta <= 0.0:
        return R64
    M = R64.shape[-1]
    tr_m = np.maximum(np.real(np.trace(R64, axis1=-2, axis2=-1)) / float(M), 1e-12)
    eye = np.eye(M, dtype=np.complex128)[None, :, :]
    return R64 + (float(delta) * tr_m)[:, None, None] * eye


def _plane_wave_csm(
    mic_pos: np.ndarray,
    freqs: np.ndarray,
    src_dir: np.ndarray,
    c: float = C_SOUND,
) -> np.ndarray:
    """Gürültüsüz tek düzlem dalga için birim-genlikli rank-1 PSD CSM [F, M, M]."""
    pos = np.asarray(mic_pos, dtype=np.float64)
    u = np.asarray(src_dir, dtype=np.float64)
    u = u / np.linalg.norm(u)
    tau = -(pos @ u) / float(c)  # [M]
    a = np.exp(-2j * np.pi * freqs[:, None] * tau[None, :])  # [F, M], |a_m| = 1
    return (a[:, :, None] * a[:, None, :].conj()).astype(np.complex128)


# ------------------------------------------------------------------ Test geometrileri
def build_test_geometries() -> dict[str, dict]:
    """Tur 2 @algo deneyleri için 5 standart 2,54 mm delikli kart geometrisi."""
    geoms: dict[str, dict] = {}

    ref10 = get_reference("pent10_perfboard")
    geoms["pent10_perfboard"] = {
        "name": "pent10_perfboard",
        "label": "pent10 (R=10 cm, ref)",
        "mics_m": ref10.mics_m,
        "holes": ref10.holes_col_row,
        "r_max_m": 0.10,
        "camera_mode": "top",
    }

    p8, h8 = pent_perfboard(0.08)
    geoms["pent8_perfboard"] = {
        "name": "pent8_perfboard",
        "label": "pent8 (R=8 cm, top)",
        "mics_m": p8,
        "holes": h8,
        "r_max_m": 0.08,
        "camera_mode": "top",
    }

    p7, h7 = pent_perfboard(0.07)
    geoms["pent7_perfboard"] = {
        "name": "pent7_perfboard",
        "label": "pent7 (R=7 cm, top)",
        "mics_m": p7,
        "holes": h7,
        "r_max_m": 0.07,
        "camera_mode": "top",
    }

    ref6 = get_reference("pent6_perfboard")
    geoms["pent6_perfboard"] = {
        "name": "pent6_perfboard",
        "label": "pent6 (R=6 cm, top)",
        "mics_m": ref6.mics_m,
        "holes": ref6.holes_col_row,
        "r_max_m": 0.06,
        "camera_mode": "top",
    }

    # Merkezsiz 3+3 burkulmuş çift-halka R=7 cm (camera_mode="center", 0 mm paralaks)
    # r1 = 3.8 cm, r2 = 7.0 cm, burkulma = 30°, döndürme = 15°, 2.54 mm ızgaraya oturtulmuş
    a1 = np.radians(15.0 + np.arange(3) * 120.0)
    a2 = np.radians(45.0 + np.arange(3) * 120.0)
    dr_cont = np.vstack([
        np.column_stack([0.038 * np.cos(a1), 0.038 * np.sin(a1), np.zeros(3)]),
        np.column_stack([0.070 * np.cos(a2), 0.070 * np.sin(a2), np.zeros(3)]),
    ])
    p_dr, h_dr = snap_to_grid_within_radius(dr_cont, r_max_m=0.07)
    geoms["dualring7_center"] = {
        "name": "dualring7_center",
        "label": "dualring7 (R=7 cm, center)",
        "mics_m": p_dr,
        "holes": h_dr,
        "r_max_m": 0.07,
        "camera_mode": "center",
    }

    for g in geoms.values():
        g["constraints"] = check_constraints(
            g["mics_m"],
            r_max_m=g["r_max_m"],
            camera_mode=g["camera_mode"],
            require_grid=True,
        )
        assert g["constraints"]["valid"], f"Geçersiz geometri {g['name']}: {g['constraints']['violations']}"
    return geoms


# ------------------------------------------------------------------ İleri Beamformer Sınıfı
class AdvancedBeamformer:
    """`HarnessBeamformer` üzerine kurulu ileri CSM algoritmaları motoru.

    Desteklenen yöntemler:
        - `das_from_csm(R)` : Gerçek ölçek (remove_diag=False) ortalama DAS (`gcc_ifft` L=8).
        - `functional_bf(R, nu, mode="per_bin"|"fast_csm"|"post_map", diag_load=0.0)`
        - `clean_sc(R, phi=0.5, max_iter=5, clean_beam_fwhm_deg=5.0, include_residual=True, mode="broadband"|"per_bin", extended_fov=False)`
        - `dl_das(R, delta)` : Diyagonal yüklemeli DAS (matematiksel kontrol — sabit taban ekler).
        - `dl_mvdr(R, delta, mode="per_bin"|"fast_csm")` : Diyagonal yüklemeli MVDR / Capon.
    """

    def __init__(
        self,
        cfg: HarnessBeamformerConfig,
        ifft_oversample: int = 8,
    ):
        # PSD korunumu garanti: remove_diag=False
        self.cfg = HarnessBeamformerConfig(
            mic_pos=np.asarray(cfg.mic_pos, dtype=np.float64),
            fs=cfg.fs,
            nfft=cfg.nfft,
            f_lo=cfg.f_lo,
            f_hi=cfg.f_hi,
            weighting=cfg.weighting,
            remove_diag=False,
            focus_distance=cfg.focus_distance,
            grid=cfg.grid,
            c=cfg.c,
            remove_dc=cfg.remove_dc,
            eps=cfg.eps,
        )
        self.bf_gcc = HarnessBeamformer(
            self.cfg, method="gcc_ifft", ifft_oversample=ifft_oversample
        )
        self.M = self.bf_gcc.M
        self.F = self.bf_gcc.F
        self.G = self.bf_gcc.G
        self.H = int(self.cfg.grid.height)
        self.W = int(self.cfg.grid.width)
        self.freqs = self.bf_gcc.freqs
        self.dirs = self.bf_gcc.dirs  # [G, 3]
        self._tau = self.bf_gcc._tau  # [G, M]

        # Birim normlu yönlendirme matrisi A_fgm: [F, G, M], ||A[f, g, :]||_2 = 1
        phase = -2j * np.pi * self.freqs[:, None, None] * self._tau[None, :, :]
        A_fgm = (np.exp(phase) / np.sqrt(float(self.M))).astype(np.complex64)
        self._A_fgm = np.ascontiguousarray(A_fgm)
        self._A_conj_fgm = np.ascontiguousarray(A_fgm.conj())

        # Genişletilmiş (FOV-dışı) CLEAN-SC tarama ızgarası (isteğe bağlı S4 tanısı için)
        self._ext_ready = False
        self._ext_dirs: np.ndarray | None = None
        self._ext_A_fgm: np.ndarray | None = None
        self._ext_A_conj_fgm: np.ndarray | None = None
        self._ext_bf_gcc: HarnessBeamformer | None = None

    def _ensure_extended_grid(self) -> None:
        """FOV dışındaki (±80° azimut, ±45° yükseklik) kaynakları yakalayan ek dış halka."""
        if self._ext_ready:
            return
        # İç FOV yönleri [0..G-1] + dış halka yönleri [G..G_ext-1]
        az_vals = np.linspace(-80.0, 80.0, 33)
        el_vals = np.linspace(-45.0, 45.0, 19)
        hfov_half = self.cfg.grid.hfov_deg / 2.0
        vfov_half = self.cfg.grid.vfov_deg / 2.0
        ext_list = []
        for az in az_vals:
            for el in el_vals:
                if abs(az) > hfov_half + 1.5 or abs(el) > vfov_half + 1.5:
                    ext_list.append(direction(float(az), float(el)))
        ext_outer = np.asarray(ext_list, dtype=np.float64)
        self._ext_dirs = np.vstack([self.dirs, ext_outer])  # [G_tot, 3]
        if self.cfg.focus_distance is None:
            tau_out = -(ext_outer @ self.bf_gcc.mic_pos.T) / self.cfg.c
        else:
            src = ext_outer * float(self.cfg.focus_distance)
            dist = np.linalg.norm(src[:, None, :] - self.bf_gcc.mic_pos[None], axis=-1)
            tau_out = (dist - float(self.cfg.focus_distance)) / self.cfg.c
        phase_out = -2j * np.pi * self.freqs[:, None, None] * tau_out[None, :, :]
        A_out = (np.exp(phase_out) / np.sqrt(float(self.M))).astype(np.complex64)
        self._ext_A_out_fgm = np.ascontiguousarray(A_out)
        self._ext_A_out_conj_fgm = np.ascontiguousarray(A_out.conj())
        self._ext_ready = True

    # ------------------------------------------------------------------ CSM üretimi
    def compute_csm(
        self,
        frame: np.ndarray,
        weighting: Literal["stft_phat", "none", "csm_phat"] | None = None,
    ) -> np.ndarray:
        """Verilen ağırlıklandırmaya göre [F, M, M] CSM üretir."""
        w = self.cfg.weighting if weighting is None else weighting
        if w == "stft_phat":
            return self.bf_gcc.stft_phat_csm(frame)
        if w == "none":
            return self.bf_gcc.csm(frame)
        if w in ("csm_phat", "phat"):
            return self.bf_gcc.csm_phat_csm(frame)
        raise ValueError(f"Bilinmeyen weighting: {w!r}")

    def peak(self, heatmap: np.ndarray) -> dict:
        return self.bf_gcc.peak(heatmap)

    def top_peaks(self, heatmap: np.ndarray, k: int = 2, min_sep_deg: float = 6.0) -> list[dict]:
        return self.bf_gcc.top_peaks(heatmap, k=k, min_sep_deg=min_sep_deg)

    # ------------------------------------------------------------------ Referans DAS
    def das_from_csm(self, R: np.ndarray) -> np.ndarray:
        """Gerçek ölçek (PSD korunmuş, 1/F ortalamalı) DAS ısı haritası [H, W]."""
        hm = self.bf_gcc.process_from_csm(R, apply_weighting=False, remove_diag=False)
        return (hm / float(self.F)).astype(np.float64)

    def _per_bin_quad_form(self, H_fmm: np.ndarray) -> np.ndarray:
        """Tüm frekans binleri için Re(w_g^H H_f w_g) -> [F, G] float64."""
        H32 = np.asarray(H_fmm, dtype=np.complex64)
        Y = np.matmul(self._A_conj_fgm, H32)  # [F, G, M]
        q = np.sum(Y.real * self._A_fgm.real - Y.imag * self._A_fgm.imag, axis=-1)
        return q.astype(np.float64, copy=False)

    # ------------------------------------------------------------------ Yöntem 1: Functional BF
    def functional_bf(
        self,
        R: np.ndarray,
        nu: float = 4.0,
        mode: Literal["per_bin", "fast_csm", "post_map"] = "per_bin",
        diag_load: float = 0.0,
    ) -> np.ndarray:
        """Functional Beamforming (Dougherty 2014).

        Modlar:
            - "per_bin"  : Tam formül — her frekans bininde b_f(g) = w_g^H R_f^(1/nu) w_g >= 0,
                           harita (1/F) sum_f b_f(g)^nu. Özdeğer izdüşümüyle garantili >= 0.
            - "fast_csm" : R_f^(1/nu) matrisini `gcc_ifft` üzerinden toplayıp üs alma:
                           [(1/F) sum_f b_f(g)]^nu (UNO Q hız alternatifi).
            - "post_map" : Yalnızca DAS haritası sonrası güç keskinleştirme: [P_DAS(g)]^nu
                           (karşılaştırma / kontrol — tepe yerlerini değiştirmez!).
        """
        if nu <= 0.0:
            raise ValueError(f"nu > 0 olmalı, gelen: {nu}")

        R_in = diagonal_load_csm(R, diag_load) if diag_load > 0.0 else symmetrize_hermitian(R)

        if mode == "post_map":
            p_das = np.maximum(self.das_from_csm(R_in), 0.0)
            return (p_das ** float(nu)).reshape(self.H, self.W)

        evals, evecs = np.linalg.eigh(R_in)  # [F, M], [F, M, M] (complex128)
        evals_pos = np.maximum(evals, 0.0)
        lam_root = evals_pos ** (1.0 / float(nu))  # [F, M] float64

        if mode == "fast_csm":
            # R_f^(1/nu) = U * diag(lam^(1/nu)) * U^H -> gcc_ifft ile hızlı toplam
            R_root = np.matmul(evecs * lam_root[:, None, :], evecs.conj().swapaxes(-1, -2))
            b_mean = np.maximum(self.das_from_csm(R_root), 0.0)
            return (b_mean ** float(nu)).reshape(self.H, self.W)

        if mode == "per_bin":
            # b_f(g) = sum_k lam_{f,k}^(1/nu) |w_g^H(f) u_{f,k}|^2 >= 0 (garantili pozitif!)
            U32 = np.ascontiguousarray(evecs.astype(np.complex64))
            V = np.matmul(self._A_conj_fgm, U32)  # [F, G, M] complex64
            V_abs2 = V.real * V.real + V.imag * V.imag  # [F, G, M] float32
            b_fg = np.matmul(V_abs2, lam_root.astype(np.float32)[..., None])[..., 0]  # [F, G]
            b_fg64 = np.maximum(b_fg.astype(np.float64), 0.0)
            P = np.mean(b_fg64 ** float(nu), axis=0)
            return P.reshape(self.H, self.W)

        raise ValueError(f"Bilinmeyen Functional BF modu: {mode!r}")

    # ------------------------------------------------------------------ Yöntem 2: CLEAN-SC
    def clean_sc(
        self,
        R: np.ndarray,
        phi: float = 0.5,
        max_iter: int = 5,
        clean_beam_fwhm_deg: float = 5.0,
        include_residual: bool = True,
        stop_rel: float = 1e-3,
        mode: Literal["broadband", "per_bin"] = "broadband",
        extended_fov: bool = False,
        return_diagnostics: bool = False,
    ) -> np.ndarray | tuple[np.ndarray, dict]:
        """CLEAN-SC (Sijtsma 2007) — diyagonal korunmuş (PSD garantili) uyarlama.

        Her iterasyonda baskın g* yönündeki tutarlı rank-1 bileşen:
            G_f = (D_f w_{g*})(D_f w_{g*})^H / (w_{g*}^H D_f w_{g*})
            D_f <- D_f - phi * G_f
        çıkarılır ve `phi * P_max` ağırlıklı Gauss temiz hüzme eklenir.
        """
        if not (0.0 < phi <= 1.0):
            raise ValueError(f"phi (0, 1] aralığında olmalı, gelen: {phi}")

        sigma_deg = float(clean_beam_fwhm_deg) / (2.0 * np.sqrt(2.0 * np.log(2.0)))
        inv_2sig2 = 0.5 / (sigma_deg * sigma_deg)

        D = symmetrize_hermitian(R)  # [F, M, M] complex128
        if mode == "per_bin":
            # Her frekans bininde bağımsız CLEAN-SC (uzamsal örtüşme etkisini göstermek için)
            Q_total = np.zeros(self.G, dtype=np.float64)
            res_total = np.zeros(self.G, dtype=np.float64)
            A_f = self._A_fgm.astype(np.complex128)
            min_eig_all = float("inf")
            for f in range(self.F):
                Df = D[f].copy()
                Af = A_f[f]  # [G, M]
                Qf = np.zeros(self.G, dtype=np.float64)
                Y = Af.conj() @ Df
                dirty_f = np.maximum(np.real(np.sum(Y * Af, axis=-1)), 0.0)
                p0 = float(np.max(dirty_f))
                for _ in range(max_iter):
                    g_star = int(np.argmax(dirty_f))
                    p_max = float(dirty_f[g_star])
                    if p_max <= 1e-12 or (p0 > 0.0 and p_max < stop_rel * p0):
                        break
                    w_star = Af[g_star]
                    Dw = Df @ w_star
                    denom = float(np.real(np.vdot(w_star, Dw)))
                    if denom <= 1e-12:
                        break
                    Df = Df - (float(phi) / denom) * np.outer(Dw, Dw.conj())
                    Df = 0.5 * (Df + Df.conj().T)
                    dots = np.clip(self.dirs @ self.dirs[g_star], -1.0, 1.0)
                    ang = np.degrees(np.arccos(dots))
                    Qf += float(phi) * p_max * np.exp(-(ang * ang) * inv_2sig2)
                    Y = Af.conj() @ Df
                    dirty_f = np.maximum(np.real(np.sum(Y * Af, axis=-1)), 0.0)
                Q_total += Qf
                res_total += dirty_f
                min_eig_all = min(min_eig_all, float(np.min(np.linalg.eigvalsh(Df))))
            Q_total /= float(self.F)
            res_total /= float(self.F)
            out = (Q_total + res_total) if include_residual else Q_total
            hm = out.reshape(self.H, self.W)
            if return_diagnostics:
                return hm, {"mode": "per_bin", "min_eig_final": min_eig_all}
            return hm

        if mode != "broadband":
            raise ValueError(f"Bilinmeyen CLEAN-SC modu: {mode!r}")

        if extended_fov:
            self._ensure_extended_grid()

        Q = np.zeros(self.G, dtype=np.float64)
        dirty_in = self.das_from_csm(D).ravel()
        p0_max = float(np.max(dirty_in))
        n_iters = 0
        out_of_fov_cleans = 0
        picked_dirs: list[np.ndarray] = []

        for _ in range(max_iter):
            if extended_fov:
                # Dış halka kirli haritası
                D32 = D.astype(np.complex64)
                Y_out = np.matmul(self._ext_A_out_conj_fgm, D32)
                p_out_fg = np.sum(
                    Y_out.real * self._ext_A_out_fgm.real - Y_out.imag * self._ext_A_out_fgm.imag,
                    axis=-1,
                )
                dirty_out = np.maximum(np.mean(p_out_fg, axis=0), 0.0)
                idx_in = int(np.argmax(dirty_in))
                idx_out = int(np.argmax(dirty_out))
                if float(dirty_out[idx_out]) > float(dirty_in[idx_in]):
                    p_max = float(dirty_out[idx_out])
                    is_in_fov = False
                    u_star = self._ext_dirs[self.G + idx_out]
                    w_star = self._ext_A_out_fgm[:, idx_out, :].astype(np.complex128)
                else:
                    p_max = float(dirty_in[idx_in])
                    is_in_fov = True
                    u_star = self.dirs[idx_in]
                    w_star = self._A_fgm[:, idx_in, :].astype(np.complex128)
            else:
                idx_in = int(np.argmax(dirty_in))
                p_max = float(dirty_in[idx_in])
                is_in_fov = True
                u_star = self.dirs[idx_in]
                w_star = self._A_fgm[:, idx_in, :].astype(np.complex128)

            if p_max <= 1e-12 or (p0_max > 0.0 and p_max < stop_rel * p0_max):
                break

            # Bin-bazlı tutarlı rank-1 çıkarma: G_f = (D_f w)(D_f w)^H / (w^H D_f w)
            Dw = np.einsum("fmn,fn->fm", D, w_star)  # [F, M]
            p_f = np.real(np.sum(w_star.conj() * Dw, axis=-1))  # [F]
            valid = p_f > 1e-12
            if not np.any(valid):
                break

            scale = np.zeros(self.F, dtype=np.float64)
            scale[valid] = float(phi) / p_f[valid]
            G_f = (Dw[:, :, None] * Dw[:, None, :].conj()) * scale[:, None, None]
            D = D - G_f
            D = 0.5 * (D + D.conj().swapaxes(-1, -2))

            n_iters += 1
            picked_dirs.append(u_star.copy())
            if is_in_fov:
                dots = np.clip(self.dirs @ u_star, -1.0, 1.0)
                ang = np.degrees(np.arccos(dots))
                Q += float(phi) * p_max * np.exp(-(ang * ang) * inv_2sig2)
            else:
                out_of_fov_cleans += 1

            dirty_in = self.das_from_csm(D).ravel()

        residual = np.maximum(dirty_in, 0.0)
        out = (Q + residual) if include_residual else Q
        hm = out.reshape(self.H, self.W)
        if return_diagnostics:
            return hm, {
                "mode": "broadband",
                "extended_fov": extended_fov,
                "n_iters": n_iters,
                "out_of_fov_cleans": out_of_fov_cleans,
                "min_eig_final": csm_min_eigenvalue(D),
                "residual_ratio": float(np.max(residual) / max(p0_max, 1e-12)),
                "picked_dirs": picked_dirs,
            }
        return hm

    # ------------------------------------------------------------------ Yöntem 3: Diagonal Loading & DL-MVDR
    def dl_das(self, R: np.ndarray, delta: float = 0.1) -> np.ndarray:
        """Diyagonal yüklemeli doğrusal DAS — haritaya yalnızca sabit taban ekler."""
        R_reg = diagonal_load_csm(R, delta)
        return self.das_from_csm(R_reg)

    def dl_mvdr(
        self,
        R: np.ndarray,
        delta: float = 0.1,
        mode: Literal["per_bin", "fast_csm"] = "per_bin",
    ) -> np.ndarray:
        """Diagonal-Loaded MVDR / Capon beamformer.

        Modlar:
            - "per_bin"  : Tam geniş bant Capon — (1/F) sum_f (w_g^H R_reg,f^{-1} w_g)^{-1}
            - "fast_csm" : Harmonik-ortalama Capon (`gcc_ifft` hızlandırmalı) —
                           [(1/F) sum_f (w_g^H R_reg,f^{-1} w_g)]^{-1}
        """
        if delta <= 0.0:
            raise ValueError(f"MVDR için delta > 0 olmalı, gelen: {delta}")
        R_reg = diagonal_load_csm(R, delta)  # [F, M, M] complex128, kesin PD

        if mode == "fast_csm":
            Q_inv = np.linalg.inv(R_reg)
            Q_inv = 0.5 * (Q_inv + Q_inv.conj().swapaxes(-1, -2))
            q_mean = np.maximum(self.das_from_csm(Q_inv), 1e-12)
            return (1.0 / q_mean).reshape(self.H, self.W)

        if mode == "per_bin":
            # eigh tabanlı garantili pozitif formül (daha hızlı ve sayısal olarak kararlı)
            evals, evecs = np.linalg.eigh(R_reg)
            inv_ev = (1.0 / np.maximum(evals, 1e-12)).astype(np.float32)
            U32 = np.ascontiguousarray(evecs.astype(np.complex64))
            V = np.matmul(self._A_conj_fgm, U32)
            V_abs2 = V.real * V.real + V.imag * V.imag
            q_fg = np.matmul(V_abs2, inv_ev[..., None])[..., 0]
            P = np.mean(1.0 / np.maximum(q_fg.astype(np.float64), 1e-12), axis=0)
            return P.reshape(self.H, self.W)

        raise ValueError(f"Bilinmeyen DL-MVDR modu: {mode!r}")

    # ------------------------------------------------------------------ Toplu özdeğer ailesi (hızlı deney değerlendirici)
    def eval_eigen_family(
        self,
        R: np.ndarray,
        fb_nus: tuple[float, ...] = (2.0, 3.0, 4.0, 6.0, 8.0),
        fb_dl_pairs: tuple[tuple[float, float], ...] = ((4.0, 0.1),),
        mvdr_deltas: tuple[float, ...] = (0.01, 0.1, 0.5, 1.0),
    ) -> dict[str, np.ndarray]:
        """Tek `eigh(R)` ve tek `A_conj @ U` çarpımıyla tüm FB(nu) ve DL-MVDR(delta) haritalarını üretir.

        Matematiksel dayanak:
            R_f = U_f Lambda_f U_f^H ise R_f + sigma_f I = U_f (Lambda_f + sigma_f I) U_f^H.
            Özvektörler U_f değişmediğinden `V_abs2 = |w_g^H U_f|^2` tüm (nu, delta) değerleri için ortaktır.
        """
        R64 = symmetrize_hermitian(R)
        evals, evecs = np.linalg.eigh(R64)  # [F, M], [F, M, M]
        evals_pos = np.maximum(evals, 0.0)
        tr_m = np.maximum(np.mean(evals, axis=-1), 1e-12)  # [F]

        U32 = np.ascontiguousarray(evecs.astype(np.complex64))
        V = np.matmul(self._A_conj_fgm, U32)  # [F, G, M]
        V_abs2 = V.real * V.real + V.imag * V.imag  # [F, G, M] float32

        out: dict[str, np.ndarray] = {}
        for nu in fb_nus:
            lam_r = (evals_pos ** (1.0 / float(nu))).astype(np.float32)
            b_fg = np.matmul(V_abs2, lam_r[..., None])[..., 0]
            P = np.mean(np.maximum(b_fg.astype(np.float64), 0.0) ** float(nu), axis=0)
            out[f"fb_nu{int(nu) if float(nu).is_integer() else nu}"] = P.reshape(self.H, self.W)

        for nu, dl in fb_dl_pairs:
            ev_dl = np.maximum(evals + float(dl) * tr_m[:, None], 0.0)
            lam_r = (ev_dl ** (1.0 / float(nu))).astype(np.float32)
            b_fg = np.matmul(V_abs2, lam_r[..., None])[..., 0]
            P = np.mean(np.maximum(b_fg.astype(np.float64), 0.0) ** float(nu), axis=0)
            dl_tag = f"{dl:g}".replace(".", "")
            out[f"fb_nu{int(nu)}_dl{dl_tag}"] = P.reshape(self.H, self.W)

        for delta in mvdr_deltas:
            ev_reg = np.maximum(evals + float(delta) * tr_m[:, None], 1e-12)
            inv_ev = (1.0 / ev_reg).astype(np.float32)
            q_fg = np.matmul(V_abs2, inv_ev[..., None])[..., 0]
            P = np.mean(1.0 / np.maximum(q_fg.astype(np.float64), 1e-12), axis=0)
            d_tag = f"{delta:g}".replace(".", "")
            if delta == 1.0:
                d_tag = "10"
            out[f"mvdr_d{d_tag}"] = P.reshape(self.H, self.W)

        return out

    # ------------------------------------------------------------------ Birleşik çağrı arayüzü
    def process_csm(self, R: np.ndarray, algo: str, **kwargs) -> np.ndarray:
        """Adla algoritma seçimi (deney betikleri ve kıyaslama döngüleri için)."""
        if algo == "das":
            return self.das_from_csm(R)
        if algo == "fb":
            return self.functional_bf(R, **kwargs)
        if algo == "clean_sc":
            return self.clean_sc(R, **kwargs)
        if algo == "dl_das":
            return self.dl_das(R, **kwargs)
        if algo == "dl_mvdr":
            return self.dl_mvdr(R, **kwargs)
        raise ValueError(f"Bilinmeyen algoritma: {algo!r}")


# ------------------------------------------------------------------ Gürültüsüz PSF değerlendirici
def evaluate_algorithm_psf(
    abf: AdvancedBeamformer,
    algo: str,
    kwargs: dict | None = None,
    in_dirs: np.ndarray = IN_DIRS,
    out_dirs: np.ndarray = OUT_DIRS_STANDARD,
    scale_power_exp: float | None = None,
) -> dict:
    """Gürültüsüz düzlem dalga CSM'si üzerinde algoritma PSF ölçütlerini hesaplar.

    Döndürülenler:
        - `mainlobe_width_deg`     : -3 dB etkin leke çapı (derece, gerçek pinhole katı açısı)
        - `psl_worst_true_db`      : En kötü yan lob (dB, haritanın kendi tepe-normalize ölçeği)
        - `psl_mean_true_db`       : Ortalama yan lob (dB)
        - `fov_leak_worst_true_db` : FOV dışı kaynak sızıntısı (dB, referans merkez tepeye göre)
        - `psl_rescaled_db`        : (Yalnızca FB/post_map için `scale_power_exp=nu` verilirse)
                                     dinamik aralık gerilmesi 1/nu ile geri alındığındaki eşdeğer yan lob (dB).
    """
    kw = kwargs or {}
    area_map = pixel_solid_angle_deg2(abf.cfg.grid)
    dirs = abf.dirs
    H, W = abf.H, abf.W

    widths: list[float] = []
    psls: list[float] = []
    peak_errs: list[float] = []

    # Merkez (0°, 0°) referans tepe gücü (FOV dışı sızıntı normalizasyonu için)
    R0 = _plane_wave_csm(abf.bf_gcc.mic_pos, abf.freqs, direction(0.0, 0.0), c=abf.cfg.c)
    hm0 = abf.process_csm(R0, algo, **kw)
    ref_peak = max(float(np.max(hm0)), 1e-18)

    for u in in_dirs:
        R_in = _plane_wave_csm(abf.bf_gcc.mic_pos, abf.freqs, u, c=abf.cfg.c)
        hm = np.maximum(abf.process_csm(R_in, algo, **kw), 0.0)
        pmax = float(np.max(hm))
        if pmax <= 0.0:
            widths.append(float("nan"))
            psls.append(0.0)
            peak_errs.append(90.0)
            continue
        hn = hm / pmax
        pk = abf.peak(hm)
        peak_errs.append(float(angle_between_deg(pk["dir"], u)))

        dots = np.clip(dirs @ u, -1.0, 1.0)
        ang = np.degrees(np.arccos(dots)).reshape(H, W)

        area = float(np.sum(area_map[(hn >= 0.5) & (ang < 35.0)]))
        wt = float(2.0 * np.sqrt(area / np.pi))
        widths.append(wt)

        lm = (hn == maximum_filter(hn, size=3, mode="nearest")) & (ang > max(wt, 6.0))
        if lm.any():
            psls.append(float(10.0 * np.log10(max(float(hn[lm].max()), 1e-9))))
        else:
            psls.append(-90.0)

    leaks: list[float] = []
    for u_out in out_dirs:
        R_out = _plane_wave_csm(abf.bf_gcc.mic_pos, abf.freqs, u_out, c=abf.cfg.c)
        hm_out = np.maximum(abf.process_csm(R_out, algo, **kw), 0.0)
        leaks.append(float(10.0 * np.log10(max(float(np.max(hm_out)) / ref_peak, 1e-9))))

    res = {
        "mainlobe_width_deg": round(float(np.nanmean(widths)), 3),
        "psl_worst_true_db": round(float(np.max(psls)), 3),
        "psl_mean_true_db": round(float(np.mean(psls)), 3),
        "fov_leak_worst_true_db": round(float(np.max(leaks)), 3),
        "fov_leak_mean_true_db": round(float(np.mean(leaks)), 3),
        "noiseless_peak_err_max_deg": round(float(np.max(peak_errs)), 4),
    }
    if scale_power_exp is not None and scale_power_exp > 0:
        res["psl_worst_unscaled_db"] = round(float(np.max(psls)) / float(scale_power_exp), 3)
        res["fov_leak_worst_unscaled_db"] = round(float(np.max(leaks)) / float(scale_power_exp), 3)
    return res
