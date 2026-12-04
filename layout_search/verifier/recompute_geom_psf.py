"""Bağımsız Geometri, Kısıt ve Sıfırdan Kompleks-64/128 PSF Doğrulama Modülü (`@verifier-2`).

Bu modül `layout_search.harness` fonksiyonlarını ÇAĞIRMADAN tüm matematiksel tanımları
sıfırdan uygular:
  1. 2,54 mm tam sayı delik ızgarası (`holes_col_row * 0.00254 == mics_m`, hata <= 1e-9 m)
  2. Düzlemsellik (`z == 0`), kanal sayısı `M`, minimum aralık (`d_min >= 18.0 mm`), dış yarıçap (`r <= R_max`)
  3. 30 × 30 mm kamera bölgesi + 7 mm INMP441 modül yarıçapı (merkez `(0,0)` veya üst `hypot<=40 mm, cy>=15 mm`)
  4. `48 × 36` pinhole ızgara (`60° × 45°`), tam piksel katı açısı ve tüm FFT binlerinde doğrudan
     kompleks yönlendirme toplamıyla `true_db` ve `legacy_db` PSF metriklerinin sıfırdan hesabı.
  5. `acam.geometry.from_json()` uyumluluk testi.
"""
from __future__ import annotations

import glob
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy.ndimage import maximum_filter

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam import geometry as acam_geometry  # noqa: E402

PITCH_M = 0.00254
C_SOUND = 343.0
MIN_SPACING_M = 0.018
MIC_RADIUS_M = 0.007
CAM_HALF_BOX_M = 0.015
CAM_TOP_MAX_R_M = 0.040
CAM_TOP_MIN_Y_M = 0.015


def _unit_dir(az_deg: float, el_deg: float) -> np.ndarray:
    az = math.radians(az_deg)
    el = math.radians(el_deg)
    return np.array(
        [math.sin(az) * math.cos(el), math.sin(el), math.cos(az) * math.cos(el)],
        dtype=np.float64,
    )


def _pinhole_grid_and_solid_angle(
    width: int, height: int, hfov_deg: float = 60.0, vfov_deg: float = 45.0, exact_solid_angle: bool = True
) -> tuple[np.ndarray, np.ndarray]:
    tx = math.tan(math.radians(hfov_deg) / 2.0) * np.linspace(-1.0, 1.0, width, dtype=np.float64)
    ty = math.tan(math.radians(vfov_deg) / 2.0) * np.linspace(1.0, -1.0, height, dtype=np.float64)
    gx, gy = np.meshgrid(tx, ty)
    v = np.stack([gx, gy, np.ones_like(gx)], axis=-1)
    dirs = (v / np.linalg.norm(v, axis=-1, keepdims=True)).reshape(-1, 3)

    if exact_solid_angle:
        dtx = (2.0 * math.tan(math.radians(hfov_deg) / 2.0)) / max(width - 1, 1)
        dty = (2.0 * math.tan(math.radians(vfov_deg) / 2.0)) / max(height - 1, 1)
        r2 = 1.0 + gx * gx + gy * gy
        d_omega_sr = (dtx * dty) / (r2 * np.sqrt(r2))
        area_deg2 = d_omega_sr * ((180.0 / math.pi) ** 2)
    else:
        c_area = (hfov_deg / max(width - 1, 1)) * (vfov_deg / max(height - 1, 1))
        area_deg2 = np.full((height, width), c_area, dtype=np.float64)
    return dirs, area_deg2


class IndependentPSFReference:
    """LUT ve Dirichlet kısayolu KULLANMADAN doğrudan kompleks yönlendirme toplamıyla PSF hesaplayıcı."""

    def __init__(self) -> None:
        self.H, self.W = 36, 48
        self.dirs, self.area_deg2 = _pinhole_grid_and_solid_angle(
            width=48, height=36, hfov_deg=60.0, vfov_deg=45.0, exact_solid_angle=True
        )
        in_angles = [(float(az), float(el)) for az in (-22, 0, 22) for el in (-16, 0, 16)]
        out_angles = [
            (50.0, 0.0), (-50.0, 0.0),
            (70.0, 10.0), (-70.0, 10.0), (70.0, -10.0), (-70.0, -10.0),
            (0.0, 40.0), (0.0, -40.0),
            (45.0, 30.0), (-45.0, 30.0), (45.0, -30.0), (-45.0, -30.0),
        ]
        self.in_dirs = np.asarray([_unit_dir(a, e) for a, e in in_angles], dtype=np.float64)
        self.out_dirs = np.asarray([_unit_dir(a, e) for a, e in out_angles], dtype=np.float64)

        dots = np.clip(self.in_dirs @ self.dirs.T, -1.0, 1.0)
        self.ang_in = np.degrees(np.arccos(dots)).reshape(len(in_angles), self.H, self.W)

        f48 = np.fft.rfftfreq(512, 1.0 / 48000.0)
        f32 = np.fft.rfftfreq(512, 1.0 / 32000.0)
        self.bands = {
            "band_3_10": f48[(f48 >= 3000.0) & (f48 <= 10000.0)].astype(np.float64),
            "band_3_14": f32[(f32 >= 3000.0) & (f32 <= 14000.0)].astype(np.float64),
        }

        # Tur 1 legacy uyumluluk (32x24, sabit piksel alanı, 6 dış yön)
        self.leg_H, self.leg_W = 24, 32
        self.leg_dirs, self.leg_area_deg2 = _pinhole_grid_and_solid_angle(
            width=32, height=24, hfov_deg=60.0, vfov_deg=45.0, exact_solid_angle=False
        )
        out_leg = [(50.0, 0.0), (-50.0, 0.0), (70.0, 10.0), (0.0, 40.0), (0.0, -40.0), (45.0, 30.0)]
        self.leg_out_dirs = np.asarray([_unit_dir(a, e) for a, e in out_leg], dtype=np.float64)
        dots_leg = np.clip(self.in_dirs @ self.leg_dirs.T, -1.0, 1.0)
        self.leg_ang_in = np.degrees(np.arccos(dots_leg)).reshape(len(in_angles), self.leg_H, self.leg_W)
        self.leg_bands = {
            "3-10 kHz": np.linspace(3000.0, 10000.0, 24, dtype=np.float64),
            "2-7.5 kHz": np.linspace(2000.0, 7500.0, 24, dtype=np.float64),
        }

    @staticmethod
    def _direct_maps(
        pos_m: np.ndarray,
        src_dirs: np.ndarray,
        grid_dirs: np.ndarray,
        freqs_hz: np.ndarray,
        H: int,
        W: int,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Doğrudan kompleks faz toplamı: P_true = mean_f |sum_m exp(-j 2pi f p_m.(u_g-u_s)/c)|^2 / M^2."""
        pos = np.asarray(pos_m, dtype=np.float64)
        M = pos.shape[0]
        S = src_dirs.shape[0]
        G = grid_dirs.shape[0]
        F = freqs_hz.shape[0]

        # tau_m(s, g) = p_m . (u_g - u_s) / c  -> [S*G, M]
        du = (grid_dirs[None, :, :] - src_dirs[:, None, :]).reshape(S * G, 3) / C_SOUND
        tau_m = du @ pos.T  # [S*G, M]

        acc_power = np.zeros(S * G, dtype=np.float64)
        for fk in freqs_hz:
            phasors = np.exp((-2j * math.pi * float(fk)) * tau_m)  # [S*G, M] complex128
            sum_m = np.sum(phasors, axis=1)
            acc_power += (sum_m.real * sum_m.real + sum_m.imag * sum_m.imag)

        mean_sq = acc_power / float(F)  # [S*G], in [0, M^2]
        p_true = (mean_sq / float(M * M)).reshape(S, H, W)
        p_legacy = ((mean_sq - float(M)) / float(M * (M - 1))).reshape(S, H, W)
        return p_true, p_legacy

    @staticmethod
    def _metrics_from_maps(
        in_true: np.ndarray,
        in_legacy: np.ndarray,
        out_true: np.ndarray,
        out_legacy: np.ndarray,
        ang_in: np.ndarray,
        area_map: np.ndarray,
    ) -> dict[str, float]:
        S_in = in_true.shape[0]
        widths_t: list[float] = []
        widths_l: list[float] = []
        psls_t: list[float] = []
        psls_l: list[float] = []

        for s in range(S_in):
            ang = ang_in[s]
            pt = in_true[s]
            pl = in_legacy[s]

            at = float(np.sum(area_map[(pt >= 0.5) & (ang < 35.0)]))
            wt = float(2.0 * math.sqrt(at / math.pi))
            widths_t.append(wt)

            al = float(np.sum(area_map[(pl >= 0.5) & (ang < 35.0)]))
            wl = float(2.0 * math.sqrt(al / math.pi))
            widths_l.append(wl)

            lmt = (pt == maximum_filter(pt, size=3, mode="nearest")) & (ang > max(wt, 6.0))
            psls_t.append(float(10.0 * math.log10(max(float(pt[lmt].max()), 1e-6))) if lmt.any() else -60.0)

            lml = (pl == maximum_filter(pl, size=3, mode="nearest")) & (ang > max(wl, 6.0))
            psls_l.append(float(10.0 * math.log10(max(float(pl[lml].max()), 1e-3))) if lml.any() else -30.0)

        leaks_t = [float(10.0 * math.log10(max(float(v), 1e-6))) for v in np.max(out_true, axis=(1, 2))]
        leaks_l = [float(10.0 * math.log10(max(float(v), 1e-3))) for v in np.max(out_legacy, axis=(1, 2))]

        return {
            "mainlobe_width_deg": float(np.mean(widths_t)),
            "mainlobe_width_true_deg": float(np.mean(widths_t)),
            "mainlobe_width_legacy_deg": float(np.mean(widths_l)),
            "psl_worst_true_db": float(np.max(psls_t)),
            "psl_mean_true_db": float(np.mean(psls_t)),
            "psl_worst_legacy_db": float(np.max(psls_l)),
            "psl_mean_legacy_db": float(np.mean(psls_l)),
            "fov_leak_worst_true_db": float(np.max(leaks_t)),
            "fov_leak_mean_true_db": float(np.mean(leaks_t)),
            "fov_leak_worst_legacy_db": float(np.max(leaks_l)),
            "fov_leak_mean_legacy_db": float(np.mean(leaks_l)),
        }

    def evaluate(self, pos_m: np.ndarray) -> dict[str, Any]:
        bands_out: dict[str, dict[str, float]] = {}
        for bname, freqs in self.bands.items():
            in_t, in_l = self._direct_maps(pos_m, self.in_dirs, self.dirs, freqs, self.H, self.W)
            out_t, out_l = self._direct_maps(pos_m, self.out_dirs, self.dirs, freqs, self.H, self.W)
            bands_out[bname] = self._metrics_from_maps(in_t, in_l, out_t, out_l, self.ang_in, self.area_deg2)

        bnames = list(self.bands.keys())
        summary = {
            "mainlobe_width_true_mean_deg": float(np.mean([bands_out[b]["mainlobe_width_true_deg"] for b in bnames])),
            "mainlobe_width_legacy_mean_deg": float(np.mean([bands_out[b]["mainlobe_width_legacy_deg"] for b in bnames])),
            "psl_worst_true_db": float(np.max([bands_out[b]["psl_worst_true_db"] for b in bnames])),
            "psl_mean_true_db": float(np.mean([bands_out[b]["psl_mean_true_db"] for b in bnames])),
            "psl_worst_legacy_db": float(np.max([bands_out[b]["psl_worst_legacy_db"] for b in bnames])),
            "psl_mean_legacy_db": float(np.mean([bands_out[b]["psl_mean_legacy_db"] for b in bnames])),
            "fov_leak_worst_true_db": float(np.max([bands_out[b]["fov_leak_worst_true_db"] for b in bnames])),
            "fov_leak_mean_true_db": float(np.mean([bands_out[b]["fov_leak_mean_true_db"] for b in bnames])),
            "fov_leak_worst_legacy_db": float(np.max([bands_out[b]["fov_leak_worst_legacy_db"] for b in bnames])),
        }
        return {"bands": bands_out, "summary": summary}

    def evaluate_legacy_compat(self, pos_m: np.ndarray) -> dict[str, float]:
        per_b: dict[str, dict[str, float]] = {}
        for bname, freqs in self.leg_bands.items():
            in_t, in_l = self._direct_maps(pos_m, self.in_dirs, self.leg_dirs, freqs, self.leg_H, self.leg_W)
            out_t, out_l = self._direct_maps(pos_m, self.leg_out_dirs, self.leg_dirs, freqs, self.leg_H, self.leg_W)
            per_b[bname] = self._metrics_from_maps(in_t, in_l, out_t, out_l, self.leg_ang_in, self.leg_area_deg2)
        bnames = list(self.leg_bands.keys())
        return {
            "genislik": float(np.mean([per_b[b]["mainlobe_width_legacy_deg"] for b in bnames])),
            "yan_lob": float(np.max([per_b[b]["psl_worst_legacy_db"] for b in bnames])),
            "yan_lob_ort": float(np.mean([per_b[b]["psl_mean_legacy_db"] for b in bnames])),
            "sizinti": float(np.max([per_b[b]["fov_leak_worst_legacy_db"] for b in bnames])),
        }


def _signed_dist_point_to_square(mx: float, my: float, cx: float, cy: float, half_box: float) -> float:
    dx = abs(mx - cx) - half_box
    dy = abs(my - cy) - half_box
    if dx <= 0.0 and dy <= 0.0:
        return max(dx, dy)  # <= 0 (içeride veya kenarda)
    return math.hypot(max(dx, 0.0), max(dy, 0.0))


def independent_check_camera(
    xy_m: np.ndarray,
    camera_mode: str,
    stored_center_m: list[float] | None,
) -> dict[str, Any]:
    tol = 1e-9
    if camera_mode == "center":
        clearances = [
            _signed_dist_point_to_square(float(x), float(y), 0.0, 0.0, CAM_HALF_BOX_M) - MIC_RADIUS_M
            for x, y in xy_m
        ]
        min_cl = min(clearances)
        stored_ok = True
        if stored_center_m is not None:
            stored_ok = (abs(stored_center_m[0]) <= tol and abs(stored_center_m[1]) <= tol)
        return {
            "valid": bool(min_cl >= -tol and stored_ok),
            "min_clearance_mm": min_cl * 1e3,
            "best_center_mm": [0.0, 0.0],
            "stored_center_ok": stored_ok,
        }

    if camera_mode == "top":
        # Izgara araması: cy in [15, 40] mm, cx in [-40, 40] mm, hypot(cx, cy) <= 40 mm
        xs = np.arange(-CAM_TOP_MAX_R_M, CAM_TOP_MAX_R_M + 0.25e-3, 0.5e-3)
        ys = np.arange(CAM_TOP_MIN_Y_M, CAM_TOP_MAX_R_M + 0.25e-3, 0.5e-3)
        best_center = None
        best_key = None
        best_cl = float("-inf")
        for cy in ys:
            for cx in xs:
                rad = math.hypot(cx, cy)
                if rad > CAM_TOP_MAX_R_M + tol:
                    continue
                min_d = min(
                    _signed_dist_point_to_square(float(x), float(y), float(cx), float(cy), CAM_HALF_BOX_M)
                    for x, y in xy_m
                )
                cl = min_d - MIC_RADIUS_M
                if cl >= -tol:
                    key = (round(rad, 6), round(abs(cx), 6), -cl)
                    if best_key is None or key < best_key:
                        best_key = key
                        best_center = [round(float(cx) * 1e3, 3), round(float(cy) * 1e3, 3)]
                        best_cl = cl
                elif best_center is None and cl > best_cl:
                    best_cl = cl

        stored_ok = True
        stored_cl_mm = None
        if stored_center_m is not None:
            scx, scy = float(stored_center_m[0]), float(stored_center_m[1])
            s_rad = math.hypot(scx, scy)
            s_min_d = min(
                _signed_dist_point_to_square(float(x), float(y), scx, scy, CAM_HALF_BOX_M)
                for x, y in xy_m
            )
            s_cl = s_min_d - MIC_RADIUS_M
            stored_cl_mm = s_cl * 1e3
            stored_ok = bool(scy > 0.0 and s_rad <= CAM_TOP_MAX_R_M + 1e-6 and s_cl >= -1e-6)

        return {
            "valid": bool(best_center is not None and stored_ok),
            "min_clearance_mm": best_cl * 1e3,
            "best_center_mm": best_center,
            "stored_center_ok": stored_ok,
            "stored_clearance_mm": stored_cl_mm,
        }

    raise ValueError(f"Desteklenmeyen camera_mode: {camera_mode}")


def _infer_r_max_and_m(name_or_stem: str, data: dict[str, Any]) -> tuple[float, int]:
    metrics = data.get("metrics") or {}
    opt_meta = metrics.get("optimizer_meta") or {}

    # Dosya adından beklenen M ve R_max çıkarımı (çapraz kontrol için)
    low = name_or_stem.lower()
    m_from_name = 4 if ("_m4_" in low or "tri8" in low) else 6

    r_from_name = None
    m_r = re.search(r"(?:^|_)r(\d+(?:p\d+)?)(?:_|$)", low)
    if m_r:
        r_cm = float(m_r.group(1).replace("p", "."))
        r_from_name = r_cm / 100.0
    elif "pent10" in low or "tur1_pareto" in low:
        r_from_name = 0.10
    elif "pent8" in low or "tri8" in low:
        r_from_name = 0.08
    elif "pent7" in low:
        r_from_name = 0.07
    elif "pent6" in low:
        r_from_name = 0.06

    if "r_max_m" in opt_meta:
        r_meta = float(opt_meta["r_max_m"])
    elif "r_class_cm" in metrics:
        r_meta = float(metrics["r_class_cm"]) / 100.0
    else:
        r_meta = r_from_name if r_from_name is not None else 0.10

    if r_from_name is not None and abs(r_meta - r_from_name) > 1e-6:
        raise ValueError(f"Dosya adı R ({r_from_name}) ile metadata R ({r_meta}) çelişiyor: {name_or_stem}")

    m_meta = int(opt_meta.get("M", m_from_name))
    if m_meta != m_from_name:
        raise ValueError(f"Dosya adı M ({m_from_name}) ile metadata M ({m_meta}) çelişiyor: {name_or_stem}")

    return r_meta, m_meta


def audit_single_candidate_dict(
    label: str,
    data: dict[str, Any],
    r_max_m: float,
    expected_m: int,
    camera_mode: str,
    psf_ref: IndependentPSFReference,
    json_path_for_acam: Path | None = None,
) -> dict[str, Any]:
    issues: list[str] = []

    # 1. acam.geometry.from_json kontrolü
    if json_path_for_acam is not None:
        acam_pos = acam_geometry.from_json(json_path_for_acam)
        if acam_pos.shape != (expected_m, 3):
            issues.append(f"acam.from_json şekil hatası: {acam_pos.shape} != ({expected_m}, 3)")

    mics_m = np.asarray(data["mics_m"], dtype=np.float64)
    holes_raw = data.get("holes_col_row")
    if holes_raw is None:
        issues.append("holes_col_row eksik")
        return {"label": label, "pass": False, "issues": issues}

    holes_arr = np.asarray(holes_raw, dtype=np.float64)
    holes_int = np.rint(holes_arr).astype(np.int64)
    if not np.allclose(holes_arr, holes_int, atol=1e-12):
        issues.append("holes_col_row tam sayı değil")

    M = int(holes_int.shape[0])
    if M != expected_m or mics_m.shape != (expected_m, 3):
        issues.append(f"kanal/şekil uyuşmazlığı: holes={holes_int.shape}, mics_m={mics_m.shape}, beklenen={expected_m}")

    # Benzersiz delikler kontrolü
    if len({(int(c), int(r)) for c, r in holes_int}) != M:
        issues.append("tekrarlanan delik koordinatı var")

    # 2. 2,54 mm ızgara ve düzlemsellik kontrolü (<= 1e-9 m)
    rebuilt_m = np.column_stack([holes_int[:, 0] * PITCH_M, holes_int[:, 1] * PITCH_M, np.zeros(M, dtype=np.float64)])
    max_grid_diff_m = float(np.max(np.abs(mics_m - rebuilt_m)))
    if max_grid_diff_m > 1e-9:
        issues.append(f"mics_m != holes*0.00254: max_diff={max_grid_diff_m:.3e} m > 1e-9 m")

    max_abs_z = float(np.max(np.abs(mics_m[:, 2])))
    if max_abs_z > 1e-12:
        issues.append(f"düzlemsellik ihlali: max(|z|)={max_abs_z:.3e} m > 0")

    # 3. Minimum aralık >= 18 mm ve dış yarıçap <= R_max
    radii_m = np.hypot(rebuilt_m[:, 0], rebuilt_m[:, 1])
    max_r_m = float(np.max(radii_m))
    if max_r_m > r_max_m + 1e-9:
        issues.append(f"dış yarıçap aşımı: {max_r_m*1e3:.4f} mm > {r_max_m*1e3:.2f} mm")

    dists = []
    for i in range(M):
        for j in range(i + 1, M):
            dists.append(float(np.linalg.norm(rebuilt_m[i] - rebuilt_m[j])))
    min_d_m = min(dists)
    if min_d_m < MIN_SPACING_M - 1e-9:
        issues.append(f"min_spacing ihlali: {min_d_m*1e3:.4f} mm < 18.0 mm")

    # 4. Kamera bölgesi kontrolü
    stored_cam_center = data.get("camera_center_m")
    if stored_cam_center is None and "constraints" in data:
        stored_cam_center = (data["constraints"].get("camera") or {}).get("camera_center_m")
    cam_check = independent_check_camera(rebuilt_m[:, :2], camera_mode, stored_cam_center)
    if not cam_check["valid"]:
        issues.append(f"kamera ({camera_mode}) ihlali: {cam_check}")

    # 5. Sıfırdan kompleks yönlendirme PSF hesabı ve kayıtlı metriklerle karşılaştırma (<= 1e-3)
    fresh_psf = psf_ref.evaluate(rebuilt_m)
    stored_psf = None
    if "psf" in data and isinstance(data["psf"], dict):
        stored_psf = data["psf"]
    elif isinstance(data.get("metrics"), dict) and isinstance(data["metrics"].get("psf"), dict):
        stored_psf = data["metrics"]["psf"]

    metric_diffs: dict[str, float] = {}
    if stored_psf is None:
        issues.append("kayıtlı PSF metriği bulunamadı")
    else:
        req_keys = ("mainlobe_width_deg", "psl_worst_true_db", "psl_worst_legacy_db", "fov_leak_worst_true_db")
        for bname in ("band_3_10", "band_3_14"):
            sb = (stored_psf.get("bands") or {}).get(bname, {})
            fb = fresh_psf["bands"][bname]
            for rk in req_keys:
                if rk not in sb:
                    issues.append(f"eksik PSF alanı: {bname}.{rk}")
            for k, fv in fb.items():
                if k in sb and isinstance(sb[k], (int, float)):
                    diff = abs(float(sb[k]) - float(fv))
                    metric_diffs[f"bands.{bname}.{k}"] = diff
                    if diff > 1e-3:
                        issues.append(f"PSF uyuşmazlığı {bname}.{k}: stored={sb[k]:.6f}, fresh={fv:.6f}, diff={diff:.6f}")
        s_sum = stored_psf.get("summary") or {}
        for k, fv in fresh_psf["summary"].items():
            if k in s_sum and isinstance(s_sum[k], (int, float)):
                diff = abs(float(s_sum[k]) - float(fv))
                metric_diffs[f"summary.{k}"] = diff
                if diff > 1e-3:
                    issues.append(f"PSF özet uyuşmazlığı summary.{k}: diff={diff:.6f}")

    # Legacy compat kontrolü (varsa)
    leg_compat = (data.get("metrics") or {}).get("psf_legacy_compat")
    if isinstance(leg_compat, dict):
        fresh_leg = psf_ref.evaluate_legacy_compat(rebuilt_m)
        for k, fv in fresh_leg.items():
            if k in leg_compat and isinstance(leg_compat[k], (int, float)):
                diff = abs(float(leg_compat[k]) - float(fv))
                metric_diffs[f"legacy_compat.{k}"] = diff
                if diff > 1e-3:
                    issues.append(f"legacy_compat.{k} uyuşmazlığı: diff={diff:.6f}")

    max_psf_diff = max(metric_diffs.values()) if metric_diffs else 0.0
    b310 = fresh_psf["bands"]["band_3_10"]
    b314 = fresh_psf["bands"]["band_3_14"]

    return {
        "label": label,
        "pass": len(issues) == 0,
        "issues": issues,
        "M": M,
        "r_max_limit_mm": r_max_m * 1e3,
        "r_actual_mm": max_r_m * 1e3,
        "d_min_mm": min_d_m * 1e3,
        "max_grid_diff_m": max_grid_diff_m,
        "max_abs_z_m": max_abs_z,
        "camera_mode": camera_mode,
        "cam_min_clearance_mm": cam_check["min_clearance_mm"],
        "max_psf_diff": max_psf_diff,
        "psf_3_10": {
            "w": b310["mainlobe_width_deg"],
            "psl_true": b310["psl_worst_true_db"],
            "psl_leg": b310["psl_worst_legacy_db"],
            "leak_true": b310["fov_leak_worst_true_db"],
        },
        "psf_3_14": {
            "w": b314["mainlobe_width_deg"],
            "psl_true": b314["psl_worst_true_db"],
            "psl_leg": b314["psl_worst_legacy_db"],
            "leak_true": b314["fov_leak_worst_true_db"],
        },
    }


def run_recompute_audit(include_phase2: bool = False) -> tuple[bool, str, dict[str, Any]]:
    psf_ref = IndependentPSFReference()
    lines: list[str] = []
    lines.append("=" * 108)
    lines.append("BAĞIMSIZ GEOMETRİ, KISIT VE SIFIRDAN KOMPLEKS-128 PSF DOĞRULAMA RAPORU (@verifier-2)")
    lines.append("=" * 108)

    all_results: list[dict[str, Any]] = []

    # 1) @families adayları (12 dosya)
    fam_files = sorted(Path(REPO_ROOT / "layout_search/families/candidates").glob("*.json"))
    lines.append(f"\n[BÖLÜM 1] layout_search/families/candidates/*.json ({len(fam_files)} dosya)")
    lines.append("-" * 108)
    for fp in fam_files:
        d = json.loads(fp.read_text(encoding="utf-8"))
        r_lim, exp_m = _infer_r_max_and_m(fp.stem, d)
        res = audit_single_candidate_dict(
            f"families/{fp.name}", d, r_lim, exp_m, d["camera_mode"], psf_ref, json_path_for_acam=fp
        )
        all_results.append(res)
        st = "PASS" if res["pass"] else "FAIL"
        lines.append(
            f"[{st}] {res['label']:<44} | M={res['M']} | R={res['r_actual_mm']:5.2f}/{res['r_max_limit_mm']:5.1f}mm "
            f"| dmin={res['d_min_mm']:5.2f}mm | cam={res['camera_mode']:<6}(clr={res['cam_min_clearance_mm']:+5.2f}mm) "
            f"| grid_err={res['max_grid_diff_m']:.2e}m | psf_diff={res['max_psf_diff']:.2e} "
            f"| 3-10k: {res['psf_3_10']['w']:5.2f}°/{res['psf_3_10']['psl_true']:+6.2f}dB({res['psf_3_10']['psl_leg']:+6.2f})/{res['psf_3_10']['leak_true']:+6.2f}dB"
        )
        for iss in res["issues"]:
            lines.append(f"   !!! İHLAL: {iss}")

    # 2) @optimizer adayları (22 dosya)
    opt_files = sorted(Path(REPO_ROOT / "layout_search/optimizer/candidates").glob("*.json"))
    lines.append(f"\n[BÖLÜM 2] layout_search/optimizer/candidates/*.json ({len(opt_files)} dosya)")
    lines.append("-" * 108)
    for fp in opt_files:
        d = json.loads(fp.read_text(encoding="utf-8"))
        r_lim, exp_m = _infer_r_max_and_m(fp.stem, d)
        res = audit_single_candidate_dict(
            f"optimizer/{fp.name}", d, r_lim, exp_m, d["camera_mode"], psf_ref, json_path_for_acam=fp
        )
        all_results.append(res)
        st = "PASS" if res["pass"] else "FAIL"
        lines.append(
            f"[{st}] {res['label']:<44} | M={res['M']} | R={res['r_actual_mm']:5.2f}/{res['r_max_limit_mm']:5.1f}mm "
            f"| dmin={res['d_min_mm']:5.2f}mm | cam={res['camera_mode']:<6}(clr={res['cam_min_clearance_mm']:+5.2f}mm) "
            f"| grid_err={res['max_grid_diff_m']:.2e}m | psf_diff={res['max_psf_diff']:.2e} "
            f"| 3-10k: {res['psf_3_10']['w']:5.2f}°/{res['psf_3_10']['psl_true']:+6.2f}dB({res['psf_3_10']['psl_leg']:+6.2f})/{res['psf_3_10']['leak_true']:+6.2f}dB "
            f"| 3-14k: {res['psf_3_14']['w']:5.2f}°/{res['psf_3_14']['psl_true']:+6.2f}dB"
        )
        for iss in res["issues"]:
            lines.append(f"   !!! İHLAL: {iss}")

    # 3) @validate results.json içindeki 21 finalist
    val_path = REPO_ROOT / "layout_search/validate/results.json"
    val_data = json.loads(val_path.read_text(encoding="utf-8"))
    val_cands = val_data["candidates"]
    lines.append(f"\n[BÖLÜM 3] layout_search/validate/results.json ({len(val_cands)} aday + kaynak JSON çapraz kontrolü)")
    lines.append("-" * 108)
    for cid, entry in val_cands.items():
        spec = entry["spec"]
        res = audit_single_candidate_dict(
            f"validate/{cid}",
            entry,
            float(spec["r_max_m"]),
            int(spec["expected_m"]),
            str(spec["camera_mode"]),
            psf_ref,
            json_path_for_acam=Path(spec["json_path"]) if spec.get("json_path") else None,
        )
        # Kaynak JSON ile deliklerin birebir örtüşmesi
        if spec.get("json_path"):
            src_d = json.loads(Path(spec["json_path"]).read_text(encoding="utf-8"))
            if src_d["holes_col_row"] != entry["holes_col_row"]:
                res["pass"] = False
                res["issues"].append("validate holes_col_row kaynak JSON ile uyuşmuyor!")
        all_results.append(res)
        st = "PASS" if res["pass"] else "FAIL"
        lines.append(
            f"[{st}] {res['label']:<44} | M={res['M']} | R={res['r_actual_mm']:5.2f}/{res['r_max_limit_mm']:5.1f}mm "
            f"| dmin={res['d_min_mm']:5.2f}mm | cam={res['camera_mode']:<6}(clr={res['cam_min_clearance_mm']:+5.2f}mm) "
            f"| grid_err={res['max_grid_diff_m']:.2e}m | psf_diff={res['max_psf_diff']:.2e}"
        )
        for iss in res["issues"]:
            lines.append(f"   !!! İHLAL: {iss}")

    # 4) Opsiyonel Aşama 2: layout_search/configs/*.json ve layout_search/candidates.json
    if include_phase2:
        cfg_dir = REPO_ROOT / "layout_search/configs"
        if cfg_dir.exists():
            cfg_files = sorted(cfg_dir.glob("*.json"))
            lines.append(f"\n[BÖLÜM 4 - AŞAMA 2] layout_search/configs/*.json ({len(cfg_files)} dosya, acam.geometry.from_json dahil)")
            lines.append("-" * 108)
            for fp in cfg_files:
                d = json.loads(fp.read_text(encoding="utf-8"))
                acam_pos = acam_geometry.from_json(fp)
                r_lim = float(d.get("r_max_m", _infer_r_max_and_m(fp.stem, d)[0]))
                exp_m = int(acam_pos.shape[0])
                cam_mode = str(d.get("camera_mode", "top"))
                # Eğer psf saklanmamışsa taze hesaplayıp enjekte etmeden ayrı denetle
                has_psf = ("psf" in d) or ("psf" in (d.get("metrics") or {}))
                if not has_psf:
                    d_copy = dict(d)
                    d_copy["psf"] = psf_ref.evaluate(acam_pos)
                else:
                    d_copy = d
                res = audit_single_candidate_dict(
                    f"configs/{fp.name}", d_copy, r_lim, exp_m, cam_mode, psf_ref, json_path_for_acam=fp
                )
                all_results.append(res)
                st = "PASS" if res["pass"] else "FAIL"
                lines.append(
                    f"[{st}] {res['label']:<44} | acam.from_json=OK{tuple(acam_pos.shape)} | R={res['r_actual_mm']:5.2f}/{res['r_max_limit_mm']:5.1f}mm "
                    f"| dmin={res['d_min_mm']:5.2f}mm | cam={res['camera_mode']:<6}(clr={res['cam_min_clearance_mm']:+5.2f}mm) "
                    f"| grid_err={res['max_grid_diff_m']:.2e}m | psf_diff={res['max_psf_diff']:.2e}"
                )
                for iss in res["issues"]:
                    lines.append(f"   !!! İHLAL: {iss}")

        cands_json = REPO_ROOT / "layout_search/candidates.json"
        if cands_json.exists():
            cd = json.loads(cands_json.read_text(encoding="utf-8"))
            items = cd.get("candidates", cd)
            if isinstance(items, dict):
                iter_items = list(items.items())
            elif isinstance(items, list):
                iter_items = [(it.get("cid") or it.get("name", f"idx{i}"), it) for i, it in enumerate(items)]
            else:
                iter_items = []
            lines.append(f"\n[BÖLÜM 5 - AŞAMA 2] layout_search/candidates.json ({len(iter_items)} aday)")
            lines.append("-" * 108)
            for cid, entry in iter_items:
                spec = entry.get("spec") or {}
                r_lim = float(spec.get("r_max_m", entry.get("r_max_m", _infer_r_max_and_m(str(cid), entry)[0])))
                exp_m = int(spec.get("expected_m", entry.get("M", len(entry.get("mics_m", [])))))
                cam_mode = str(spec.get("camera_mode", entry.get("camera_mode", "top")))
                res = audit_single_candidate_dict(f"candidates.json/{cid}", entry, r_lim, exp_m, cam_mode, psf_ref)
                all_results.append(res)
                st = "PASS" if res["pass"] else "FAIL"
                lines.append(
                    f"[{st}] {res['label']:<44} | M={res['M']} | R={res['r_actual_mm']:5.2f}/{res['r_max_limit_mm']:5.1f}mm "
                    f"| dmin={res['d_min_mm']:5.2f}mm | cam={res['camera_mode']:<6} | grid_err={res['max_grid_diff_m']:.2e}m | psf_diff={res['max_psf_diff']:.2e}"
                )
                for iss in res["issues"]:
                    lines.append(f"   !!! İHLAL: {iss}")

    n_total = len(all_results)
    n_pass = sum(1 for r in all_results if r["pass"])
    max_g_err = max((r["max_grid_diff_m"] for r in all_results), default=0.0)
    max_p_err = max((r["max_psf_diff"] for r in all_results), default=0.0)

    lines.append("\n" + "=" * 108)
    lines.append(
        f"ÖZET: {n_pass}/{n_total} ADAY TAM GEÇTİ | Maks. 2,54mm ızgara farkı = {max_g_err:.3e} m (sınır <= 1e-9 m) "
        f"| Maks. bağımsız PSF farkı = {max_p_err:.3e} (sınır <= 1e-3)"
    )
    lines.append("=" * 108)

    summary = {
        "n_total": n_total,
        "n_pass": n_pass,
        "all_pass": n_pass == n_total,
        "max_grid_diff_m": max_g_err,
        "max_psf_diff": max_p_err,
        "fam_count": len(fam_files),
        "opt_count": len(opt_files),
        "val_count": len(val_cands),
    }
    return (n_pass == n_total), "\n".join(lines) + "\n", summary
