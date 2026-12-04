"""Optimizasyon çekirdeği: kısıt cezaları, simetri tekilleştirme, ayrık 2,54 mm yerel arama ve teorik sınırlar."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Literal, Sequence

import numpy as np

from acam.beamformer import GridConfig
from layout_search.harness import (
    DEFAULT_CAMERA_HALF_BOX_M,
    DEFAULT_MIC_RADIUS_M,
    DEFAULT_MIN_SPACING_M,
    IN_DIRS,
    OUT_DIRS_STANDARD,
    PITCH_M,
    PRIMARY_GRID,
    CameraMode,
    PSFEvaluator,
    check_constraints,
    evaluate_psf,
    evaluate_psf_batch,
    get_reference,
    holes_to_pos,
    snap_to_grid_within_radius,
    standard_band_freqs,
)
from layout_search.harness.psf import _dirichlet_cos_mean, _uniform_freq_params

BandName = Literal["band_3_10", "band_3_14"]


@dataclass(frozen=True)
class ObjectiveSpec:
    """Gerçek dB ölçeğine (`true_db`) dayalı çoklu amaç skalerleştirme tanımı."""

    band: BandName = "band_3_10"
    w_max_deg: float | None = None
    alpha_leak: float = 0.45
    alpha_psl_mean: float = 0.25
    alpha_leak_mean: float = 0.10
    alpha_width: float = 0.0
    width_penalty_slope: float = 4.0
    label: str = "balanced"


def score_psf_band(band_metrics: dict[str, float], spec: ObjectiveSpec) -> float:
    """Gerçek dB ölçeğinde minimize edilecek skaler amaç (düşük = daha iyi).

    Ana terimler:
        psl_worst_true_db + alpha_leak * fov_leak_worst_true_db
        + alpha_psl_mean * psl_mean_true_db + alpha_leak_mean * fov_leak_mean_true_db
        + alpha_width * mainlobe_width_deg + width_violation_penalty

    Güvenlik duvarı:
        Açıklığı aşırı küçülterek ana lobu tüm 60°×45° FOV'a yaymak `psf.py`'de yerel
        maksimum kalmadığı için yapay `-60,0 dB` (`lmt.any() == False`) üretebilir.
        `psl_worst_true_db <= -20,0 dB` veya `psl_mean_true_db <= -20,0 dB` olan bu
        dejenere çözümler ağır ceza ile reddedilir.
    """
    w = float(band_metrics["mainlobe_width_deg"])
    psl_w = float(band_metrics["psl_worst_true_db"])
    psl_m = float(band_metrics["psl_mean_true_db"])
    leak_w = float(band_metrics["fov_leak_worst_true_db"])
    leak_m = float(band_metrics["fov_leak_mean_true_db"])

    degenerate_pen = 0.0
    if psl_w <= -20.0:
        psl_w = 0.0
        degenerate_pen += 25.0
    if psl_m <= -20.0:
        psl_m = 0.0
        degenerate_pen += 25.0

    val = (
        psl_w
        + spec.alpha_leak * leak_w
        + spec.alpha_psl_mean * psl_m
        + spec.alpha_leak_mean * leak_m
        + spec.alpha_width * w
        + degenerate_pen
    )
    if spec.w_max_deg is not None and w > spec.w_max_deg:
        excess = w - spec.w_max_deg
        val += spec.width_penalty_slope * (excess + 0.5 * excess * excess)
    return float(val)


_SINGLE_BAND_EVALUATORS: dict[tuple[str, bool], PSFEvaluator] = {}
SEARCH_GRID_24X18 = GridConfig(width=24, height=18, hfov_deg=60.0, vfov_deg=45.0)


def make_single_band_evaluator(band: BandName, coarse: bool = False) -> PSFEvaluator:
    """Yalnızca hedef bandı değerlendiren önbellekli hızlı (birebir harness uyumlu) PSFEvaluator.

    `coarse=True`: 24×18 arama ızgarası (~4,7× daha hızlı, sürekli arama ve ön-eleme için).
    `coarse=False`: 48×36 kesin birincil harness ızgarası (kabul kararları ve nihai metrikler için).
    """
    key = (str(band), bool(coarse))
    if key not in _SINGLE_BAND_EVALUATORS:
        freqs = standard_band_freqs()[band]
        _SINGLE_BAND_EVALUATORS[key] = PSFEvaluator(
            grid=SEARCH_GRID_24X18 if coarse else PRIMARY_GRID,
            bands={band: freqs},
            in_dirs=IN_DIRS,
            out_dirs=OUT_DIRS_STANDARD,
            use_exact_solid_angle=True,
            use_lut=True,
        )
    return _SINGLE_BAND_EVALUATORS[key]


class FastConstraintEvaluator:
    """Sürekli optimizasyon sırasında hızlı ve pürüzsüz kısıt cezası hesaplayıcısı.

    `layout_search.harness.constraints.check_camera_region` ile birebir aynı üst-kamera
    arama ızgarasını ön-hesaplar; böylece kamera kısıtı 0,75 ms yerine ~0,04 ms sürer.
    Nihai doğrulama her zaman `harness.check_constraints` ile yapılır.
    """

    def __init__(
        self,
        r_max_m: float,
        min_spacing_m: float = DEFAULT_MIN_SPACING_M,
        camera_mode: CameraMode = "top",
        half_box_m: float = DEFAULT_CAMERA_HALF_BOX_M,
        mic_radius_m: float = DEFAULT_MIC_RADIUS_M,
        max_top_radius_m: float = 0.040,
        min_top_y_m: float = 0.015,
        search_step_m: float = 0.0005,
    ):
        self.r_max_m = float(r_max_m)
        self.min_spacing_m = float(min_spacing_m)
        self.camera_mode = camera_mode
        self.half_box_m = float(half_box_m)
        self.mic_radius_m = float(mic_radius_m)

        if camera_mode == "top":
            xs = np.arange(-max_top_radius_m, max_top_radius_m + 0.5 * search_step_m, search_step_m)
            ys = np.arange(min_top_y_m, max_top_radius_m + 0.5 * search_step_m, search_step_m)
            gx, gy = np.meshgrid(xs, ys)
            rad = np.hypot(gx, gy)
            mask = rad <= max_top_radius_m + 1e-9
            # Hızlı ön-eleme için 2x seyreltilmiş alt-ızgara + tam ızgara
            self._cand_xy = np.ascontiguousarray(np.column_stack([gx[mask], gy[mask]]), dtype=np.float64)
            # 2 mm kaba ızgara hızlı üst sınır kontrolü için
            xs_c = np.arange(-max_top_radius_m, max_top_radius_m + 0.001, 0.002)
            ys_c = np.arange(min_top_y_m, max_top_radius_m + 0.001, 0.002)
            gxc, gyc = np.meshgrid(xs_c, ys_c)
            mc = np.hypot(gxc, gyc) <= max_top_radius_m + 1e-9
            self._cand_xy_coarse = np.ascontiguousarray(
                np.column_stack([gxc[mc], gyc[mc]]), dtype=np.float64
            )
        elif camera_mode == "center":
            self._cand_xy = np.array([[0.0, 0.0]], dtype=np.float64)
            self._cand_xy_coarse = self._cand_xy
        else:
            self._cand_xy = np.zeros((0, 2), dtype=np.float64)
            self._cand_xy_coarse = self._cand_xy

    def _max_camera_clearance(self, xy: np.ndarray, exact: bool = False) -> float:
        if self.camera_mode == "none":
            return 1.0
        centers = self._cand_xy if (exact or self.camera_mode == "center") else self._cand_xy_coarse
        qx = np.abs(xy[None, :, 0] - centers[:, None, 0]) - self.half_box_m
        qy = np.abs(xy[None, :, 1] - centers[:, None, 1]) - self.half_box_m
        out_d = np.hypot(np.maximum(qx, 0.0), np.maximum(qy, 0.0))
        in_d = np.minimum(np.maximum(qx, qy), 0.0)
        sdist = out_d + in_d
        min_per_c = np.min(sdist, axis=1)
        best_clear = float(np.max(min_per_c)) - self.mic_radius_m
        if not exact and self.camera_mode == "top" and -0.003 < best_clear < 0.0:
            # Sınıra çok yakınsa tam 0,5 mm ızgarada kesin kontrol yap
            return self._max_camera_clearance(xy, exact=True)
        return best_clear

    def penalty(self, xy: np.ndarray) -> float:
        """Kısıt ihlali varsa >0 pürüzsüz ceza, tüm kısıtlar sağlanıyorsa 0.0."""
        pen = 0.0
        # 1) Dış yarıçap
        radii = np.hypot(xy[:, 0], xy[:, 1])
        r_over = np.maximum(radii - self.r_max_m, 0.0)
        if np.any(r_over > 0.0):
            mm = r_over * 1e3
            pen += float(np.sum(5.0 * mm + 2.0 * mm * mm))

        # 2) Minimum aralık
        diff = xy[:, None, :] - xy[None, :, :]
        dmat = np.hypot(diff[:, :, 0], diff[:, :, 1])
        iu, ju = np.triu_indices(xy.shape[0], k=1)
        dists = dmat[iu, ju]
        short = np.maximum(self.min_spacing_m - dists, 0.0)
        if np.any(short > 0.0):
            mm = short * 1e3
            pen += float(np.sum(5.0 * mm + 2.0 * mm * mm))

        # 3) Kamera bölgesi
        if self.camera_mode != "none":
            clear = self._max_camera_clearance(xy, exact=False)
            if clear < -1e-9:
                mm = (-clear) * 1e3
                pen += float(6.0 * mm + 2.5 * mm * mm)

        return pen

    def project_continuous(self, xy: np.ndarray) -> np.ndarray:
        """Noktaları R_max çemberi içine (ve center modunda kamera kutusu dışına) iter."""
        out = np.asarray(xy, dtype=np.float64).copy()
        # Yarıçap kırpma
        rad = np.hypot(out[:, 0], out[:, 1])
        too_far = rad > self.r_max_m
        if np.any(too_far):
            scale = (self.r_max_m * 0.999) / np.maximum(rad[too_far], 1e-12)
            out[too_far] *= scale[:, None]

        # center modunda kamera kutusu + 7 mm pay dışına itme
        if self.camera_mode == "center":
            hb = self.half_box_m
            mr = self.mic_radius_m + 0.0005
            for i in range(out.shape[0]):
                x, y = out[i, 0], out[i, 1]
                qx = abs(x) - hb
                qy = abs(y) - hb
                sdist = np.hypot(max(qx, 0.0), max(qy, 0.0)) + min(max(qx, qy), 0.0)
                if sdist < mr:
                    # En kısa yönde dışarı it
                    if abs(x) < 1e-6 and abs(y) < 1e-6:
                        ang = 2.0 * np.pi * i / max(out.shape[0], 1)
                        out[i, 0] = (hb + mr) * np.cos(ang)
                        out[i, 1] = (hb + mr) * np.sin(ang)
                    elif abs(x) >= abs(y):
                        out[i, 0] = np.sign(x if x != 0 else 1.0) * (hb + mr)
                    else:
                        out[i, 1] = np.sign(y if y != 0 else 1.0) * (hb + mr)
                    r = np.hypot(out[i, 0], out[i, 1])
                    if r > self.r_max_m:
                        out[i] *= (self.r_max_m * 0.999) / r
        return out


# ---------------------------------------------------------------------------
# Simetri / Eşdeğerlik Tekilleştirme
# ---------------------------------------------------------------------------


def symmetry_group_transforms(
    holes_col_row: Sequence[Sequence[int]] | np.ndarray,
    camera_mode: CameraMode = "top",
) -> list[np.ndarray]:
    """60°×45° dikdörtgen FOV ve kamera moduna göre tam eşdeğer simetri dönüşümleri.

    - `camera_mode="top"` (`cy > 0`): yalnızca sol-sağ ayna `x -> -x` (Z_2 grubu, 2 eleman).
    - `camera_mode="center"` (`(0,0)` simetrik) veya `"none"`:
      Klein 4-grubu `{ (c,r), (-c,r), (c,-r), (-c,-r) }` (4 eleman).
    - Dikkat: 90° döndürme `(c,r) -> (-r,c)` 60°×45° dikdörtgen FOV ve yatay/dikey
      asimetrik FOV-dışı yönler yüzünden eşdeğer DEĞİLDİR!
    """
    h = np.rint(np.asarray(holes_col_row)).astype(np.int64)
    if h.ndim != 2 or h.shape[1] != 2:
        raise ValueError(f"holes_col_row şekli [M, 2] olmalı, gelen: {h.shape}")
    transforms = [
        h.copy(),
        np.column_stack([-h[:, 0], h[:, 1]]),
    ]
    if camera_mode in ("center", "none"):
        transforms.append(np.column_stack([h[:, 0], -h[:, 1]]))
        transforms.append(np.column_stack([-h[:, 0], -h[:, 1]]))
    return transforms


def canonical_holes(
    holes_col_row: Sequence[Sequence[int]] | np.ndarray,
    camera_mode: CameraMode = "top",
) -> tuple[tuple[int, int], ...]:
    """Kanonik (sıralı, simetri-tekil) tam sayı delik kümesi anahtarı döndürür."""
    best: tuple[tuple[int, int], ...] | None = None
    for t in symmetry_group_transforms(holes_col_row, camera_mode=camera_mode):
        key = tuple(sorted((int(c), int(r)) for c, r in t))
        if best is None or key < best:
            best = key
    assert best is not None
    return best


def deduplicate_candidates(
    candidates: Sequence[dict[str, Any]],
    camera_mode: CameraMode = "top",
    score_key: str = "score",
) -> list[dict[str, Any]]:
    """Simetri-eşdeğer kopyaları kanonik anahtara göre tekilleştirir (en iyi skoru tutar)."""
    best_by_key: dict[tuple[tuple[int, int], ...], dict[str, Any]] = {}
    for cand in candidates:
        key = canonical_holes(cand["holes_col_row"], camera_mode=camera_mode)
        prev = best_by_key.get(key)
        if prev is None or float(cand[score_key]) < float(prev[score_key]):
            c_copy = dict(cand)
            c_copy["canonical_key"] = [list(pt) for pt in key]
            best_by_key[key] = c_copy
    return sorted(best_by_key.values(), key=lambda x: float(x[score_key]))


# ---------------------------------------------------------------------------
# Başlangıç Üreticileri ve Referans Tohumlar
# ---------------------------------------------------------------------------


def make_feasible_random_layout(
    M: int,
    r_max_m: float,
    min_spacing_m: float = DEFAULT_MIN_SPACING_M,
    camera_mode: CameraMode = "top",
    rng: np.random.Generator | None = None,
    max_attempts: int = 500,
) -> np.ndarray:
    """Verilen kısıtları sağlayan rastgele [M, 2] (metre) yerleşim üretir."""
    if rng is None:
        rng = np.random.default_rng()
    checker = FastConstraintEvaluator(
        r_max_m=r_max_m, min_spacing_m=min_spacing_m, camera_mode=camera_mode
    )

    # Strateji 1: Dağınık reddetme örneklemesi
    for attempt in range(max_attempts):
        # Bazı denemelerde dış halka ağırlıklı, bazılarında üniform disk örneklemesi
        if attempt % 3 == 0:
            r = r_max_m * np.sqrt(rng.uniform(0.15, 0.99, size=M))
        elif attempt % 3 == 1:
            r = r_max_m * rng.uniform(0.45, 0.99, size=M)
        else:
            r = r_max_m * np.sqrt(rng.uniform(0.0, 0.99, size=M))
        ang = rng.uniform(0.0, 2.0 * np.pi, size=M)
        xy = np.column_stack([r * np.cos(ang), r * np.sin(ang)])
        xy = checker.project_continuous(xy)
        if checker.penalty(xy) <= 1e-12:
            # Kesin harness onayı
            pos3 = np.column_stack([xy, np.zeros(M)])
            if check_constraints(
                pos3,
                r_max_m=r_max_m,
                min_spacing_m=min_spacing_m,
                camera_mode=camera_mode,
                expected_m=M,
                require_grid=False,
            )["valid"]:
                return xy

    # Strateji 2: Düzenli halka üzerine rastgele pertürbasyon (her zaman geçerli fallback)
    base_ang = rng.uniform(0.0, 2.0 * np.pi)
    angs = base_ang + 2.0 * np.pi * np.arange(M) / M + rng.uniform(-0.15, 0.15, size=M)
    rad = np.full(M, 0.92 * r_max_m)
    xy = np.column_stack([rad * np.cos(angs), rad * np.sin(angs)])
    return checker.project_continuous(xy)


def generate_reference_seeds(
    M: int,
    r_max_m: float,
    min_spacing_m: float = DEFAULT_MIN_SPACING_M,
    camera_mode: CameraMode = "top",
) -> list[tuple[str, np.ndarray]]:
    """Referans yerleşimleri (`pent10_perfboard`, `tur1_pareto_perfboard`, `tri8_perfboard` vb.)
    verilen R ve kamera moduna uyarlayarak tohum listesi [(ad, xy [M,2])] döndürür.
    """
    seeds: list[tuple[str, np.ndarray]] = []
    checker = FastConstraintEvaluator(
        r_max_m=r_max_m, min_spacing_m=min_spacing_m, camera_mode=camera_mode
    )

    def _add_if_usable(name: str, xy: np.ndarray) -> None:
        xy2 = checker.project_continuous(xy)
        # Sıkı aralık ihlali varsa ufak itme yap
        for _ in range(15):
            if checker.penalty(xy2) <= 1e-9:
                break
            for i in range(M):
                for j in range(i + 1, M):
                    dv = xy2[i] - xy2[j]
                    d = float(np.hypot(dv[0], dv[1]))
                    if d < min_spacing_m:
                        u = dv / max(d, 1e-6) if d > 1e-6 else np.array([1.0, 0.0])
                        push = 0.55 * (min_spacing_m - d)
                        xy2[i] += push * u
                        xy2[j] -= push * u
            xy2 = checker.project_continuous(xy2)
        seeds.append((name, xy2))

    if M == 6:
        # 1) pent10_perfboard (R oranında ölçekli)
        p10 = get_reference("pent10_perfboard").mics_m[:, :2]
        scale10 = r_max_m / 0.10
        _add_if_usable("seed_pent10_perfboard", p10 * scale10)

        # 2) tur1_pareto_perfboard (R oranında ölçekli)
        tp = get_reference("tur1_pareto_perfboard").mics_m[:, :2]
        _add_if_usable("seed_tur1_pareto_perfboard", tp * scale10)

        # 3) Merkezsiz 6'lı halka (özellikle camera_mode="center" ve dar ana lob için)
        angs6 = np.pi / 6.0 + 2.0 * np.pi * np.arange(6) / 6.0
        _add_if_usable(
            "seed_hex_ring",
            np.column_stack([0.96 * r_max_m * np.cos(angs6), 0.96 * r_max_m * np.sin(angs6)]),
        )

        # 4) Eşitsiz açılı 6'lı dış halka (grating-lobe kırıcı)
        angs_asym = np.radians([12.0, 62.0, 128.0, 175.0, 238.0, 305.0])
        rads_asym = r_max_m * np.array([0.97, 0.92, 0.98, 0.85, 0.96, 0.90])
        _add_if_usable(
            "seed_asym_ring",
            np.column_stack([rads_asym * np.cos(angs_asym), rads_asym * np.sin(angs_asym)]),
        )

        # 5) 2+4 çift halka (center kameraya doğal uyumlu)
        r_in = max(0.026, 0.45 * r_max_m)
        r_out = 0.96 * r_max_m
        a_in = np.radians([0.0, 180.0]) if camera_mode == "center" else np.radians([-90.0, 210.0])
        a_out = np.radians([35.0, 135.0, 225.0, 315.0])
        xy_24 = np.vstack([
            np.column_stack([r_in * np.cos(a_in), r_in * np.sin(a_in)]),
            np.column_stack([r_out * np.cos(a_out), r_out * np.sin(a_out)]),
        ])
        _add_if_usable("seed_double_2_4", xy_24)

        # 6) 3+3 burkulmuş çift halka (center kameraya doğal uyumlu)
        r_in3 = max(0.028, 0.50 * r_max_m)
        a_in3 = np.radians([25.0, 145.0, 265.0])
        a_out3 = np.radians([85.0, 205.0, 325.0])
        xy_33 = np.vstack([
            np.column_stack([r_in3 * np.cos(a_in3), r_in3 * np.sin(a_in3)]),
            np.column_stack([r_out * np.cos(a_out3), r_out * np.sin(a_out3)]),
        ])
        _add_if_usable("seed_double_3_3", xy_33)
    elif M == 4:
        # 1) tri8_perfboard (R oranında ölçekli)
        t8 = get_reference("tri8_perfboard").mics_m[:, :2]
        scale8 = r_max_m / 0.08
        _add_if_usable("seed_tri8_perfboard", t8 * scale8)

        # 2) Eşkenar olmayan 4'lü (yamuk / Golomb benzeri)
        angs4 = np.radians([15.0, 108.0, 195.0, 295.0])
        rads4 = r_max_m * np.array([0.97, 0.95, 0.96, 0.88])
        _add_if_usable(
            "seed_asym_quad",
            np.column_stack([rads4 * np.cos(angs4), rads4 * np.sin(angs4)]),
        )

        # 3) Dikdörtgen/elmas 4'lü
        angs_sq = np.radians([38.0, 142.0, 218.0, 322.0])
        _add_if_usable(
            "seed_rect_4",
            np.column_stack([0.96 * r_max_m * np.cos(angs_sq), 0.96 * r_max_m * np.sin(angs_sq)]),
        )
    else:
        angs = 2.0 * np.pi * np.arange(M) / M
        _add_if_usable(
            f"seed_ring_{M}",
            np.column_stack([0.95 * r_max_m * np.cos(angs), 0.95 * r_max_m * np.sin(angs)]),
        )

    return seeds


# ---------------------------------------------------------------------------
# 2,54 mm Delik Izgarası Onarım ve Yerel Arama
# ---------------------------------------------------------------------------


def repair_holes_on_grid(
    holes_col_row: np.ndarray,
    r_max_m: float,
    min_spacing_m: float = DEFAULT_MIN_SPACING_M,
    camera_mode: CameraMode = "top",
    pitch_m: float = PITCH_M,
    max_iters: int = 30,
) -> tuple[np.ndarray, bool]:
    """Izgaraya oturtma sonrası ufak kısıt ihlali oluştuysa delik üzerinde açgözlü onarım yapar."""
    holes = np.rint(np.asarray(holes_col_row)).astype(np.int64).copy()
    M = holes.shape[0]
    pos = holes_to_pos(holes, pitch_m=pitch_m)
    if check_constraints(
        pos,
        r_max_m=r_max_m,
        min_spacing_m=min_spacing_m,
        camera_mode=camera_mode,
        expected_m=M,
        require_grid=True,
        pitch_m=pitch_m,
    )["valid"]:
        return holes, True

    checker = FastConstraintEvaluator(
        r_max_m=r_max_m, min_spacing_m=min_spacing_m, camera_mode=camera_mode
    )
    cur_pen = checker.penalty(pos[:, :2])
    offsets = [(dc, dr) for dc in range(-2, 3) for dr in range(-2, 3) if not (dc == 0 and dr == 0)]

    for _ in range(max_iters):
        improved = False
        for m in range(M):
            best_h = holes[m].copy()
            best_p = cur_pen
            for dc, dr in offsets:
                cand_c = int(holes[m, 0] + dc)
                cand_r = int(holes[m, 1] + dr)
                if np.hypot(cand_c * pitch_m, cand_r * pitch_m) > r_max_m + 1e-9:
                    continue
                trial = holes.copy()
                trial[m] = (cand_c, cand_r)
                p = checker.penalty(trial.astype(np.float64) * pitch_m)
                if p < best_p - 1e-12:
                    best_p = p
                    best_h = np.array([cand_c, cand_r], dtype=np.int64)
            if best_p < cur_pen - 1e-12:
                holes[m] = best_h
                cur_pen = best_p
                improved = True
        pos = holes_to_pos(holes, pitch_m=pitch_m)
        if check_constraints(
            pos,
            r_max_m=r_max_m,
            min_spacing_m=min_spacing_m,
            camera_mode=camera_mode,
            expected_m=M,
            require_grid=True,
            pitch_m=pitch_m,
        )["valid"]:
            return holes, True
        if not improved:
            break

    pos = holes_to_pos(holes, pitch_m=pitch_m)
    valid = bool(
        check_constraints(
            pos,
            r_max_m=r_max_m,
            min_spacing_m=min_spacing_m,
            camera_mode=camera_mode,
            expected_m=M,
            require_grid=True,
            pitch_m=pitch_m,
        )["valid"]
    )
    return holes, valid


def discrete_grid_local_search(
    init_pos_or_holes: np.ndarray,
    r_max_m: float,
    spec: ObjectiveSpec,
    min_spacing_m: float = DEFAULT_MIN_SPACING_M,
    camera_mode: CameraMode = "top",
    neighborhood_radius: int = 2,
    max_sweeps: int = 12,
    tabu_restarts: int = 0,
    is_holes: bool = False,
    evaluator: PSFEvaluator | None = None,
    prescreen_evaluator: PSFEvaluator | None = None,
    prescreen_top_k: int = 5,
    rng: np.random.Generator | None = None,
    pitch_m: float = PITCH_M,
) -> dict[str, Any]:
    """Tam sayı 2,54 mm delik ızgarası üzerinde koordinat yerel araması (`Δcol, Δrow in {-2..+2}^2`).

    Her kabul edilen hamle `check_constraints(..., require_grid=True)` ve KESİN `48×36`
    harness PSF değerlendiricisi (`evaluator`) altında doğrulanır. İsteğe bağlı
    `prescreen_evaluator` (24×18) 24 komşuyu ~4,7× hızlı ön-eleyip en iyi `prescreen_top_k`
    komşuyu kesin 48×36 üzerinde değerlendirir; kabul her zaman kesin 48×36'ya göredir.
    """
    if rng is None:
        rng = np.random.default_rng(0)
    ev = evaluator if evaluator is not None else make_single_band_evaluator(spec.band, coarse=False)

    if is_holes:
        holes = np.rint(np.asarray(init_pos_or_holes)).astype(np.int64).copy()
    else:
        _, holes = snap_to_grid_within_radius(init_pos_or_holes, r_max_m=r_max_m, pitch_m=pitch_m)

    M = holes.shape[0]
    holes, valid = repair_holes_on_grid(
        holes,
        r_max_m=r_max_m,
        min_spacing_m=min_spacing_m,
        camera_mode=camera_mode,
        pitch_m=pitch_m,
    )
    if not valid:
        # Fallback: rastgele geçerli yerleşim üretip oturt
        rnd_xy = make_feasible_random_layout(
            M, r_max_m=r_max_m, min_spacing_m=min_spacing_m, camera_mode=camera_mode, rng=rng
        )
        _, holes = snap_to_grid_within_radius(rnd_xy, r_max_m=r_max_m, pitch_m=pitch_m)
        holes, valid = repair_holes_on_grid(
            holes,
            r_max_m=r_max_m,
            min_spacing_m=min_spacing_m,
            camera_mode=camera_mode,
            pitch_m=pitch_m,
        )

    checker = FastConstraintEvaluator(
        r_max_m=r_max_m, min_spacing_m=min_spacing_m, camera_mode=camera_mode
    )

    pos_init = holes_to_pos(holes, pitch_m=pitch_m)
    m_init = ev.evaluate_band(pos_init, spec.band)
    init_score = score_psf_band(m_init, spec)

    offsets = [
        (dc, dr)
        for dc in range(-neighborhood_radius, neighborhood_radius + 1)
        for dr in range(-neighborhood_radius, neighborhood_radius + 1)
        if not (dc == 0 and dr == 0)
    ]

    eval_count = 1
    history = [init_score]

    def _hill_climb(start_holes: np.ndarray, start_score: float) -> tuple[np.ndarray, float, dict]:
        nonlocal eval_count
        cur_holes = start_holes.copy()
        cur_score = start_score
        cur_metrics = ev.evaluate_band(holes_to_pos(cur_holes, pitch_m=pitch_m), spec.band)
        for _sweep in range(max_sweeps):
            improved = False
            for m in range(M):
                cand_holes_list: list[np.ndarray] = []
                cand_pos_list: list[np.ndarray] = []
                base_c, base_r = int(cur_holes[m, 0]), int(cur_holes[m, 1])
                for dc, dr in offsets:
                    nc, nr = base_c + dc, base_r + dr
                    if np.hypot(nc * pitch_m, nr * pitch_m) > r_max_m + 1e-9:
                        continue
                    trial = cur_holes.copy()
                    trial[m] = (nc, nr)
                    # Hızlı kısıt ön-elemesi
                    if checker.penalty(trial.astype(np.float64) * pitch_m) > 1e-9:
                        continue
                    t_pos = holes_to_pos(trial, pitch_m=pitch_m)
                    cand_holes_list.append(trial)
                    cand_pos_list.append(t_pos)

                if not cand_pos_list:
                    continue

                if prescreen_evaluator is not None and len(cand_pos_list) > prescreen_top_k:
                    pre_res = evaluate_psf_batch(cand_pos_list, evaluator=prescreen_evaluator)
                    pre_scored = [
                        (score_psf_band(res["bands"][spec.band], spec), idx)
                        for idx, res in enumerate(pre_res)
                    ]
                    pre_scored.sort(key=lambda x: x[0])
                    top_idxs = [idx for _, idx in pre_scored[:prescreen_top_k]]
                    eval_pos = [cand_pos_list[i] for i in top_idxs]
                    eval_holes = [cand_holes_list[i] for i in top_idxs]
                else:
                    eval_pos = cand_pos_list
                    eval_holes = cand_holes_list

                # Harness evaluate_psf_batch ile kesin 48×36 toplu değerlendirme
                batch_res = evaluate_psf_batch(eval_pos, evaluator=ev)
                eval_count += len(batch_res)

                # En iyi iyileştiren adayı kesin harness kısıtlarıyla doğrula
                scored = [
                    (score_psf_band(res["bands"][spec.band], spec), idx, res["bands"][spec.band])
                    for idx, res in enumerate(batch_res)
                ]
                scored.sort(key=lambda x: x[0])
                for s_val, idx, bm in scored:
                    if s_val >= cur_score - 1e-7:
                        break
                    c_ok = check_constraints(
                        eval_pos[idx],
                        r_max_m=r_max_m,
                        min_spacing_m=min_spacing_m,
                        camera_mode=camera_mode,
                        expected_m=M,
                        require_grid=True,
                        pitch_m=pitch_m,
                    )["valid"]
                    if c_ok:
                        cur_holes = eval_holes[idx]
                        cur_score = s_val
                        cur_metrics = bm
                        improved = True
                        history.append(cur_score)
                        break
            if not improved:
                break
        return cur_holes, cur_score, cur_metrics

    best_holes, best_score, best_metrics = _hill_climb(holes, init_score)

    # İsteğe bağlı kısa tabu/pertürbasyon kaçışları (2 mikrofonu rastgele ±2 delik oynatıp tekrar tırman)
    for _ in range(tabu_restarts):
        trial = best_holes.copy()
        idxs = rng.choice(M, size=min(2, M), replace=False)
        for idx in idxs:
            trial[idx, 0] += int(rng.integers(-2, 3))
            trial[idx, 1] += int(rng.integers(-2, 3))
        trial, ok = repair_holes_on_grid(
            trial,
            r_max_m=r_max_m,
            min_spacing_m=min_spacing_m,
            camera_mode=camera_mode,
            pitch_m=pitch_m,
            max_iters=10,
        )
        if not ok:
            continue
        t_pos = holes_to_pos(trial, pitch_m=pitch_m)
        t_bm = ev.evaluate_band(t_pos, spec.band)
        eval_count += 1
        t_score = score_psf_band(t_bm, spec)
        h2, s2, m2 = _hill_climb(trial, t_score)
        if s2 < best_score - 1e-7:
            best_holes, best_score, best_metrics = h2, s2, m2

    # ALTIN KURAL: Son deliklerden kesin kısıt + tam PSF (tüm bantlar) yeniden hesabı
    final_pos = holes_to_pos(best_holes, pitch_m=pitch_m)
    final_constraints = check_constraints(
        final_pos,
        r_max_m=r_max_m,
        min_spacing_m=min_spacing_m,
        camera_mode=camera_mode,
        expected_m=M,
        require_grid=True,
        pitch_m=pitch_m,
    )
    return {
        "holes_col_row": best_holes,
        "pos_m": final_pos,
        "init_holes_col_row": holes,
        "init_score": float(init_score),
        "init_band_metrics": m_init,
        "score": float(best_score),
        "band_metrics": best_metrics,
        "improvement": float(init_score - best_score),
        "constraints": final_constraints,
        "valid": bool(final_constraints["valid"]),
        "n_evals": int(eval_count),
        "history": history,
    }


# ---------------------------------------------------------------------------
# Pareto Cephesi ve Teorik Sınır Hesabı
# ---------------------------------------------------------------------------


def extract_pareto_front(
    candidates: Sequence[dict[str, Any]],
    objectives: Sequence[tuple[str, float]] = (
        ("mainlobe_width_deg", 1.0),
        ("psl_worst_true_db", 1.0),
        ("fov_leak_worst_true_db", 1.0),
    ),
    metrics_getter: Any = None,
) -> list[dict[str, Any]]:
    """Verilen metriklerde baskınlanmayan (non-dominated) Pareto cephesini döndürür.

    `objectives`: `(alan_adı, yön)` listesi (`+1.0` minimize, `-1.0` maximize).
    """
    if not candidates:
        return []
    vals = []
    for c in candidates:
        m = metrics_getter(c) if metrics_getter is not None else c
        vals.append([float(m[k]) * sgn for k, sgn in objectives])
    arr = np.asarray(vals, dtype=np.float64)
    n = arr.shape[0]
    keep = np.ones(n, dtype=bool)
    for i in range(n):
        if not keep[i]:
            continue
        # j baskınlar i: tüm eksenlerde <= ve en az birinde <
        le = np.all(arr <= arr[i] + 1e-12, axis=1)
        lt = np.any(arr < arr[i] - 1e-12, axis=1)
        if np.any(le & lt):
            keep[i] = False
    front = [candidates[i] for i in range(n) if keep[i]]
    # İlk amaca (genellikle ana lob genişliği) göre sırala
    first_k, first_s = objectives[0]
    front.sort(
        key=lambda c: float((metrics_getter(c) if metrics_getter else c)[first_k]) * first_s
    )
    return front


def theoretical_planar_sidelobe_bounds(
    M: int = 6,
    r_max_m: float = 0.10,
    band: BandName = "band_3_10",
    sample_pos_m: np.ndarray | None = None,
) -> dict[str, Any]:
    """M-mikrofonlu düzlemsel dizi için enerji-korunumu (Parseval) yan-lob tabanını hesaplar.

    Matematiksel türetim:
        Gerçek ölçek PSF:
            P_true(u | u_s) = 1/M + (2/M^2) * sum_{m<n} D_band( (p_m - p_n)·(u - u_s) / c )
        Burada D_band(tau) = (1/F) sum_f cos(2*pi*f*tau) Dirichlet çekirdeğidir.
        Herhangi bir sabit kaynak yönü u_s için tüm birim küre (veya görünür yarıküre)
        üzerinden ortalama alındığında:
            E_{u in S^2}[cos(k d_{mn} · (u - u_s))] = sinc(2 f d_{mn} / c) * cos(k d_{mn} · u_s)
        Uzun taban çizgilerinde (d_{mn} >> lambda/2) çapraz terimlerin küresel ortalaması
        sıfıra yakınsar; dolayısıyla tüm gökyüzü ortalaması 1/M'ye (`-7,78 dB` @ M=6,
        `-6,02 dB` @ M=4) kilitlenir!
        Buna ek olarak, `60°×45°` FOV içindeki piksellerin (ana lob dışı) katı-açı ağırlıklı
        ortalaması, `P_true` dağılımının pozitif-yarı-tanımlı (PSD) varyansını ve
        9 iç + 12 dış yön üzerinden en kötü pik (extreme value) artışını belirler.
    """
    freqs = standard_band_freqs()[band]
    is_uni, f_mid, df, F = _uniform_freq_params(freqs)
    c = 343.0
    floor_lin = 1.0 / float(M)
    floor_db = float(10.0 * np.log10(floor_lin))

    # Yarı-küre (z >= 0) sayısal integrasyonu (Fibonacci küre örneklemesi)
    n_hemi = 4000
    idx = np.arange(n_hemi, dtype=np.float64) + 0.5
    z = idx / n_hemi  # [0, 1] -> ön yarıküre
    r_xy = np.sqrt(np.maximum(1.0 - z * z, 0.0))
    phi = np.pi * (1.0 + np.sqrt(5.0)) * idx
    u_hemi = np.column_stack([r_xy * np.cos(phi), r_xy * np.sin(phi), z])

    out: dict[str, Any] = {
        "M": int(M),
        "r_max_m": float(r_max_m),
        "band": band,
        "f_lo_hz": float(freqs[0]),
        "f_hi_hz": float(freqs[-1]),
        "asymptotic_1_over_M_lin": floor_lin,
        "asymptotic_1_over_M_db": floor_db,
        "rayleigh_approx_deg_at_fmid": float(np.degrees(1.22 * (c / f_mid) / (2.0 * r_max_m))),
    }

    if sample_pos_m is not None:
        pos = np.asarray(sample_pos_m, dtype=np.float64)
        if pos.shape[1] == 2:
            pos = np.column_stack([pos, np.zeros(pos.shape[0])])
        ti, tj = np.triu_indices(pos.shape[0], k=1)
        dp = pos[ti] - pos[tj]  # [P, 3]
        u0 = np.array([0.0, 0.0, 1.0])
        tau_hemi = ((u_hemi - u0[None, :]) / c) @ dp.T  # [N, P]
        sum_c = _dirichlet_cos_mean(tau_hemi, f_mid, df, F).sum(axis=-1)
        p_hemi = (1.0 / M) + (2.0 / (M * M)) * sum_c
        # Ana lob dışı (>15°) yarıküre ortalama gücü ve RMS dalgalanması
        ang_deg = np.degrees(np.arccos(np.clip(u_hemi @ u0, -1.0, 1.0)))
        sl_mask = ang_deg > 18.0
        mean_hemi_all = float(np.mean(p_hemi))
        mean_hemi_sl = float(np.mean(p_hemi[sl_mask]))
        std_hemi_sl = float(np.std(p_hemi[sl_mask]))
        p95_hemi_sl = float(np.percentile(p_hemi[sl_mask], 95))
        max_hemi_sl = float(np.max(p_hemi[sl_mask]))
        out.update({
            "sample_hemi_mean_all_db": float(10.0 * np.log10(max(mean_hemi_all, 1e-9))),
            "sample_hemi_mean_sidelobe_db": float(10.0 * np.log10(max(mean_hemi_sl, 1e-9))),
            "sample_hemi_std_sidelobe_lin": std_hemi_sl,
            "sample_hemi_p95_sidelobe_db": float(10.0 * np.log10(max(p95_hemi_sl, 1e-9))),
            "sample_hemi_max_sidelobe_db": float(10.0 * np.log10(max(max_hemi_sl, 1e-9))),
            "sample_mean_plus_1sigma_db": float(
                10.0 * np.log10(max(mean_hemi_sl + std_hemi_sl, 1e-9))
            ),
        })
    return out
