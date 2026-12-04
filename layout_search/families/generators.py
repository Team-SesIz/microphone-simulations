"""Tur 2 Parametrik Geometri Aileleri Üreteci ve Yapım Kolaylığı Ölçütü.

Kapsanan 7 aile:
  1. Halka + Merkez (1+5): düzenli beşgen, eliptik, açısal modülasyonlu, merkez kayık
  2. Merkezsiz Tek Halka (0+6): düzenli altıgen, Golomb-benzeri eşitsiz açılı, eliptik/modüle
  3. Çift Halka (3+3, 2+4, 1+5): iç/dış yarıçap, burkulma açısı Δθ, döndürme θ_0
  4. Spiraller: logaritmik spiral, Fermat / altın-açı (137,508°) ve taranan açı adımları
  5. "Y" ve Yıldız Düzenleri: 3 kollu Y (3×2), merkez+5 kollu yıldız, 6 kollu yıldız, T/haç
  6. Izgara Tabanlı Düzenler: eksene hizalı dikdörtgen+2, L-düzeni, 6×6 Costas & 2B Golomb
  7. 4 Mikrofonlu Yedek Plan (M=4, R<=8 cm): üçgen+merkez, kare/dikdörtgen, yamuk, Y-4,
     düzensiz 4'lü halka, 4×4 Costas

Altın kural: Her üretilen sürekli yerleşim `snap_to_grid_within_radius` ile 2,54 mm delikli
karta oturtulur ve tüm metrikler yalnızca oturtulmuş delik konumlarından hesaplanır.
"""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Iterator

import numpy as np

from layout_search.harness import PITCH_M, holes_to_pos, snap_to_grid_within_radius

FAMILY_LABELS_TR: dict[str, str] = {
    "1_halka_merkez": "1. Halka+Merkez (1+5)",
    "2_merkezsiz_halka": "2. Merkezsiz Halka (0+6)",
    "3_cift_halka": "3. Çift Halka (3+3/2+4/1+5)",
    "4_spiral": "4. Spiraller (Log/Fermat)",
    "5_y_yildiz": "5. Y ve Yıldız/T/Haç",
    "6_izgara": "6. Izgara/Costas/Golomb",
    "7_yedek_4mik": "7. 4-Mik Yedek (M=4)",
}


@dataclass(frozen=True)
class ParametricCandidate:
    family: str
    subfamily: str
    params_desc: str
    r_class_m: float
    m_count: int
    holes_col_row: tuple[tuple[int, int], ...]


def canonical_holes_key(holes: np.ndarray) -> tuple[tuple[int, int], ...]:
    """Delik koordinatlarını sıralı değişmez demete çevirir."""
    pts = sorted((int(c), int(r)) for c, r in holes)
    return tuple(pts)


def translation_invariant_key(holes_key: tuple[tuple[int, int], ...]) -> tuple[tuple[int, int], ...]:
    """Uzak-alan PSF için ötelemeden bağımsız (min_c, min_r sıfırlanmış) anahtar."""
    c0 = min(c for c, _ in holes_key)
    r0 = min(r for _, r in holes_key)
    return tuple((c - c0, r - r0) for c, r in holes_key)


def _generate_costas_arrays(n: int) -> list[tuple[int, ...]]:
    """n×n boyutundaki tüm Costas permütasyonlarını (sıfır vektör tekrarı) üretir."""
    out: list[tuple[int, ...]] = []
    for perm in itertools.permutations(range(n)):
        ok = True
        for d in range(1, n):
            diffs = [perm[i + d] - perm[i] for i in range(n - d)]
            if len(set(diffs)) != len(diffs):
                ok = False
                break
        if ok:
            out.append(perm)
    return out


_COSTAS_6_CACHE: list[tuple[int, ...]] | None = None
_COSTAS_4_CACHE: list[tuple[int, ...]] | None = None


def get_costas_6() -> list[tuple[int, ...]]:
    global _COSTAS_6_CACHE
    if _COSTAS_6_CACHE is None:
        _COSTAS_6_CACHE = _generate_costas_arrays(6)
    return _COSTAS_6_CACHE


def get_costas_4() -> list[tuple[int, ...]]:
    global _COSTAS_4_CACHE
    if _COSTAS_4_CACHE is None:
        _COSTAS_4_CACHE = _generate_costas_arrays(4)
    return _COSTAS_4_CACHE


def _fit_and_snap(
    xy_m: np.ndarray,
    r_max_m: float,
    min_spacing_floor_m: float = 0.015,
) -> tuple[tuple[tuple[int, int], ...], np.ndarray] | None:
    """2B koordinatları gerekirse R içine ölçekler, 2,54 mm deliğe oturtur ve kaba ön-filtre uygular."""
    xy = np.asarray(xy_m, dtype=np.float64)
    if xy.ndim != 2 or xy.shape[1] != 2:
        return None
    radii = np.hypot(xy[:, 0], xy[:, 1])
    rmax_in = float(np.max(radii))
    if rmax_in > r_max_m + 1e-9:
        xy = xy * (r_max_m / rmax_in)
    pos3 = np.column_stack([xy, np.zeros(xy.shape[0], dtype=np.float64)])
    snapped, holes = snap_to_grid_within_radius(pos3, r_max_m=r_max_m, pitch_m=PITCH_M)
    # Çakışan delik veya < min_spacing_floor_m elemesi
    diffs = snapped[:, None, :2] - snapped[None, :, :2]
    dmat = np.hypot(diffs[:, :, 0], diffs[:, :, 1])
    iu, ju = np.triu_indices(snapped.shape[0], k=1)
    if float(np.min(dmat[iu, ju])) < min_spacing_floor_m - 1e-9:
        return None
    if float(np.max(np.hypot(snapped[:, 0], snapped[:, 1]))) > r_max_m + 1e-9:
        return None
    return canonical_holes_key(holes), snapped


def compute_buildability(
    holes_col_row: np.ndarray | tuple[tuple[int, int], ...],
    subfamily: str = "",
) -> dict:
    """Nesnel, deterministik delikli kart yapım kolaylığı puanı (0–10) ve sınıfı.

    Alt ölçütler:
      1. Ayna / Dönme Simetrisi (0–3 puan):
         - x veya y eksenine göre 1-delik toleransla tam ayna simetrisi: +2 (her iki eksen: +3)
         - Yoksa 3/4/5/6 katlı dönme simetrisi (1-delik tolerans): +2
         - Yoksa 2 katlı (180°) merkez simetrisi: +1
      2. Ortak Satır / Sütun Hizalaması (0–3 puan):
         - Eksende (col==0 veya row==0) oturan delikler ve satır/sütun paylaşım oranı.
      3. Yarıçap / Halka Düzeni (0–2 puan):
         - 1-delik (2,54 mm) toleransla gruplanan benzersiz yarıçap katmanı sayısı:
           <= 2 halka -> +2, == 3 halka -> +1, >= 4 -> 0
      4. I2S Çiftleme / Kablolama Düzeni (0–2 puan):
         - En kısa toplam uzunluklu mükemmel eşleme (M/2 çift) çift mesafelerinin
           dengesi ve eksenel yakınlığı.

    Sınıflar:
      - 7..10 -> "Yüksek"
      - 4..6  -> "Orta"
      - 0..3  -> "Düşük"
    """
    h = np.asarray(holes_col_row, dtype=np.int64)
    M = int(h.shape[0])
    pts = h.astype(np.float64)

    def _matches_transformed(pts_t: np.ndarray, tol: float = 1.05) -> bool:
        # Her nokta dönüştürülmüş kümede tol delik içinde bir eş bulmalı (birebir)
        used = [False] * M
        for i in range(M):
            best_j = -1
            best_d = 1e9
            for j in range(M):
                if used[j]:
                    continue
                d = float(np.hypot(pts[i, 0] - pts_t[j, 0], pts[i, 1] - pts_t[j, 1]))
                if d < best_d:
                    best_d = d
                    best_j = j
            if best_d > tol or best_j < 0:
                return False
            used[best_j] = True
        return True

    # 1. Simetri puanı (0..3)
    sym_x = _matches_transformed(np.column_stack([-pts[:, 0], pts[:, 1]]))
    sym_y = _matches_transformed(np.column_stack([pts[:, 0], -pts[:, 1]]))
    sym_score = 0
    sym_tags: list[str] = []
    if sym_x and sym_y:
        sym_score = 3
        sym_tags.append("XY-ayna")
    elif sym_x or sym_y:
        sym_score = 2
        sym_tags.append("X-ayna" if sym_x else "Y-ayna")
    else:
        # Dönme simetrisi kontrolü (k=3,4,5,6 ve k=2)
        rot_high = False
        for k in (6, 5, 4, 3):
            ang = 2.0 * math.pi / k
            ca, sa = math.cos(ang), math.sin(ang)
            pr = np.column_stack([pts[:, 0] * ca - pts[:, 1] * sa, pts[:, 0] * sa + pts[:, 1] * ca])
            if _matches_transformed(pr, tol=1.45):
                rot_high = True
                sym_tags.append(f"C{k}-dönme")
                break
        if rot_high:
            sym_score = 2
        elif _matches_transformed(-pts, tol=1.1):
            sym_score = 1
            sym_tags.append("C2-merkez")

    # 2. Ortak satır/sütun hizalaması (0..3)
    uniq_cols = len(set(int(c) for c in h[:, 0]))
    uniq_rows = len(set(int(r) for r in h[:, 1]))
    # Paylaşılan satır/sütun oranı: (2M - uniq_cols - uniq_rows) / (2M - 2)
    shared_ratio = max(0.0, (2 * M - uniq_cols - uniq_rows) / max(2 * M - 2, 1))
    on_axis = int(np.sum((h[:, 0] == 0) | (h[:, 1] == 0)))
    # Ek olarak 1-delik yakın hizalama değil, tam delik sırası paylaşımı ödüllendirilir
    if shared_ratio >= 0.45 or (uniq_cols <= 3 and uniq_rows <= 3):
        align_score = 3
    elif shared_ratio >= 0.25 or on_axis >= 2:
        align_score = 2
    elif shared_ratio >= 0.10 or on_axis >= 1:
        align_score = 1
    else:
        align_score = 0

    # 3. Yarıçap katmanı düzeni (0..2)
    radii = sorted(float(np.hypot(c, r)) for c, r in h)
    clusters: list[list[float]] = []
    for rv in radii:
        if not clusters or abs(rv - clusters[-1][0]) > 1.5:
            clusters.append([rv])
        else:
            clusters[-1].append(rv)
    n_rings = len(clusters)
    if n_rings <= 2:
        ring_score = 2
    elif n_rings == 3:
        ring_score = 1
    else:
        ring_score = 0

    # 4. I2S çiftleme düzeni (0..2): en kısa toplam mesafeli M/2 eşleme
    best_pairs, best_len, spread_ratio = optimal_geometric_i2s_pairs(h)
    # Yarıçapa göre ortalama çift mesafesi küçük ve çift uzunlukları dengeliyse +2
    rmax = max(radii) if radii else 1.0
    norm_pair = best_len / max((M // 2) * rmax, 1e-6)
    if norm_pair <= 1.15 and spread_ratio <= 1.35:
        i2s_score = 2
    elif norm_pair <= 1.45 and spread_ratio <= 1.80:
        i2s_score = 1
    else:
        i2s_score = 0

    total = int(sym_score + align_score + ring_score + i2s_score)
    if total >= 7:
        level = "Yüksek"
    elif total >= 4:
        level = "Orta"
    else:
        level = "Düşük"

    return {
        "sinif": level,
        "puan": total,
        "alt_puanlar": {
            "simetri": sym_score,
            "hizalama": align_score,
            "halka_duzeni": ring_score,
            "i2s_ciftleme": i2s_score,
        },
        "simetri_etiketleri": sym_tags,
        "benzersiz_sutun": uniq_cols,
        "benzersiz_satir": uniq_rows,
        "halka_sayisi": n_rings,
        "i2s_pairs_geom": best_pairs,
    }


def optimal_geometric_i2s_pairs(
    holes_col_row: np.ndarray | tuple[tuple[int, int], ...],
) -> tuple[list[list[int]], float, float]:
    """En kısa toplam kablo uzunluğunu veren M/2 I2S mikrofon eşlemesini bulur."""
    h = np.asarray(holes_col_row, dtype=np.float64)
    M = int(h.shape[0])
    if M % 2 != 0:
        # Tek sayıda (ör. 7. arka mik) ilk M-1 mikrofonu eşle, sonuncuyu tek bırakma
        pairs, tot, spr = optimal_geometric_i2s_pairs(h[:-1])
        return pairs, tot, spr

    def _pairings(items: list[int]) -> Iterator[list[tuple[int, int]]]:
        if not items:
            yield []
            return
        first = items[0]
        for idx in range(1, len(items)):
            second = items[idx]
            rest = items[1:idx] + items[idx + 1 :]
            for tail in _pairings(rest):
                yield [(first, second)] + tail

    best_p: list[tuple[int, int]] = []
    best_total = float("inf")
    best_spread = float("inf")
    for p in _pairings(list(range(M))):
        lens = [float(np.hypot(h[a, 0] - h[b, 0], h[a, 1] - h[b, 1])) for a, b in p]
        tot = sum(lens)
        if tot < best_total - 1e-9:
            best_total = tot
            best_p = p
            best_spread = max(lens) / max(min(lens), 1e-6)
    return [[int(a), int(b)] for a, b in best_p], best_total, best_spread


def _polar_xy(radii: np.ndarray, angles_rad: np.ndarray) -> np.ndarray:
    return np.column_stack([radii * np.cos(angles_rad), radii * np.sin(angles_rad)])


def generate_family_1_ring_center(r_max_m: float, quick: bool = False) -> Iterator[tuple[str, str, np.ndarray]]:
    """Aile 1 — Halka + Merkez (1+5)."""
    # 1a: Düzenli beşgen + merkez (ince döndürme adımları)
    r_fracs = (1.0,) if quick else (1.0, 0.96, 0.90)
    step_deg = 18 if quick else 2
    for rf in r_fracs:
        r = rf * r_max_m
        for th0 in range(0, 72, step_deg):
            ang = np.radians(th0) + 2.0 * np.pi * np.arange(5) / 5.0
            xy = np.vstack([[0.0, 0.0], _polar_xy(np.full(5, r), ang)])
            yield "1a_duzenli_besgen", f"r={r*1e3:.1f}mm,th0={th0}", xy

    # 1b: Eliptik beşgen + merkez
    aspects = (0.86,) if quick else (0.80, 0.88, 0.94, 1.06, 1.12)
    th_step = 45 if quick else 15
    for asp in aspects:
        for th0 in range(0, 180, th_step):
            ang = np.radians(th0) + 2.0 * np.pi * np.arange(5) / 5.0
            rx = r_max_m / max(1.0, asp)
            ry = rx * asp
            outer = np.column_stack([rx * np.cos(ang), ry * np.sin(ang)])
            xy = np.vstack([[0.0, 0.0], outer])
            yield "1b_eliptik_besgen", f"asp={asp:.2f},th0={th0}", xy

    # 1c: Açısal modülasyonlu beşgen + merkez
    alphas = (8.0,) if quick else (5.0, 10.0, 15.0)
    psis = (0.0,) if quick else (0.0, 45.0, 90.0)
    th_step = 36 if quick else 12
    for alp in alphas:
        for psi in psis:
            for th0 in range(0, 72, th_step):
                base = 2.0 * np.pi * np.arange(5) / 5.0
                ang = np.radians(th0) + base + np.radians(alp) * np.sin(2.0 * base + np.radians(psi))
                xy = np.vstack([[0.0, 0.0], _polar_xy(np.full(5, r_max_m), ang)])
                yield "1c_acisal_mod_besgen", f"a={alp:.0f},psi={psi:.0f},th0={th0}", xy

    # 1d: Hafif merkez kayık + isteğe bağlı hafif açısal modülasyonlu 1+5
    rc_fracs = (0.12,) if quick else (0.08, 0.13, 0.20)
    phi_steps = 120 if quick else 45
    th_steps = 36 if quick else 18
    amods = (0.0,) if quick else (0.0, 6.0)
    for rcf in rc_fracs:
        rc = rcf * r_max_m
        for amod in amods:
            for th0 in range(0, 72, th_steps):
                base = 2.0 * np.pi * np.arange(5) / 5.0
                ang = np.radians(th0) + base + np.radians(amod) * np.sin(2.0 * base)
                outer = _polar_xy(np.full(5, r_max_m), ang)
                for phic in range(0, 360, phi_steps):
                    c_pt = np.array([[rc * math.cos(math.radians(phic)), rc * math.sin(math.radians(phic))]])
                    yield "1d_merkez_kayik_1_5", f"rc={rc*1e3:.1f}mm,am={amod:.0f},phi={phic},th0={th0}", np.vstack([c_pt, outer])


def generate_family_2_ring_only(r_max_m: float, quick: bool = False) -> Iterator[tuple[str, str, np.ndarray]]:
    """Aile 2 — Merkezsiz Tek Halka (0+6)."""
    # 2a: Düzenli altıgen
    r_fracs = (1.0,) if quick else (1.0, 0.94, 0.86)
    step_deg = 15 if quick else 2
    for rf in r_fracs:
        r = rf * r_max_m
        for th0 in range(0, 60, step_deg):
            ang = np.radians(th0) + 2.0 * np.pi * np.arange(6) / 6.0
            yield "2a_duzenli_altigen", f"r={r*1e3:.1f}mm,th0={th0}", _polar_xy(np.full(6, r), ang)

    # 2b: Golomb-benzeri eşitsiz açılı 6'lı halka (farklı çift mesafeleri)
    golomb_patterns: list[tuple[str, tuple[int, ...], int]] = [
        ("G31", (0, 1, 3, 7, 12, 20), 31),
        ("G35", (0, 1, 3, 8, 14, 23), 35),
        ("G36a", (0, 1, 4, 10, 18, 29), 36),
        ("G36b", (0, 2, 5, 11, 19, 28), 36),
        ("G41", (0, 3, 7, 13, 21, 30), 41),
        ("G42a", (0, 2, 6, 13, 21, 31), 42),
        ("G42b", (0, 3, 8, 14, 22, 31), 42),
        ("G43", (0, 4, 9, 15, 23, 32), 43),
        ("G46", (0, 5, 11, 18, 26, 35), 46),
        ("G47", (0, 4, 10, 17, 25, 35), 47),
        ("G50", (0, 5, 12, 20, 29, 39), 50),
    ]
    if quick:
        golomb_patterns = golomb_patterns[::4]
    th_step = 72 if quick else 20
    eps_vals = (0.0,) if quick else (0.0, 0.08)
    for tag, marks, mod_n in golomb_patterns:
        base_rad = 2.0 * np.pi * np.asarray(marks, dtype=np.float64) / float(mod_n)
        for sign, sname in ((1.0, "cw"), (-1.0, "ccw")):
            if quick and sign < 0:
                continue
            for eps in eps_vals:
                radii = r_max_m * (1.0 - eps * (np.arange(6) % 2))
                for th0 in range(0, 360, th_step):
                    ang = np.radians(th0) + sign * base_rad
                    yield "2b_golomb_halka", f"{tag}_{sname},eps={eps:.2f},th0={th0}", _polar_xy(radii, ang)

    # 2c: Harmonik açısal & eliptik modülasyonlu 6'lı halka
    a1s = (12.0,) if quick else (8.0, 16.0, 24.0)
    a2s = (0.0,) if quick else (0.0, 8.0)
    asps = (1.0,) if quick else (1.0, 0.86)
    th_step = 60 if quick else 30
    for a1 in a1s:
        for a2 in a2s:
            for asp in asps:
                for th0 in range(0, 180, th_step):
                    base = 2.0 * np.pi * np.arange(6) / 6.0
                    ang = np.radians(th0) + base + np.radians(a1) * np.sin(base) + np.radians(a2) * np.sin(2.0 * base)
                    xy = np.column_stack([r_max_m * np.cos(ang), r_max_m * asp * np.sin(ang)])
                    yield "2c_eliptik_mod_halka", f"a1={a1:.0f},a2={a2:.0f},asp={asp:.2f},th0={th0}", xy


def generate_family_3_dual_ring(r_max_m: float, quick: bool = False) -> Iterator[tuple[str, str, np.ndarray]]:
    """Aile 3 — Çift Halka (3+3, 2+4, 1+5)."""
    # İç yarıçap listesi: oran + merkez kamera uyumlu fiziksel yarıçaplar (24..36 mm)
    fracs_33 = (0.45,) if quick else (0.34, 0.46, 0.58, 0.72)
    extra_r1 = (0.028,) if quick else (0.026, 0.032)
    r1_33 = sorted(set(
        [round(f * r_max_m, 4) for f in fracs_33]
        + [rv for rv in extra_r1 if rv < 0.85 * r_max_m]
    ))

    # 3a: 3 + 3 çift halka
    dth_step = 30 if quick else 12
    th0_step = 60 if quick else 24
    for r1 in r1_33:
        for dth in range(0, 120, dth_step):
            for th0 in range(0, 120, th0_step):
                a_in = np.radians(th0) + 2.0 * np.pi * np.arange(3) / 3.0
                a_out = np.radians(th0 + dth) + 2.0 * np.pi * np.arange(3) / 3.0
                xy = np.vstack([_polar_xy(np.full(3, r1), a_in), _polar_xy(np.full(3, r_max_m), a_out)])
                yield "3a_cift_3_3", f"r1={r1*1e3:.1f}mm,dth={dth},th0={th0}", xy

    # 3a-asym: hafif asimetrik 3+3 (3-katlı tekrarlılığı kırar)
    asym_deltas = (12.0,) if quick else (10.0, 18.0)
    r1_asym = r1_33[::2]
    for r1 in r1_asym:
        for delta in asym_deltas:
            for dth in range(20, 105, 40 if quick else 25):
                for th0 in range(0, 120, 60 if quick else 40):
                    a_in = np.radians([th0, th0 + 120 - delta, th0 + 240 + 0.5 * delta])
                    a_out = np.radians([th0 + dth, th0 + dth + 120 + 0.5 * delta, th0 + dth + 240 - delta])
                    xy = np.vstack([_polar_xy(np.full(3, r1), a_in), _polar_xy(np.full(3, r_max_m), a_out)])
                    yield "3a_cift_3_3_asim", f"r1={r1*1e3:.1f}mm,d={delta:.0f},dth={dth},th0={th0}", xy

    # 3b: 2 + 4 çift halka
    fracs_24 = (0.45,) if quick else (0.34, 0.48, 0.64)
    r1_24 = sorted(set(
        [round(f * r_max_m, 4) for f in fracs_24]
        + [rv for rv in ((0.025,) if quick else (0.024, 0.030)) if rv < 0.85 * r_max_m]
    ))
    inner_spans = (180.0,) if quick else (180.0, 140.0, 110.0)
    outer_asps = (1.0,) if quick else (1.0, 0.86)
    for r1 in r1_24:
        for span in inner_spans:
            for asp in outer_asps:
                for dth in range(0, 90, 45 if quick else 18):
                    for th0 in range(0, 180, 90 if quick else 36):
                        a_in = np.radians([th0, th0 + span])
                        a_out = np.radians(th0 + dth) + 2.0 * np.pi * np.arange(4) / 4.0
                        outer = np.column_stack([r_max_m * np.cos(a_out), r_max_m * asp * np.sin(a_out)])
                        xy = np.vstack([_polar_xy(np.full(2, r1), a_in), outer])
                        yield "3b_cift_2_4", f"r1={r1*1e3:.1f}mm,sp={span:.0f},asp={asp:.2f},dth={dth},th0={th0}", xy

    # 3c: 1 + 5 çift halka (iç mikrofon merkezden kayık — kamera merkezde dahil!)
    r1_15 = sorted(set(
        [round(f * r_max_m, 4) for f in ((0.35,) if quick else (0.24, 0.38, 0.52))]
        + [rv for rv in ((0.024,) if quick else (0.023, 0.027, 0.032)) if rv < 0.82 * r_max_m]
    ))
    for r1 in r1_15:
        for dth in range(0, 72, 36 if quick else 12):
            for th0 in range(0, 360, 90 if quick else 36):
                a_in = np.radians([th0])
                a_out = np.radians(th0 + dth) + 2.0 * np.pi * np.arange(5) / 5.0
                xy = np.vstack([_polar_xy(np.array([r1]), a_in), _polar_xy(np.full(5, r_max_m), a_out)])
                yield "3c_cift_1_5", f"r1={r1*1e3:.1f}mm,dth={dth},th0={th0}", xy


def generate_family_4_spirals(r_max_m: float, quick: bool = False) -> Iterator[tuple[str, str, np.ndarray]]:
    """Aile 4 — Logaritmik ve Fermat / Altın-Açı Spiralleri."""
    k = np.arange(6, dtype=np.float64)

    # 4a: Logaritmik spiral
    rmin_log = sorted(set(
        [round(f * r_max_m, 4) for f in ((0.30,) if quick else (0.18, 0.32, 0.46))]
        + [rv for rv in ((0.024,) if quick else (0.023, 0.029)) if rv < 0.70 * r_max_m]
    ))
    dths_log = (75.0, 137.508) if quick else (
        65.0, 82.0, 102.0, 120.0, 137.508, 152.0, 165.0
    )
    th_step = 90 if quick else 45
    for rmin in rmin_log:
        radii = rmin * (r_max_m / max(rmin, 1e-4)) ** (k / 5.0)
        for dth in dths_log:
            for sign, sn in ((1.0, "cw"), (-1.0, "ccw")):
                if quick and sign < 0:
                    continue
                for th0 in range(0, 360, th_step):
                    ang = np.radians(th0) + sign * np.radians(dth) * k
                    yield "4a_log_spiral", f"rmin={rmin*1e3:.1f}mm,dth={dth:.1f},{sn},th0={th0}", _polar_xy(radii, ang)

    # 4b: Fermat / Altın-Açı (137,508°) ve üs-yasası spiralleri
    rmin_fer = sorted(set(
        [0.0]
        + [round(f * r_max_m, 4) for f in (() if quick else (0.28, 0.44))]
        + [rv for rv in ((0.024,) if quick else (0.023, 0.029)) if rv < 0.70 * r_max_m]
    ))
    powers = (0.5,) if quick else (0.5, 0.8, 1.1)
    dths_fer = (137.508,) if quick else (
        108.0, 124.0, 137.508, 146.0, 158.0
    )
    for rmin in rmin_fer:
        for p in powers:
            radii = rmin + (r_max_m - rmin) * ((k / 5.0) ** p)
            for dth in dths_fer:
                for th0 in range(0, 360, 90 if quick else 45):
                    ang = np.radians(th0) + np.radians(dth) * k
                    yield "4b_fermat_spiral", f"rmin={rmin*1e3:.1f}mm,p={p:.2f},dth={dth:.1f},th0={th0}", _polar_xy(radii, ang)


def generate_family_5_y_star(r_max_m: float, quick: bool = False) -> Iterator[tuple[str, str, np.ndarray]]:
    """Aile 5 — "Y", Yıldız (5 & 6 kollu) ve T / Haç Düzenleri."""
    # 5a: 3 kollu Y (3 x 2 kol üstü mikrofonlar)
    r1_y = sorted(set(
        [round(f * r_max_m, 4) for f in ((0.42,) if quick else (0.34, 0.48, 0.60))]
        + [rv for rv in ((0.028,) if quick else (0.024, 0.030)) if rv < 0.75 * r_max_m]
    ))
    arm_skews = (0.0,) if quick else (0.0, 10.0, 18.0)
    arm_twists = (0.0, 15.0) if quick else (0.0, 12.0, 22.0)
    staggers = ((1.0, 1.0, 1.0),) if quick else ((1.0, 1.0, 1.0), (0.82, 1.0, 1.15))
    for r1 in r1_y:
        for sk in arm_skews:
            for tw in arm_twists:
                for stg in staggers:
                    for th0 in range(0, 120, 60 if quick else 30):
                        base = np.array([th0, th0 + 120.0 + sk, th0 + 240.0 - sk], dtype=np.float64)
                        r_in = np.clip(r1 * np.asarray(stg), 0.015, 0.85 * r_max_m)
                        a_in = np.radians(base)
                        a_out = np.radians(base + tw)
                        xy = np.vstack([_polar_xy(r_in, a_in), _polar_xy(np.full(3, r_max_m), a_out)])
                        yield "5a_uc_kollu_Y", f"r1={r1*1e3:.1f},sk={sk:.0f},tw={tw:.0f},th0={th0}", xy

    # 5b: Merkez + 5 kollu almaşık yarıçaplı yıldız
    alphas_5 = (0.72,) if quick else (0.60, 0.72, 0.84, 0.92)
    betas_5 = (1.0,) if quick else (1.0, 0.85)
    for alp in alphas_5:
        for bet in betas_5:
            radii = r_max_m * np.array([1.0, alp, bet, alp, 1.0], dtype=np.float64)
            for th0 in range(0, 360, 90 if quick else 30):
                ang = np.radians(th0) + 2.0 * np.pi * np.arange(5) / 5.0
                xy = np.vstack([[0.0, 0.0], _polar_xy(radii, ang)])
                yield "5b_yildiz_1_5", f"a={alp:.2f},b={bet:.2f},th0={th0}", xy

    # 5c: 6 kollu almaşık yıldız (merkezsiz, r_a / r_b)
    alphas_6 = (0.55,) if quick else (0.38, 0.48, 0.58, 0.68, 0.80)
    skews_6 = (0.0,) if quick else (0.0, 8.0, 16.0)
    for alp in alphas_6:
        radii = r_max_m * np.array([1.0, alp, 1.0, alp, 1.0, alp], dtype=np.float64)
        for sk in skews_6:
            for th0 in range(0, 60, 30 if quick else 12):
                ang = np.radians(th0) + 2.0 * np.pi * np.arange(6) / 6.0 + np.radians(sk) * (np.arange(6) % 2)
                yield "5c_yildiz_6", f"a={alp:.2f},sk={sk:.0f},th0={th0}", _polar_xy(radii, ang)

    # 5d: T ve Haç (+) düzenleri
    ax_fracs = (0.45,) if quick else (0.34, 0.48, 0.62)
    for af in ax_fracs:
        ri = max(af * r_max_m, 0.023)
        if ri >= 0.85 * r_max_m:
            continue
        for rot in ((0,) if quick else (0, 15, 30, 45)):
            ca, sa = math.cos(math.radians(rot)), math.sin(math.radians(rot))
            Rmat = np.array([[ca, -sa], [sa, ca]])
            pts1 = np.array([
                [r_max_m, 0], [-r_max_m, 0], [0, r_max_m], [0, -r_max_m],
                [ri, 0], [-ri, 0],
            ]) @ Rmat.T
            yield "5d_hac_4_2", f"x_in,ri={ri*1e3:.1f},rot={rot}", pts1
            d = ri / math.sqrt(2.0)
            pts2 = np.array([
                [r_max_m, 0], [-r_max_m, 0], [0, r_max_m], [0, -r_max_m],
                [d, d], [-d, -d],
            ]) @ Rmat.T
            yield "5d_hac_capraz", f"diag,ri={ri*1e3:.1f},rot={rot}", pts2
            pts3 = np.array([
                [r_max_m, 0], [-r_max_m, 0], [0, r_max_m], [0, -r_max_m],
                [0.0, 0.0], [0.0, -ri],
            ]) @ Rmat.T
            yield "5d_hac_merkez", f"c1,ri={ri*1e3:.1f},rot={rot}", pts3

    # T-düzeni (yatay çubuk 3 veya 4 mik + dikey gövde 3 veya 2 mik)
    y_bars = (0.55,) if quick else (0.42, 0.60, 0.74)
    for yb_f in y_bars:
        yb = yb_f * r_max_m
        xb = math.sqrt(max(r_max_m ** 2 - yb ** 2, 1e-6))
        if xb < 0.025:
            continue
        for stem_x_f in ((0.0,) if quick else (0.0, 0.20)):
            sx = stem_x_f * xb
            y_bot = -math.sqrt(max(r_max_m ** 2 - sx ** 2, 1e-6))
            for mid_y_f in ((-0.25,) if quick else (0.05, -0.25, -0.50)):
                ym = mid_y_f * r_max_m
                pts_t33 = np.array([
                    [-xb, yb], [0.0, yb], [xb, yb],
                    [sx, ym], [sx, 0.5 * (ym + y_bot)], [sx, y_bot],
                ])
                pts_t42 = np.array([
                    [-xb, yb], [-0.33 * xb, yb], [0.33 * xb, yb], [xb, yb],
                    [sx, ym], [sx, y_bot],
                ])
                for rot in ((0,) if quick else (0, 90, 180, 270)):
                    ca, sa = math.cos(math.radians(rot)), math.sin(math.radians(rot))
                    Rmat = np.array([[ca, -sa], [sa, ca]])
                    yield "5d_T_3_3", f"yb={yb*1e3:.0f},ym={ym*1e3:.0f},rot={rot}", pts_t33 @ Rmat.T
                    yield "5d_T_4_2", f"yb={yb*1e3:.0f},ym={ym*1e3:.0f},rot={rot}", pts_t42 @ Rmat.T


def generate_family_6_grid(r_max_m: float, quick: bool = False) -> Iterator[tuple[str, str, np.ndarray]]:
    """Aile 6 — Delikli Kart Izgara Tabanlı Düzenler (Dikdörtgen+2, L, Costas/Golomb)."""
    max_h = int(math.floor(r_max_m / PITCH_M))

    # 6a: Eksene hizalı dikdörtgen/kare (±a, ±b) + 2 mikrofon
    a_vals = range(max(9, int(0.50 * max_h)), max_h - 1, 7 if quick else 3)
    for a in a_vals:
        b_max = int(math.floor(math.sqrt(max(max_h * max_h - a * a, 0))))
        if b_max < 9:
            continue
        b_vals = range(max(9, int(0.50 * b_max)), b_max + 1, 7 if quick else 3)
        for b in b_vals:
            if math.hypot(a, b) * PITCH_M > r_max_m + 1e-9:
                continue
            corners = np.array([[-a, -b], [-a, b], [a, -b], [a, b]], dtype=np.float64) * PITCH_M
            c_step = 8 if quick else 3
            for c in range(max(9, int(0.45 * max_h)), max_h + 1, c_step):
                extra = np.array([[-c, 0], [c, 0]], dtype=np.float64) * PITCH_M
                yield "6a_dikdortgen_x2", f"a={a},b={b},cx={c}", np.vstack([corners, extra])
                extra_y = np.array([[0, -c], [0, c]], dtype=np.float64) * PITCH_M
                yield "6a_dikdortgen_y2", f"a={a},b={b},cy={c}", np.vstack([corners, extra_y])
            if not quick:
                c_mid = max(9, int(0.55 * max_h))
                for dx, dy in ((0, -max_h), (max_h, 0)):
                    for ex, ey in ((-c_mid, 0), (0, max_h), (0, 0)):
                        if (dx, dy) == (ex, ey):
                            continue
                        if math.hypot(dx, dy) * PITCH_M <= r_max_m and math.hypot(ex, ey) * PITCH_M <= r_max_m:
                            extra = np.array([[dx, dy], [ex, ey]], dtype=np.float64) * PITCH_M
                            yield "6a_dikdortgen_asim2", f"a={a},b={b},e=({dx},{dy},{ex},{ey})", np.vstack([corners, extra])

    # 6b: L-düzeni (eksene hizalı iki kol, eşit ve Golomb aralıklı)
    l_patterns = [
        ((0.0, 0.35, 0.70, 1.0), (0.50, 1.0)),
        ((0.0, 0.25, 0.65, 1.0), (0.40, 1.0)),
        ((0.0, 0.45, 1.0), (0.30, 0.65, 1.0)),
        ((0.0, 0.33, 1.0), (0.33, 0.72, 1.0)),
    ]
    if quick:
        l_patterns = l_patterns[:1]
    for xs_f, ys_f in l_patterns:
        for span_f in ((0.68,) if quick else (0.62, 0.68)):
            span = span_f * 2.0 * r_max_m
            x0, y0 = -0.5 * span, -0.5 * span
            pts = [[x0 + xf * span, y0] for xf in xs_f] + [[x0, y0 + yf * span] for yf in ys_f]
            pts_arr = np.asarray(pts, dtype=np.float64)
            for rot in ((0, 180) if quick else (0, 90, 180, 270)):
                ca, sa = math.cos(math.radians(rot)), math.sin(math.radians(rot))
                Rmat = np.array([[ca, -sa], [sa, ca]])
                yield "6b_L_duzeni", f"nx={len(xs_f)},ny={len(ys_f)},rot={rot}", pts_arr @ Rmat.T

    # 6c: 6×6 Costas dizileri (sıfır vektör tekrarlı 2B delikli kart seyrek cetvelleri!)
    costas6 = get_costas_6()
    if quick:
        costas6 = costas6[::16]
    s_max = max(2, int(math.floor(r_max_m / (2.5 * math.sqrt(2.0) * PITCH_M))))
    s_candidates = sorted(set([s_max, s_max + 1, s_max + 2]))
    if quick:
        s_candidates = [s_max]
    for idx_c, perm in enumerate(costas6):
        cols = np.arange(6, dtype=np.float64) - 2.5
        rows = np.asarray(perm, dtype=np.float64) - 2.5
        for sx in s_candidates:
            sy_list = (sx,) if quick else sorted(set([sx, sx + 1]))
            for sy in sy_list:
                xy = np.column_stack([cols * sx * PITCH_M, rows * sy * PITCH_M])
                if float(np.max(np.hypot(xy[:, 0], xy[:, 1]))) <= r_max_m + 1e-9:
                    yield "6c_costas_6x6", f"id={idx_c},sx={sx},sy={sy}", xy
                elif sx == sy == s_max + 1:
                    yield "6c_costas_6x6", f"id={idx_c},scaled", xy

    # 6d: 2B Golomb Cetveli tabanlı seyrek delik yerleşimleri (tam sayı katları)
    golomb_2d_templates = [
        ((-3, -2, 1, 3, -1, 2), (-3, 2, -2, 1, 3, -1)),
        ((-4, -2, 0, 3, 4, -1), (-2, 3, -4, 2, -1, 4)),
        ((-5, -3, 0, 2, 5, -1), (-1, 4, -4, 3, 1, -3)),
        ((-5, -1, 1, 4, 5, -4), (-3, 5, -5, 2, -1, 3)),
        ((-4, -3, 1, 4, 0, -1), (2, -3, 4, -1, -4, 3)),
        ((-5, -2, 2, 5, 0, 0), (-2, 4, -4, 2, 5, -5)),
        ((-5, -2, 2, 5, -3, 3), (-3, 4, -4, 3, 2, -2)),
        ((-6, -2, 2, 6, -4, 4), (-2, 5, -5, 2, -4, 4)),
    ]
    for tid, (cu, ru) in enumerate(golomb_2d_templates[::2] if quick else golomb_2d_templates):
        c_arr = np.asarray(cu, dtype=np.float64)
        r_arr = np.asarray(ru, dtype=np.float64)
        rmax_u = float(np.max(np.hypot(c_arr, r_arr)))
        step_h = max(1, int(math.floor(r_max_m / (rmax_u * PITCH_M))))
        for sh in (([step_h]) if quick else sorted(set([step_h, max(1, step_h - 1)]))):
            xy0 = np.column_stack([c_arr * sh * PITCH_M, r_arr * sh * PITCH_M])
            for rot in ((0, 90) if quick else (0, 90, 180, 270)):
                ca, sa = math.cos(math.radians(rot)), math.sin(math.radians(rot))
                Rmat = np.array([[ca, -sa], [sa, ca]])
                yield "6d_golomb_2d", f"tpl={tid},sh={sh},rot={rot}", xy0 @ Rmat.T


def generate_family_7_backup_4mic(r_max_m: float, quick: bool = False) -> Iterator[tuple[str, str, np.ndarray]]:
    """Aile 7 — 4 Mikrofonlu Yedek Plan (M = 4, R <= 8 cm)."""
    # 7a: Üçgen + merkez (tri8_perfboard ve döndürülmüş/ölçekli/hafif asimetrik varyantları)
    r_fracs = (1.0,) if quick else (1.0, 0.94, 0.86)
    th_step = 20 if quick else 4
    for rf in r_fracs:
        r = rf * r_max_m
        for th0 in range(0, 120, th_step):
            ang = np.radians(th0) + 2.0 * np.pi * np.arange(3) / 3.0
            xy = np.vstack([[0.0, 0.0], _polar_xy(np.full(3, r), ang)])
            yield "7a_ucgen_merkez", f"r={r*1e3:.1f}mm,th0={th0}", xy

    # 7a-asim: üçgen + kayık iç mik veya eşit olmayan kol açıları
    for rc_f in ((0.22,) if quick else (0.14, 0.26, 0.38)):
        rc = rc_f * r_max_m
        for d_ang in ((0.0,) if quick else (0.0, 14.0)):
            for th0 in range(0, 120, 60 if quick else 24):
                ang = np.radians([th0, th0 + 120.0 + d_ang, th0 + 240.0 - d_ang])
                outer = _polar_xy(np.full(3, r_max_m), ang)
                for phic in range(0, 360, 120 if quick else 60):
                    c_pt = np.array([[rc * math.cos(math.radians(phic)), rc * math.sin(math.radians(phic))]])
                    yield "7a_ucgen_kayik", f"rc={rc*1e3:.1f},da={d_ang:.0f},phi={phic},th0={th0}", np.vstack([c_pt, outer])

    # 7b: Kare ve dikdörtgen (0+4)
    asps = (1.0, 0.75) if quick else (1.0, 0.88, 0.76, 0.64)
    for asp in asps:
        for th0 in range(0, 90, 30 if quick else 8):
            a = r_max_m / math.hypot(1.0, asp)
            b = a * asp
            pts = np.array([[-a, -b], [-a, b], [a, -b], [a, b]], dtype=np.float64)
            ca, sa = math.cos(math.radians(th0)), math.sin(math.radians(th0))
            Rmat = np.array([[ca, -sa], [sa, ca]])
            yield "7b_kare_dikdortgen", f"asp={asp:.2f},th0={th0}", pts @ Rmat.T

    # 7c: Eşkenar olmayan yamuk / uçurtma (0+4, merkez kamera dostu)
    w_ratios = (0.60,) if quick else (0.48, 0.65, 0.82)
    y_ratios = (0.55,) if quick else (0.40, 0.56, 0.72)
    for wr in w_ratios:
        for yr in y_ratios:
            y_top = yr * r_max_m
            x_top = math.sqrt(max(r_max_m ** 2 - y_top ** 2, 1e-6))
            y_bot = -math.sqrt(max(r_max_m ** 2 - (wr * x_top) ** 2, 1e-6)) * 0.92
            x_bot = wr * x_top
            pts = np.array([[-x_top, y_top], [x_top, y_top], [-x_bot, y_bot], [x_bot, y_bot]], dtype=np.float64)
            for rot in range(0, 360, 120 if quick else 30):
                ca, sa = math.cos(math.radians(rot)), math.sin(math.radians(rot))
                Rmat = np.array([[ca, -sa], [sa, ca]])
                yield "7c_yamuk_dortgen", f"wr={wr:.2f},yr={yr:.2f},rot={rot}", pts @ Rmat.T

    # 7d: Y-4 düzeni (3 dış kol + 1 iç mik — merkez kamera için r1 >= 23 mm)
    r1_y4 = sorted(set(
        [round(f * r_max_m, 4) for f in ((0.42,) if quick else (0.32, 0.48))]
        + [rv for rv in ((0.025,) if quick else (0.024, 0.030)) if rv < 0.78 * r_max_m]
    ))
    for r1 in r1_y4:
        for th0 in range(0, 120, 60 if quick else 24):
            for arm_idx_deg in range(0, 360, 120 if quick else 45):
                a_out = np.radians(th0) + 2.0 * np.pi * np.arange(3) / 3.0
                a_in = np.radians([th0 + arm_idx_deg])
                xy = np.vstack([_polar_xy(np.array([r1]), a_in), _polar_xy(np.full(3, r_max_m), a_out)])
                yield "7d_Y4", f"r1={r1*1e3:.1f},phi={arm_idx_deg},th0={th0}", xy

    # 7e: Düzensiz 4'lü halka (Golomb açıları — 6 çiftin tamamı farklı!)
    golomb4 = [
        ("G7", (0, 1, 3, 6), 10),
        ("G11", (0, 1, 4, 6), 11),
        ("G14", (0, 2, 5, 9), 14),
        ("G17", (0, 2, 6, 11), 17),
        ("G20", (0, 3, 7, 13), 20),
        ("G23", (0, 4, 9, 15), 23),
    ]
    for tag, marks, mod_n in (golomb4[::3] if quick else golomb4):
        base = 2.0 * np.pi * np.asarray(marks, dtype=np.float64) / float(mod_n)
        for r_mod in ((0.0,) if quick else (0.0, 0.16)):
            radii = r_max_m * np.array([1.0, 1.0 - r_mod, 1.0, 1.0 - 0.5 * r_mod])
            for th0 in range(0, 360, 90 if quick else 24):
                ang = np.radians(th0) + base
                yield "7e_duzensiz_halka_4", f"{tag},rm={r_mod:.2f},th0={th0}", _polar_xy(radii, ang)

    # 7f: 4×4 Costas dizileri
    costas4 = get_costas_4()
    s_max = max(3, int(math.floor(r_max_m / (1.5 * math.sqrt(2.0) * PITCH_M))))
    for idx_c, perm in enumerate(costas4[::3] if quick else costas4):
        cols = np.arange(4, dtype=np.float64) - 1.5
        rows = np.asarray(perm, dtype=np.float64) - 1.5
        for sx in (([s_max]) if quick else sorted(set([s_max, s_max + 1]))):
            for sy in (sx,) if quick else sorted(set([sx, sx + 1])):
                xy = np.column_stack([cols * sx * PITCH_M, rows * sy * PITCH_M])
                if float(np.max(np.hypot(xy[:, 0], xy[:, 1]))) <= r_max_m + 1e-9:
                    yield "7f_costas_4x4", f"id={idx_c},sx={sx},sy={sy}", xy


def collect_unique_candidates(
    r_classes_m6: tuple[float, ...] = (0.06, 0.07, 0.08, 0.09, 0.10),
    r_classes_m4: tuple[float, ...] = (0.06, 0.07, 0.08),
    quick: bool = False,
    min_spacing_floor_m: float = 0.015,
) -> list[ParametricCandidate]:
    """Tüm 7 aile ve boyut sınıfları için deliğe oturtulmuş benzersiz adayları toplar."""
    m6_generators = [
        ("1_halka_merkez", generate_family_1_ring_center),
        ("2_merkezsiz_halka", generate_family_2_ring_only),
        ("3_cift_halka", generate_family_3_dual_ring),
        ("4_spiral", generate_family_4_spirals),
        ("5_y_yildiz", generate_family_5_y_star),
        ("6_izgara", generate_family_6_grid),
    ]
    out: list[ParametricCandidate] = []

    for r_m in r_classes_m6:
        for fam, gen_fn in m6_generators:
            seen: set[tuple[tuple[int, int], ...]] = set()
            for subfam, desc, xy in gen_fn(r_m, quick=quick):
                snapped = _fit_and_snap(xy, r_max_m=r_m, min_spacing_floor_m=min_spacing_floor_m)
                if snapped is None:
                    continue
                hkey, _ = snapped
                if hkey in seen:
                    continue
                seen.add(hkey)
                out.append(
                    ParametricCandidate(
                        family=fam,
                        subfamily=subfam,
                        params_desc=desc,
                        r_class_m=r_m,
                        m_count=6,
                        holes_col_row=hkey,
                    )
                )

    for r_m in r_classes_m4:
        seen4: set[tuple[tuple[int, int], ...]] = set()
        for subfam, desc, xy in generate_family_7_backup_4mic(r_m, quick=quick):
            snapped = _fit_and_snap(xy, r_max_m=r_m, min_spacing_floor_m=min_spacing_floor_m)
            if snapped is None:
                continue
            hkey, _ = snapped
            if hkey in seen4:
                continue
            seen4.add(hkey)
            out.append(
                ParametricCandidate(
                    family="7_yedek_4mik",
                    subfamily=subfam,
                    params_desc=desc,
                    r_class_m=r_m,
                    m_count=4,
                    holes_col_row=hkey,
                )
            )

    return out
