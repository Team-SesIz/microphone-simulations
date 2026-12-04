"""C2 bagimsiz dogrulama betigi: 20 cm cercevede (r <= 10 cm, d >= 2 cm) 6-mikrofon optimizasyonu.

Kontroller:
1. pent10 ve kayitli configs/geometry_opt_r12_*.json dosyalarinin optimize_layout.evaluate() ile
   yeniden hesaplanmasi (centering+projection bug tespiti).
2. PSF ayriklastirma duyarliligi: N_FREQ=24 vs gercek FFT binleri (75/59 bin), 32x24 vs 64x48 izgara,
   sabit _cell_deg2 vs gercek kuresel kati-aci hucre alani.
3. Bagimsiz global arama (r <= 10 cm, d >= 2 cm, w <= 13.4°):
   - Coklu baslangicli Benzetilmis Tavlama (Simulated Annealing) + koordinat/Nelder-Mead iyilestirme
   - Scipy differential_evolution (polar/kartezyen parametrizasyon)
   - pent10 cevresinde yerel pertürbasyon aramasi
   Amac: pent10 (-10.305 dB yan lob, 13.405° genislik, -8.390 dB sizinti) gecilebiliyor mu?

Calistirma:
    .venv/bin/python research/dsp-audit/verify_c2_layout.py [--quick]
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
from scipy.ndimage import maximum_filter
from scipy.optimize import differential_evolution, minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acam import GridConfig, direction, geometry
import experiments.optimize_layout as ol

M = 6
R_MAX = 0.10
MIN_SPACING = 0.02


def evaluate_highres(pos: np.ndarray, width: int = 64, height: int = 48, exact_fft_bins: bool = True, exact_solid_angle: bool = True) -> dict:
    """Yuksek cozunurluklu ve gercek FFT binli + gercek kati acili PSF degerlendirmesi."""
    grid = GridConfig(width=width, height=height)
    dirs = grid.directions()  # [H, W, 3]
    dirs_flat = dirs.reshape(-1, 3)

    # Her hucrenin gercek kati acisi (deg^2): pinhole Jacobian
    # tx = tan(hfov/2) * u, ty = tan(vfov/2) * v, u in [-1, 1], v in [1, -1]
    # dOmega = du * dv * tan(hfov/2)*tan(vfov/2) / (1 + tx^2 + ty^2)^(3/2)
    tx_lin = np.tan(np.radians(grid.hfov_deg) / 2) * np.linspace(-1, 1, width)
    ty_lin = np.tan(np.radians(grid.vfov_deg) / 2) * np.linspace(1, -1, height)
    gx, gy = np.meshgrid(tx_lin, ty_lin)
    dtx = 2 * np.tan(np.radians(grid.hfov_deg) / 2) / (width - 1)
    dty = 2 * np.tan(np.radians(grid.vfov_deg) / 2) / (height - 1)
    if exact_solid_angle:
        cell_deg2 = (dtx * dty / (1.0 + gx ** 2 + gy ** 2) ** 1.5) * (180.0 / np.pi) ** 2
    else:
        cell_deg2 = np.full((height, width), (grid.hfov_deg / (width - 1)) * (grid.vfov_deg / (height - 1)))

    ang_in = [np.degrees(np.arccos(np.clip(dirs_flat @ u, -1, 1))).reshape(height, width) for u in ol.IN_DIRS]
    if exact_fft_bins:
        freqs_all = np.fft.rfftfreq(512, 1 / 48000)
        bands = {
            "3-10 kHz": freqs_all[(freqs_all >= 3000) & (freqs_all <= 10000)],
            "2-7.5 kHz": freqs_all[(freqs_all >= 2000) & (freqs_all <= 7500)],
        }
    else:
        bands = ol._freqs

    def maps_fn(src_dirs, freqs):
        k = 2j * np.pi * freqs[None, :, None] / ol.C
        Ag = np.exp(k * (dirs_flat @ pos.T)[:, None, :])
        As = np.exp(k * (np.asarray(src_dirs) @ pos.T)[:, None, :])
        B = np.einsum("gfm,sfm->sgf", Ag.conj(), As)
        P = (np.abs(B) ** 2).sum(-1) - len(freqs) * M
        P /= len(freqs) * (M * M - M)
        return P.reshape(len(src_dirs), height, width)

    widths, psls, leaks = [], [], []
    for _, f in bands.items():
        maps = maps_fn(ol.IN_DIRS, f)
        for p, ang in zip(maps, ang_in):
            mask = (p >= 0.5) & (ang < 35)
            area = float(np.sum(cell_deg2[mask]))
            w = 2.0 * np.sqrt(area / np.pi)
            widths.append(w)
            lm = (p == maximum_filter(p, size=3, mode="nearest")) & (ang > max(w, 6.0))
            psls.append(10 * np.log10(max(p[lm].max(), 1e-3)) if lm.any() else -30.0)
        out = maps_fn(ol.OUT_DIRS, f)
        leaks.append(10 * np.log10(max(out.max(), 1e-3)))
    return {
        "genislik": float(np.mean(widths)),
        "yan_lob": float(np.max(psls)),
        "yan_lob_ort": float(np.mean(psls)),
        "sizinti": float(np.max(leaks)),
    }


def vec_to_pos(v: np.ndarray) -> np.ndarray:
    """12 boyutlu (veya 9 boyutlu simetrisiz) vektoru [6, 3] konuma cevirir."""
    pos = np.zeros((M, 3), dtype=float)
    pos[:, :2] = v.reshape(M, 2)
    return pos


def penalty_objective(v: np.ndarray, r_max: float = R_MAX, w_max: float = 13.405) -> float:
    pos = vec_to_pos(v)
    radii = np.linalg.norm(pos[:, :2], axis=1)
    r_viol = float(np.sum(np.maximum(0.0, radii - r_max)))
    d = np.linalg.norm(pos[:, None, :2] - pos[None, :, :2], axis=-1)
    d_min = float(d[np.triu_indices(M, 1)].min())
    d_viol = max(0.0, MIN_SPACING - d_min)
    if r_viol > 0 or d_viol > 0:
        return 50.0 + 1000.0 * (r_viol + d_viol)
    m = ol.evaluate(pos)
    return ol.objective(m, w_max)


def run_simulated_annealing(n_starts: int, n_iter: int, w_max: float, seed: int, init_list=None):
    rng = np.random.default_rng(seed)
    best_pos, best_J, best_m = None, np.inf, None
    history = []
    for s in range(n_starts):
        if init_list is not None and s < len(init_list):
            pos = init_list[s].copy()
        else:
            pos = ol.random_layout(R_MAX, rng)
        m = ol.evaluate(pos)
        J = ol.objective(m, w_max)
        cur_pos, cur_m, cur_J = pos.copy(), m, J
        loc_best_pos, loc_best_m, loc_best_J = pos.copy(), m, J
        for it in range(n_iter):
            frac = it / max(n_iter - 1, 1)
            step = 0.025 * (1 - frac) + 0.0015
            temp = 0.8 * ((0.01 / 0.8) ** frac)
            cand = cur_pos.copy()
            # Bazen 1, bazen 2 mikrofonu birden hareket ettir
            n_move = 1 if rng.random() < 0.75 else 2
            idxs = rng.choice(M, size=n_move, replace=False)
            cand[idxs, :2] += rng.normal(0, step, (n_move, 2))
            cand = ol.project(cand, R_MAX)
            if not ol.feasible(cand, R_MAX):
                continue
            mc = ol.evaluate(cand)
            Jc = ol.objective(mc, w_max)
            dJ = Jc - cur_J
            if dJ < 0 or rng.random() < np.exp(-dJ / max(temp, 1e-6)):
                cur_pos, cur_m, cur_J = cand, mc, Jc
                if Jc < loc_best_J:
                    loc_best_pos, loc_best_m, loc_best_J = cand.copy(), mc, Jc
        # Son ince yerel arama (kucuk adim, saf greedy)
        for _ in range(max(40, n_iter // 4)):
            cand = loc_best_pos.copy()
            i = rng.integers(M)
            cand[i, :2] += rng.normal(0, 0.0015, 2)
            cand = ol.project(cand, R_MAX)
            if not ol.feasible(cand, R_MAX):
                continue
            mc = ol.evaluate(cand)
            Jc = ol.objective(mc, w_max)
            if Jc < loc_best_J:
                loc_best_pos, loc_best_m, loc_best_J = cand, mc, Jc
        history.append((loc_best_J, loc_best_m))
        if loc_best_J < best_J:
            best_pos, best_m, best_J = loc_best_pos.copy(), loc_best_m, loc_best_J
    return best_pos, best_m, best_J, history


def run_de(maxiter: int, popsize: int, w_max: float, seed: int):
    # Polar koordinat parametrizasyonu: 6 mikrofon -> (r_i in [0, R_MAX], theta_i in [0, 2*pi])
    # Rotasyon ve yansima simetrisini kirmak icin ilk mikrofon theta_0 = pi/2 sabitlenebilir (11 degisken)
    bounds = [(0.0, R_MAX)] + [(0.0, R_MAX), (0.0, 2 * np.pi)] * (M - 1)

    def unpack(x):
        pos = np.zeros((M, 3))
        pos[0, 0] = 0.0
        pos[0, 1] = x[0]
        for i in range(1, M):
            r = x[1 + 2 * (i - 1)]
            th = x[2 + 2 * (i - 1)]
            pos[i, 0] = r * np.cos(th)
            pos[i, 1] = r * np.sin(th)
        return pos

    def obj(x):
        pos = unpack(x)
        d = np.linalg.norm(pos[:, None, :2] - pos[None, :, :2], axis=-1)
        d_min = float(d[np.triu_indices(M, 1)].min())
        if d_min < MIN_SPACING:
            return 50.0 + 1000.0 * (MIN_SPACING - d_min)
        m = ol.evaluate(pos)
        return ol.objective(m, w_max)

    res = differential_evolution(obj, bounds, maxiter=maxiter, popsize=popsize, seed=seed, tol=1e-3, polish=False)
    pos = unpack(res.x)
    # Ince yerel arama
    rng = np.random.default_rng(seed + 77)
    m = ol.evaluate(pos)
    J = ol.objective(m, w_max)
    for _ in range(150):
        cand = pos.copy()
        i = rng.integers(M)
        cand[i, :2] += rng.normal(0, 0.002, 2)
        cand = ol.project(cand, R_MAX)
        if not ol.feasible(cand, R_MAX):
            continue
        mc = ol.evaluate(cand)
        Jc = ol.objective(mc, w_max)
        if Jc < J:
            pos, m, J = cand, mc, Jc
    return pos, m, J, res.nfev


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    t0 = time.time()

    pent10 = geometry.from_json(ROOT / "configs" / "geometry_pent10.json")
    pent10_exact = geometry.circle(5, 0.10, center_mic=True)

    print("=" * 72)
    print("1. REFERANS VE KAYITLI YERLESIMLERIN YENIDEN DEGERLENDIRILMESI")
    print("=" * 72)
    for label, pos in [
        ("pent10 (circle exact)", pent10_exact),
        ("pent10 (json)", pent10),
        ("pent12 (circle exact)", geometry.circle(5, 0.12, center_mic=True)),
        ("opt_r12_w110 (json)", geometry.from_json(ROOT / "configs" / "geometry_opt_r12_w110.json")),
        ("opt_r12_w120 (json)", geometry.from_json(ROOT / "configs" / "geometry_opt_r12_w120.json")),
    ]:
        m_ol = ol.evaluate(pos)
        m_hr = evaluate_highres(pos, width=64, height=48, exact_fft_bins=True, exact_solid_angle=True)
        J_134 = ol.objective(m_ol, 13.4)
        print(f"  {label:24s} | OL(32x24,24f): w={m_ol['genislik']:.3f}° yl={m_ol['yan_lob']:.3f} dB ort={m_ol['yan_lob_ort']:.3f} siz={m_ol['sizinti']:.3f} dB (J@13.4={J_134:.3f})")
        print(f"  {'':24s} | HR(64x48,FFT): w={m_hr['genislik']:.3f}° yl={m_hr['yan_lob']:.3f} dB ort={m_hr['yan_lob_ort']:.3f} siz={m_hr['sizinti']:.3f} dB")

    # 2. Ayriklastirma bileşen etkileri (pent10)
    print("\n" + "=" * 72)
    print("2. PSF AYRIKLASTIRMA DUYARLILIGI (pent10)")
    print("=" * 72)
    for desc, kw in [
        ("32x24, 24f, sabit cell_deg2 (orijinal)", dict(width=32, height=24, exact_fft_bins=False, exact_solid_angle=False)),
        ("32x24, 24f, gercek kati aci", dict(width=32, height=24, exact_fft_bins=False, exact_solid_angle=True)),
        ("32x24, gercek FFT binleri (75/59), sabit cell", dict(width=32, height=24, exact_fft_bins=True, exact_solid_angle=False)),
        ("48x36, gercek FFT binleri, gercek kati aci", dict(width=48, height=36, exact_fft_bins=True, exact_solid_angle=True)),
        ("64x48, gercek FFT binleri, gercek kati aci", dict(width=64, height=48, exact_fft_bins=True, exact_solid_angle=True)),
    ]:
        m = evaluate_highres(pent10_exact, **kw)
        print(f"  {desc:46s} | w={m['genislik']:.3f}° yl={m['yan_lob']:.3f} dB ort={m['yan_lob_ort']:.3f} siz={m['sizinti']:.3f} dB")

    # 3. Bagimsiz optimizasyon: R <= 10 cm, d >= 2 cm, w_max = 13.405 (pent10 esigi)
    print("\n" + "=" * 72)
    print("3. BAGIMSIZ GLOBAL OPTIMIZASYON (R <= 10 cm, d >= 2 cm, w_max = 13.405°)")
    print("=" * 72)
    pent_m = ol.evaluate(pent10_exact)
    pent_J = ol.objective(pent_m, 13.405)
    print(f"  Referans pent10: w={pent_m['genislik']:.3f}°, yl={pent_m['yan_lob']:.3f} dB, siz={pent_m['sizinti']:.3f} dB, J={pent_J:.3f}")

    # 3a: Simulated Annealing (rastgele baslangiclar)
    n_starts = 6 if args.quick else 32
    n_iter = 100 if args.quick else 350
    sa_pos, sa_m, sa_J, sa_hist = run_simulated_annealing(n_starts, n_iter, 13.405, seed=2026)
    print(f"\n  3a) Simulated Annealing ({n_starts} rastgele baslangic x {n_iter} adim):")
    print(f"      En iyi: w={sa_m['genislik']:.3f}°, yl={sa_m['yan_lob']:.3f} dB, ort={sa_m['yan_lob_ort']:.3f} dB, siz={sa_m['sizinti']:.3f} dB, J={sa_J:.3f}")
    sa_hr = evaluate_highres(sa_pos)
    print(f"      HR(64x48,FFT): w={sa_hr['genislik']:.3f}°, yl={sa_hr['yan_lob']:.3f} dB, ort={sa_hr['yan_lob_ort']:.3f} dB, siz={sa_hr['sizinti']:.3f} dB")
    Js = sorted(h[0] for h in sa_hist)
    print(f"      Tum {n_starts} baslangic J dagilimi: en iyi 5 = {[round(x, 3) for x in Js[:5]]}, medyan={np.median(Js):.3f}")
    print(f"      Feasible? {ol.feasible(sa_pos, R_MAX)}, r_max={np.linalg.norm(sa_pos[:,:2], axis=1).max()*100:.2f} cm, "
          f"d_min={np.linalg.norm(sa_pos[:,None,:2]-sa_pos[None,:,:2],axis=-1)[np.triu_indices(M,1)].min()*100:.2f} cm")
    print(f"      Konumlar (cm): {np.round(sa_pos[:, :2]*100, 2).tolist()}")

    # 3b: Differential Evolution (polar parametrizasyon)
    de_iter = 25 if args.quick else 80
    de_pop = 8 if args.quick else 12
    de_pos, de_m, de_J, de_nfev = run_de(de_iter, de_pop, 13.405, seed=2027)
    print(f"\n  3b) Differential Evolution (polar, maxiter={de_iter}, popsize={de_pop}, nfev={de_nfev}):")
    print(f"      En iyi: w={de_m['genislik']:.3f}°, yl={de_m['yan_lob']:.3f} dB, ort={de_m['yan_lob_ort']:.3f} dB, siz={de_m['sizinti']:.3f} dB, J={de_J:.3f}")
    de_hr = evaluate_highres(de_pos)
    print(f"      HR(64x48,FFT): w={de_hr['genislik']:.3f}°, yl={de_hr['yan_lob']:.3f} dB, ort={de_hr['yan_lob_ort']:.3f} dB, siz={de_hr['sizinti']:.3f} dB")
    print(f"      Feasible? {ol.feasible(de_pos, R_MAX)}, r_max={np.linalg.norm(de_pos[:,:2], axis=1).max()*100:.2f} cm, "
          f"d_min={np.linalg.norm(de_pos[:,None,:2]-de_pos[None,:,:2],axis=-1)[np.triu_indices(M,1)].min()*100:.2f} cm")
    print(f"      Konumlar (cm): {np.round(de_pos[:, :2]*100, 2).tolist()}")

    # 3c: pent10 cevresinde pertürbasyonlu SA (yerel optimum testi)
    rng = np.random.default_rng(2028)
    inits = [pent10_exact.copy()]
    for scale in [0.003, 0.005, 0.010, 0.015, 0.020, 0.030]:
        for _ in range(1 if args.quick else 3):
            p = pent10_exact.copy()
            p[:, :2] += rng.normal(0, scale, (M, 2))
            p = ol.project(p, R_MAX)
            if ol.feasible(p, R_MAX):
                inits.append(p)
    p_pos, p_m, p_J, _ = run_simulated_annealing(len(inits), 100 if args.quick else 300, 13.405, seed=2029, init_list=inits)
    print(f"\n  3c) pent10 + perturbasyonlardan SA ({len(inits)} baslangic):")
    print(f"      En iyi: w={p_m['genislik']:.3f}°, yl={p_m['yan_lob']:.3f} dB, ort={p_m['yan_lob_ort']:.3f} dB, siz={p_m['sizinti']:.3f} dB, J={p_J:.3f}")
    p_hr = evaluate_highres(p_pos)
    print(f"      HR(64x48,FFT): w={p_hr['genislik']:.3f}°, yl={p_hr['yan_lob']:.3f} dB, ort={p_hr['yan_lob_ort']:.3f} dB, siz={p_hr['sizinti']:.3f} dB")
    print(f"      Konumlar (cm): {np.round(p_pos[:, :2]*100, 2).tolist()}")

    # 3d: R <= 10 cm icinde sadece pentagon yari-cap / ic-dis yaricap taramasi (duzenli aile)
    print("\n  3d) Besgen+merkez yaricap taramasi (r = 8, 9, 9.5, 10, 11, 12 cm):")
    for r_cm in [8.0, 9.0, 9.5, 10.0, 11.0, 12.0]:
        pos = geometry.circle(5, r_cm / 100.0, center_mic=True)
        m = ol.evaluate(pos)
        mh = evaluate_highres(pos)
        print(f"      r={r_cm:4.1f} cm | OL: w={m['genislik']:5.2f}° yl={m['yan_lob']:6.2f} dB siz={m['sizinti']:6.2f} dB | "
              f"HR: w={mh['genislik']:5.2f}° yl={mh['yan_lob']:6.2f} dB siz={mh['sizinti']:6.2f} dB")

    # 3e: pent10'da merkez mikrofon kaydirilmasi veya asimetrik besgen (ince tarama)
    print(f"\n  Toplam sure: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
