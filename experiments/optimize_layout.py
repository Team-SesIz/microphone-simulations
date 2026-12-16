"""6 mikrofonlu dizinin yerleşimini arama ile optimize eder.

Hızlı amaç fonksiyonu: simülasyon yerine dizinin nokta yayılım fonksiyonu (PSF), yani gürültüsüz
tek kaynak için beamforming haritası analitik olarak hesaplanır. Ölçütler:
    genislik   : ana lobun -3 dB eşdeğer çapı (derece), görüş alanındaki 9 kaynak yönünün ortalaması
    yan_lob    : ana lob dışındaki en yüksek yerel tepe (dB), en kötü yön ve bant
    sizinti    : görüş alanı DIŞINDAKİ bir kaynağın haritada görüş alanı içinde bıraktığı en yüksek iz (dB)
İki bant birlikte değerlendirilir: 3-10 kHz (48 kHz örnekleme) ve 2-7,5 kHz (veri hattı 16 kHz'e düşerse).

Kısıtlar: genişlik <= W_MAX; tüm mikrofonlar R_MAX yarıçaplı daire içinde, mikrofonlar arası en az MIN_SPACING
(INMP441 kartının boyutu). Arama: rastgele başlangıçlar + daralan adımlı tepe tırmanma,
amaç J = yan_lob_en_kotu + 0.5 * max(0, sizinti + 8) + 3 * max(0, genislik - W_MAX).

Çalıştırma: python experiments/optimize_layout.py [--quick]
Çıktılar: results/opt_layouts.md, results/opt_layouts.png, configs/geometry_opt_*.json
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import maximum_filter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from acam import GridConfig, direction, geometry  # noqa: E402

C = 343.0
M = 6
MIN_SPACING = 0.02
BANDS = {"3-10 kHz": (3000, 10000), "2-7.5 kHz": (2000, 7500)}
N_FREQ = 24
GRID = GridConfig(width=32, height=24)
IN_DIRS = [direction(a, e) for a in (-22, 0, 22) for e in (-16, 0, 16)]
OUT_DIRS = [direction(a, e) for a, e in ((50, 0), (-50, 0), (70, 10), (0, 40), (0, -40), (45, 30))]

_dirs = GRID.directions().reshape(-1, 3)
_ang_in = [np.degrees(np.arccos(np.clip(_dirs @ u, -1, 1))).reshape(GRID.height, GRID.width) for u in IN_DIRS]
_cell_deg2 = (GRID.hfov_deg / (GRID.width - 1)) * (GRID.vfov_deg / (GRID.height - 1))
_freqs = {b: np.linspace(lo, hi, N_FREQ) for b, (lo, hi) in BANDS.items()}


def psf_maps(pos: np.ndarray, src_dirs, freqs) -> np.ndarray:
    """Gürültüsüz tek kaynak haritaları, otospektrum atılmış, eşleşen tepe = 1. Dönüş [S, H, W]."""
    k = 2j * np.pi * freqs[None, :, None] / C
    Ag = np.exp(k * (_dirs @ pos.T)[:, None, :])                         # [G, F, M]
    As = np.exp(k * (np.asarray(src_dirs) @ pos.T)[:, None, :])          # [S, F, M]
    B = np.einsum("gfm,sfm->sgf", Ag.conj(), As)                         # [S, G, F]
    P = (np.abs(B) ** 2).sum(-1) - len(freqs) * M                        # köşegen terimi atıldı
    P /= len(freqs) * (M * M - M)
    return P.reshape(len(src_dirs), GRID.height, GRID.width)


def evaluate(pos: np.ndarray) -> dict:
    widths, psls, leaks = [], [], []
    for b, f in _freqs.items():
        maps = psf_maps(pos, IN_DIRS, f)
        for p, ang in zip(maps, _ang_in):
            area = np.count_nonzero((p >= 0.5) & (ang < 35)) * _cell_deg2
            w = 2 * np.sqrt(area / np.pi)
            widths.append(w)
            lm = (p == maximum_filter(p, size=3, mode="nearest")) & (ang > max(w, 6.0))
            psls.append(10 * np.log10(max(p[lm].max(), 1e-3)) if lm.any() else -30.0)
        out = psf_maps(pos, OUT_DIRS, f)
        leaks.append(10 * np.log10(max(out.max(), 1e-3)))
    return {"genislik": float(np.mean(widths)), "yan_lob": float(np.max(psls)),
            "yan_lob_ort": float(np.mean(psls)), "sizinti": float(np.max(leaks))}


def objective(m: dict, w_max: float) -> float:
    """Genişlik w_max'ı aşamaz (ağır ceza); onun altında yan lob ve FOV dışı sızıntı küçültülür."""
    return m["yan_lob"] + 0.5 * max(0.0, m["sizinti"] + 8) + 3.0 * max(0.0, m["genislik"] - w_max)


def feasible(pos, r_max) -> bool:
    if np.any(np.linalg.norm(pos[:, :2], axis=1) > r_max + 1e-9):
        return False
    d = np.linalg.norm(pos[:, None, :2] - pos[None, :, :2], axis=-1)
    return d[np.triu_indices(M, 1)].min() >= MIN_SPACING


def random_layout(r_max, rng):
    while True:
        r = r_max * np.sqrt(rng.uniform(0, 1, M))
        a = rng.uniform(0, 2 * np.pi, M)
        pos = np.stack([r * np.cos(a), r * np.sin(a), np.zeros(M)], axis=1)
        if feasible(pos, r_max):
            return pos


def project(pos, r_max):
    r = np.linalg.norm(pos[:, :2], axis=1, keepdims=True)
    scale = np.minimum(1.0, r_max / np.maximum(r, 1e-12))
    pos = pos.copy()
    pos[:, :2] *= scale
    return pos


def optimize(r_max, w_max, n_starts, n_iter, rng):
    best_pos, best_J, best_m = None, np.inf, None
    for _ in range(n_starts):
        pos = random_layout(r_max, rng)
        m = evaluate(pos)
        J = objective(m, w_max)
        for it in range(n_iter):
            step = 0.015 * (1 - it / n_iter) + 0.002
            cand = pos.copy()
            i = rng.integers(M)                 # tek mikrofon oynat
            cand[i, :2] += rng.normal(0, step, 2)
            cand = project(cand, r_max)
            if not feasible(cand, r_max):
                continue
            mc = evaluate(cand)
            Jc = objective(mc, w_max)
            if Jc < J:
                pos, m, J = cand, mc, Jc
        if J < best_J:
            best_pos, best_J, best_m = pos, J, m
    # merkezle (yalnızca kısıtları bozmadan sığıyorsa; öteleme PSF ölçütünü değiştirmez)
    centered = best_pos - np.r_[best_pos[:, :2].mean(0), 0]
    if feasible(centered, r_max):
        best_pos = centered
    best_m = evaluate(best_pos)
    return best_pos, best_m


def _job(args):
    r_max, w_max, n_starts, n_iter, seed = args
    return optimize(r_max, w_max, n_starts, n_iter, np.random.default_rng(1000 + seed))


def main(quick: bool):
    n_starts, n_iter = (4, 60) if quick else (16, 220)
    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    rows = []
    refs = {
        "beşgen+merkez r=10 (önceki öneri)": geometry.circle(5, 0.10, center_mic=True),
        "beşgen+merkez r=12": geometry.circle(5, 0.12, center_mic=True),
        "daire r=10": geometry.circle(6, 0.10),
        "spiral 3-12": geometry.spiral(6, 0.03, 0.12, 0.85),
    }
    for name, pos in refs.items():
        rows.append((name, pos, evaluate(pos)))
        print(rows[-1][0], {k: round(v, 1) for k, v in rows[-1][2].items()}, flush=True)
    # genişlik hedefleri: beşgen r=10 (13.4°) ile aynı ya da daha dar
    jobs = [(r_max, w_max, n_starts, n_iter, seed) for seed, (r_max, w_max) in
            enumerate(((0.10, 13.4), (0.10, 12.0), (0.12, 12.0), (0.12, 11.0)))]
    from multiprocessing import Pool
    with Pool(min(len(jobs), 4)) as pool:
        results = pool.map(_job, jobs)
    for (r_max, w_max, *_), (pos, m) in zip(jobs, results):
        name = f"opt R≤{int(r_max * 100)} w≤{w_max}"
        rows.append((name, pos, m))
        print(name, {k: round(v, 1) for k, v in m.items()}, flush=True)
        geometry.to_json(pos, ROOT / "configs" / f"geometry_opt_r{int(r_max * 100)}_w{int(w_max * 10)}.json", name)
    with open(out / "opt_layouts.md", "w") as f:
        f.write("| yerleşim | açıklık cm | genişlik ° | yan lob en kötü dB | yan lob ort dB | FOV dışı sızıntı dB |\n")
        f.write("|---|---|---|---|---|---|\n")
        for name, pos, m in rows:
            f.write(f"| {name} | {100 * geometry.aperture(pos):.1f} | {m['genislik']:.1f} | {m['yan_lob']:.1f} | "
                    f"{m['yan_lob_ort']:.1f} | {m['sizinti']:.1f} |\n")
    plot(out, rows)


def plot(out, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, len(rows), figsize=(2.5 * len(rows), 3.0))
    for ax, (name, pos, m) in zip(axes, rows):
        ax.add_patch(plt.Circle((0, 0), 10, fill=False, ls=":", color="0.6"))
        ax.add_patch(plt.Circle((0, 0), 12, fill=False, ls=":", color="0.8"))
        ax.scatter(100 * pos[:, 0], 100 * pos[:, 1], s=36, c="k")
        for i, p in enumerate(pos):
            ax.annotate(str(i), (100 * p[0], 100 * p[1]), xytext=(3, 3), textcoords="offset points", fontsize=7)
        ax.set_xlim(-13, 13)
        ax.set_ylim(-13, 13)
        ax.set_aspect("equal")
        ax.set_title(f"{name}\nw {m['genislik']:.1f}°  yl {m['yan_lob']:.1f} dB", fontsize=7.5)
        ax.tick_params(labelsize=6)
    fig.suptitle("Yerleşimler (cm, önden). Noktalı daireler: r = 10 ve 12 cm", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(out / "opt_layouts.png", dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    main(ap.parse_args().quick)
