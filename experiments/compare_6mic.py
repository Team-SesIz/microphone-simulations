"""6 (+2 yedek) mikrofon için geometri karşılaştırması.

compare_geometries.py'deki ölçümlere ek olarak fazla mikrofonun fayda sağlaması beklenen iki senaryo:
    gurultu_hata   : yankılı oda + SNR 0 dB (gürültülü atölye), açı hatası medyanı
    iki_kaynak_%   : iki kaynak 12-20° arayla, ikincisi 6 dB zayıf (makine yanında kaçak);
                     ikisinin de 5° içinde bulunma oranı
ve işlem süresi (bu makinede, 100 ms kare başına ms).

Bant 3-10 kHz (kaçak tıslaması / demo sesi), ağırlık PHAT.

Çalıştırma: python experiments/compare_6mic.py [--quick]
Çıktılar: results/6mic_table.md, results/6mic_two_sources.png
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
from scipy.ndimage import maximum_filter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments"))

from acam import Beamformer, BeamformerConfig, GridConfig, angle_between_deg, direction, geometry  # noqa: E402
from acam.sim import Impairments, band_noise, simulate_free_field, simulate_room  # noqa: E402
from compare_geometries import FRAME, FS, IMP, beam_metrics  # noqa: E402

BAND = (3000, 10000)
GEOMETRIES = {
    "4: üçgen+merkez r=8 (referans)": geometry.circle(3, 0.08, center_mic=True),
    "6: daire r=8": geometry.circle(6, 0.08),
    "6: beşgen+merkez r=8": geometry.circle(5, 0.08, center_mic=True),
    "6: beşgen+merkez r=10": geometry.circle(5, 0.10, center_mic=True),
    "6: spiral 3-12 cm": geometry.spiral(6, 0.03, 0.12, 0.85),
    "8: yedigen+merkez r=10 (yedekler de dizide)": geometry.circle(7, 0.10, center_mic=True),
}


def peaks(h: np.ndarray, bf: Beamformer, k: int = 2):
    """En yüksek k yerel tepenin yön vektörleri."""
    lm = (h == maximum_filter(h, size=3, mode="nearest")) & (h > 0)
    idx = np.argsort(h[lm])[::-1][:k]
    rc = np.argwhere(lm)[idx]
    W = h.shape[1]
    return [bf.dirs[r * W + c] for r, c in rc]


def two_source_hit(bf, pos, rng):
    """Yankılı oda: kaynak 1 (2 m) ve 6 dB daha zayıf kaynak 2 (2,5 m), 12-20° arayla. SNR 20 dB."""
    while True:
        a1, a2 = rng.uniform(-22, 22, 2)
        if 12 <= abs(a1 - a2) <= 20:
            break
    e1, e2 = rng.uniform(-12, 12, 2)
    u1, u2 = direction(a1, e1), direction(a2, e2)
    s1, s2 = band_noise(FRAME, FS, *BAND, rng), band_noise(FRAME, FS, *BAND, rng)
    # simulate_room her çıktıyı normalize eder; zayıflatma toplamadan önce uygulanır
    x = simulate_room(s1, 2 * u1, pos, FS, imp=Impairments(snr_db=None), rng=rng) + \
        0.5 * simulate_room(s2, 2.5 * u2, pos, FS, imp=Impairments(snr_db=None), rng=rng)
    x = x + rng.standard_normal(x.shape) * np.std(x) * 0.1
    hits = {}
    for w in ("none", "phat"):
        bf.cfg.weighting = w
        pk = peaks(bf.process(x), bf, 2)
        hits[w] = len(pk) == 2 and all(
            min(angle_between_deg(p, u) for p in pk) < 5 for u in (u1, u2))
    bf.cfg.weighting = "phat"
    return hits


def run(quick: bool):
    rng = np.random.default_rng(0)
    n = 6 if quick else 30
    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    rows = []
    for gname, pos in GEOMETRIES.items():
        bf = Beamformer(BeamformerConfig(mic_pos=pos, fs=FS, f_lo=BAND[0], f_hi=BAND[1], weighting="phat"))
        widths, psls, room_err, noisy_err = [], [], [], []
        for _ in range(n):
            az, el = rng.uniform(-24, 24), rng.uniform(-18, 18)
            u = direction(az, el)
            s = band_noise(FRAME, FS, *BAND, rng)
            h = bf.process(simulate_free_field(s, 2 * u, pos, FS, IMP, rng=rng))
            w, full, psl = beam_metrics(bf, h)
            widths.append(60 if full else w)
            if np.isfinite(psl):
                psls.append(psl)
            h = bf.process(simulate_room(s, 2 * u, pos, FS, imp=IMP, rng=rng))
            room_err.append(angle_between_deg(bf.peak(h)["dir"], u))
            h = bf.process(simulate_room(s, 2 * u, pos, FS, imp=Impairments(snr_db=0, gain_mismatch_db=1,
                                                                                pos_error_m=0.001), rng=rng))
            noisy_err.append(angle_between_deg(bf.peak(h)["dir"], u))
        hits = [two_source_hit(bf, pos, rng) for _ in range(n)]
        x = np.random.default_rng(1).standard_normal((pos.shape[0], FRAME)).astype(np.float32)
        t = time.perf_counter()
        for _ in range(20):
            bf.process(x)
        ms = (time.perf_counter() - t) / 20 * 1000
        rec = {
            "geometri": gname, "mik": pos.shape[0],
            "aciklik_cm": round(100 * geometry.aperture(pos), 1),
            "huzme_deg": round(float(np.mean(widths)), 1),
            "yan_lob_ort_db": round(float(np.mean(psls)), 1) if psls else "yok",
            "yan_lob_en_kotu_db": round(float(np.max(psls)), 1) if psls else "yok",
            "oda_hata_med": round(float(np.median(room_err)), 1),
            "oda_hata_p90": round(float(np.percentile(room_err, 90)), 1),
            "gurultu_0dB_hata_med": round(float(np.median(noisy_err)), 1),
            "gurultu_0dB_hata_p90": round(float(np.percentile(noisy_err, 90)), 1),
            "iki_kaynak_%_phat": int(100 * np.mean([h["phat"] for h in hits])),
            "iki_kaynak_%_none": int(100 * np.mean([h["none"] for h in hits])),
            "ms_kare": round(ms, 1),
        }
        rows.append(rec)
        print(rec, flush=True)

    keys = list(rows[0].keys())
    with open(out / "6mic_table.md", "w") as f:
        f.write("| " + " | ".join(keys) + " |\n|" + "---|" * len(keys) + "\n")
        for r in rows:
            f.write("| " + " | ".join(str(r[k]) for k in keys) + " |\n")
    plot_examples(out)
    plot_layouts(out)


def plot_examples(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from acam import to_display
    grid = GridConfig()
    ext = [-grid.hfov_deg / 2, grid.hfov_deg / 2, -grid.vfov_deg / 2, grid.vfov_deg / 2]
    # aynı sahne: güçlü kaynak (-8°, 3°) 2 m, 6 dB zayıf kaynak (8°, -2°) 2,5 m
    u1, u2 = direction(-8, 3), direction(8, -2)
    rng = np.random.default_rng(5)
    s1, s2 = band_noise(FRAME, FS, *BAND, rng), band_noise(FRAME, FS, *BAND, rng)
    fig, axes = plt.subplots(2, len(GEOMETRIES), figsize=(3.3 * len(GEOMETRIES), 6.0))
    for j, (gname, pos) in enumerate(GEOMETRIES.items()):
        x = simulate_room(s1, 2 * u1, pos, FS, imp=Impairments(snr_db=None), rng=1) + \
            0.5 * simulate_room(s2, 2.5 * u2, pos, FS, imp=Impairments(snr_db=None), rng=1)
        for i, w in enumerate(("none", "phat")):
            bf = Beamformer(BeamformerConfig(mic_pos=pos, fs=FS, f_lo=BAND[0], f_hi=BAND[1], grid=grid,
                                             weighting=w))
            ax = axes[i, j]
            ax.imshow(to_display(bf.process(x), 10.0), extent=ext, cmap="inferno", vmin=0, vmax=1)
            for u in (u1, u2):
                ax.plot(np.degrees(np.arctan2(u[0], u[2])), np.degrees(np.arcsin(u[1])), "c+", ms=12, mew=2)
            ax.set_title(gname.split(" (")[0] + f"\n{w}", fontsize=8.5)
            ax.tick_params(labelsize=7)
    fig.suptitle("Güçlü kaynak (-8°) + 6 dB zayıf kaynak (+8°), yankılı oda, 3-10 kHz, 10 dB gösterim aralığı", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(out / "6mic_two_sources.png", dpi=110)
    plt.close(fig)


def plot_layouts(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, len(GEOMETRIES), figsize=(2.6 * len(GEOMETRIES), 2.9))
    for ax, (gname, pos) in zip(axes, GEOMETRIES.items()):
        ax.scatter(100 * pos[:, 0], 100 * pos[:, 1], s=40, c="k")
        for i, p in enumerate(pos):
            ax.annotate(str(i), (100 * p[0], 100 * p[1]), xytext=(4, 4), textcoords="offset points", fontsize=8)
        ax.set_xlim(-13, 13)
        ax.set_ylim(-13, 13)
        ax.set_aspect("equal")
        ax.grid(alpha=0.3)
        ax.set_title(gname.split(" (")[0], fontsize=8.5)
        ax.tick_params(labelsize=7)
    fig.suptitle("Mikrofon yerleşimleri (cm, önden görünüş; numara = kanal sırası)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(out / "6mic_layouts.png", dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    run(ap.parse_args().quick)
