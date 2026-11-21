"""H2 kararı için: hangi mikrofon dizisi geometrisi?

Her geometri için ölçülenler:
    hata_med / hata_p90  : rastgele yönlerdeki kaynakların açı hatası (derece)
    huzme_genisligi      : merkezdeki kaynak için -3 dB ana lob genişliği (yatay, derece)
    yan_lob_db           : ana tepe dışındaki en yüksek yerel tepe, ana tepeye göre (dB; 0'a yakınsa hayalet kaynak riski)

İki bant denenir: hoparlör/konuşma (500-4000 Hz) ve kaçak tıslaması (3-10 kHz).
İki ortam: yankısız (free) ve yankılı oda (room, RT60 = 0.4 s).

Çalıştırma:
    python experiments/compare_geometries.py            # tam deney (birkaç dakika)
    python experiments/compare_geometries.py --quick    # hızlı deneme
Çıktılar: results/geometry_table.md, results/geometry_table.csv, results/heatmaps_*.png
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from acam import Beamformer, BeamformerConfig, GridConfig, angle_between_deg, direction, geometry  # noqa: E402
from acam.sim import Impairments, band_noise, simulate_free_field, simulate_room  # noqa: E402

FS = 48000
FRAME = 4800          # 100 ms kare -> saniyede 10 güncelleme
DIST = 2.0            # kaynak mesafesi (m)

GEOMETRIES = {
    "kare 6 cm": geometry.square(0.06),
    "kare 10 cm": geometry.square(0.10),
    "üçgen+merkez r=6 cm": geometry.circle(3, 0.06, center_mic=True),
    "üçgen+merkez r=8 cm": geometry.circle(3, 0.08, center_mic=True),
    "üçgen+merkez r=10 cm": geometry.circle(3, 0.10, center_mic=True),
    "daire 6 mik r=5 cm (ekstra)": geometry.circle(6, 0.05),
}
BANDS = {"500-4000 Hz": (500, 4000), "3-10 kHz": (3000, 10000)}
IMP = Impairments(snr_db=20, gain_mismatch_db=1.0, pos_error_m=0.001)


def random_dirs(n, grid: GridConfig, rng):
    """Kamera görüş alanının iç %80'inde rastgele yönler."""
    az = rng.uniform(-0.4, 0.4, n) * grid.hfov_deg
    el = rng.uniform(-0.4, 0.4, n) * grid.vfov_deg
    return list(zip(az, el))


def beam_metrics(bf: Beamformer, h: np.ndarray):
    p = h / (h.max() + 1e-12)
    pk = bf.peak(h)
    r = int(round(pk["row"]))
    c0 = int(round(pk["col"]))
    row = p[r]
    lo = c0
    while lo > 0 and row[lo - 1] >= 0.5:
        lo -= 1
    hi = c0
    while hi < len(row) - 1 and row[hi + 1] >= 0.5:
        hi += 1
    deg_per_col = bf.cfg.grid.hfov_deg / (bf.cfg.grid.width - 1)
    width = (hi - lo + 1) * deg_per_col
    full = lo == 0 and hi == len(row) - 1
    # yan lob: ana tepe dışındaki en yüksek yerel tepe (hayalet kaynak adayı)
    from scipy.ndimage import maximum_filter
    local_max = (p == maximum_filter(p, size=3, mode="nearest")) & (p > 1e-6)
    local_max[np.unravel_index(np.argmax(p), p.shape)] = False
    psl = 10 * np.log10(p[local_max].max()) if local_max.any() else np.nan
    return width, full, psl


def run(quick: bool):
    rng = np.random.default_rng(0)
    grid = GridConfig()
    n_free, n_room = (6, 3) if quick else (40, 15)
    rows = []
    out = ROOT / "results"
    out.mkdir(exist_ok=True)

    for gname, pos in GEOMETRIES.items():
        for bname, (f_lo, f_hi) in BANDS.items():
            for weighting in ("none", "phat"):
                bf = Beamformer(BeamformerConfig(mic_pos=pos, fs=FS, f_lo=f_lo, f_hi=f_hi,
                                                 weighting=weighting, grid=grid))
                rec = {"geometri": gname, "bant": bname, "agirlik": weighting,
                       "aciklik_cm": round(100 * geometry.aperture(pos), 1),  # en uzak iki mikrofon arası
                       "ortusme_hz": int(geometry.aliasing_freq(pos))}
                # merkezdeki kaynak: huzme genişliği ve yan lob
                s = band_noise(FRAME, FS, f_lo, f_hi, rng)
                h = bf.process(simulate_free_field(s, DIST * direction(0, 0), pos, FS, IMP, rng=rng))
                width, full, psl = beam_metrics(bf, h)
                rec["huzme_genisligi"] = f">{grid.hfov_deg:.0f}" if full else round(width, 1)
                rec["yan_lob_db"] = round(float(psl), 1) if np.isfinite(psl) else "yok"
                for env, n in (("free", n_free), ("room", n_room)):
                    errs = []
                    for az, el in random_dirs(n, grid, rng):
                        u = direction(az, el)
                        s = band_noise(FRAME, FS, f_lo, f_hi, rng)
                        if env == "free":
                            x = simulate_free_field(s, DIST * u, pos, FS, IMP, rng=rng)
                        else:
                            x = simulate_room(s, DIST * u, pos, FS, imp=IMP, rng=rng)
                        errs.append(angle_between_deg(bf.peak(bf.process(x))["dir"], u))
                    rec[f"{env}_hata_med"] = round(float(np.median(errs)), 1)
                    rec[f"{env}_hata_p90"] = round(float(np.percentile(errs, 90)), 1)
                rows.append(rec)
                print(rec, flush=True)

    keys = list(rows[0].keys())
    with open(out / "geometry_table.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    with open(out / "geometry_table.md", "w") as f:
        f.write("| " + " | ".join(keys) + " |\n|" + "---|" * len(keys) + "\n")
        for r in rows:
            f.write("| " + " | ".join(str(r[k]) for k in keys) + " |\n")
    plot_heatmaps(out, rng)


def plot_heatmaps(out: Path, rng):
    """Aynı sahne, her geometri için ısı haritası: (15°, 5°) yönünde kaynak, yankılı oda."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from acam import to_display

    grid = GridConfig()
    src = DIST * direction(15, 5)
    for bname, (f_lo, f_hi) in BANDS.items():
        fig, axes = plt.subplots(2, len(GEOMETRIES), figsize=(3.2 * len(GEOMETRIES), 6.2))
        s = band_noise(FRAME, FS, f_lo, f_hi, rng)
        for j, (gname, pos) in enumerate(GEOMETRIES.items()):
            x = simulate_room(s, src, pos, FS, imp=IMP, rng=1)
            for i, weighting in enumerate(("none", "phat")):
                bf = Beamformer(BeamformerConfig(mic_pos=pos, fs=FS, f_lo=f_lo, f_hi=f_hi,
                                                 weighting=weighting, grid=grid))
                h = bf.process(x)
                ax = axes[i, j]
                ext = [-grid.hfov_deg / 2, grid.hfov_deg / 2, -grid.vfov_deg / 2, grid.vfov_deg / 2]
                ax.imshow(to_display(h), extent=ext, cmap="inferno", vmin=0, vmax=1)
                ax.plot(15, 5, "c+", ms=12, mew=2)
                pk = bf.peak(h)
                ax.plot(pk["az_deg"], pk["el_deg"], "wx", ms=8, mew=1.5)
                ax.set_title(f"{gname}\n{weighting}", fontsize=9)
                ax.tick_params(labelsize=7)
        fig.suptitle(f"Kaynak (15°, 5°), 2 m, yankılı oda, bant {bname}   + gerçek konum   x bulunan tepe",
                     fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        fig.savefig(out / f"heatmaps_{bname.replace(' ', '').replace('-', '_')}.png", dpi=110)
        plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    run(ap.parse_args().quick)
