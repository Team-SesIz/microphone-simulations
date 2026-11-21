"""Aday 6 mikrofonlu yerleşimleri geniş bir senaryo setinde karşılaştırır.

Senaryolar (hepsi yankılı oda RT60 = 0,4 s, aksi belirtilmedikçe 3-10 kHz, 48 kHz, PHAT):
    S1 tek kaynak, SNR 20 dB                          -> açı hatası medyan / p90
    S2 tek kaynak, SNR 0 dB (gürültülü atölye)        -> açı hatası medyan
    S3 iki kaynak 12-20° arayla, ikincisi 6 dB zayıf  -> ikisinin de bulunma oranı
    S4 görüş alanı dışında (45-60° yanda) güçlü kaynak + içeride 6 dB zayıf kaynak
                                                       -> içerideki kaynağın doğru bulunma oranı
    S5 yakın kaynak 0,6 m, uzak alan beamformer        -> açı hatası; 1 m'ye odaklı beamformer ile
    S6 16 kHz örnekleme, 2-7,5 kHz (veri hattı yetmezse) -> açı hatası, leke genişliği
    S7 tek frekanslı ton (4 kHz ve 7 kHz)              -> açı hatası, hayalet tepe (en yüksek yan lob)
    S8 bir mikrofon bozuk, config'ten çıkarılmış (en kötü kanal) -> açı hatası
    S9 kaynak kameranın ARKASINDA                     -> haritada görünür mü (düzlemsel dizinin ön/arka belirsizliği)

Çalıştırma: python experiments/scenarios_6mic.py [--quick]
Çıktı: results/scenarios_6mic.md
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import maximum_filter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from acam import Beamformer, BeamformerConfig, angle_between_deg, direction, geometry  # noqa: E402
from acam.sim import Impairments, band_noise, simulate_room, tone  # noqa: E402

FRAME_S = 0.1
CANDIDATES = {
    "beşgen+merkez r=10": "geometry_pent10.json",
    "opt R≤12 w≤11": "geometry_opt_r12_w110.json",
    "opt R≤12 w≤12": "geometry_opt_r12_w120.json",
    "beşgen+merkez r=12": None,
    "daire r=10 (kötü referans)": None,
}


def load(name, fname):
    if fname:
        return geometry.from_json(ROOT / "configs" / fname)
    return geometry.circle(5, 0.12, center_mic=True) if "r=12" in name else geometry.circle(6, 0.10)


def bf_for(pos, fs=48000, band=(3000, 10000), **kw):
    return Beamformer(BeamformerConfig(mic_pos=pos, fs=fs, f_lo=band[0], f_hi=band[1], **kw))


def room(sig, u, dist, pos, fs, snr=20, rng=None):
    return simulate_room(sig, dist * u, pos, fs, imp=Impairments(snr_db=snr, gain_mismatch_db=1, pos_error_m=0.001),
                         rng=rng)


def rand_dir(rng, az=24, el=16):
    return direction(rng.uniform(-az, az), rng.uniform(-el, el))


def top_peaks(h, bf, k=2):
    lm = (h == maximum_filter(h, size=3, mode="nearest")) & (h > 0)
    idx = np.argsort(h[lm])[::-1][:k]
    W = h.shape[1]
    return [bf.dirs[r * W + c] for r, c in np.argwhere(lm)[idx]]


def psl_db(h, bf):
    pk = bf.peak(h)["dir"]
    p = h / h.max()
    ang = np.degrees(np.arccos(np.clip(bf.dirs @ pk, -1, 1))).reshape(h.shape)
    lm = (p == maximum_filter(p, size=3, mode="nearest")) & (ang > 8)
    return 10 * np.log10(p[lm].max()) if lm.any() else -30.0


def run_candidate(pos, n, rng):
    fs = 48000
    N = int(FRAME_S * fs)
    B = (3000, 10000)
    bf = bf_for(pos)
    r = {}
    # S1, S2
    e1, e2 = [], []
    for _ in range(n):
        u = rand_dir(rng)
        s = band_noise(N, fs, *B, rng)
        e1.append(angle_between_deg(bf.peak(bf.process(room(s, u, 2, pos, fs, 20, rng)))["dir"], u))
        e2.append(angle_between_deg(bf.peak(bf.process(room(s, u, 2, pos, fs, 0, rng)))["dir"], u))
    r["S1 hata med/p90"] = f"{np.median(e1):.1f} / {np.percentile(e1, 90):.1f}"
    r["S2 SNR0 hata"] = f"{np.median(e2):.1f}"
    # S3
    hits = []
    for _ in range(n):
        while True:
            a1, a2 = rng.uniform(-22, 22, 2)
            if 12 <= abs(a1 - a2) <= 20:
                break
        u1, u2 = direction(a1, rng.uniform(-12, 12)), direction(a2, rng.uniform(-12, 12))
        x = room(band_noise(N, fs, *B, rng), u1, 2, pos, fs, None, rng) + \
            0.5 * room(band_noise(N, fs, *B, rng), u2, 2.5, pos, fs, None, rng)
        pk = top_peaks(bf.process(x), bf)
        hits.append(len(pk) == 2 and all(min(angle_between_deg(p, u) for p in pk) < 5 for u in (u1, u2)))
    r["S3 iki kaynak %"] = int(100 * np.mean(hits))
    # S4
    hits = []
    for _ in range(n):
        u_out = direction(rng.choice([-1, 1]) * rng.uniform(45, 60), rng.uniform(-10, 10))
        u_in = rand_dir(rng, 18, 12)
        x = room(band_noise(N, fs, *B, rng), u_out, 2, pos, fs, None, rng) + \
            0.5 * room(band_noise(N, fs, *B, rng), u_in, 2, pos, fs, None, rng)
        hits.append(angle_between_deg(bf.peak(bf.process(x))["dir"], u_in) < 5)
    r["S4 FOV dışı gürültüde içerideki kaynak %"] = int(100 * np.mean(hits))
    # S5
    bf_focus = bf_for(pos, focus_distance=1.0)
    ef, ec = [], []
    for _ in range(n):
        u = rand_dir(rng)
        x = room(band_noise(N, fs, *B, rng), u, 0.6, pos, fs, 20, rng)
        ef.append(angle_between_deg(bf.peak(bf.process(x))["dir"], u))
        ec.append(angle_between_deg(bf_focus.peak(bf_focus.process(x))["dir"], u))
    r["S5 0,6 m hata (uzak / 1 m odak)"] = f"{np.median(ef):.1f} / {np.median(ec):.1f}"
    # S6
    fs16, B16 = 16000, (2000, 7500)
    bf16 = bf_for(pos, fs=fs16, band=B16)
    e6, w6 = [], []
    for _ in range(n):
        u = rand_dir(rng)
        h = bf16.process(room(band_noise(int(FRAME_S * fs16), fs16, *B16, rng), u, 2, pos, fs16, 20, rng))
        e6.append(angle_between_deg(bf16.peak(h)["dir"], u))
        p = h / h.max()
        w6.append(2 * np.sqrt(np.count_nonzero(p >= 0.5) * (60 / 47) * (45 / 35) / np.pi))
    r["S6 16 kHz hata / leke°"] = f"{np.median(e6):.1f} / {np.median(w6):.0f}"
    # S7
    for f0 in (4000, 7000):
        bft = bf_for(pos, band=(f0 - 200, f0 + 200), weighting="none")
        e7, p7 = [], []
        for _ in range(n):
            u = rand_dir(rng)
            h = bft.process(room(tone(N, fs, f0, rng.uniform(0, 6.28)), u, 2, pos, fs, 20, rng))
            e7.append(angle_between_deg(bft.peak(h)["dir"], u))
            p7.append(psl_db(h, bft))
        r[f"S7 ton {f0 // 1000} kHz hata / yan lob dB"] = f"{np.median(e7):.1f} / {np.median(p7):.1f}"
    # S8
    worst = 0
    for dead in range(pos.shape[0]):
        bfd = bf_for(np.delete(pos, dead, axis=0))
        e8 = []
        for _ in range(max(4, n // 4)):
            u = rand_dir(rng)
            x = np.delete(room(band_noise(N, fs, *B, rng), u, 2, pos, fs, 20, rng), dead, axis=0)
            e8.append(angle_between_deg(bfd.peak(bfd.process(x))["dir"], u))
        worst = max(worst, np.median(e8))
    r["S8 bozuk mik (en kötü) hata"] = f"{worst:.1f}"
    # S9
    u_front = direction(15, 5)
    u_back = np.array([u_front[0], u_front[1], -u_front[2]])   # aynı x,y, kameranın arkasında
    h = bf.process(simulate_room(band_noise(N, fs, *B, rng), 2 * u_back, pos, fs,
                                 array_center=(3.0, 3.5, 1.2), rng=rng))
    r["S9 arkadaki kaynak (15°,5°) aynası olarak görünür mü"] = \
        "evet" if angle_between_deg(bf.peak(h)["dir"], u_front) < 5 else "hayır"
    return r


def _one(name, fname, n):
    return run_candidate(load(name, fname), n, np.random.default_rng(7))


def main(quick):
    n = 6 if quick else 24
    from multiprocessing import Pool
    names = list(CANDIDATES)
    with Pool(2) as pool:
        res = pool.starmap(_one, [(name, CANDIDATES[name], n) for name in names])
    rows = dict(zip(names, res))
    keys = list(next(iter(rows.values())).keys())
    out = ROOT / "results" / "scenarios_6mic.md"
    with open(out, "w") as f:
        f.write("| senaryo | " + " | ".join(rows) + " |\n|---|" + "---|" * len(rows) + "\n")
        for k in keys:
            f.write(f"| {k} | " + " | ".join(str(rows[c][k]) for c in rows) + " |\n")
    print(out.read_text())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    main(ap.parse_args().quick)
