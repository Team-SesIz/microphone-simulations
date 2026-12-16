"""Ön/arka belirsizliği: düzlemsel dizi kameranın arkasındaki bir kaynağı aynası olarak öne çizer.

Çözüm denemesi: yedek mikrofonlardan biri dizinin merkezinin dz kadar arkasına (z = -dz) konur.
Her karede aynı CSM ile hem ön hem arka yarıkürenin haritası hesaplanır; arka daha güçlüyse
kaynak arkadadır (haritada gösterilmez ya da uyarı verilir).

Çalıştırma: python experiments/front_back.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from acam import Beamformer, BeamformerConfig, angle_between_deg, direction, geometry  # noqa: E402
from acam.sim import Impairments, band_noise, simulate_room  # noqa: E402

FS, N, BAND = 48000, 4800, (3000, 10000)


def front_and_back(pos):
    """Aynı mikrofonlar için ön ve arka (z ekseni ters) yarıküre beamformer'ları."""
    bf = Beamformer(BeamformerConfig(mic_pos=pos, fs=FS, f_lo=BAND[0], f_hi=BAND[1]))
    bfb = Beamformer(BeamformerConfig(mic_pos=pos, fs=FS, f_lo=BAND[0], f_hi=BAND[1]))
    d = bf.dirs * np.array([1, 1, -1])
    bfb.dirs = d
    tau = -(d @ pos.T) / bfb.cfg.c
    bfb.A = (np.exp(-2j * np.pi * bfb.freqs[None, :, None] * tau[:, None, :]) / np.sqrt(len(pos))).astype(np.complex64)
    return bf, bfb


def main():
    pent = geometry.from_json(ROOT / "configs" / "geometry_pent10.json")
    layouts = {"6 mik düzlemsel": pent}
    for dz in (0.02, 0.03, 0.05):
        layouts[f"6+1 (merkezin {dz * 100:.0f} cm arkası)"] = np.vstack([pent, [[0, 0, -dz]]])
    rng = np.random.default_rng(3)
    for label, pos in layouts.items():
        bf, bfb = front_and_back(pos)
        ok, margin, errs = 0, [], []
        for i in range(24):
            u = direction(rng.uniform(-20, 20), rng.uniform(-12, 12))
            behind = i % 2 == 1
            src = u * np.array([1, 1, -1]) if behind else u
            x = simulate_room(band_noise(N, FS, *BAND, rng), 2 * src, pos, FS,
                              room_dim=(6.0, 6.0, 3.0), array_center=(3.0, 3.0, 1.2),
                              imp=Impairments(snr_db=20, gain_mismatch_db=1, pos_error_m=0.001), rng=rng)
            R = bf.csm(x)
            pf, pb = bf.from_csm(R).max(), bfb.from_csm(R).max()
            ok += (pb > pf) == behind
            margin.append(10 * np.log10(max(pf, 1e-9) / max(pb, 1e-9)) * (-1 if behind else 1))
            if not behind:
                errs.append(angle_between_deg(bf.peak(bf.from_csm(R))["dir"], u))
        print(f"{label:30s} ön/arka doğru: {ok}/24   doğru tarafın üstünlüğü medyan {np.median(margin):.1f} dB"
              f"   öndeki kaynak hata {np.median(errs):.1f}°")


if __name__ == "__main__":
    main()
