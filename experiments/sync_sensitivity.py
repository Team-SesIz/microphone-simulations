"""Senkron ve montaj hatalarına duyarlılık (Nisa'nın firmware'i ve çerçeve toleransı için).

Bir kanal k örnek kayarsa ya da mikrofonlar çerçevede birkaç mm yanlış yerdeyse
açı hatası ne olur? 48 kHz'de 1 örnek = 20,8 µs = yaklaşık 7 mm ses yolu.

Çalıştırma: python experiments/sync_sensitivity.py [configs içindeki json adı]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from acam import Beamformer, BeamformerConfig, angle_between_deg, direction, geometry  # noqa: E402
from acam.sim import Impairments, band_noise, simulate_free_field  # noqa: E402

FS, FRAME = 48000, 4800
POS = geometry.from_json(ROOT / "configs" / (sys.argv[1] if len(sys.argv) > 1 else "geometry_pent10.json"))  # noqa: E501
BAND = (3000, 10000)


def mean_error(imp_fn, n=20, seed=0):
    rng = np.random.default_rng(seed)
    bf = Beamformer(BeamformerConfig(mic_pos=POS, fs=FS, f_lo=BAND[0], f_hi=BAND[1]))
    errs = []
    for _ in range(n):
        az, el = rng.uniform(-20, 20), rng.uniform(-12, 12)
        u = direction(az, el)
        x = simulate_free_field(band_noise(FRAME, FS, *BAND, rng), 2 * u, POS, FS, imp_fn(rng), rng=rng)
        errs.append(angle_between_deg(bf.peak(bf.process(x))["dir"], u))
    return np.median(errs), np.percentile(errs, 90)


def mean_error_dead(dead, drop, n=20, seed=0):
    rng = np.random.default_rng(seed)
    pos_bf = np.delete(POS, dead, axis=0) if drop else POS
    bf = Beamformer(BeamformerConfig(mic_pos=pos_bf, fs=FS, f_lo=BAND[0], f_hi=BAND[1]))
    errs = []
    for _ in range(n):
        u = direction(rng.uniform(-20, 20), rng.uniform(-12, 12))
        x = simulate_free_field(band_noise(FRAME, FS, *BAND, rng), 2 * u, POS, FS, Impairments(snr_db=20), rng=rng)
        x[dead] = 1e-3 * rng.standard_normal(x.shape[1])   # bozuk mikrofon: sadece çok küçük gürültü
        if drop:
            x = np.delete(x, dead, axis=0)
        errs.append(angle_between_deg(bf.peak(bf.process(x))["dir"], u))
    return np.median(errs), np.percentile(errs, 90)


def main():
    print(f"Dizi: {POS.shape[0]} mikrofon, bant {BAND[0]}-{BAND[1]} Hz\n")
    print("Kanal 1'de örnek kayması -> açı hatası (medyan / p90, derece)")
    for k in (0, 1, 2, 4):
        med, p90 = mean_error(lambda rng, k=k: Impairments(snr_db=20, sync_offset_samples=[0, k] + [0] * (POS.shape[0] - 2)))
        print(f"  {k} örnek ({k / FS * 1e6:5.1f} µs): {med:5.1f} / {p90:5.1f}")
    print("\nBir I2S veri hattı (stereo çift: kanal 1 ve 2) k örnek geç -> açı hatası")
    for k in (1, 2):
        off = [0] * POS.shape[0]
        off[1] = off[2] = k
        med, p90 = mean_error(lambda rng, off=off: Impairments(snr_db=20, sync_offset_samples=off))
        print(f"  {k} örnek: {med:5.1f} / {p90:5.1f}")
    print("\nBir mikrofon bozuk (kanal sıfır) -> açı hatası; ve o kanal config'ten çıkarılırsa")
    for dead in (0, 1):
        med_k, p90_k = mean_error_dead(dead, drop=False)
        med_d, p90_d = mean_error_dead(dead, drop=True)
        print(f"  kanal {dead} bozuk: olduğu gibi {med_k:5.1f} / {p90_k:5.1f}   çıkarılınca {med_d:5.1f} / {p90_d:5.1f}")
    print("\nMontaj hatası (mikrofon konumu sapması) -> açı hatası")
    for e in (0.0, 0.001, 0.002, 0.005):
        med, p90 = mean_error(lambda rng, e=e: Impairments(snr_db=20, pos_error_m=e))
        print(f"  {e * 1000:.0f} mm: {med:5.1f} / {p90:5.1f}")
    print("\nMikrofon kazanç farkı -> açı hatası")
    for g in (0.0, 1.0, 3.0):
        med, p90 = mean_error(lambda rng, g=g: Impairments(snr_db=20, gain_mismatch_db=g))
        print(f"  ±{g:.0f} dB: {med:5.1f} / {p90:5.1f}")


if __name__ == "__main__":
    main()
