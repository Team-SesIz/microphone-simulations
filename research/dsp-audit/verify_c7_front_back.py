"""C7 bagimsiz dogrulama betigi: duzlemsel ayna belirsizligi ve 7. arka mikrofon (dz=2-5 cm).

Kontroller:
1. Orijinal experiments/front_back.py yeniden uretimi ve oda duvari hatasi (room_dim=(6,5,3),
   array_center=(3,3,1.2) -> on kaynaklar y=5 m duvarina mm mesafede, az=0/el=0'da ValueError).
2. Kapali form teorik ustunluk hesabi: 10*log10(42/30) = 1.46 dB + frekans ortalamasi duzeltmesi.
3. Bagimsiz genisletilmis dogrulama (coklu cekirdek paralel):
   - Uygun oda boyutu (8x8x3.5 m, merkez (4,4,1.5)) ve asimetrik duvar yakini oda (6x5x3 m, merkez (3,2.5,1.2))
   - Coklu tohum (tam mod: 60 deneme / kosul; --quick: 24 deneme)
   - Farkli aci araliklari, mesafeler, RT60, SNR, z-ekseni montaj hatasi, 4. I2S hatti +-1 ornek kayma
   - Alternatif ayirt edici: sadece 7. mikrofonu iceren 12 ciftin kullanilmasi

Calistirma:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/dsp-audit/verify_c7_front_back.py [--quick]
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acam import Beamformer, angle_between_deg, direction, geometry
from acam.sim import Impairments, band_noise, simulate_free_field, simulate_room
from experiments.front_back import front_and_back

FS, N, BAND = 48000, 4800, (3000, 10000)


def theoretical_margin_db(dz: float, u_z: float = 1.0, freqs: np.ndarray | None = None, c: float = 343.0) -> float:
    if freqs is None:
        all_f = np.fft.rfftfreq(512, 1 / FS)
        freqs = all_f[(all_f >= BAND[0]) & (all_f <= BAND[1])]
    c_wrong = float(np.mean(np.cos(4.0 * np.pi * freqs * u_z * dz / c)))
    return 10.0 * np.log10(42.0 / max(30.0 + 12.0 * c_wrong, 1e-12))


def cross_pair_only_power(bf: Beamformer, R: np.ndarray, mic_idx: int = 6) -> np.ndarray:
    R_ph = R / (np.abs(R) + 1e-12)
    R_sub = np.zeros_like(R_ph)
    R_sub[:, mic_idx, :] = R_ph[:, mic_idx, :]
    R_sub[:, :, mic_idx] = R_ph[:, :, mic_idx]
    R_sub[:, mic_idx, mic_idx] = 0.0
    P = np.einsum("gfm,fmn,gfn->g", bf.A.conj(), R_sub, bf.A, optimize=True).real
    g = bf.cfg.grid
    return P.reshape(g.height, g.width)


def _run_single_trial(args):
    (
        pos, trial_idx, seed, az_max, el_max, dist,
        room_dim, array_center, rt60, snr_db, z_err_m, sync_err_mic7,
    ) = args
    bf, bfb = front_and_back(pos)
    rng = np.random.default_rng(seed * 10000 + trial_idx)
    u = direction(rng.uniform(-az_max, az_max), rng.uniform(-el_max, el_max))
    behind = (trial_idx % 2 == 1)
    src = u * np.array([1, 1, -1]) if behind else u
    sim_pos = pos.copy()
    if z_err_m > 0 and len(sim_pos) == 7:
        sim_pos[6, 2] += rng.normal(0.0, z_err_m)
    sync_off = [0] * len(pos)
    if sync_err_mic7 != 0 and len(pos) == 7:
        sync_off[6] = sync_err_mic7
    imp = Impairments(
        snr_db=snr_db,
        gain_mismatch_db=1.0,
        pos_error_m=0.001,
        sync_offset_samples=sync_off if any(sync_off) else None,
    )
    sig = band_noise(N, FS, *BAND, rng)
    if rt60 is None:
        x = simulate_free_field(sig, dist * src, sim_pos, FS, imp=imp, rng=rng)
    else:
        x = simulate_room(sig, dist * src, sim_pos, FS, room_dim=room_dim, rt60=rt60, array_center=array_center, imp=imp, rng=rng)
    R = bf.csm(x)
    hf, hb = bf.from_csm(R), bfb.from_csm(R)
    pf, pb = float(hf.max()), float(hb.max())
    ok_full = int((pb > pf) == behind)
    m_full = 10.0 * np.log10(max(pf, 1e-9) / max(pb, 1e-9)) * (-1 if behind else 1)
    err = angle_between_deg(bf.peak(hf)["dir"], u) if not behind else None
    if len(pos) == 7:
        r_pk, c_pk = np.unravel_index(np.argmax(hf), hf.shape)
        cf = float(cross_pair_only_power(bf, R)[r_pk, c_pk])
        cb = float(cross_pair_only_power(bfb, R)[r_pk, c_pk])
        ok_cross = int((cb > cf) == behind)
        m_cross = 10.0 * np.log10(max(cf, 1e-3) / max(cb, 1e-3)) * (-1 if behind else 1)
    else:
        ok_cross, m_cross = 0, float("nan")
    return ok_full, m_full, err, ok_cross, m_cross


def eval_condition(
    pool: Pool,
    pos: np.ndarray,
    n_trials: int,
    seed: int,
    az_max: float = 20.0,
    el_max: float = 12.0,
    dist: float = 2.0,
    room_dim=(8.0, 8.0, 3.5),
    array_center=(4.0, 4.0, 1.5),
    rt60: float | None = 0.4,
    snr_db: float = 20.0,
    z_err_m: float = 0.0,
    sync_err_mic7: int = 0,
):
    tasks = [
        (pos, i, seed, az_max, el_max, dist, room_dim, array_center, rt60, snr_db, z_err_m, sync_err_mic7)
        for i in range(n_trials)
    ]
    res = pool.map(_run_single_trial, tasks)
    ok_full = sum(r[0] for r in res)
    margins_full = [r[1] for r in res]
    errs = [r[2] for r in res if r[2] is not None]
    ok_cross = sum(r[3] for r in res)
    margins_cross = [r[4] for r in res]
    return {
        "n": n_trials,
        "ok": ok_full,
        "acc": ok_full / n_trials,
        "med_db": float(np.median(margins_full)),
        "p10_db": float(np.percentile(margins_full, 10)),
        "min_db": float(np.min(margins_full)),
        "err_med": float(np.median(errs)) if errs else float("nan"),
        "ok_cross": ok_cross,
        "acc_cross": ok_cross / n_trials if len(pos) == 7 else float("nan"),
        "med_cross_db": float(np.median(margins_cross)) if len(pos) == 7 else float("nan"),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    t0 = time.time()

    pent = geometry.from_json(ROOT / "configs" / "geometry_pent10.json")
    n_trials = 24 if args.quick else 60
    n_workers = min(os.cpu_count() or 4, 10)

    print("=" * 72, flush=True)
    print("1. ORIJINAL front_back.py DENETIMI (DUVAR YAKINLIGI VE HATA TESTI)", flush=True)
    print("=" * 72, flush=True)
    rng = np.random.default_rng(3)
    front_wall_dists, back_wall_dists = [], []
    for i in range(24):
        u = direction(rng.uniform(-20, 20), rng.uniform(-12, 12))
        behind = i % 2 == 1
        src = u * np.array([1, 1, -1]) if behind else u
        y_room = 3.0 + 2.0 * src[2]
        if not behind:
            front_wall_dists.append(5.0 - y_room)
        else:
            back_wall_dists.append(y_room - 0.0)
    print("  Orijinal seed=3 (room_dim=(6,5,3), center=(3,3,1.2)):", flush=True)
    print(f"    On kaynaklarin y=5m duvarina uzakligi: min={min(front_wall_dists)*100:.2f} cm, medyan={np.median(front_wall_dists)*100:.2f} cm, max={max(front_wall_dists)*100:.2f} cm", flush=True)
    print(f"    Arka kaynaklarin y=0m duvarina uzakligi: min={min(back_wall_dists)*100:.2f} cm, medyan={np.median(back_wall_dists)*100:.2f} cm", flush=True)
    try:
        simulate_room(band_noise(N, FS, *BAND, 0), 2 * direction(0, 0), pent, FS, array_center=(3.0, 3.0, 1.2), rng=0)
        print("    az=0, el=0 testi: BASARILI (beklenmeyen)", flush=True)
    except ValueError as e:
        print(f"    az=0, el=0 testi: HATA YAKALANDI -> ValueError: {e}", flush=True)

    print("\n" + "=" * 72, flush=True)
    print("2. TEORIK KAPALI FORM USTUNLUK (6+1 MIKROFON, PHAT + DIAG_RM)", flush=True)
    print("=" * 72, flush=True)
    for dz in (0.02, 0.03, 0.05):
        m_on = theoretical_margin_db(dz, u_z=1.0)
        m_20 = theoretical_margin_db(dz, u_z=np.cos(np.radians(20)) * np.cos(np.radians(12)))
        m_30 = theoretical_margin_db(dz, u_z=np.cos(np.radians(30)) * np.cos(np.radians(20)))
        print(f"  dz={dz*100:.0f} cm | eksen ustu (0°): {m_on:.2f} dB | (20°,12°): {m_20:.2f} dB | (30°,20°): {m_30:.2f} dB (asimptotik 10log10(42/30)=1.46 dB)", flush=True)

    print("\n" + "=" * 72, flush=True)
    print(f"3. BAGIMSIZ COKLU KOSUL DOGRULAMASI (n={n_trials} deneme/kosul, oda=8x8x3.5 m, {n_workers} isci)", flush=True)
    print("=" * 72, flush=True)
    with Pool(n_workers) as pool:
        print("  3a) Temel kosul (RT60=0.4s, SNR=20 dB, dist=2m, az<=20°, el<=12°):", flush=True)
        for idx_b, (label, pos) in enumerate([
            ("6 mik duzlemsel", pent),
            ("6+1 (dz=2 cm)", np.vstack([pent, [[0, 0, -0.02]]])),
            ("6+1 (dz=3 cm)", np.vstack([pent, [[0, 0, -0.03]]])),
            ("6+1 (dz=5 cm)", np.vstack([pent, [[0, 0, -0.05]]])),
        ]):
            r = eval_condition(pool, pos, n_trials, seed=101 + idx_b)
            extra = f" | 12-cift: {r['ok_cross']}/{r['n']} ({r['acc_cross']*100:.1f}%, med {r['med_cross_db']:+.1f} dB)" if len(pos) == 7 else ""
            print(f"    {label:18s} | {r['ok']:3d}/{r['n']:<3d} ({r['acc']*100:5.1f}%) | med={r['med_db']:+5.2f} dB p10={r['p10_db']:+5.2f} min={r['min_db']:+5.2f} | hata={r['err_med']:.2f}°{extra}", flush=True)

        pos3 = np.vstack([pent, [[0, 0, -0.03]]])
        pos2 = np.vstack([pent, [[0, 0, -0.02]]])
        pos5 = np.vstack([pent, [[0, 0, -0.05]]])
        print("\n  3b) Stress testleri (6+1, farkli mesafe / aci / RT60 / SNR / donanim kusurlari):", flush=True)
        scenarios = [
            ("Yankisiz (serbest alan), 2m, dz=3", pos3, dict(rt60=None, dist=2.0)),
            ("Yakin mesafe 1.0 m, RT60=0.4s, dz=3", pos3, dict(rt60=0.4, dist=1.0)),
            ("Uzak mesafe 3.0 m, RT60=0.4s, dz=3", pos3, dict(rt60=0.4, dist=3.0)),
            ("Genis aci (az<=28°, el<=20°), dz=3", pos3, dict(rt60=0.4, az_max=28.0, el_max=20.0)),
            ("Yuksek yanki RT60=0.8 s, 2m, dz=3", pos3, dict(rt60=0.8, dist=2.0)),
            ("Cok yuksek yanki RT60=1.0 s, 2m, dz=3", pos3, dict(rt60=1.0, dist=2.0)),
            ("Dusuk SNR=5 dB, RT60=0.4s, dz=3", pos3, dict(rt60=0.4, snr_db=5.0)),
            ("Cok dusuk SNR=0 dB, RT60=0.4s, dz=3", pos3, dict(rt60=0.4, snr_db=0.0)),
            ("Asimetrik oda (6x5x3, ctr 3,2.5,1.2)", pos3, dict(room_dim=(6.0, 5.0, 3.0), array_center=(3.0, 2.5, 1.2), dist=2.0)),
            ("7. mik z-montaj hatasi +-2 mm (dz=3)", pos3, dict(rt60=0.4, z_err_m=0.002)),
            ("7. mik 4. I2S hatti +1 ornek kayik!", pos3, dict(rt60=0.4, sync_err_mic7=1)),
            ("7. mik 4. I2S hatti -1 ornek kayik!", pos3, dict(rt60=0.4, sync_err_mic7=-1)),
            ("RT60=0.8 s + SNR=5 dB (dz=2 cm)", pos2, dict(rt60=0.8, snr_db=5.0)),
            ("RT60=0.8 s + SNR=5 dB (dz=5 cm)", pos5, dict(rt60=0.8, snr_db=5.0)),
        ]
        for idx_s, (name, pos, kw) in enumerate(scenarios):
            r = eval_condition(pool, pos, n_trials, seed=200 + idx_s, **kw)
            print(
                f"    {name:38s} | tam: {r['ok']:3d}/{r['n']:<3d} ({r['acc']*100:5.1f}%) med={r['med_db']:+5.2f} p10={r['p10_db']:+5.2f} min={r['min_db']:+5.2f} | "
                f"12-cift: {r['ok_cross']:3d}/{r['n']:<3d} ({r['acc_cross']*100:5.1f}%) med={r['med_cross_db']:+5.1f}",
                flush=True,
            )

    print(f"\n  Toplam sure: {time.time() - t0:.1f} s", flush=True)


if __name__ == "__main__":
    main()
