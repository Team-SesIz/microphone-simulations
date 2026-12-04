"""Mevcut iddiaların (C3, C4, C5, C6, C8, C11) çoklu tohum ve %95 güven aralığıyla
bağımsız yeniden ölçümü.

Çalıştırma:
    .venv/bin/python research/sim-gaps/exp_verify_claims.py [--quick]

Çıktılar:
    research/sim-gaps/logs/verify_claims.json
    research/sim-gaps/logs/verify_claims.txt
"""
from __future__ import annotations

import argparse
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.ndimage import maximum_filter

from common import (
    LOG_DIR,
    Beamformer,
    BeamformerConfig,
    GridConfig,
    Impairments,
    angle_between_deg,
    band_noise,
    bootstrap_ci,
    direction,
    geometry,
    load_all_geometries,
    make_bf,
    rand_dir,
    save_json_log,
    simulate_free_field,
    simulate_room,
    spot_metrics,
    summarize_errors,
    tone,
    top_peaks,
    wilson_ci,
)

FS = 48000
FRAME_N = 4800
BAND = (3000.0, 10000.0)
SEEDS = [101, 202, 303, 404, 505]


def _psl_db(h: np.ndarray, bf: Beamformer) -> float:
    pk = bf.peak(h)["dir"]
    p = h / (h.max() + 1e-12)
    ang = np.degrees(np.arccos(np.clip(bf.dirs @ pk, -1.0, 1.0))).reshape(h.shape)
    lm = (p == maximum_filter(p, size=3, mode="nearest")) & (ang > 8.0) & (p > 1e-12)
    return float(10.0 * np.log10(p[lm].max())) if lm.any() else -30.0


# ==================================================================== C3 (S4)
def _eval_c3(args):
    gname, pos, with_noise, n_per_seed, seeds = args
    bf = make_bf(pos, FS, BAND, weighting="phat")
    hits_by_seed = []
    all_hits = []
    all_errs = []
    for seed in seeds:
        rng = np.random.default_rng(seed + (7000 if with_noise else 3000))
        shits = []
        for _ in range(n_per_seed):
            u_out = direction(float(rng.choice([-1, 1]) * rng.uniform(45.0, 60.0)), float(rng.uniform(-10.0, 10.0)))
            u_in = rand_dir(rng, 18.0, 12.0)
            imp = Impairments(snr_db=None, gain_mismatch_db=1.0, pos_error_m=0.001)
            x = simulate_room(band_noise(FRAME_N, FS, *BAND, rng), 2.0 * u_out, pos, FS, rt60=0.4, imp=imp, rng=rng) + \
                0.5 * simulate_room(band_noise(FRAME_N, FS, *BAND, rng), 2.0 * u_in, pos, FS, rt60=0.4, imp=imp, rng=rng)
            if with_noise:
                # 20 dB sensör gürültüsü (zayıf kaynağa göre değil toplam sinyale göre)
                x = x + rng.standard_normal(x.shape).astype(np.float32) * float(np.std(x) * 0.1)
            err = angle_between_deg(bf.peak(bf.process(x))["dir"], u_in)
            hit = bool(err < 5.0)
            shits.append(hit)
            all_hits.append(hit)
            all_errs.append(err)
        hits_by_seed.append(round(float(np.mean(shits)), 4))
    k = int(sum(all_hits))
    n = len(all_hits)
    rate, lo, hi = wilson_ci(k, n)
    return {
        "geometry": gname,
        "with_sensor_noise_20db": with_noise,
        "k": k,
        "n": n,
        "hit_rate": round(rate, 4),
        "wilson_ci95": [round(lo, 4), round(hi, 4)],
        "per_seed_rates": hits_by_seed,
        "error": summarize_errors(all_errs),
    }


# ==================================================================== C4 (Sync)
def _eval_c4(args):
    gname, pos, mode, k_samples, env, n_per_seed, seeds = args
    bf = make_bf(pos, FS, BAND, weighting="phat")
    M = pos.shape[0]
    errs = []
    for seed in seeds:
        rng = np.random.default_rng(seed + k_samples * 100 + abs(hash((gname, mode, env))) % 10000)
        for _ in range(n_per_seed):
            az, el = float(rng.uniform(-20.0, 20.0)), float(rng.uniform(-12.0, 12.0))
            u = direction(az, el)
            off = [0] * M
            if mode == "ch1":
                off[1] = k_samples
            elif mode == "ch0_center":
                off[0] = k_samples
            elif mode == "random_ch":
                off[int(rng.integers(0, M))] = k_samples
            elif mode == "pair_1_2":
                off[1] = k_samples
                off[2] = k_samples
            elif mode == "pair_0_1":
                off[0] = k_samples
                off[1] = k_samples
            elif mode == "random_pair":
                pair = rng.choice(M, size=2, replace=False)
                off[int(pair[0])] = k_samples
                off[int(pair[1])] = k_samples
            imp = Impairments(snr_db=20.0, sync_offset_samples=off)
            s = band_noise(FRAME_N, FS, *BAND, rng)
            if env == "free":
                x = simulate_free_field(s, 2.0 * u, pos, FS, imp, rng=rng)
            else:
                x = simulate_room(s, 2.0 * u, pos, FS, rt60=0.4, imp=imp, rng=rng)
            errs.append(angle_between_deg(bf.peak(bf.process(x))["dir"], u))
    return {
        "geometry": gname,
        "M": M,
        "mode": mode,
        "k_samples": k_samples,
        "delay_us": round(k_samples / FS * 1e6, 2),
        "env": env,
        "error": summarize_errors(errs),
        "raw_sample": [round(float(v), 3) for v in errs],
    }


# ==================================================================== C5 (Mounting & Gain)
def _eval_c5(args):
    gname, pos, kind, val, weighting, env, n_per_seed, seeds = args
    bf = make_bf(pos, FS, BAND, weighting=weighting)
    errs = []
    for seed in seeds:
        rng = np.random.default_rng(seed + abs(hash((gname, kind, val, weighting, env))) % 100000)
        for _ in range(n_per_seed):
            az, el = float(rng.uniform(-20.0, 20.0)), float(rng.uniform(-12.0, 12.0))
            u = direction(az, el)
            s = band_noise(FRAME_N, FS, *BAND, rng)
            if kind == "pos_2d_mm":
                imp = Impairments(snr_db=20.0, pos_error_m=val / 1000.0)
                x = simulate_free_field(s, 2.0 * u, pos, FS, imp, rng=rng) if env == "free" else simulate_room(s, 2.0 * u, pos, FS, rt60=0.4, imp=imp, rng=rng)
            elif kind == "pos_3d_mm":
                # Düzlem dışı (z ekseni dahil) 3B montaj hatası (std = val/sqrt(3) eksen başına)
                d = rng.standard_normal(pos.shape) * (val / 1000.0 / np.sqrt(3.0))
                true_pos = pos + d
                imp = Impairments(snr_db=20.0)
                x = simulate_free_field(s, 2.0 * u, true_pos, FS, imp, rng=rng) if env == "free" else simulate_room(s, 2.0 * u, true_pos, FS, rt60=0.4, imp=imp, rng=rng)
            elif kind == "gain_db":
                imp = Impairments(snr_db=20.0, gain_mismatch_db=val)
                x = simulate_free_field(s, 2.0 * u, pos, FS, imp, rng=rng) if env == "free" else simulate_room(s, 2.0 * u, pos, FS, rt60=0.4, imp=imp, rng=rng)
            else:
                raise ValueError(kind)
            errs.append(angle_between_deg(bf.peak(bf.process(x))["dir"], u))
    return {
        "geometry": gname,
        "kind": kind,
        "value": val,
        "weighting": weighting,
        "env": env,
        "error": summarize_errors(errs),
        "raw_sample": [round(float(v), 3) for v in errs],
    }


# ==================================================================== C6 (Single Tones)
def _eval_c6(args):
    gname, pos, freq_hz, bf_mode, n_per_seed, seeds = args
    steady_state = bf_mode.endswith("_ss")
    base_mode = bf_mode[:-3] if steady_state else bf_mode
    if base_mode == "narrow_none":
        bf = make_bf(pos, FS, (freq_hz - 200.0, freq_hz + 200.0), weighting="none")
    elif base_mode == "narrow_phat":
        bf = make_bf(pos, FS, (freq_hz - 200.0, freq_hz + 200.0), weighting="phat")
    elif base_mode == "wide_phat":
        bf = make_bf(pos, FS, BAND, weighting="phat")
    elif base_mode == "wide_none":
        bf = make_bf(pos, FS, BAND, weighting="none")
    else:
        raise ValueError(bf_mode)

    errs, psls = [], []
    for seed in seeds:
        rng = np.random.default_rng(seed + freq_hz + abs(hash((gname, bf_mode))) % 10000)
        for _ in range(n_per_seed):
            u = rand_dir(rng)
            n_sig = 3 * FRAME_N if steady_state else FRAME_N
            s = tone(n_sig, FS, float(freq_hz), float(rng.uniform(0, 2 * np.pi)))
            x = simulate_room(s, 2.0 * u, pos, FS, rt60=0.4, imp=Impairments(snr_db=20.0, gain_mismatch_db=1.0, pos_error_m=0.001), rng=rng)
            if steady_state:
                x = x[:, -FRAME_N:]
            h = bf.process(x)
            errs.append(angle_between_deg(bf.peak(h)["dir"], u))
            psls.append(_psl_db(h, bf))
    psl_med, psl_lo, psl_hi = bootstrap_ci(psls, np.median)
    psl_p90, psl90_lo, psl90_hi = bootstrap_ci(psls, lambda a: float(np.percentile(a, 90)))
    return {
        "geometry": gname,
        "freq_hz": freq_hz,
        "bf_mode": bf_mode,
        "error": summarize_errors(errs),
        "psl_med_db": round(psl_med, 2),
        "psl_med_ci95": [round(psl_lo, 2), round(psl_hi, 2)],
        "psl_p90_db": round(psl_p90, 2),
        "psl_p90_ci95": [round(psl90_lo, 2), round(psl90_hi, 2)],
    }


# ==================================================================== C8 (Two Close Sources)
def _eval_c8(args):
    gname, pos, sep_mode, weighting, n_per_seed, seeds = args
    bf = make_bf(pos, FS, BAND, weighting=weighting)
    hits = []
    seps_3d = []
    hits_by_seed = []
    for seed in seeds:
        rng = np.random.default_rng(seed + abs(hash((gname, sep_mode, weighting))) % 100000)
        shits = []
        for _ in range(n_per_seed):
            if sep_mode == "orig_az_12_20":
                # scenarios_6mic.py ile birebir aynı örnekleme
                while True:
                    a1, a2 = rng.uniform(-22.0, 22.0, 2)
                    if 12.0 <= abs(a1 - a2) <= 20.0:
                        break
                u1 = direction(float(a1), float(rng.uniform(-12.0, 12.0)))
                u2 = direction(float(a2), float(rng.uniform(-12.0, 12.0)))
            elif sep_mode == "true_3d_12_20":
                # Gerçek 3B açısal ayrım 12-20° arasında olacak şekilde örnekleme
                while True:
                    u1 = direction(float(rng.uniform(-22.0, 22.0)), float(rng.uniform(-12.0, 12.0)))
                    u2 = direction(float(rng.uniform(-22.0, 22.0)), float(rng.uniform(-12.0, 12.0)))
                    sep = angle_between_deg(u1, u2)
                    if 12.0 <= sep <= 20.0:
                        break
            else:
                raise ValueError(sep_mode)
            sep3d = angle_between_deg(u1, u2)
            imp = Impairments(snr_db=None, gain_mismatch_db=1.0, pos_error_m=0.001)
            x = simulate_room(band_noise(FRAME_N, FS, *BAND, rng), 2.0 * u1, pos, FS, rt60=0.4, imp=imp, rng=rng) + \
                0.5 * simulate_room(band_noise(FRAME_N, FS, *BAND, rng), 2.5 * u2, pos, FS, rt60=0.4, imp=imp, rng=rng)
            pk = top_peaks(bf.process(x), bf, k=2)
            hit = bool(len(pk) == 2 and all(min(angle_between_deg(p, u) for p in pk) < 5.0 for u in (u1, u2)))
            hits.append(hit)
            shits.append(hit)
            seps_3d.append(sep3d)
        hits_by_seed.append(round(float(np.mean(shits)), 4))

    k = int(sum(hits))
    n = len(hits)
    rate, lo, hi = wilson_ci(k, n)
    # Açısal ayrım kırılımı
    bins = [(12, 14), (14, 16), (16, 18), (18, 20), (20, 35)]
    by_sep = {}
    seps_arr = np.asarray(seps_3d)
    hits_arr = np.asarray(hits, dtype=bool)
    for b_lo, b_hi in bins:
        m = (seps_arr >= b_lo) & (seps_arr < b_hi)
        nb = int(np.sum(m))
        if nb > 0:
            kb = int(np.sum(hits_arr[m]))
            rb, rlo, rhi = wilson_ci(kb, nb)
            by_sep[f"{b_lo}-{b_hi}"] = {"k": kb, "n": nb, "rate": round(rb, 4), "wilson_ci95": [round(rlo, 4), round(rhi, 4)]}
    return {
        "geometry": gname,
        "aperture_cm": round(100.0 * geometry.aperture(pos), 1),
        "sep_mode": sep_mode,
        "weighting": weighting,
        "k": k,
        "n": n,
        "hit_rate": round(rate, 4),
        "wilson_ci95": [round(lo, 4), round(hi, 4)],
        "per_seed_rates": hits_by_seed,
        "mean_sep3d_deg": round(float(np.mean(seps_3d)), 2),
        "by_sep3d_deg": by_sep,
    }


# ==================================================================== C11 (500-4000 vs 3-10kHz)
def _eval_c11(args):
    gname, pos, bname, band, env, weighting, n_per_seed, seeds = args
    bf = make_bf(pos, FS, band, weighting=weighting)
    hw, vw, eqd, a3, ad4, hfov_f, vfov_f, errs = [], [], [], [], [], [], [], []
    for seed in seeds:
        rng = np.random.default_rng(seed + abs(hash((gname, bname, env, weighting))) % 100000)
        for _ in range(n_per_seed):
            u = rand_dir(rng, 20.0, 14.0)
            s = band_noise(FRAME_N, FS, *band, rng)
            imp = Impairments(snr_db=20.0, gain_mismatch_db=1.0, pos_error_m=0.001)
            x = simulate_free_field(s, 2.0 * u, pos, FS, imp, rng=rng) if env == "free" else simulate_room(s, 2.0 * u, pos, FS, rt60=0.4, imp=imp, rng=rng)
            h = bf.process(x)
            errs.append(angle_between_deg(bf.peak(h)["dir"], u))
            sm = spot_metrics(bf, h, display_range_db=4.0)
            hw.append(sm["h_width_deg"])
            vw.append(sm["v_width_deg"])
            eqd.append(sm["eq_diam_3db_deg"])
            a3.append(sm["area_frac_3db"])
            ad4.append(sm["area_frac_disp4db"])
            hfov_f.append(sm["h_fov_frac"])
            vfov_f.append(sm["v_fov_frac"])

    def _med_ci(vals):
        m, lo, hi = bootstrap_ci(vals, np.median)
        return {"median": round(m, 4), "ci95": [round(lo, 4), round(hi, 4)]}

    return {
        "geometry": gname,
        "aperture_cm": round(100.0 * geometry.aperture(pos), 1),
        "band": bname,
        "env": env,
        "weighting": weighting,
        "n": len(errs),
        "error": summarize_errors(errs),
        "h_width_deg": _med_ci(hw),
        "v_width_deg": _med_ci(vw),
        "eq_diam_3db_deg": _med_ci(eqd),
        "h_fov_frac": _med_ci(hfov_f),
        "v_fov_frac": _med_ci(vfov_f),
        "area_frac_3db": _med_ci(a3),
        "area_frac_disp4db": _med_ci(ad4),
    }


def main(quick: bool):
    t0 = time.perf_counter()
    geoms = load_all_geometries()
    geoms["pent15_ap28"] = geometry.circle(5, 0.15, center_mic=True)  # C8 açıklık sınırı incelemesi
    geoms["pent20_ap38"] = geometry.circle(5, 0.20, center_mic=True)

    n_c3 = 3 if quick else 40    # 5*40 = 200
    n_c4 = 4 if quick else 40    # 5*40 = 200
    n_c5 = 4 if quick else 40    # 5*40 = 200
    n_c6 = 3 if quick else 30    # 5*30 = 150
    n_c8 = 3 if quick else 40    # 5*40 = 200
    n_c11 = 2 if quick else 20   # 5*20 = 100
    max_workers = min(10, os.cpu_count() or 4)
    print(f"[exp_verify_claims] quick={quick}, workers={max_workers}", flush=True)

    # C3 tasks
    tasks_c3 = []
    for gname in ("pent10", "opt_r12_w110", "pent12", "circle10"):
        tasks_c3.append((gname, geoms[gname], False, n_c3, SEEDS))
    for gname in ("pent10", "opt_r12_w110"):
        tasks_c3.append((gname, geoms[gname], True, n_c3, SEEDS))

    # C4 tasks
    tasks_c4 = []
    for gname in ("pent10", "opt_r12_w110", "tri8"):
        for env in ("free", "room"):
            n_ps = n_c4 if env == "free" else max(5, n_c4 // 2)
            for mode in ("ch1", "ch0_center", "random_ch", "pair_1_2", "random_pair"):
                ks = (1,) if (quick or mode in ("ch0_center", "random_ch", "random_pair")) else (1, 2)
                for k in ks:
                    if mode in ("ch1", "pair_1_2") and env == "free" and not quick:
                        pass
                    tasks_c4.append((gname, geoms[gname], mode, k, env, n_ps, SEEDS))

    # C5 tasks
    tasks_c5 = []
    for gname in ("pent10", "opt_r12_w110", "tri8"):
        for env in ("free", "room"):
            n_ps = n_c5 if env == "free" else max(5, n_c5 // 2)
            for mm in ((5.0,) if quick else (0.0, 2.0, 5.0)):
                tasks_c5.append((gname, geoms[gname], "pos_2d_mm", mm, "phat", env, n_ps, SEEDS))
            tasks_c5.append((gname, geoms[gname], "pos_3d_mm", 5.0, "phat", env, n_ps, SEEDS))
            for w in ("phat", "none"):
                tasks_c5.append((gname, geoms[gname], "gain_db", 3.0, w, env, n_ps, SEEDS))

    # C6 tasks
    tasks_c6 = []
    for gname in ("pent10", "opt_r12_w110", "tri8"):
        for f0 in (4000, 7000):
            modes = ("narrow_none", "wide_phat_ss") if quick else ("narrow_none", "wide_none", "wide_phat", "wide_phat_ss")
            for bm in modes:
                tasks_c6.append((gname, geoms[gname], f0, bm, n_c6, SEEDS))

    # C8 tasks
    tasks_c8 = []
    for gname in ("pent10", "opt_r12_w110", "pent12", "circle10", "pent15_ap28", "pent20_ap38"):
        tasks_c8.append((gname, geoms[gname], "orig_az_12_20", "phat", n_c8, SEEDS))
    for gname in ("pent10", "opt_r12_w110"):
        tasks_c8.append((gname, geoms[gname], "true_3d_12_20", "phat", n_c8, SEEDS))
        tasks_c8.append((gname, geoms[gname], "orig_az_12_20", "none", n_c8, SEEDS))

    # C11 tasks
    tasks_c11 = []
    for gname in ("tri8", "pent10", "opt_r12_w110"):
        for bname, band in (("500-4000 Hz", (500.0, 4000.0)), ("3-10 kHz", (3000.0, 10000.0))):
            for env in ("free", "room"):
                for w in (("phat",) if quick else ("phat", "none")):
                    tasks_c11.append((gname, geoms[gname], bname, band, env, w, n_c11, SEEDS))

    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        res_c3 = list(ex.map(_eval_c3, tasks_c3))
        print(f"  C3 done ({time.perf_counter()-t0:.1f}s)", flush=True)
        res_c4 = list(ex.map(_eval_c4, tasks_c4))
        print(f"  C4 done ({time.perf_counter()-t0:.1f}s)", flush=True)
        res_c5 = list(ex.map(_eval_c5, tasks_c5))
        print(f"  C5 done ({time.perf_counter()-t0:.1f}s)", flush=True)
        res_c6 = list(ex.map(_eval_c6, tasks_c6))
        print(f"  C6 done ({time.perf_counter()-t0:.1f}s)", flush=True)
        res_c8 = list(ex.map(_eval_c8, tasks_c8))
        print(f"  C8 done ({time.perf_counter()-t0:.1f}s)", flush=True)
        res_c11 = list(ex.map(_eval_c11, tasks_c11))
        print(f"  C11 done ({time.perf_counter()-t0:.1f}s)", flush=True)

    payload = {
        "meta": {"quick": quick, "seeds": SEEDS, "elapsed_s": round(time.perf_counter() - t0, 2)},
        "C3": res_c3,
        "C4": res_c4,
        "C5": res_c5,
        "C6": res_c6,
        "C8": res_c8,
        "C11": res_c11,
    }
    json_path = save_json_log("verify_claims.json", payload)

    lines = [f"exp_verify_claims (quick={quick}, elapsed={payload['meta']['elapsed_s']}s)\n"]
    lines.append("=== C3: FOV dışı güçlü + içeride -6 dB zayıf kaynak ===")
    for r in res_c3:
        lines.append(
            f"  {r['geometry']:13s} noise20={str(r['with_sensor_noise_20db']):5s}: {r['k']}/{r['n']} = "
            f"{r['hit_rate']*100:.1f}% (95% Wilson [{r['wilson_ci95'][0]*100:.1f}%, {r['wilson_ci95'][1]*100:.1f}%]) seeds={r['per_seed_rates']}"
        )
    lines.append("\n=== C4: Senkron kayması (med / p90 derece) ===")
    for r in res_c4:
        e = r["error"]
        lines.append(
            f"  {r['geometry']:13s} ({r['M']}m) {r['env']:4s} {r['mode']:11s} k={r['k_samples']}: "
            f"med={e['median']:.2f} {e['median_ci95']} p90={e['p90']:.2f} {e['p90_ci95']}"
        )
    lines.append("\n=== C5: Montaj ve kazanç hatası (med / p90 derece) ===")
    for r in res_c5:
        e = r["error"]
        lines.append(
            f"  {r['geometry']:13s} {r['env']:4s} {r['weighting']:4s} {r['kind']:9s}={r['value']}: "
            f"med={e['median']:.2f} {e['median_ci95']} p90={e['p90']:.2f} {e['p90_ci95']}"
        )
    lines.append("\n=== C6: Tek frekanslı tonlar (4 kHz & 7 kHz) ===")
    for r in res_c6:
        e = r["error"]
        lines.append(
            f"  {r['geometry']:13s} {r['freq_hz']:4d}Hz {r['bf_mode']:11s}: "
            f"med={e['median']:.2f} {e['median_ci95']} p90={e['p90']:.2f} | PSL med={r['psl_med_db']:.2f} {r['psl_med_ci95']} dB"
        )
    lines.append("\n=== C8: Yakın iki kaynak (12-20°, ikincisi -6 dB) ===")
    for r in res_c8:
        lines.append(
            f"  {r['geometry']:13s} (D={r['aperture_cm']:4.1f}cm) {r['sep_mode']:13s} {r['weighting']:4s}: "
            f"{r['k']}/{r['n']} = {r['hit_rate']*100:.1f}% (95% Wilson [{r['wilson_ci95'][0]*100:.1f}%, {r['wilson_ci95'][1]*100:.1f}%]) mean_3d={r['mean_sep3d_deg']}°"
        )
    lines.append("\n=== C11: 500-4000 Hz vs 3-10 kHz leke boyutu / FOV oranı ===")
    for r in res_c11:
        lines.append(
            f"  {r['geometry']:13s} {r['band']:11s} {r['env']:4s} {r['weighting']:4s}: "
            f"hW={r['h_width_deg']['median']:.1f}° ({r['h_fov_frac']['median']*100:.1f}% HFOV) "
            f"vW={r['v_width_deg']['median']:.1f}° ({r['v_fov_frac']['median']*100:.1f}% VFOV) "
            f"area-3dB={r['area_frac_3db']['median']*100:.1f}% area-4dB={r['area_frac_disp4db']['median']*100:.1f}% err_med={r['error']['median']:.2f}°"
        )
    txt_path = LOG_DIR / "verify_claims.txt"
    txt_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved {json_path} and {txt_path}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    main(ap.parse_args().quick)
