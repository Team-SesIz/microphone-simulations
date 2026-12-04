"""Modellenmemiş gerçek dünya etkileri — Bölüm 1: (a) faz/frekans yanıtı farkı,
(b) 24-bit vs 16-bit nicemleme / DC ofset / HPF, (c) örnekleme hızı ve kare uzunluğu.

Çalıştırma:
    .venv/bin/python research/sim-gaps/exp_unmodeled_a_b_c.py [--quick]

Çıktılar:
    research/sim-gaps/logs/unmodeled_a_b_c.json
    research/sim-gaps/logs/unmodeled_a_b_c.txt
"""
from __future__ import annotations

import argparse
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy import signal as sp_signal

from common import (
    LOG_DIR,
    Impairments,
    angle_between_deg,
    apply_fractional_delays,
    apply_per_mic_hpf,
    apply_per_mic_lpf_or_tilt,
    band_noise,
    load_geometries,
    make_bf,
    quantize_pcm,
    rand_dir,
    save_json_log,
    simulate_free_field,
    simulate_room,
    spot_metrics,
    summarize_errors,
)

FS = 48000
FRAME_N = 4800
BAND_HI = (3000.0, 10000.0)
BAND_LO = (500.0, 4000.0)
SEEDS = [11, 22, 33, 44, 55]


# ==================================================================== 1(a)
def _eval_1a_group_delay_batch(args):
    """Aynı akustik sahne üzerinde tüm grup gecikmesi seviyelerini eşleştirerek ölçer."""
    gname, pos, deltas_us, env, n_per_seed, seeds = args
    bf = make_bf(pos, FS, BAND_HI, weighting="phat")
    errs = {d: [] for d in deltas_us}
    for seed in seeds:
        rng = np.random.default_rng(seed + (1000 if env == "room" else 0))
        for _ in range(n_per_seed):
            u = rand_dir(rng)
            s = band_noise(FRAME_N, FS, *BAND_HI, rng)
            imp = Impairments(snr_db=20.0)
            x0 = simulate_free_field(s, 2.0 * u, pos, FS, imp, rng=rng) if env == "free" else simulate_room(s, 2.0 * u, pos, FS, rt60=0.4, imp=imp, rng=rng)
            # Normalize random unit vector per mic so sweeps are paired
            unit_d = rng.uniform(-1.0, 1.0, size=pos.shape[0])
            for d_us in deltas_us:
                x = apply_fractional_delays(x0, unit_d * (d_us * 1e-6), FS) if d_us > 0 else x0
                errs[d_us].append(angle_between_deg(bf.peak(bf.process(x))["dir"], u))
    return [{"geometry": gname, "env": env, "delta_us": d, "error": summarize_errors(errs[d])} for d in deltas_us]


def _eval_1a_hpf_mismatch(args):
    gname, pos, fc0, rel_tol, band_name, band, n_per_seed, seeds = args
    bf = make_bf(pos, FS, band, weighting="phat")
    errs = []
    for seed in seeds:
        rng = np.random.default_rng(seed + int(fc0) + (5000 if band_name == "500-4000" else 0))
        for _ in range(n_per_seed):
            u = rand_dir(rng)
            s = band_noise(FRAME_N, FS, *band, rng)
            x = simulate_free_field(s, 2.0 * u, pos, FS, Impairments(snr_db=20.0), rng=rng)
            if fc0 > 0:
                fcs = fc0 * (1.0 + rng.uniform(-rel_tol, rel_tol, size=pos.shape[0]))
                x = apply_per_mic_hpf(x, fcs, FS, order=1)
            errs.append(angle_between_deg(bf.peak(bf.process(x))["dir"], u))
    return {"geometry": gname, "band": band_name, "fc0_hz": fc0, "rel_tol": rel_tol, "error": summarize_errors(errs)}


def _eval_1a_hf_mismatch(args):
    gname, pos, mode, param, weighting, n_per_seed, seeds = args
    bf = make_bf(pos, FS, BAND_HI, weighting=weighting)
    errs = []
    for seed in seeds:
        rng = np.random.default_rng(seed + abs(hash((mode, param, weighting))) % 100000)
        for _ in range(n_per_seed):
            u = rand_dir(rng)
            s = band_noise(FRAME_N, FS, *BAND_HI, rng)
            imp = Impairments(snr_db=20.0, gain_mismatch_db=param if mode in ("gain_db", "inmp441_composite") else 0.0)
            x = simulate_free_field(s, 2.0 * u, pos, FS, imp, rng=rng)
            if mode == "tilt_db_oct" and param > 0:
                tilts = rng.uniform(-param, param, size=pos.shape[0])
                x = apply_per_mic_lpf_or_tilt(x, FS, tilt_db_per_oct=tilts)
            elif mode == "lpf_range":
                f_lo_c, f_hi_c = param
                fcs = rng.uniform(f_lo_c, f_hi_c, size=pos.shape[0])
                x = apply_per_mic_lpf_or_tilt(x, FS, lpf_cutoffs_hz=fcs)
            elif mode == "inmp441_composite":
                # DS-INMP441 birleşik profil: ±3 dB hassasiyet, 60 Hz ±25% HPF, 15 kHz ±15% LPF, ±5 µs grup gecikmesi
                x = apply_per_mic_hpf(x, rng.uniform(45.0, 75.0, size=pos.shape[0]), FS, order=1)
                x = apply_per_mic_lpf_or_tilt(x, FS, lpf_cutoffs_hz=rng.uniform(12750.0, 17250.0, size=pos.shape[0]))
                x = apply_fractional_delays(x, rng.uniform(-5e-6, 5e-6, size=pos.shape[0]), FS)
            errs.append(angle_between_deg(bf.peak(bf.process(x))["dir"], u))
    return {"geometry": gname, "mode": mode, "param": str(param), "weighting": weighting, "error": summarize_errors(errs)}


# ==================================================================== 1(b)
def _eval_1b_quant_batch(args):
    """Aynı akustik sahne üzerinde 24-bit ve 16-bit nicemlemeyi tüm dBFS seviyelerinde eşleştirir."""
    gname, pos, levels, env, n_per_seed, seeds = args
    bf = make_bf(pos, FS, BAND_HI, weighting="phat")
    errs = {(b, lvl): [] for b in (24, 16) for lvl in levels}
    for seed in seeds:
        rng = np.random.default_rng(seed + (2000 if env == "room" else 0))
        for _ in range(n_per_seed):
            u = rand_dir(rng)
            s = band_noise(FRAME_N, FS, *BAND_HI, rng)
            imp = Impairments(snr_db=20.0)
            x0 = simulate_free_field(s, 2.0 * u, pos, FS, imp, rng=rng) if env == "free" else simulate_room(s, 2.0 * u, pos, FS, rt60=0.4, imp=imp, rng=rng)
            for bits in (24, 16):
                for lvl in levels:
                    xq = quantize_pcm(x0, bits=bits, rms_dbfs=lvl)
                    if float(np.max(np.abs(xq))) == 0.0:
                        # Tamamen sıfırlanan sinyal: tepe bulunamaz (maksimum/rastgele hata yerine 90° veya FOV ort. sapma)
                        errs[(bits, lvl)].append(angle_between_deg(bf.peak(bf.process(xq))["dir"], u))
                    else:
                        errs[(bits, lvl)].append(angle_between_deg(bf.peak(bf.process(xq))["dir"], u))
    out = []
    for bits in (24, 16):
        for lvl in levels:
            out.append({"geometry": gname, "env": env, "bits": bits, "rms_dbfs": lvl, "error": summarize_errors(errs[(bits, lvl)])})
    return out


def _eval_1b_dc_batch(args):
    gname, pos, band_name, band, rms_list, dc_list, n_per_seed, seeds = args
    bf = make_bf(pos, FS, band, weighting="phat")
    keys = [(rms, dc, False) for rms in rms_list for dc in dc_list] + [(rms, dc, True) for rms in rms_list for dc in dc_list if dc >= 10]
    errs = {k: [] for k in keys}
    for seed in seeds:
        rng = np.random.default_rng(seed + (4000 if band_name == "500-4000" else 0))
        for _ in range(n_per_seed):
            u = rand_dir(rng)
            s = band_noise(FRAME_N, FS, *band, rng)
            x0 = simulate_free_field(s, 2.0 * u, pos, FS, Impairments(snr_db=20.0), rng=rng)
            unit_dc = rng.uniform(-1.0, 1.0, size=pos.shape[0])
            for rms, dc_pct, rm_mean in keys:
                dc = unit_dc * (dc_pct / 100.0) if dc_pct > 0 else None
                xq = quantize_pcm(x0, bits=24, rms_dbfs=rms, dc_offsets_fs=dc)
                if rm_mean:
                    xq = xq - np.mean(xq, axis=-1, keepdims=True)
                errs[(rms, dc_pct, rm_mean)].append(angle_between_deg(bf.peak(bf.process(xq))["dir"], u))
    return [
        {"geometry": gname, "band": band_name, "rms_dbfs": rms, "dc_pct_fs": dc, "remove_mean": rm, "error": summarize_errors(errs[(rms, dc, rm)])}
        for rms, dc, rm in keys
    ]


def _eval_1b_hpf_rumble_batch(args):
    gname, pos, rumbles, hpfs, n_per_seed, seeds = args
    bf = make_bf(pos, FS, BAND_HI, weighting="phat")
    sos_map = {fc: sp_signal.butter(2, fc / (FS / 2.0), btype="highpass", output="sos") for fc in hpfs if fc > 0}
    keys = [(b, rdb, fc) for b in (24, 16) for rdb in rumbles for fc in hpfs]
    errs = {k: [] for k in keys}
    for seed in seeds:
        rng = np.random.default_rng(seed + 8888)
        for _ in range(n_per_seed):
            u = rand_dir(rng)
            s_leak = band_noise(FRAME_N, FS, *BAND_HI, rng)
            x_leak = simulate_room(s_leak, 2.0 * u, pos, FS, rt60=0.4, imp=Impairments(snr_db=20.0), rng=rng)
            u_r = rand_dir(rng, 25, 15)
            s_rumble = band_noise(FRAME_N, FS, 50.0, 300.0, rng)
            xr_unit = simulate_free_field(s_rumble, 2.0 * u_r, pos, FS, Impairments(snr_db=None), rng=rng)
            xr_unit = xr_unit / (np.std(xr_unit) + 1e-12) * np.std(x_leak)
            for rdb in rumbles:
                x = x_leak if rdb is None else (x_leak + xr_unit * (10.0 ** (rdb / 20.0)))
                for bits in (24, 16):
                    xq = quantize_pcm(x, bits=bits, rms_dbfs=-12.0)
                    for fc in hpfs:
                        xf = sp_signal.sosfilt(sos_map[fc], xq, axis=-1).astype(np.float32) if fc > 0 else xq
                        errs[(bits, rdb, fc)].append(angle_between_deg(bf.peak(bf.process(xf))["dir"], u))
    return [
        {"geometry": gname, "bits": b, "rumble_db": rdb, "hpf_hz": fc, "error": summarize_errors(errs[(b, rdb, fc)])}
        for b, rdb, fc in keys
    ]


# ==================================================================== 1(c)
def _eval_1c_fs_frame(args):
    gname, pos, fs, band, frame_ms, nfft, n_per_seed, seeds = args
    N = int(round(fs * frame_ms / 1000.0))
    bf = make_bf(pos, fs=fs, band=band, nfft=nfft, weighting="phat")
    n_blocks = 1 + (N - nfft) // (nfft // 2)
    errs = {20: [], 0: []}
    widths = {20: [], 0: []}
    psls = {20: [], 0: []}
    for seed in seeds:
        rng = np.random.default_rng(seed + fs + frame_ms * 10 + nfft)
        for _ in range(n_per_seed):
            u = rand_dir(rng)
            s = band_noise(N, fs, *band, rng)
            x_clean = simulate_room(s, 2.0 * u, pos, fs, rt60=0.4, imp=Impairments(snr_db=None, gain_mismatch_db=1.0, pos_error_m=0.001), rng=rng)
            w_noise = rng.standard_normal(x_clean.shape)
            sig_p = float(np.mean(x_clean.astype(np.float64) ** 2))
            for snr_db in (20, 0):
                x = (x_clean + w_noise * np.sqrt(sig_p / (10.0 ** (snr_db / 10.0)))).astype(np.float32)
                h = bf.process(x)
                errs[snr_db].append(angle_between_deg(bf.peak(h)["dir"], u))
                sm = spot_metrics(bf, h)
                widths[snr_db].append(sm["eq_diam_3db_deg"])
                psls[snr_db].append(sm["psl_db"])
    return [
        {
            "geometry": gname,
            "fs_hz": fs,
            "band_hz": list(band),
            "frame_ms": frame_ms,
            "refresh_hz": round(1000.0 / frame_ms, 1),
            "nfft": nfft,
            "n_blocks": n_blocks,
            "snr_db": snr_db,
            "error": summarize_errors(errs[snr_db]),
            "spot_diam_med_deg": round(float(np.median(widths[snr_db])), 2),
            "psl_med_db": round(float(np.median(psls[snr_db])), 2),
        }
        for snr_db in (20, 0)
    ]


def main(quick: bool):
    t0 = time.perf_counter()
    geoms = load_geometries()
    n_fast = 3 if quick else 25   # 5 seeds -> 15 (quick) or 125 (full)
    n_room = 2 if quick else 16   # 5 seeds -> 10 (quick) or 80 (full)
    max_workers = min(10, os.cpu_count() or 4)
    print(f"[exp_unmodeled_a_b_c] quick={quick}, workers={max_workers}, n_fast={n_fast*5}, n_room={n_room*5}", flush=True)

    deltas = (0, 5, 20, 40) if quick else (0, 2, 5, 10, 20, 40, 80)
    tasks_gd = [(g, pos, deltas, env, n_fast if env == "free" else n_room, SEEDS) for g, pos in geoms.items() for env in ("free", "room")]

    tasks_hpf = []
    for gname, pos in geoms.items():
        for bname, band in (("3-10kHz", BAND_HI), ("500-4000", BAND_LO)):
            cases = ((0, 0.0), (60, 0.5), (500, 0.3), (1000, 0.3)) if quick else ((0, 0.0), (60, 0.5), (100, 0.3), (500, 0.3), (1000, 0.3), (2000, 0.3))
            for fc0, tol in cases:
                if bname == "500-4000" and fc0 == 2000:
                    continue
                tasks_hpf.append((gname, pos, fc0, tol, bname, band, n_fast, SEEDS))

    tasks_hf = []
    for gname, pos in geoms.items():
        for w in ("phat", "none"):
            for tilt in ((0.0, 3.0) if quick else (0.0, 1.0, 3.0, 6.0)):
                tasks_hf.append((gname, pos, "tilt_db_oct", tilt, w, n_fast, SEEDS))
            for lpf_r in ((12000, 18000), (8000, 16000)):
                tasks_hf.append((gname, pos, "lpf_range", lpf_r, w, n_fast, SEEDS))
            for gdb in ((3.0,) if quick else (1.0, 3.0, 6.0)):
                tasks_hf.append((gname, pos, "gain_db", gdb, w, n_fast, SEEDS))
            tasks_hf.append((gname, pos, "inmp441_composite", 3.0, w, n_fast, SEEDS))

    q_levels = (-20, -60, -85, -95) if quick else (-12, -24, -40, -55, -70, -80, -85, -90, -95)
    tasks_q = [(g, pos, q_levels, env, n_fast if env == "free" else n_room, SEEDS) for g, pos in geoms.items() for env in ("free", "room")]

    dc_list = (0, 5, 10) if quick else (0, 1, 5, 10, 25)
    tasks_dc = [(g, pos, bname, band, (-20, -40), dc_list, n_fast, SEEDS) for g, pos in geoms.items() for bname, band in (("3-10kHz", BAND_HI), ("500-4000", BAND_LO))]

    rumbles = (None, 35) if quick else (None, 20, 35, 50)
    tasks_hpf_r = [(g, pos, rumbles, (0, 100, 500), n_room, SEEDS) for g, pos in geoms.items()]

    fs_configs = [
        (16000, (2000.0, 7500.0), 512),
        (16000, (3000.0, 7500.0), 256),
        (32000, (3000.0, 10000.0), 512),
        (48000, (3000.0, 10000.0), 512),
    ]
    tasks_fs = [(g, pos, fs, band, fms, nfft, n_room, SEEDS) for g, pos in geoms.items() for fs, band, nfft in fs_configs for fms in (50, 100, 200)]

    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        res_gd = [r for grp in ex.map(_eval_1a_group_delay_batch, tasks_gd) for r in grp]
        res_hpf = list(ex.map(_eval_1a_hpf_mismatch, tasks_hpf))
        res_hf = list(ex.map(_eval_1a_hf_mismatch, tasks_hf))
        print(f"  1(a) done ({time.perf_counter()-t0:.1f}s)", flush=True)
        res_q = [r for grp in ex.map(_eval_1b_quant_batch, tasks_q) for r in grp]
        res_dc = [r for grp in ex.map(_eval_1b_dc_batch, tasks_dc) for r in grp]
        res_hpf_r = [r for grp in ex.map(_eval_1b_hpf_rumble_batch, tasks_hpf_r) for r in grp]
        print(f"  1(b) done ({time.perf_counter()-t0:.1f}s)", flush=True)
        res_fs = [r for grp in ex.map(_eval_1c_fs_frame, tasks_fs) for r in grp]
        print(f"  1(c) done ({time.perf_counter()-t0:.1f}s)", flush=True)

    payload = {
        "meta": {"quick": quick, "seeds": SEEDS, "elapsed_s": round(time.perf_counter() - t0, 2)},
        "exp_1a_group_delay": res_gd,
        "exp_1a_hpf_mismatch": res_hpf,
        "exp_1a_hf_mismatch": res_hf,
        "exp_1b_quantization": res_q,
        "exp_1b_dc_offset": res_dc,
        "exp_1b_hpf_rumble": res_hpf_r,
        "exp_1c_fs_frame": res_fs,
    }
    json_path = save_json_log("unmodeled_a_b_c.json", payload)

    lines = [f"exp_unmodeled_a_b_c (quick={quick}, elapsed={payload['meta']['elapsed_s']}s)\n"]
    lines.append("=== 1(a) Grup Gecikmesi Farkı (med / p90 derece) ===")
    for row in res_gd:
        e = row["error"]
        lines.append(f"  {row['geometry']:13s} {row['env']:4s} ±{row['delta_us']:4.0f} µs : med={e['median']:.2f} {e['median_ci95']} p90={e['p90']:.2f}")
    lines.append("\n=== 1(a) HPF Kesim Farkı (med / p90 derece) ===")
    for row in res_hpf:
        e = row["error"]
        lines.append(f"  {row['geometry']:13s} {row['band']:8s} fc={row['fc0_hz']:4.0f}±{int(row['rel_tol']*100):2d}% : med={e['median']:.2f} p90={e['p90']:.2f}")
    lines.append("\n=== 1(a) Yüksek Frekans / Kazanç Farkı ===")
    for row in res_hf:
        e = row["error"]
        lines.append(f"  {row['geometry']:13s} {row['weighting']:4s} {row['mode']:17s} {row['param']:14s} : med={e['median']:.2f} p90={e['p90']:.2f}")
    lines.append("\n=== 1(b) 24-bit vs 16-bit Nicemleme ===")
    for row in res_q:
        e = row["error"]
        lines.append(f"  {row['geometry']:13s} {row['env']:4s} {row['bits']:2d}bit {row['rms_dbfs']:4.0f} dBFS : med={e['median']:.2f} p90={e['p90']:.2f} fail>5°={e['fail_gt5_rate']*100:.1f}%")
    lines.append("\n=== 1(b) DC Ofset ===")
    for row in res_dc:
        e = row["error"]
        lines.append(f"  {row['geometry']:13s} {row['band']:8s} rms={row['rms_dbfs']:3.0f} dc=±{row['dc_pct_fs']:2.0f}% rm_mean={str(row['remove_mean']):5s} : med={e['median']:.2f} p90={e['p90']:.2f}")
    lines.append("\n=== 1(b) Alçak Frekans Uğultu + HPF ===")
    for row in res_hpf_r:
        e = row["error"]
        lines.append(f"  {row['geometry']:13s} {row['bits']:2d}bit rumble={str(row['rumble_db']):4s}dB hpf={row['hpf_hz']:3.0f}Hz : med={e['median']:.2f} p90={e['p90']:.2f} fail>5°={e['fail_gt5_rate']*100:.1f}%")
    lines.append("\n=== 1(c) Örnekleme Hızı ve Kare Uzunluğu ===")
    for row in res_fs:
        e = row["error"]
        lines.append(
            f"  {row['geometry']:13s} fs={row['fs_hz']:5d} {row['band_hz']} frame={row['frame_ms']:3d}ms ({row['refresh_hz']:4.1f}Hz) nfft={row['nfft']} B={row['n_blocks']:2d} SNR={row['snr_db']:2d}dB : "
            f"med={e['median']:.2f} p90={e['p90']:.2f} spot={row['spot_diam_med_deg']:.1f}° psl={row['psl_med_db']:.1f}dB"
        )
    txt_path = LOG_DIR / "unmodeled_a_b_c.txt"
    txt_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved {json_path} and {txt_path}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    main(ap.parse_args().quick)
