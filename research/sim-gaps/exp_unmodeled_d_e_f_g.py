"""Modellenmemiş gerçek dünya etkileri — Bölüm 2:
(d) hareket eden kaynak,
(e) yankı süresi RT60 taraması (0,2–1,0 s),
(f) kamera–dizi paralaksı (analitik + simülasyon doğrulaması + sabit kalibrasyon analizi),
(g) yayılı (diffuse) ve renkli (pembe / fan-havalandırma) arka plan gürültüsü.

Çalıştırma:
    .venv/bin/python research/sim-gaps/exp_unmodeled_d_e_f_g.py [--quick]

Çıktılar:
    research/sim-gaps/logs/unmodeled_d_e_f_g.json
    research/sim-gaps/logs/unmodeled_d_e_f_g.txt
"""
from __future__ import annotations

import argparse
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from common import (
    LOG_DIR,
    GridConfig,
    Impairments,
    angle_between_deg,
    band_noise,
    band_rms,
    bootstrap_ci,
    direction,
    generate_diffuse_noise,
    load_geometries,
    make_bf,
    rand_dir,
    save_json_log,
    shaped_noise,
    simulate_free_field,
    simulate_moving_source,
    simulate_room,
    spot_metrics,
    summarize_errors,
)

FS = 48000
FRAME_N = 4800
BAND = (3000.0, 10000.0)
SEEDS = [11, 22, 33, 44, 55]


# ==================================================================== 1(d) Hareket eden kaynak
def _eval_1d_moving(args):
    gname, pos, omega_dps, frame_ms, n_per_seed, seeds = args
    N = int(round(FS * frame_ms / 1000.0))
    T = N / FS
    bf = make_bf(pos, FS, BAND, weighting="phat")
    os_factor = 8
    dist = 2.0
    errs_mid, errs_end, hwidths, eqdiams, peak_vals = [], [], [], [], []
    for seed in seeds:
        rng = np.random.default_rng(seed + int(omega_dps * 10) + frame_ms * 100)
        for _ in range(n_per_seed):
            az_mid = float(rng.uniform(-10.0, 10.0))
            el_mid = float(rng.uniform(-8.0, 8.0))
            sign = float(rng.choice([-1.0, 1.0]))
            # Aşırı örneklenmiş kaynak sinyali (+20 ms güvenlik payı)
            n_os = int(np.ceil((T + 0.03) * FS * os_factor))
            sig_os = band_noise(n_os, FS * os_factor, *BAND, rng).astype(np.float64)

            def pos_fn(t_arr: np.ndarray) -> np.ndarray:
                az = np.radians(az_mid + sign * omega_dps * (t_arr - T / 2.0))
                el = np.radians(el_mid)
                return dist * np.stack(
                    [np.sin(az) * np.cos(el), np.full_like(az, np.sin(el)), np.cos(az) * np.cos(el)],
                    axis=-1,
                )

            x = simulate_moving_source(sig_os, os_factor, FS, N, pos, pos_fn, snr_db=20.0, rng=rng)
            h = bf.process(x)
            pk_dir = bf.peak(h)["dir"]
            u_mid = direction(az_mid, el_mid)
            u_end = direction(az_mid + sign * omega_dps * (T / 2.0), el_mid)
            errs_mid.append(angle_between_deg(pk_dir, u_mid))
            errs_end.append(angle_between_deg(pk_dir, u_end))
            sm = spot_metrics(bf, h)
            hwidths.append(sm["h_width_deg"])
            eqdiams.append(sm["eq_diam_3db_deg"])
            peak_vals.append(float(h.max()))

    hw_med, hw_lo, hw_hi = bootstrap_ci(hwidths, np.median)
    eq_med, eq_lo, eq_hi = bootstrap_ci(eqdiams, np.median)
    return {
        "geometry": gname,
        "omega_deg_s": omega_dps,
        "linear_speed_m_s_at_2m": round(dist * np.radians(omega_dps), 3),
        "frame_ms": frame_ms,
        "sweep_in_frame_deg": round(omega_dps * T, 2),
        "err_vs_mid": summarize_errors(errs_mid),
        "err_vs_end": summarize_errors(errs_end),
        "h_width_deg_med": round(hw_med, 2),
        "h_width_deg_ci95": [round(hw_lo, 2), round(hw_hi, 2)],
        "eq_diam_deg_med": round(eq_med, 2),
        "eq_diam_deg_ci95": [round(eq_lo, 2), round(eq_hi, 2)],
        "peak_power_med": round(float(np.median(peak_vals)), 5),
    }


# ==================================================================== 1(e) RT60 taraması
def _eval_1e_rt60(args):
    gname, pos, room_name, room_dim, array_center, rt60, n_per_seed, seeds = args
    bf_phat = make_bf(pos, FS, BAND, weighting="phat")
    bf_none = make_bf(pos, FS, BAND, weighting="none")
    errs = {"phat": [], "none": []}
    spots = {"phat": [], "none": []}
    psls = {"phat": [], "none": []}
    for seed in seeds:
        rng = np.random.default_rng(seed + int(rt60 * 1000) + (5000 if room_name != "std_6x5x3" else 0))
        for _ in range(n_per_seed):
            u = rand_dir(rng)
            s = band_noise(FRAME_N, FS, *BAND, rng)
            imp = Impairments(snr_db=20.0, gain_mismatch_db=1.0, pos_error_m=0.001)
            x = simulate_room(s, 2.0 * u, pos, FS, room_dim=room_dim, rt60=rt60, array_center=array_center, imp=imp, rng=rng)
            for w, bf in (("phat", bf_phat), ("none", bf_none)):
                h = bf.process(x)
                errs[w].append(angle_between_deg(bf.peak(h)["dir"], u))
                sm = spot_metrics(bf, h)
                spots[w].append(sm["eq_diam_3db_deg"])
                psls[w].append(sm["psl_db"])
    out = []
    for w in ("phat", "none"):
        out.append({
            "geometry": gname,
            "room": room_name,
            "room_dim_m": list(room_dim),
            "rt60_s": rt60,
            "weighting": w,
            "error": summarize_errors(errs[w]),
            "spot_diam_med_deg": round(float(np.median(spots[w])), 2),
            "psl_med_db": round(float(np.median(psls[w])), 2),
        })
    return out


# ==================================================================== 1(f) Kamera–dizi paralaksı
def _pinhole_uv(u: np.ndarray, grid: GridConfig, img_w: int = 640, img_h: int = 480) -> tuple[float, float]:
    """Birim yön vektörünü pinhole görüntü piksel koordinatına (x_px, y_px) çevirir."""
    tx = u[0] / max(u[2], 1e-9)
    ty = u[1] / max(u[2], 1e-9)
    hx = np.tan(np.radians(grid.hfov_deg) / 2.0)
    hy = np.tan(np.radians(grid.vfov_deg) / 2.0)
    px = (tx / hx + 1.0) * 0.5 * img_w
    py = (1.0 - ty / hy) * 0.5 * img_h
    return float(px), float(py)


def _eval_1f_parallax(geoms: dict[str, np.ndarray], quick: bool) -> dict:
    grid = GridConfig()
    img_w, img_h = 640, 480
    distances = [0.5, 1.0, 2.0, 3.0, 5.0]
    offsets = {
        "up_3cm": np.array([0.0, 0.03, 0.0]),
        "up_5cm": np.array([0.0, 0.05, 0.0]),
        "side_3cm": np.array([0.03, 0.0, 0.0]),
        "side_5cm": np.array([0.05, 0.0, 0.0]),
    }
    n_rand = 12 if quick else 40
    # 1) Analitik tablo (eksen üstü kaynak p = [0, 0, d])
    analytical = []
    for oname, ovec in offsets.items():
        h_m = float(np.linalg.norm(ovec))
        axis = "vertical" if abs(ovec[1]) > 0 else "horizontal"
        fov_axis = grid.vfov_deg if axis == "vertical" else grid.hfov_deg
        px_axis = img_h if axis == "vertical" else img_w
        for d in distances:
            ang_deg = float(np.degrees(np.arctan2(h_m, d)))
            # Eksen üstünde pinhole piksel kayması: Δpx = (h/d) / (2*tan(FOV/2)) * N_px
            px_shift = float((h_m / d) / (2.0 * np.tan(np.radians(fov_axis) / 2.0)) * px_axis)
            fov_pct = float(100.0 * px_shift / px_axis)
            # Sabit d_cal = 2.0 m kalibrasyon sonrası kalan hata: |arctan(h/d) - arctan(h/2.0)|
            resid_cal2m_deg = float(abs(ang_deg - np.degrees(np.arctan2(h_m, 2.0))))
            resid_cal1p5m_deg = float(abs(ang_deg - np.degrees(np.arctan2(h_m, 1.5))))
            analytical.append({
                "offset_name": oname,
                "offset_cm": round(h_m * 100.0, 1),
                "axis": axis,
                "distance_m": d,
                "angle_deg": round(ang_deg, 3),
                "fov_pct_pinhole": round(fov_pct, 2),
                "px_shift_640x480": round(px_shift, 1),
                "resid_after_fixed_2m_cal_deg": round(resid_cal2m_deg, 3),
                "resid_after_fixed_1p5m_cal_deg": round(resid_cal1p5m_deg, 3),
            })

    # 2) Simülasyon doğrulaması (pent10 ve opt_r12_w110, uzak alan + odaklı)
    simulated = []
    for gname, pos in geoms.items():
        bf_ff = make_bf(pos, FS, BAND, weighting="phat", focus_distance=None, grid=grid)
        for oname in ("up_3cm", "up_5cm", "side_5cm"):
            ovec = offsets[oname]
            axis = "vertical" if abs(ovec[1]) > 0 else "horizontal"
            px_axis = img_h if axis == "vertical" else img_w
            for d in distances:
                bf_foc = make_bf(pos, FS, BAND, weighting="phat", focus_distance=d, grid=grid)
                rng = np.random.default_rng(777 + int(d * 100) + abs(hash((gname, oname))) % 1000)
                # Eksen üstü tek nokta doğrulaması
                s0 = band_noise(FRAME_N, FS, *BAND, rng)
                p0 = np.array([0.0, 0.0, d])
                x0 = simulate_free_field(s0, p0, pos, FS, Impairments(snr_db=25.0), rng=rng)
                u_cam0 = (p0 - ovec) / np.linalg.norm(p0 - ovec)
                u_bf0_ff = bf_ff.peak(bf_ff.process(x0))["dir"]
                u_bf0_foc = bf_foc.peak(bf_foc.process(x0))["dir"]
                on_axis_ff_deg = angle_between_deg(u_bf0_ff, u_cam0)
                on_axis_foc_deg = angle_between_deg(u_bf0_foc, u_cam0)

                # Rastgele FOV yönlerinde simülasyon (düşük paralaks + sabit 2 m kalibrasyon)
                errs_ff, errs_foc, errs_cal2m, px_errs_ff = [], [], [], []
                for _ in range(n_rand):
                    u_true = rand_dir(rng, 22.0, 15.0)
                    p_src = d * u_true
                    u_cam = (p_src - ovec) / np.linalg.norm(p_src - ovec)
                    s = band_noise(FRAME_N, FS, *BAND, rng)
                    x = simulate_free_field(s, p_src, pos, FS, Impairments(snr_db=25.0), rng=rng)
                    u_est_ff = bf_ff.peak(bf_ff.process(x))["dir"]
                    u_est_foc = bf_foc.peak(bf_foc.process(x))["dir"]
                    errs_ff.append(angle_between_deg(u_est_ff, u_cam))
                    errs_foc.append(angle_between_deg(u_est_foc, u_cam))
                    # Sabit d_cal=2.0 m düzeltmesi: p_est_cam = 2.0*u_est_ff - ovec
                    u_cal = (2.0 * u_est_ff - ovec)
                    u_cal /= np.linalg.norm(u_cal)
                    errs_cal2m.append(angle_between_deg(u_cal, u_cam))
                    px1 = _pinhole_uv(u_est_ff, grid, img_w, img_h)
                    px2 = _pinhole_uv(u_cam, grid, img_w, img_h)
                    px_errs_ff.append(float(np.hypot(px1[0] - px2[0], px1[1] - px2[1])))

                simulated.append({
                    "geometry": gname,
                    "offset_name": oname,
                    "distance_m": d,
                    "on_axis_ff_deg": round(on_axis_ff_deg, 3),
                    "on_axis_foc_deg": round(on_axis_foc_deg, 3),
                    "fov_ff_err": summarize_errors(errs_ff, n_boot=2000),
                    "fov_foc_err": summarize_errors(errs_foc, n_boot=2000),
                    "fov_after_fixed_2m_cal_err": summarize_errors(errs_cal2m, n_boot=2000),
                    "fov_px_err_med_640x480": round(float(np.median(px_errs_ff)), 1),
                    "fov_pct_med": round(100.0 * float(np.median(px_errs_ff)) / px_axis, 2),
                })

    return {"analytical": analytical, "simulated": simulated}


# ==================================================================== 1(g) Yayılı & renkli gürültü
def _eval_1g_noise(args):
    gname, pos, noise_type, snr_mode, snr_list, n_per_seed, seeds = args
    bf_phat = make_bf(pos, FS, BAND, weighting="phat")
    bf_none = make_bf(pos, FS, BAND, weighting="none")
    errs = {(snr, w): [] for snr in snr_list for w in ("phat", "none")}
    bb_snrs = {snr: [] for snr in snr_list}
    ib_snrs = {snr: [] for snr in snr_list}
    M = pos.shape[0]

    for seed in seeds:
        rng = np.random.default_rng(seed + abs(hash((gname, noise_type, snr_mode))) % 100000)
        for _ in range(n_per_seed):
            u = rand_dir(rng)
            s = band_noise(FRAME_N, FS, *BAND, rng)
            x_sig = simulate_room(
                s, 2.0 * u, pos, FS, rt60=0.4,
                imp=Impairments(snr_db=None, gain_mismatch_db=1.0, pos_error_m=0.001),
                rng=rng,
            )
            # Ham arka plan gürültüsü üret
            if noise_type == "white_sensor":
                n_raw = rng.standard_normal((M, FRAME_N)).astype(np.float32)
            elif noise_type == "uncorr_pink":
                n_raw = np.stack([shaped_noise(FRAME_N, FS, "pink", rng) for _ in range(M)], axis=0)
            elif noise_type == "uncorr_fan":
                n_raw = np.stack([shaped_noise(FRAME_N, FS, "fan", rng) for _ in range(M)], axis=0)
            elif noise_type == "diffuse_white":
                n_raw = generate_diffuse_noise(pos, FRAME_N, FS, "white", rng, n_waves=64)
            elif noise_type == "diffuse_pink":
                n_raw = generate_diffuse_noise(pos, FRAME_N, FS, "pink", rng, n_waves=64)
            elif noise_type == "diffuse_fan":
                n_raw = generate_diffuse_noise(pos, FRAME_N, FS, "fan", rng, n_waves=64)
            else:
                raise ValueError(noise_type)

            sig_ib = band_rms(x_sig, FS, *BAND)
            sig_bb = float(np.sqrt(np.mean(x_sig.astype(np.float64) ** 2)))
            noi_ib = band_rms(n_raw, FS, *BAND)
            noi_bb = float(np.sqrt(np.mean(n_raw.astype(np.float64) ** 2)))

            for snr_db in snr_list:
                if snr_mode == "inband_3_10k":
                    scale = (sig_ib / (noi_ib + 1e-15)) * (10.0 ** (-snr_db / 20.0))
                else:
                    scale = (sig_bb / (noi_bb + 1e-15)) * (10.0 ** (-snr_db / 20.0))
                n_scaled = n_raw * float(scale)
                bb_snrs[snr_db].append(float(20.0 * np.log10((sig_bb + 1e-15) / (noi_bb * scale + 1e-15))))
                ib_snrs[snr_db].append(float(20.0 * np.log10((sig_ib + 1e-15) / (noi_ib * scale + 1e-15))))
                x_mix = (x_sig + n_scaled).astype(np.float32)
                for w, bf in (("phat", bf_phat), ("none", bf_none)):
                    errs[(snr_db, w)].append(angle_between_deg(bf.peak(bf.process(x_mix))["dir"], u))

    rows = []
    for snr_db in snr_list:
        for w in ("phat", "none"):
            rows.append({
                "geometry": gname,
                "noise_type": noise_type,
                "snr_mode": snr_mode,
                "target_snr_db": snr_db,
                "actual_inband_snr_db": round(float(np.mean(ib_snrs[snr_db])), 1),
                "actual_broadband_snr_db": round(float(np.mean(bb_snrs[snr_db])), 1),
                "weighting": w,
                "error": summarize_errors(errs[(snr_db, w)]),
            })
    return rows


def main(quick: bool):
    t0 = time.perf_counter()
    geoms = load_geometries()
    n_mov = 3 if quick else 20      # 5*20 = 100
    n_rt = 2 if quick else 16       # 5*16 = 80
    n_noi = 2 if quick else 16      # 5*16 = 80
    max_workers = min(10, os.cpu_count() or 4)
    print(f"[exp_unmodeled_d_e_f_g] quick={quick}, workers={max_workers}", flush=True)

    # 1(d)
    tasks_1d = []
    omegas = (0, 30, 90, 180) if quick else (0, 15, 30, 60, 120, 180)
    frames = (50, 100) if quick else (50, 100, 200)
    for gname, pos in geoms.items():
        for fms in frames:
            for om in omegas:
                tasks_1d.append((gname, pos, om, fms, n_mov, SEEDS))

    # 1(e)
    tasks_1e = []
    rt60s = (0.2, 0.4, 0.6, 0.8, 1.0)
    for gname, pos in geoms.items():
        for rt in rt60s:
            tasks_1e.append((gname, pos, "std_6x5x3", (6.0, 5.0, 3.0), (3.0, 1.0, 1.2), rt, n_rt, SEEDS))
        # Daha büyük atölye/hol karşılaştırması
        for rt in ((0.6, 1.0) if quick else (0.4, 0.8, 1.0)):
            tasks_1e.append((gname, pos, "hall_12x10x5", (12.0, 10.0, 5.0), (6.0, 2.0, 1.5), rt, max(3, n_rt // 2), SEEDS))

    # 1(g)
    tasks_1g = []
    snrs_ib = (20, 0, -5, -10) if quick else (20, 10, 5, 0, -5, -10)
    noise_types = ("white_sensor", "diffuse_white", "uncorr_pink", "diffuse_pink", "diffuse_fan")
    for gname, pos in geoms.items():
        for nt in noise_types:
            tasks_1g.append((gname, pos, nt, "inband_3_10k", snrs_ib, n_noi, SEEDS))
        # Geniş bant SNR referansı (pembe ve fan gürültüsü için)
        for nt in ("diffuse_pink", "diffuse_fan"):
            tasks_1g.append((gname, pos, nt, "broadband", (0, -10, -20), n_noi, SEEDS))

    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        res_1d = list(ex.map(_eval_1d_moving, tasks_1d))
        print(f"  1(d) moving source done ({time.perf_counter()-t0:.1f}s)", flush=True)
        res_1e_nested = list(ex.map(_eval_1e_rt60, tasks_1e))
        res_1e = [row for grp in res_1e_nested for row in grp]
        print(f"  1(e) RT60 sweep done ({time.perf_counter()-t0:.1f}s)", flush=True)
        res_1g_nested = list(ex.map(_eval_1g_noise, tasks_1g))
        res_1g = [row for grp in res_1g_nested for row in grp]
        print(f"  1(g) diffuse/colored noise done ({time.perf_counter()-t0:.1f}s)", flush=True)

    res_1f = _eval_1f_parallax(geoms, quick=quick)
    print(f"  1(f) camera parallax done ({time.perf_counter()-t0:.1f}s)", flush=True)

    payload = {
        "meta": {"quick": quick, "seeds": SEEDS, "elapsed_s": round(time.perf_counter() - t0, 2)},
        "exp_1d_moving": res_1d,
        "exp_1e_rt60": res_1e,
        "exp_1f_parallax": res_1f,
        "exp_1g_noise": res_1g,
    }
    json_path = save_json_log("unmodeled_d_e_f_g.json", payload)

    lines = [f"exp_unmodeled_d_e_f_g (quick={quick}, elapsed={payload['meta']['elapsed_s']}s)\n"]
    lines.append("=== 1(d) Hareket Eden Kaynak ===")
    for r in res_1d:
        em, ee = r["err_vs_mid"], r["err_vs_end"]
        lines.append(
            f"  {r['geometry']:13s} frame={r['frame_ms']:3d}ms w={r['omega_deg_s']:3.0f}°/s ({r['linear_speed_m_s_at_2m']:.2f}m/s, tarama={r['sweep_in_frame_deg']:4.1f}°): "
            f"orta_hata={em['median']:.2f}/{em['p90']:.2f}° son_hata={ee['median']:.2f}° hW={r['h_width_deg_med']:.1f}°"
        )
    lines.append("\n=== 1(e) Yankı Süresi RT60 Taraması ===")
    for r in res_1e:
        e = r["error"]
        lines.append(
            f"  {r['geometry']:13s} {r['room']:12s} RT60={r['rt60_s']:.1f}s {r['weighting']:4s}: "
            f"med={e['median']:.2f} {e['median_ci95']} p90={e['p90']:.2f} fail>5°={e['fail_gt5_rate']*100:.1f}% spot={r['spot_diam_med_deg']:.1f}° psl={r['psl_med_db']:.1f}dB"
        )
    lines.append("\n=== 1(f) Kamera–Dizi Paralaksı (Analitik) ===")
    for r in res_1f["analytical"]:
        lines.append(
            f"  {r['offset_name']:8s} d={r['distance_m']:.1f}m: açı={r['angle_deg']:.2f}° FOV={r['fov_pct_pinhole']:.1f}% px={r['px_shift_640x480']:.1f} "
            f"(2m kalib. sonrası={r['resid_after_fixed_2m_cal_deg']:.2f}°)"
        )
    lines.append("\n=== 1(f) Kamera–Dizi Paralaksı (Simülasyon) ===")
    for r in res_1f["simulated"]:
        ef = r["fov_ff_err"]
        ec = r["fov_after_fixed_2m_cal_err"]
        lines.append(
            f"  {r['geometry']:13s} {r['offset_name']:8s} d={r['distance_m']:.1f}m: on_axis_ff={r['on_axis_ff_deg']:.2f}° on_axis_foc={r['on_axis_foc_deg']:.2f}° "
            f"fov_med={ef['median']:.2f}° (kal2m={ec['median']:.2f}°) px={r['fov_px_err_med_640x480']:.1f}"
        )
    lines.append("\n=== 1(g) Yayılı ve Renkli Gürültü ===")
    for r in res_1g:
        e = r["error"]
        lines.append(
            f"  {r['geometry']:13s} {r['noise_type']:13s} {r['snr_mode']:12s} tgt={r['target_snr_db']:3.0f}dB (ib={r['actual_inband_snr_db']:5.1f} bb={r['actual_broadband_snr_db']:5.1f}) {r['weighting']:4s}: "
            f"med={e['median']:.2f} p90={e['p90']:.2f} fail>5°={e['fail_gt5_rate']*100:.1f}%"
        )
    txt_path = LOG_DIR / "unmodeled_d_e_f_g.txt"
    txt_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved {json_path} and {txt_path}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    main(ap.parse_args().quick)
