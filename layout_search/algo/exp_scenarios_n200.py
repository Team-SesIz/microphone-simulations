"""Kompakt dizilerde (R=6, 7, 8 cm + dualring7_center vs pent10) N=200 eşleştirilmiş oda deneyleri.

Senaryolar (`SceneSuite(n_trials=200, seed=2026)`, 6×5×3 m, RT60=0,4 s):
    - S1: Tek kaynak SNR 20 dB (doğruluk + yön yanlılığı / bias)
    - S2: Tek kaynak SNR 0 dB (düşük SNR dayanıklılığı)
    - S3: İki yakın kaynak 3B 12–20°, ikinci kaynak -6 dB (Wilson %95 GA + zayıf kaynak/hayalet lob analizi)
    - S4: FOV dışı güçlü bozucu (45–70°) + FOV içi -6 dB zayıf kaynak (Wilson %95 GA)
    - S5: 0,6 m yakın alan (uzak alan vs 0,6 m odaklı)

Bantlar:
    - band_3_10: 3–10 kHz @ 48 kHz (nfft=512)
    - band_3_14: 3–14 kHz @ 32 kHz (nfft=512)

Çıktılar:
    layout_search/algo/logs/scenarios_n200.json
    layout_search/algo/logs/scenarios_n200.txt

Kullanım:
    .venv/bin/python layout_search/algo/exp_scenarios_n200.py [--quick]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam.beamformer import angle_between_deg  # noqa: E402
from layout_search.algo.algorithms import (  # noqa: E402
    AdvancedBeamformer,
    build_test_geometries,
)
from layout_search.harness import HarnessBeamformerConfig, SceneSuite  # noqa: E402
from layout_search.harness.psf import PRIMARY_GRID, STANDARD_BAND_SPECS  # noqa: E402
from layout_search.harness.scenarios import (  # noqa: E402
    _add_noise_and_gain,
    _match_two_peaks,
    _simulate_room_raw,
    bootstrap_ci,
    summarize_errors,
    wilson_ci,
)

ALGO_DIR = Path(__file__).resolve().parent
LOG_DIR = ALGO_DIR / "logs"

# Tüm geometri ve bantlarda değerlendirilecek algoritma listesi
ALGO_SPECS: list[tuple[str, str, dict]] = [
    ("das", "das", {}),
    ("fb_nu2", "fb", {"nu": 2.0, "mode": "per_bin"}),
    ("fb_nu3", "fb", {"nu": 3.0, "mode": "per_bin"}),
    ("fb_nu4", "fb", {"nu": 4.0, "mode": "per_bin"}),
    ("fb_nu6", "fb", {"nu": 6.0, "mode": "per_bin"}),
    ("fb_nu8", "fb", {"nu": 8.0, "mode": "per_bin"}),
    ("fb_nu4_fast", "fb", {"nu": 4.0, "mode": "fast_csm"}),
    ("fb_nu4_post", "fb", {"nu": 4.0, "mode": "post_map"}),
    ("fb_nu4_dl01", "fb", {"nu": 4.0, "mode": "per_bin", "diag_load": 0.1}),
    ("csc_p05_k5", "clean_sc", {"phi": 0.5, "max_iter": 5, "mode": "broadband"}),
    ("csc_p05_k10", "clean_sc", {"phi": 0.5, "max_iter": 10, "mode": "broadband"}),
    ("csc_p08_k5", "clean_sc", {"phi": 0.8, "max_iter": 5, "mode": "broadband"}),
    ("csc_p08_k10", "clean_sc", {"phi": 0.8, "max_iter": 10, "mode": "broadband"}),
    ("csc_p08_k5_ext", "clean_sc", {"phi": 0.8, "max_iter": 5, "mode": "broadband", "extended_fov": True}),
    ("dl_das_05", "dl_das", {"delta": 0.5}),
    ("mvdr_d001", "dl_mvdr", {"delta": 0.01, "mode": "per_bin"}),
    ("mvdr_d01", "dl_mvdr", {"delta": 0.1, "mode": "per_bin"}),
    ("mvdr_d05", "dl_mvdr", {"delta": 0.5, "mode": "per_bin"}),
    ("mvdr_d10", "dl_mvdr", {"delta": 1.0, "mode": "per_bin"}),
    ("mvdr_d01_fast", "dl_mvdr", {"delta": 0.1, "mode": "fast_csm"}),
    ("mvdr_d05_fast", "dl_mvdr", {"delta": 0.5, "mode": "fast_csm"}),
]

# S5 yakın alan için temsili alt küme (hız + tam kapsam)
S5_ALGO_KEYS = {
    "das", "fb_nu2", "fb_nu4", "fb_nu8", "fb_nu4_fast",
    "csc_p05_k5", "csc_p08_k5", "csc_p08_k10",
    "dl_das_05", "mvdr_d001", "mvdr_d01", "mvdr_d05", "mvdr_d10", "mvdr_d01_fast",
}

_NON_EIGEN_SPECS: list[tuple[str, str, dict]] = [
    ("das", "das", {}),
    ("fb_nu4_fast", "fb", {"nu": 4.0, "mode": "fast_csm"}),
    ("fb_nu4_post", "fb", {"nu": 4.0, "mode": "post_map"}),
    ("csc_p05_k5", "clean_sc", {"phi": 0.5, "max_iter": 5, "mode": "broadband"}),
    ("csc_p05_k10", "clean_sc", {"phi": 0.5, "max_iter": 10, "mode": "broadband"}),
    ("csc_p08_k5", "clean_sc", {"phi": 0.8, "max_iter": 5, "mode": "broadband"}),
    ("csc_p08_k10", "clean_sc", {"phi": 0.8, "max_iter": 10, "mode": "broadband"}),
    ("csc_p08_k5_ext", "clean_sc", {"phi": 0.8, "max_iter": 5, "mode": "broadband", "extended_fov": True}),
    ("dl_das_05", "dl_das", {"delta": 0.5}),
    ("mvdr_d01_fast", "dl_mvdr", {"delta": 0.1, "mode": "fast_csm"}),
    ("mvdr_d05_fast", "dl_mvdr", {"delta": 0.5, "mode": "fast_csm"}),
]


def _eval_all_maps(abf: AdvancedBeamformer, R: np.ndarray, subset: set[str] | None = None) -> dict[str, np.ndarray]:
    """Tek `eigh + matmul` ile tüm özdeğer ailesini, ardından kalan yöntemleri üretir."""
    maps = abf.eval_eigen_family(R)
    for key, algo, kw in _NON_EIGEN_SPECS:
        if subset is not None and key not in subset:
            continue
        maps[key] = abf.process_csm(R, algo, **kw)
    if subset is not None:
        return {k: v for k, v in maps.items() if k in subset}
    return maps


def _u_to_az_el(u: np.ndarray) -> tuple[float, float]:
    az = float(np.degrees(np.arctan2(u[0], u[2])))
    el = float(np.degrees(np.arcsin(np.clip(u[1], -1.0, 1.0))))
    return az, el


def _eval_one_geom_band(args: tuple) -> tuple[str, str, dict]:
    """Tek bir (geometri, bant) çifti için tüm senaryoları eşleştirilmiş olarak çalıştırır."""
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    gname, pos_m, bname, f_lo, f_hi, fs, nfft, n_trials, seed = args
    t0 = time.perf_counter()

    suite = SceneSuite(n_trials=n_trials, fs=fs, band=(f_lo, f_hi), seed=seed)
    pos = np.asarray(pos_m, dtype=np.float64)

    cfg_far = HarnessBeamformerConfig(
        mic_pos=pos, fs=fs, nfft=nfft, f_lo=f_lo, f_hi=f_hi,
        weighting="stft_phat", remove_diag=False, focus_distance=None, grid=PRIMARY_GRID,
    )
    cfg_near = HarnessBeamformerConfig(
        mic_pos=pos, fs=fs, nfft=nfft, f_lo=f_lo, f_hi=f_hi,
        weighting="stft_phat", remove_diag=False, focus_distance=0.6, grid=PRIMARY_GRID,
    )
    abf = AdvancedBeamformer(cfg_far)
    abf_near = AdvancedBeamformer(cfg_near)

    algo_keys = [k for k, _, _ in ALGO_SPECS]
    s5_specs = [s for s in ALGO_SPECS if s[0] in S5_ALGO_KEYS]

    # Toplayıcılar
    s1_err = {k: [] for k in algo_keys}
    s1_az_bias = {k: [] for k in algo_keys}
    s1_el_bias = {k: [] for k in algo_keys}
    s1_rad_bias = {k: [] for k in algo_keys}
    s2_err = {k: [] for k in algo_keys}

    s3_hit = {k: [] for k in algo_keys}
    s3_max_err = {k: [] for k in algo_keys}
    s3_two_pks = {k: [] for k in algo_keys}
    s3_strong_hit = {k: [] for k in algo_keys}
    s3_weak_hit = {k: [] for k in algo_keys}
    s3_ghost = {k: [] for k in algo_keys}

    s4_hit = {k: [] for k in algo_keys}
    s4_top2_hit = {k: [] for k in algo_keys}
    s4_err = {k: [] for k in algo_keys}

    s5_far = {k: [] for k, _, _ in s5_specs}
    s5_foc = {k: [] for k, _, _ in s5_specs}

    # --- S1 (SNR 20 dB) ve S2 (SNR 0 dB) ---
    for u, sig, sc_seed in zip(suite.s1_dirs, suite.s1_sigs, suite.s1_seeds):
        rng = np.random.default_rng(sc_seed)
        d = rng.standard_normal(pos.shape)
        d[:, 2] = 0.0
        true_pos = pos + (0.001 / np.sqrt(2.0)) * d

        x_raw = _simulate_room_raw(
            sig, 2.0 * u, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        x1 = _add_noise_and_gain(x_raw, 20.0, 1.0, np.random.default_rng(sc_seed + 1))
        x2 = _add_noise_and_gain(x_raw, 0.0, 1.0, np.random.default_rng(sc_seed + 2))
        R1 = abf.compute_csm(x1, "stft_phat")
        R2 = abf.compute_csm(x2, "stft_phat")
        true_az, true_el = _u_to_az_el(u)

        maps1 = _eval_all_maps(abf, R1)
        maps2 = _eval_all_maps(abf, R2)
        for key in algo_keys:
            pk1 = abf.peak(maps1[key])
            s1_err[key].append(float(angle_between_deg(pk1["dir"], u)))
            s1_az_bias[key].append(pk1["az_deg"] - true_az)
            s1_el_bias[key].append(pk1["el_deg"] - true_el)
            s1_rad_bias[key].append(np.hypot(pk1["az_deg"], pk1["el_deg"]) - np.hypot(true_az, true_el))

            pk2 = abf.peak(maps2[key])
            s2_err[key].append(float(angle_between_deg(pk2["dir"], u)))

    # --- S3: İki yakın kaynak (3B 12–20°, ikinci kaynak -6 dB) ---
    for u1, u2, sig1, sig2, _sep, sc_seed in suite.s3_3d:
        rng = np.random.default_rng(sc_seed)
        d = rng.standard_normal(pos.shape)
        d[:, 2] = 0.0
        true_pos = pos + (0.001 / np.sqrt(2.0)) * d

        x1 = _simulate_room_raw(sig1, 2.0 * u1, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        x2 = _simulate_room_raw(sig2, 2.5 * u2, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        x = _add_noise_and_gain(x1 + np.float32(0.5) * x2, 20.0, 1.0, np.random.default_rng(sc_seed + 11))
        R = abf.compute_csm(x, "stft_phat")

        maps3 = _eval_all_maps(abf, R)
        for key in algo_keys:
            hm = maps3[key]
            pks = abf.top_peaks(hm, k=2, min_sep_deg=6.0)
            hit, max_err = _match_two_peaks(pks, u1, u2, thresh_deg=5.0)
            s3_hit[key].append(hit)
            if np.isfinite(max_err):
                s3_max_err[key].append(max_err)
            has2 = len(pks) >= 2
            s3_two_pks[key].append(has2)
            # Güçlü (u1) ve zayıf (u2) kaynaklardan hangileri ilk-2 tepede yakalandı?
            u1_ok = any(angle_between_deg(p["dir"], u1) < 5.0 for p in pks)
            u2_ok = any(angle_between_deg(p["dir"], u2) < 5.0 for p in pks)
            s3_strong_hit[key].append(u1_ok)
            s3_weak_hit[key].append(u2_ok)
            # Hayalet lob: 2 tepe bulundu ama u2 yakalanamadı (2. tepe yanlış yerde)
            s3_ghost[key].append(bool(has2 and u1_ok and not u2_ok))

    # --- S4: FOV dışı güçlü (45–70°) + FOV içi -6 dB zayıf ---
    for u_out, u_in, sig_out, sig_in, sc_seed in suite.s4:
        rng = np.random.default_rng(sc_seed)
        d = rng.standard_normal(pos.shape)
        d[:, 2] = 0.0
        true_pos = pos + (0.001 / np.sqrt(2.0)) * d

        xo = _simulate_room_raw(sig_out, 2.0 * u_out, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        xi = _simulate_room_raw(sig_in, 2.0 * u_in, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        x = _add_noise_and_gain(xo + np.float32(0.5) * xi, 20.0, 1.0, np.random.default_rng(sc_seed + 17))
        R = abf.compute_csm(x, "stft_phat")

        maps4 = _eval_all_maps(abf, R)
        for key in algo_keys:
            hm = maps4[key]
            err = float(angle_between_deg(abf.peak(hm)["dir"], u_in))
            s4_err[key].append(err)
            s4_hit[key].append(bool(err < 5.0))
            pks = abf.top_peaks(hm, k=2, min_sep_deg=6.0)
            s4_top2_hit[key].append(any(angle_between_deg(p["dir"], u_in) < 5.0 for p in pks))

    # --- S5: 0,6 m yakın alan ---
    for u, sig, sc_seed in zip(suite.s5_dirs, suite.s5_sigs, suite.s5_seeds):
        rng = np.random.default_rng(sc_seed)
        d = rng.standard_normal(pos.shape)
        d[:, 2] = 0.0
        true_pos = pos + (0.001 / np.sqrt(2.0)) * d

        x_raw = _simulate_room_raw(
            sig, 0.6 * u, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        x = _add_noise_and_gain(x_raw, 20.0, 1.0, np.random.default_rng(sc_seed + 23))
        R = abf.compute_csm(x, "stft_phat")
        maps5_far = _eval_all_maps(abf, R, subset=S5_ALGO_KEYS)
        maps5_foc = _eval_all_maps(abf_near, R, subset=S5_ALGO_KEYS)
        for key, _, _ in s5_specs:
            s5_far[key].append(float(angle_between_deg(abf.peak(maps5_far[key])["dir"], u)))
            s5_foc[key].append(float(angle_between_deg(abf_near.peak(maps5_foc[key])["dir"], u)))

    # Özetleme
    algos_out: dict = {}
    for key in algo_keys:
        k3 = int(sum(s3_hit[key]))
        r3, lo3, hi3 = wilson_ci(k3, n_trials)
        k4 = int(sum(s4_hit[key]))
        r4, lo4, hi4 = wilson_ci(k4, n_trials)
        k4_t2 = int(sum(s4_top2_hit[key]))
        r4_t2, lo4_t2, hi4_t2 = wilson_ci(k4_t2, n_trials)

        az_b, az_lo, az_hi = bootstrap_ci(s1_az_bias[key], np.mean, n_boot=1000, seed=2026)
        el_b, el_lo, el_hi = bootstrap_ci(s1_el_bias[key], np.mean, n_boot=1000, seed=2027)
        rad_b, rad_lo, rad_hi = bootstrap_ci(s1_rad_bias[key], np.mean, n_boot=1000, seed=2028)

        entry = {
            "S1_snr20": {
                **summarize_errors(s1_err[key], n_boot=1000),
                "bias_az_deg": round(az_b, 4),
                "bias_az_ci95_deg": [round(az_lo, 4), round(az_hi, 4)],
                "bias_el_deg": round(el_b, 4),
                "bias_el_ci95_deg": [round(el_lo, 4), round(el_hi, 4)],
                "bias_radial_deg": round(rad_b, 4),
                "bias_radial_ci95_deg": [round(rad_lo, 4), round(rad_hi, 4)],
            },
            "S2_snr0": summarize_errors(s2_err[key], n_boot=1000),
            "S3_two_src_3d": {
                "k": k3,
                "n": n_trials,
                "hit_rate": round(r3, 4),
                "wilson_ci95": [round(lo3, 4), round(hi3, 4)],
                "found_2_peaks_rate": round(float(np.mean(s3_two_pks[key])), 4),
                "strong_src_hit_rate": round(float(np.mean(s3_strong_hit[key])), 4),
                "weak_src_hit_rate": round(float(np.mean(s3_weak_hit[key])), 4),
                "ghost_lobe_rate": round(float(np.mean(s3_ghost[key])), 4),
                "matched_pair_max_err": summarize_errors(s3_max_err[key], n_boot=1000) if s3_max_err[key] else None,
            },
            "S4_out_of_fov": {
                "k": k4,
                "n": n_trials,
                "hit_rate": round(r4, 4),
                "wilson_ci95": [round(lo4, 4), round(hi4, 4)],
                "top2_hit_rate": round(r4_t2, 4),
                "top2_wilson_ci95": [round(lo4_t2, 4), round(hi4_t2, 4)],
                "error": summarize_errors(s4_err[key], n_boot=1000),
            },
        }
        if key in S5_ALGO_KEYS:
            entry["S5_near_0p6m"] = {
                "far_field": summarize_errors(s5_far[key], n_boot=1000),
                "focused_0p6m": summarize_errors(s5_foc[key], n_boot=1000),
            }
        algos_out[key] = entry

    return bname, gname, {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "n_trials": n_trials,
        "algos": algos_out,
    }


def format_summary(payload: dict) -> str:
    lines: list[str] = []
    n = payload["meta"]["n_trials"]
    lines.append(f"=== N={n} EŞLEŞTİRİLMİŞ ODA SENARYOLARI ÖZETİ (RT60=0,4 s, STFT-PHAT, remove_diag=False) ===")
    for bname, bdata in payload["bands"].items():
        lines.append(f"\n================ {bname} ================")
        ref_s3 = bdata["pent10_perfboard"]["algos"]["das"]["S3_two_src_3d"]
        ref_s4 = bdata["pent10_perfboard"]["algos"]["das"]["S4_out_of_fov"]
        ref_s1 = bdata["pent10_perfboard"]["algos"]["das"]["S1_snr20"]
        ref_s2 = bdata["pent10_perfboard"]["algos"]["das"]["S2_snr0"]
        lines.append(
            f"REFERANS (pent10_perfboard + STFT-PHAT DAS): "
            f"S1={ref_s1['median_deg']:.2f}° (p90 {ref_s1['p90_deg']:.2f}°), "
            f"S2={ref_s2['median_deg']:.2f}° (>5° {ref_s2['fail_gt5_rate']*100:.1f}%), "
            f"S3={ref_s3['hit_rate']*100:.1f}% [{ref_s3['wilson_ci95'][0]*100:.1f}–{ref_s3['wilson_ci95'][1]*100:.1f}%], "
            f"S4={ref_s4['hit_rate']*100:.1f}% [{ref_s4['wilson_ci95'][0]*100:.1f}–{ref_s4['wilson_ci95'][1]*100:.1f}%]"
        )
        for gname in ("pent10_perfboard", "pent8_perfboard", "pent7_perfboard", "pent6_perfboard", "dualring7_center"):
            lines.append(f"\n--- {gname} ---")
            lines.append(
                f"{'Algoritma':15s} | {'S1 med(p90)':>12s} {'BiasR':>6s} | {'S2 med(>5%)':>12s} | "
                f"{'S3 % [Wilson95]':>19s} {'Zayıf':>5s} {'Hayal':>5s} | "
                f"{'S4 % [Wilson95]':>19s} {'Top2':>5s}"
            )
            lines.append("-" * 116)
            for key, _, _ in ALGO_SPECS:
                a = bdata[gname]["algos"][key]
                s1 = a["S1_snr20"]
                s2 = a["S2_snr0"]
                s3 = a["S3_two_src_3d"]
                s4 = a["S4_out_of_fov"]
                lines.append(
                    f"{key:15s} | {s1['median_deg']:5.2f}({s1['p90_deg']:5.2f}) {s1['bias_radial_deg']:+6.2f} | "
                    f"{s2['median_deg']:5.2f}({s2['fail_gt5_rate']*100:4.1f}%) | "
                    f"{s3['hit_rate']*100:5.1f}% [{s3['wilson_ci95'][0]*100:4.1f}-{s3['wilson_ci95'][1]*100:4.1f}] "
                    f"{s3['weak_src_hit_rate']*100:4.1f}% {s3['ghost_lobe_rate']*100:4.1f}% | "
                    f"{s4['hit_rate']*100:5.1f}% [{s4['wilson_ci95'][0]*100:4.1f}-{s4['wilson_ci95'][1]*100:4.1f}] "
                    f"{s4['top2_hit_rate']*100:4.1f}%"
                )
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="Hızlı doğrulama modu (N=24)")
    ap.add_argument("--n-trials", type=int, default=200)
    ap.add_argument("--workers", type=int, default=5)
    args = ap.parse_args()

    n_trials = 24 if args.quick else args.n_trials
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()

    geoms = build_test_geometries()
    tasks = []
    for bname, (f_lo, f_hi, fs, nfft) in STANDARD_BAND_SPECS.items():
        for gname, g in geoms.items():
            tasks.append((gname, g["mics_m"], bname, f_lo, f_hi, fs, nfft, n_trials, 2026))

    bands_out: dict = {b: {} for b in STANDARD_BAND_SPECS}
    n_workers = max(1, min(args.workers, len(tasks)))
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for bname, gname, res in ex.map(_eval_one_geom_band, tasks):
            bands_out[bname][gname] = res
            print(f"  [bitti] {bname} / {gname} ({res['elapsed_s']} s)", flush=True)

    payload = {
        "meta": {
            "quick": args.quick,
            "n_trials": n_trials,
            "seed": 2026,
            "elapsed_s": round(time.perf_counter() - t0, 2),
            "geometries": {
                k: {
                    "label": v["label"],
                    "r_max_m": v["r_max_m"],
                    "camera_mode": v["camera_mode"],
                    "holes": v["holes"].tolist(),
                    "r_max_actual_mm": v["constraints"]["board"]["r_max_actual_mm"],
                    "min_spacing_mm": v["constraints"]["board"]["min_spacing_actual_mm"],
                }
                for k, v in geoms.items()
            },
        },
        "bands": bands_out,
    }
    txt = format_summary(payload)
    suffix = "_quick" if args.quick else ""
    (LOG_DIR / f"scenarios_n200{suffix}.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    (LOG_DIR / f"scenarios_n200{suffix}.txt").write_text(txt, encoding="utf-8")
    print(txt)
    print(f"Toplam süre: {payload['meta']['elapsed_s']} s")


if __name__ == "__main__":
    main()
