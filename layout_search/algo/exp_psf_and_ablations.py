"""Gürültüsüz PSF, dinamik aralık gerilmesi ve CSM ağırlıklandırma (STFT-PHAT vs Ham CSM) deneyleri.

Çıktılar:
    layout_search/algo/logs/psf_and_ablations.json
    layout_search/algo/logs/psf_and_ablations.txt

Kullanım:
    .venv/bin/python layout_search/algo/exp_psf_and_ablations.py [--quick]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam.beamformer import angle_between_deg  # noqa: E402
from layout_search.algo.algorithms import (  # noqa: E402
    AdvancedBeamformer,
    build_test_geometries,
    csm_min_eigenvalue,
    evaluate_algorithm_psf,
)
from layout_search.harness import HarnessBeamformerConfig, SceneSuite  # noqa: E402
from layout_search.harness.psf import PRIMARY_GRID, STANDARD_BAND_SPECS  # noqa: E402
from layout_search.harness.scenarios import (  # noqa: E402
    _add_noise_and_gain,
    _match_two_peaks,
    _simulate_room_raw,
    summarize_errors,
    wilson_ci,
)

ALGO_DIR = Path(__file__).resolve().parent
LOG_DIR = ALGO_DIR / "logs"

PSF_ALGO_SPECS: list[tuple[str, str, dict, float | None]] = [
    ("das", "das", {}, None),
    ("fb_nu2", "fb", {"nu": 2.0, "mode": "per_bin"}, 2.0),
    ("fb_nu3", "fb", {"nu": 3.0, "mode": "per_bin"}, 3.0),
    ("fb_nu4", "fb", {"nu": 4.0, "mode": "per_bin"}, 4.0),
    ("fb_nu6", "fb", {"nu": 6.0, "mode": "per_bin"}, 6.0),
    ("fb_nu8", "fb", {"nu": 8.0, "mode": "per_bin"}, 8.0),
    ("fb_nu4_fast", "fb", {"nu": 4.0, "mode": "fast_csm"}, 4.0),
    ("fb_nu2_post", "fb", {"nu": 2.0, "mode": "post_map"}, 2.0),
    ("fb_nu4_post", "fb", {"nu": 4.0, "mode": "post_map"}, 4.0),
    ("fb_nu8_post", "fb", {"nu": 8.0, "mode": "post_map"}, 8.0),
    ("fb_nu4_dl01", "fb", {"nu": 4.0, "mode": "per_bin", "diag_load": 0.1}, 4.0),
    ("csc_p05_k5", "clean_sc", {"phi": 0.5, "max_iter": 5, "mode": "broadband"}, None),
    ("csc_p05_k10", "clean_sc", {"phi": 0.5, "max_iter": 10, "mode": "broadband"}, None),
    ("csc_p08_k5", "clean_sc", {"phi": 0.8, "max_iter": 5, "mode": "broadband"}, None),
    ("csc_p08_k10", "clean_sc", {"phi": 0.8, "max_iter": 10, "mode": "broadband"}, None),
    ("csc_p08_k5_ext", "clean_sc", {"phi": 0.8, "max_iter": 5, "mode": "broadband", "extended_fov": True}, None),
    ("csc_per_bin", "clean_sc", {"phi": 0.8, "max_iter": 5, "mode": "per_bin"}, None),
    ("dl_das_001", "dl_das", {"delta": 0.01}, None),
    ("dl_das_01", "dl_das", {"delta": 0.1}, None),
    ("dl_das_05", "dl_das", {"delta": 0.5}, None),
    ("dl_das_10", "dl_das", {"delta": 1.0}, None),
    ("mvdr_d001", "dl_mvdr", {"delta": 0.01, "mode": "per_bin"}, None),
    ("mvdr_d01", "dl_mvdr", {"delta": 0.1, "mode": "per_bin"}, None),
    ("mvdr_d05", "dl_mvdr", {"delta": 0.5, "mode": "per_bin"}, None),
    ("mvdr_d10", "dl_mvdr", {"delta": 1.0, "mode": "per_bin"}, None),
    ("mvdr_d01_fast", "dl_mvdr", {"delta": 0.1, "mode": "fast_csm"}, None),
    ("mvdr_d05_fast", "dl_mvdr", {"delta": 0.5, "mode": "fast_csm"}, None),
]


def run_psf_sweep(geoms: dict[str, dict]) -> dict:
    out: dict = {}
    for bname, (f_lo, f_hi, fs, nfft) in STANDARD_BAND_SPECS.items():
        out[bname] = {}
        for gname, g in geoms.items():
            cfg = HarnessBeamformerConfig(
                mic_pos=g["mics_m"],
                fs=fs,
                nfft=nfft,
                f_lo=f_lo,
                f_hi=f_hi,
                weighting="stft_phat",
                remove_diag=False,
                grid=PRIMARY_GRID,
            )
            abf = AdvancedBeamformer(cfg)
            # Tüm algoritmalar pent7 ve pent10 için; csc_per_bin yalnızca band_3_10 (örtüşme gösterimi)
            if gname in ("pent7_perfboard", "pent10_perfboard"):
                specs = [s for s in PSF_ALGO_SPECS if not (bname == "band_3_14" and s[0] == "csc_per_bin")]
            else:
                core_names = {
                    "das", "fb_nu2", "fb_nu4", "fb_nu8", "fb_nu4_fast", "fb_nu4_post",
                    "csc_p05_k5", "csc_p08_k5", "csc_p08_k10", "csc_p08_k5_ext",
                    "dl_das_05", "mvdr_d001", "mvdr_d01", "mvdr_d05", "mvdr_d10", "mvdr_d01_fast",
                }
                specs = [s for s in PSF_ALGO_SPECS if s[0] in core_names]
            out[bname][gname] = {}
            for label, algo, kw, pexp in specs:
                out[bname][gname][label] = evaluate_algorithm_psf(
                    abf, algo, kw, scale_power_exp=pexp
                )
    return out


def run_weighting_and_psd_ablation(geoms: dict[str, dict], n_trials: int) -> dict:
    """pent7_perfboard (3-10 kHz) üzerinde STFT-PHAT vs Ham CSM (none) vs bozuk CSM-PHAT kıyaslaması."""
    suite = SceneSuite(n_trials=n_trials, fs=48000, band=(3000.0, 10000.0), seed=2026)
    pos = geoms["pent7_perfboard"]["mics_m"]
    cfg = HarnessBeamformerConfig(
        mic_pos=pos, fs=48000, nfft=512, f_lo=3000.0, f_hi=10000.0,
        weighting="stft_phat", remove_diag=False, grid=PRIMARY_GRID,
    )
    abf = AdvancedBeamformer(cfg)

    algos = [
        ("das", "das", {}),
        ("fb_nu4", "fb", {"nu": 4.0, "mode": "per_bin"}),
        ("csc_p08_k5", "clean_sc", {"phi": 0.8, "max_iter": 5}),
        ("mvdr_d01", "dl_mvdr", {"delta": 0.1, "mode": "per_bin"}),
        ("mvdr_d05", "dl_mvdr", {"delta": 0.5, "mode": "per_bin"}),
    ]

    weightings = ("stft_phat", "none", "csm_phat")
    acc = {
        w: {
            "min_eig_s3": [],
            "s1": {a[0]: [] for a in algos},
            "s2": {a[0]: [] for a in algos},
            "s3_hits": {a[0]: [] for a in algos},
            "s4_hits": {a[0]: [] for a in algos},
        }
        for w in weightings
    }

    # S1 & S2
    for u, sig, seed in zip(suite.s1_dirs, suite.s1_sigs, suite.s1_seeds):
        rng = np.random.default_rng(seed)
        d = rng.standard_normal(pos.shape)
        d[:, 2] = 0.0
        true_pos = pos + (0.001 / np.sqrt(2.0)) * d
        x_raw = _simulate_room_raw(
            sig, 2.0 * u, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        x1 = _add_noise_and_gain(x_raw, 20.0, 1.0, np.random.default_rng(seed + 1))
        x2 = _add_noise_and_gain(x_raw, 0.0, 1.0, np.random.default_rng(seed + 2))
        for w in weightings:
            R1 = abf.compute_csm(x1, w)
            R2 = abf.compute_csm(x2, w)
            for name, algo, kw in algos:
                acc[w]["s1"][name].append(angle_between_deg(abf.peak(abf.process_csm(R1, algo, **kw))["dir"], u))
                acc[w]["s2"][name].append(angle_between_deg(abf.peak(abf.process_csm(R2, algo, **kw))["dir"], u))

    # S3
    for u1, u2, s1, s2, _sep, seed in suite.s3_3d:
        rng = np.random.default_rng(seed)
        d = rng.standard_normal(pos.shape)
        d[:, 2] = 0.0
        true_pos = pos + (0.001 / np.sqrt(2.0)) * d
        x1 = _simulate_room_raw(s1, 2.0 * u1, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        x2 = _simulate_room_raw(s2, 2.5 * u2, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        x = _add_noise_and_gain(x1 + np.float32(0.5) * x2, 20.0, 1.0, np.random.default_rng(seed + 11))
        for w in weightings:
            R = abf.compute_csm(x, w)
            acc[w]["min_eig_s3"].append(csm_min_eigenvalue(R))
            for name, algo, kw in algos:
                pks = abf.top_peaks(abf.process_csm(R, algo, **kw), k=2, min_sep_deg=6.0)
                hit, _ = _match_two_peaks(pks, u1, u2, thresh_deg=5.0)
                acc[w]["s3_hits"][name].append(hit)

    # S4
    for u_out, u_in, s_out, s_in, seed in suite.s4:
        rng = np.random.default_rng(seed)
        d = rng.standard_normal(pos.shape)
        d[:, 2] = 0.0
        true_pos = pos + (0.001 / np.sqrt(2.0)) * d
        xo = _simulate_room_raw(s_out, 2.0 * u_out, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        xi = _simulate_room_raw(s_in, 2.0 * u_in, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        x = _add_noise_and_gain(xo + np.float32(0.5) * xi, 20.0, 1.0, np.random.default_rng(seed + 17))
        for w in weightings:
            R = abf.compute_csm(x, w)
            for name, algo, kw in algos:
                err = angle_between_deg(abf.peak(abf.process_csm(R, algo, **kw))["dir"], u_in)
                acc[w]["s4_hits"][name].append(bool(err < 5.0))

    summary: dict = {"n_trials": n_trials, "geometry": "pent7_perfboard", "weightings": {}}
    for w in weightings:
        me = np.asarray(acc[w]["min_eig_s3"], dtype=np.float64)
        w_out: dict = {
            "s3_min_eig_min": round(float(np.min(me)), 5),
            "s3_min_eig_median": round(float(np.median(me)), 5),
            "s3_psd_violated_rate": round(float(np.mean(me < -1e-4)), 4),
            "algos": {},
        }
        for name, _, _ in algos:
            k3 = int(sum(acc[w]["s3_hits"][name]))
            r3, lo3, hi3 = wilson_ci(k3, n_trials)
            k4 = int(sum(acc[w]["s4_hits"][name]))
            r4, lo4, hi4 = wilson_ci(k4, n_trials)
            w_out["algos"][name] = {
                "S1_snr20": summarize_errors(acc[w]["s1"][name]),
                "S2_snr0": summarize_errors(acc[w]["s2"][name]),
                "S3_two_src_3d": {"k": k3, "n": n_trials, "hit_rate": round(r3, 4), "wilson_ci95": [round(lo3, 4), round(hi3, 4)]},
                "S4_out_of_fov": {"k": k4, "n": n_trials, "hit_rate": round(r4, 4), "wilson_ci95": [round(lo4, 4), round(hi4, 4)]},
            }
        summary["weightings"][w] = w_out
    return summary


def run_stress_diagnostics(geoms: dict[str, dict], n_trials: int) -> dict:
    """Hedefli stres testleri (pent7_perfboard, 3-10 kHz, STFT-PHAT):
    1) S3_equal_0dB : İki EŞİT güçlü kaynak (0 dB, 12-20°) — Rayleigh birleşme sınırı (CLEAN-SC kısıtı)
    2) S3_snr0      : İki yakın kaynak (-6 dB) ama düşük SNR (0 dB) — gürültü dayanıklılığı
    3) S4_hard_12dB : FOV dışı çok güçlü bozucu (+12 dB, yani içerideki kaynak -12 dB!) — baskın özdeğer testi
    """
    suite = SceneSuite(n_trials=n_trials, fs=48000, band=(3000.0, 10000.0), seed=2026)
    pos = geoms["pent7_perfboard"]["mics_m"]
    cfg = HarnessBeamformerConfig(
        mic_pos=pos, fs=48000, nfft=512, f_lo=3000.0, f_hi=10000.0,
        weighting="stft_phat", remove_diag=False, grid=PRIMARY_GRID,
    )
    abf = AdvancedBeamformer(cfg)

    algos = [
        ("das", "das", {}),
        ("fb_nu4", "fb", {"nu": 4.0, "mode": "per_bin"}),
        ("fb_nu8", "fb", {"nu": 8.0, "mode": "per_bin"}),
        ("fb_nu4_fast", "fb", {"nu": 4.0, "mode": "fast_csm"}),
        ("csc_p05_k5", "clean_sc", {"phi": 0.5, "max_iter": 5}),
        ("csc_p08_k5", "clean_sc", {"phi": 0.8, "max_iter": 5}),
        ("csc_p08_k5_ext", "clean_sc", {"phi": 0.8, "max_iter": 5, "extended_fov": True}),
        ("mvdr_d001", "dl_mvdr", {"delta": 0.01, "mode": "per_bin"}),
        ("mvdr_d01", "dl_mvdr", {"delta": 0.1, "mode": "per_bin"}),
        ("mvdr_d05", "dl_mvdr", {"delta": 0.5, "mode": "per_bin"}),
        ("mvdr_d01_fast", "dl_mvdr", {"delta": 0.1, "mode": "fast_csm"}),
    ]
    names = [a[0] for a in algos]
    res_eq = {k: [] for k in names}
    res_snr0 = {k: [] for k in names}
    res_s4_12 = {k: [] for k in names}
    res_s4_12_top2 = {k: [] for k in names}

    # S3_equal_0dB ve S3_snr0 aynı oda kayıtlarını paylaşır
    for u1, u2, s1, s2, _sep, seed in suite.s3_3d:
        rng = np.random.default_rng(seed)
        d = rng.standard_normal(pos.shape)
        d[:, 2] = 0.0
        true_pos = pos + (0.001 / np.sqrt(2.0)) * d
        x1 = _simulate_room_raw(s1, 2.0 * u1, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        x2 = _simulate_room_raw(s2, 2.5 * u2, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)

        x_eq = _add_noise_and_gain(x1 + x2, 20.0, 1.0, np.random.default_rng(seed + 101))
        R_eq = abf.compute_csm(x_eq, "stft_phat")
        x_s0 = _add_noise_and_gain(x1 + np.float32(0.5) * x2, 0.0, 1.0, np.random.default_rng(seed + 102))
        R_s0 = abf.compute_csm(x_s0, "stft_phat")

        for name, algo, kw in algos:
            h_eq, _ = _match_two_peaks(abf.top_peaks(abf.process_csm(R_eq, algo, **kw), k=2, min_sep_deg=6.0), u1, u2, 5.0)
            res_eq[name].append(h_eq)
            h_s0, _ = _match_two_peaks(abf.top_peaks(abf.process_csm(R_s0, algo, **kw), k=2, min_sep_deg=6.0), u1, u2, 5.0)
            res_snr0[name].append(h_s0)

    # S4_hard_12dB: içerideki kaynak -12 dB (0.25 genlik, 1/16 güç!)
    for u_out, u_in, s_out, s_in, seed in suite.s4:
        rng = np.random.default_rng(seed)
        d = rng.standard_normal(pos.shape)
        d[:, 2] = 0.0
        true_pos = pos + (0.001 / np.sqrt(2.0)) * d
        xo = _simulate_room_raw(s_out, 2.0 * u_out, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        xi = _simulate_room_raw(s_in, 2.0 * u_in, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order)
        x = _add_noise_and_gain(xo + np.float32(0.25) * xi, 20.0, 1.0, np.random.default_rng(seed + 103))
        R = abf.compute_csm(x, "stft_phat")
        for name, algo, kw in algos:
            hm = abf.process_csm(R, algo, **kw)
            res_s4_12[name].append(bool(angle_between_deg(abf.peak(hm)["dir"], u_in) < 5.0))
            pks = abf.top_peaks(hm, k=2, min_sep_deg=6.0)
            res_s4_12_top2[name].append(any(angle_between_deg(p["dir"], u_in) < 5.0 for p in pks))

    out: dict = {"n_trials": n_trials, "geometry": "pent7_perfboard", "algos": {}}
    for name in names:
        k_eq = int(sum(res_eq[name]))
        r_eq, lo_eq, hi_eq = wilson_ci(k_eq, n_trials)
        k_s0 = int(sum(res_snr0[name]))
        r_s0, lo_s0, hi_s0 = wilson_ci(k_s0, n_trials)
        k_12 = int(sum(res_s4_12[name]))
        r_12, lo_12, hi_12 = wilson_ci(k_12, n_trials)
        k_12_t2 = int(sum(res_s4_12_top2[name]))
        r_12_t2, lo_12_t2, hi_12_t2 = wilson_ci(k_12_t2, n_trials)
        out["algos"][name] = {
            "S3_equal_0dB": {"k": k_eq, "n": n_trials, "hit_rate": round(r_eq, 4), "wilson_ci95": [round(lo_eq, 4), round(hi_eq, 4)]},
            "S3_snr0": {"k": k_s0, "n": n_trials, "hit_rate": round(r_s0, 4), "wilson_ci95": [round(lo_s0, 4), round(hi_s0, 4)]},
            "S4_hard_12dB": {"k": k_12, "n": n_trials, "hit_rate": round(r_12, 4), "wilson_ci95": [round(lo_12, 4), round(hi_12, 4)]},
            "S4_hard_12dB_top2": {"k": k_12_t2, "n": n_trials, "hit_rate": round(r_12_t2, 4), "wilson_ci95": [round(lo_12_t2, 4), round(hi_12_t2, 4)]},
        }
    return out


def format_report(data: dict) -> str:
    lines: list[str] = []
    lines.append("=== GÜRÜLTÜSÜZ PSF TARAMASI (pent7_perfboard vs pent10_perfboard, 3-10 kHz) ===")
    p7 = data["psf"]["band_3_10"]["pent7_perfboard"]
    p10 = data["psf"]["band_3_10"]["pent10_perfboard"]
    lines.append(f"{'Algoritma':16s} | {'pent7 w(°)':>10s} {'PSL(dB)':>9s} {'PSL/nu':>8s} {'Leak(dB)':>9s} | {'pent10 w(°)':>11s} {'PSL(dB)':>9s}")
    lines.append("-" * 86)
    for k, v7 in p7.items():
        v10 = p10[k]
        unsc = f"{v7['psl_worst_unscaled_db']:8.2f}" if "psl_worst_unscaled_db" in v7 else "       -"
        lines.append(
            f"{k:16s} | {v7['mainlobe_width_deg']:10.2f} {v7['psl_worst_true_db']:9.2f} {unsc} {v7['fov_leak_worst_true_db']:9.2f} | "
            f"{v10['mainlobe_width_deg']:11.2f} {v10['psl_worst_true_db']:9.2f}"
        )

    lines.append("\n=== AĞIRLIKLANDIRMA & PSD KIYASLAMASI (pent7_perfboard, 3-10 kHz, N=" + str(data["weighting_ablation"]["n_trials"]) + ") ===")
    for w, wdata in data["weighting_ablation"]["weightings"].items():
        lines.append(
            f"\n[{w}] S3 min_eig: min={wdata['s3_min_eig_min']:.4f}, med={wdata['s3_min_eig_median']:.4f}, "
            f"PSD ihlal oranı={wdata['s3_psd_violated_rate']*100:.1f}%"
        )
        for aname, ares in wdata["algos"].items():
            s1 = ares["S1_snr20"]["median_deg"]
            s2 = ares["S2_snr0"]["median_deg"]
            s3 = ares["S3_two_src_3d"]
            s4 = ares["S4_out_of_fov"]
            lines.append(
                f"  {aname:12s}: S1={s1:5.2f}° S2={s2:5.2f}° | "
                f"S3={s3['hit_rate']*100:5.1f}% [{s3['wilson_ci95'][0]*100:4.1f}-{s3['wilson_ci95'][1]*100:4.1f}] | "
                f"S4={s4['hit_rate']*100:5.1f}% [{s4['wilson_ci95'][0]*100:4.1f}-{s4['wilson_ci95'][1]*100:4.1f}]"
            )
    if "stress_diagnostics" in data:
        sd = data["stress_diagnostics"]
        lines.append(f"\n=== HEDEFLİ STRES TESTLERİ (pent7_perfboard, 3-10 kHz, STFT-PHAT, N={sd['n_trials']}) ===")
        lines.append(f"{'Algoritma':15s} | {'S3 Eşit(0dB) [GA95]':>21s} | {'S3 SNR=0dB [GA95]':>21s} | {'S4 -12dB [GA95]':>21s} {'Top2':>5s}")
        lines.append("-" * 92)
        for aname, ares in sd["algos"].items():
            e = ares["S3_equal_0dB"]
            s0 = ares["S3_snr0"]
            s12 = ares["S4_hard_12dB"]
            t2 = ares["S4_hard_12dB_top2"]
            lines.append(
                f"{aname:15s} | {e['hit_rate']*100:5.1f}% [{e['wilson_ci95'][0]*100:4.1f}-{e['wilson_ci95'][1]*100:4.1f}]   | "
                f"{s0['hit_rate']*100:5.1f}% [{s0['wilson_ci95'][0]*100:4.1f}-{s0['wilson_ci95'][1]*100:4.1f}]   | "
                f"{s12['hit_rate']*100:5.1f}% [{s12['wilson_ci95'][0]*100:4.1f}-{s12['wilson_ci95'][1]*100:4.1f}] {t2['hit_rate']*100:4.1f}%"
            )
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="Hızlı doğrulama modu (N=24)")
    ap.add_argument("--n-trials", type=int, default=200)
    args = ap.parse_args()

    n_trials = 24 if args.quick else args.n_trials
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()

    geoms = build_test_geometries()
    psf_res = run_psf_sweep(geoms)
    w_res = run_weighting_and_psd_ablation(geoms, n_trials=n_trials)
    s_res = run_stress_diagnostics(geoms, n_trials=n_trials)

    payload = {
        "meta": {"quick": args.quick, "n_trials": n_trials, "elapsed_s": round(time.perf_counter() - t0, 2)},
        "psf": psf_res,
        "weighting_ablation": w_res,
        "stress_diagnostics": s_res,
    }
    txt = format_report(payload)
    suffix = "_quick" if args.quick else ""
    (LOG_DIR / f"psf_and_ablations{suffix}.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    (LOG_DIR / f"psf_and_ablations{suffix}.txt").write_text(txt, encoding="utf-8")
    print(txt)
    print(f"Tamamlandı ({payload['meta']['elapsed_s']} s).")


if __name__ == "__main__":
    main()
