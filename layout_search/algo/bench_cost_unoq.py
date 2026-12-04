"""İleri beamforming algoritmalarının kare başına çalışma süresi ve UNO Q (QRB2210) tahmini.

Tek iş parçacığı (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`) altında tüm algoritmaların
Ryzen 5 7500F host süresi + bellek boyutu ölçülür ve Tur 1 (`unoq_projection_and_plots.py`)
ölçekleme katsayılarıyla UNO Q Cortex-A53 1-çekirdek `(tahmin)` değerleri hesaplanır.

Çıktılar:
    layout_search/algo/logs/cost_unoq.json
    layout_search/algo/logs/cost_unoq.txt

Kullanım:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python layout_search/algo/bench_cost_unoq.py [--quick]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from layout_search.algo.algorithms import AdvancedBeamformer, build_test_geometries  # noqa: E402
from layout_search.harness import HarnessBeamformer, HarnessBeamformerConfig  # noqa: E402
from layout_search.harness.psf import PRIMARY_GRID, STANDARD_BAND_SPECS  # noqa: E402

ALGO_DIR = Path(__file__).resolve().parent
LOG_DIR = ALGO_DIR / "logs"

# Tur 1 unoq_projection_and_plots.py ölçekleme katsayıları (Ryzen 1T -> UNO Q Cortex-A53 1T)
SCALE_STFT_CSM = (10.0, 14.0, 20.0)      # float32 FFT + küçük 6x6 CSM (L1/L2 içi)
SCALE_GCC_EVAL = (10.0, 15.0, 22.0)      # 15x irfft + kübik interpolasyon (L2 içi)
SCALE_DENSE_ALG = (12.0, 18.0, 28.0)     # [F, G, 6] kompleks matmul + batched eigh/inv (L2 taşmalı)
SYS_OVERHEAD_MS = {"iyimser": 20.0, "beklenen": 35.0, "kotumser": 50.0}


def _bench_fn(fn, n_warmup: int, n_runs: int) -> tuple[float, float]:
    for _ in range(n_warmup):
        fn()
    ts = []
    for _ in range(n_runs):
        t0 = time.perf_counter()
        fn()
        ts.append((time.perf_counter() - t0) * 1e3)
    return float(np.median(ts)), float(np.percentile(ts, 95))


def _project_unoq(front_ms: float, algo_ms: float, algo_scale: tuple[float, float, float]) -> dict:
    opt = front_ms * SCALE_STFT_CSM[0] + algo_ms * algo_scale[0]
    exp = front_ms * SCALE_STFT_CSM[1] + algo_ms * algo_scale[1]
    pess = front_ms * SCALE_STFT_CSM[2] + algo_ms * algo_scale[2]
    return {
        "unoq_1c_ms_est": {
            "iyimser_tahmin": round(opt, 1),
            "beklenen_tahmin": round(exp, 1),
            "kotumser_tahmin": round(pess, 1),
        },
        "unoq_sys_fps_est": {
            "iyimser_tahmin": round(1000.0 / (opt + SYS_OVERHEAD_MS["iyimser"]), 1),
            "beklenen_tahmin": round(1000.0 / (exp + SYS_OVERHEAD_MS["beklenen"]), 1),
            "kotumser_tahmin": round(1000.0 / (pess + SYS_OVERHEAD_MS["kotumser"]), 1),
        },
        "meets_10fps_expected_tahmin": bool(exp + SYS_OVERHEAD_MS["beklenen"] <= 100.0),
        "meets_10fps_pessimistic_tahmin": bool(pess + SYS_OVERHEAD_MS["kotumser"] <= 100.0),
        "fits_50ms_dsp_budget_expected_tahmin": bool(exp <= 50.0),
    }


def benchmark_band(
    pos_m: np.ndarray,
    band_name: str,
    f_lo: float,
    f_hi: float,
    fs: int,
    nfft: int,
    frame_ms: float,
    n_warmup: int,
    n_runs: int,
) -> dict:
    n_samples = int(round(fs * frame_ms / 1000.0))
    rng = np.random.default_rng(2026)
    frame = rng.standard_normal((pos_m.shape[0], n_samples)).astype(np.float32)

    cfg = HarnessBeamformerConfig(
        mic_pos=pos_m, fs=fs, nfft=nfft, f_lo=f_lo, f_hi=f_hi,
        weighting="stft_phat", remove_diag=False, grid=PRIMARY_GRID,
    )
    abf = AdvancedBeamformer(cfg)
    bf_gemv = HarnessBeamformer(cfg, method="hermitian_gemv")

    # 1) Ön-uç: STFT-PHAT [F, 6, 6] CSM üretimi (ileri algoritmaların tamamı için ortak)
    csm_med, csm_p95 = _bench_fn(lambda: abf.compute_csm(frame, "stft_phat"), n_warmup, n_runs)
    R_sample = abf.compute_csm(frame, "stft_phat")

    # Doğrudan DAS (gcc_ifft & hermitian_gemv) kendi hızlı ön-ucunu kullanır
    das_gcc_med, das_gcc_p95 = _bench_fn(lambda: abf.bf_gcc.process(frame), n_warmup, n_runs)
    das_gemv_med, das_gemv_p95 = _bench_fn(lambda: bf_gemv.process(frame), n_warmup, n_runs)

    # Çift ön-ucu (DAS gcc_ifft için)
    def _pair_front():
        X, nb = abf.bf_gcc._stft_band(frame)
        Xn = X / (np.abs(X) + abf.bf_gcc._eps)
        abf.bf_gcc._pairs_from_stft(Xn, nb, need_diag=True)

    pfront_med, _ = _bench_fn(_pair_front, n_warmup, n_runs)

    rows = []

    # DAS gcc_ifft (tam uçtan uca)
    das_eval = max(das_gcc_med - pfront_med, 0.02)
    rows.append({
        "name": "DAS (STFT-PHAT, gcc_ifft)",
        "key": "das_gcc_ifft",
        "front_ms": round(pfront_med, 3),
        "algo_ms": round(das_eval, 3),
        "total_host_ms": round(das_gcc_med, 3),
        "total_host_p95_ms": round(das_gcc_p95, 3),
        "precomp_kb": round(abf.bf_gcc.precomputed_memory_bytes() / 1024.0, 1),
        "scale_type": "L2_gcc",
        **_project_unoq(pfront_med, das_eval, SCALE_GCC_EVAL),
    })

    # DAS hermitian_gemv
    gemv_eval = max(das_gemv_med - pfront_med, 0.02)
    rows.append({
        "name": "DAS (STFT-PHAT, hermitian_gemv)",
        "key": "das_hermitian_gemv",
        "front_ms": round(pfront_med, 3),
        "algo_ms": round(gemv_eval, 3),
        "total_host_ms": round(das_gemv_med, 3),
        "total_host_p95_ms": round(das_gemv_p95, 3),
        "precomp_kb": round(bf_gemv.precomputed_memory_bytes() / 1024.0, 1),
        "scale_type": "dense_L2_overflow",
        **_project_unoq(pfront_med, gemv_eval, SCALE_DENSE_ALG),
    })

    # İleri CSM algoritmaları (stft_phat_csm + algoritma çekirdeği)
    a_mem_kb = (abf._A_fgm.nbytes + abf._A_conj_fgm.nbytes) / 1024.0
    gcc_mem_kb = abf.bf_gcc.precomputed_memory_bytes() / 1024.0

    algo_cases = [
        ("FB nu=4 (fast_csm, gcc_ifft)", "fb_nu4_fast", lambda: abf.functional_bf(R_sample, nu=4.0, mode="fast_csm"), SCALE_GCC_EVAL, gcc_mem_kb, "L2_gcc"),
        ("FB nu=4 (per_bin, tam)", "fb_nu4_per_bin", lambda: abf.functional_bf(R_sample, nu=4.0, mode="per_bin"), SCALE_DENSE_ALG, a_mem_kb, "dense_L2_overflow"),
        ("FB nu=8 (per_bin, tam)", "fb_nu8_per_bin", lambda: abf.functional_bf(R_sample, nu=8.0, mode="per_bin"), SCALE_DENSE_ALG, a_mem_kb, "dense_L2_overflow"),
        ("CLEAN-SC (phi=0.8, K=5)", "csc_p08_k5", lambda: abf.clean_sc(R_sample, phi=0.8, max_iter=5), SCALE_GCC_EVAL, gcc_mem_kb + a_mem_kb / 2.0, "L2_gcc"),
        ("CLEAN-SC (phi=0.8, K=10)", "csc_p08_k10", lambda: abf.clean_sc(R_sample, phi=0.8, max_iter=10), SCALE_GCC_EVAL, gcc_mem_kb + a_mem_kb / 2.0, "L2_gcc"),
        ("CLEAN-SC (phi=0.8, K=5, ext-FOV)", "csc_p08_k5_ext", lambda: abf.clean_sc(R_sample, phi=0.8, max_iter=5, extended_fov=True), SCALE_DENSE_ALG, gcc_mem_kb + a_mem_kb, "dense_L2_overflow"),
        ("DL-DAS (delta=0.5, gcc_ifft)", "dl_das_05", lambda: abf.dl_das(R_sample, delta=0.5), SCALE_GCC_EVAL, gcc_mem_kb, "L2_gcc"),
        ("DL-MVDR (delta=0.1, fast_csm)", "mvdr_d01_fast", lambda: abf.dl_mvdr(R_sample, delta=0.1, mode="fast_csm"), SCALE_GCC_EVAL, gcc_mem_kb, "L2_gcc"),
        ("DL-MVDR (delta=0.1, per_bin)", "mvdr_d01_per_bin", lambda: abf.dl_mvdr(R_sample, delta=0.1, mode="per_bin"), SCALE_DENSE_ALG, a_mem_kb, "dense_L2_overflow"),
    ]

    for label, key, fn, scale, mem_kb, stype in algo_cases:
        alg_med, alg_p95 = _bench_fn(fn, n_warmup, n_runs)
        tot_med = csm_med + alg_med
        tot_p95 = csm_p95 + alg_p95
        rows.append({
            "name": label,
            "key": key,
            "front_ms": round(csm_med, 3),
            "algo_ms": round(alg_med, 3),
            "total_host_ms": round(tot_med, 3),
            "total_host_p95_ms": round(tot_p95, 3),
            "precomp_kb": round(mem_kb, 1),
            "scale_type": stype,
            **_project_unoq(csm_med, alg_med, scale),
        })

    return {
        "band": band_name,
        "f_lo": f_lo,
        "f_hi": f_hi,
        "fs": fs,
        "nfft": nfft,
        "F": abf.F,
        "frame_ms": frame_ms,
        "csm_front_host_ms": round(csm_med, 3),
        "rows": rows,
    }


def format_report(payload: dict) -> str:
    lines = [
        f"=== MALİYET VE UNO Q (QRB2210, 1 ÇEKİRDEK) TAHMİNİ (tahmin) ===",
        f"Env: OPENBLAS_NUM_THREADS={payload['meta']['openblas_threads']}, OMP_NUM_THREADS={payload['meta']['omp_threads']}",
        "Not: Sistem yükü (kamera+web+ses) iyimser=20 ms, beklenen=35 ms, kötümser=50 ms; 10 FPS sınırı <= 100 ms toplam (<= ~50-65 ms DSP).",
    ]
    for bname, bdata in payload["bands"].items():
        lines.append(f"\n--- {bname} (fs={bdata['fs']} Hz, F={bdata['F']}, kare={bdata['frame_ms']} ms) ---")
        lines.append(
            f"{'Yöntem':34s} | {'Host(ms)':>8s} {'ÖnUç':>6s} {'Çek.':>6s} {'KB':>7s} | "
            f"{'UNO Q(İyi/Bek/Köt ms)':>22s} | {'SysFPS(Bek/Köt)':>15s} | {'10FPS?':>8s}"
        )
        lines.append("-" * 118)
        for r in bdata["rows"]:
            u = r["unoq_1c_ms_est"]
            f = r["unoq_sys_fps_est"]
            ok = "EVET/EVET" if (r["meets_10fps_expected_tahmin"] and r["meets_10fps_pessimistic_tahmin"]) else (
                "EVET/HAYIR" if r["meets_10fps_expected_tahmin"] else "HAYIR"
            )
            lines.append(
                f"{r['name']:34s} | {r['total_host_ms']:8.3f} {r['front_ms']:6.3f} {r['algo_ms']:6.3f} {r['precomp_kb']:7.1f} | "
                f"{u['iyimser_tahmin']:6.1f} / {u['beklenen_tahmin']:5.1f} / {u['kotumser_tahmin']:6.1f} | "
                f"{f['beklenen_tahmin']:6.1f} / {f['kotumser_tahmin']:6.1f} | {ok:>8s}"
            )
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()

    n_warmup = 4 if args.quick else 10
    n_runs = 15 if args.quick else 40
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    geoms = build_test_geometries()
    pos = geoms["pent7_perfboard"]["mics_m"]

    bands_out = {}
    for bname, (f_lo, f_hi, fs, nfft) in STANDARD_BAND_SPECS.items():
        bands_out[bname] = benchmark_band(
            pos, bname, f_lo, f_hi, fs, nfft, frame_ms=100.0, n_warmup=n_warmup, n_runs=n_runs
        )

    payload = {
        "meta": {
            "quick": args.quick,
            "openblas_threads": os.environ.get("OPENBLAS_NUM_THREADS", "unset"),
            "omp_threads": os.environ.get("OMP_NUM_THREADS", "unset"),
            "unoq_note": "(tahmin) — Tur 1 QRB2210 Cortex-A53 @ 2,0 GHz tek çekirdek modeli.",
        },
        "bands": bands_out,
    }
    txt = format_report(payload)
    suffix = "_quick" if args.quick else ""
    (LOG_DIR / f"cost_unoq{suffix}.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    (LOG_DIR / f"cost_unoq{suffix}.txt").write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
