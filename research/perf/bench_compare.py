"""Orijinal `Beamformer` vs `FastBeamformer` optimizasyon karşılaştırması ve mikro-benchmark'lar.

Kullanım:
    .venv/bin/python research/perf/bench_compare.py
    .venv/bin/python research/perf/bench_compare.py --quick

Çıktılar:
    research/perf/logs/compare_results.json
    research/perf/logs/compare_summary.md
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy import fft as sp_fft

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from acam import Beamformer, BeamformerConfig, GridConfig, geometry  # noqa: E402
from acam.sim import Impairments, band_noise, simulate_free_field  # noqa: E402
from acam.beamformer import direction  # noqa: E402
from research.perf.fast_beamformer import FastBeamformer  # noqa: E402

FS = 48000
BAND = (3000.0, 10000.0)
LOG_DIR = Path(__file__).resolve().parent / "logs"

VARIANTS = [
    ("orig", None, "numpy", 8),
    ("fft_csm_only", "fft_csm_only", "scipy", 8),
    ("blas_complex", "blas_complex", "scipy", 8),
    ("hermitian_gemv_npfft", "hermitian_gemv", "numpy", 8),
    ("hermitian_gemv", "hermitian_gemv", "scipy", 8),
    ("gcc_ifft_L4", "gcc_ifft", "scipy", 4),
    ("gcc_ifft_L8", "gcc_ifft", "scipy", 8),
]


def _make_bf(cfg: BeamformerConfig, vname: str, method: str | None, fft_backend: str, L: int):
    if method is None:
        return Beamformer(cfg)
    return FastBeamformer(cfg, method=method, fft_backend=fft_backend, ifft_oversample=L)


def _time_fn(fn, warmup: int, repeats: int) -> dict:
    for _ in range(warmup):
        fn()
    ts = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        fn()
        ts.append((time.perf_counter() - t0) * 1e3)
    arr = np.asarray(ts)
    return {
        "median_ms": round(float(np.median(arr)), 4),
        "mean_ms": round(float(np.mean(arr)), 4),
        "std_ms": round(float(np.std(arr)), 4),
        "p95_ms": round(float(np.percentile(arr, 95)), 4),
    }


def _profile_fast(bf: FastBeamformer, x: np.ndarray, repeats: int) -> dict:
    """FastBeamformer adım bazlı profil (ms)."""
    s_stft, s_csm, s_phat, s_eval = [], [], [], []
    for _ in range(repeats):
        t0 = time.perf_counter()
        X, n_blocks = bf._stft_band(x)
        t1 = time.perf_counter()
        if bf.method in ("hermitian_gemv", "gcc_ifft"):
            inv_b = np.float32(1.0 / n_blocks)
            Xi, Xj = X[bf._triu_i], X[bf._triu_j]
            xr_i, xi_i = Xi.real, Xi.imag
            xr_j, xi_j = Xj.real, Xj.imag
            re = np.einsum("pbf,pbf->pf", xr_i, xr_j) + np.einsum("pbf,pbf->pf", xi_i, xi_j)
            im = np.einsum("pbf,pbf->pf", xi_i, xr_j) - np.einsum("pbf,pbf->pf", xr_i, xi_j)
            R_pairs = (re + 1j * im).astype(np.complex64)
            R_pairs *= inv_b
            t2 = time.perf_counter()
            if bf.cfg.weighting == "phat":
                R_pairs /= np.abs(R_pairs) + np.float32(1e-12)
            t3 = time.perf_counter()
            _ = bf._eval_from_pairs(R_pairs, 0.0)
            t4 = time.perf_counter()
        else:
            R = bf.csm(x)
            t2 = time.perf_counter()
            t3 = t2
            _ = bf.from_csm(R)
            t4 = time.perf_counter()
        s_stft.append((t1 - t0) * 1e3)
        s_csm.append((t2 - t1) * 1e3)
        s_phat.append((t3 - t2) * 1e3)
        s_eval.append((t4 - t3) * 1e3)
    return {
        "stft_ms": round(float(np.median(s_stft)), 4),
        "csm_ms": round(float(np.median(s_csm)), 4),
        "phat_ms": round(float(np.median(s_phat)), 4),
        "eval_ms": round(float(np.median(s_eval)), 4),
    }


def _host_microbench(quick: bool) -> dict:
    """Roofline / UNO Q ölçekleme için konak makine BLAS/FFT mikro-benchmark'ı."""
    rng = np.random.default_rng(7)
    n_rep = 8 if quick else 30

    # 1) SGEMM 512x512 (compute-bound GFLOPS)
    A = rng.standard_normal((512, 512)).astype(np.float32)
    B = rng.standard_normal((512, 512)).astype(np.float32)
    sgemm_t = _time_fn(lambda: A @ B, 3, n_rep)
    sgemm_gflops = round((2.0 * 512**3) / (sgemm_t["median_ms"] * 1e-3) / 1e9, 2)

    # 2) SGEMV [1728, 2250] @ [2250] (hermitian_gemv çekirdeği, bellek bant genişliği testi)
    W = rng.standard_normal((1728, 2250)).astype(np.float32)
    r = rng.standard_normal(2250).astype(np.float32)
    sgemv_t = _time_fn(lambda: W @ r, 5, n_rep)
    sgemv_bw_gbs = round((W.nbytes + r.nbytes + 1728 * 4) / (sgemv_t["median_ms"] * 1e-3) / 1e9, 2)

    # 3) Batch rfft [6, 17, 512] float32 (100 ms kare, nfft=512)
    blk = rng.standard_normal((6, 17, 512)).astype(np.float32)
    rfft_np = _time_fn(lambda: np.fft.rfft(blk, axis=-1), 5, n_rep)
    rfft_sp = _time_fn(lambda: sp_fft.rfft(blk, axis=-1), 5, n_rep)

    # 4) Batch irfft [15, 2049] -> 4096 (gcc_ifft L=8 çekirdeği)
    Z = (rng.standard_normal((15, 2049)) + 1j * rng.standard_normal((15, 2049))).astype(np.complex64)
    irfft_sp = _time_fn(lambda: sp_fft.irfft(Z, n=4096, axis=-1), 5, n_rep)

    return {
        "sgemm_512_ms": sgemm_t["median_ms"],
        "sgemm_512_gflops": sgemm_gflops,
        "sgemv_1728x2250_ms": sgemv_t["median_ms"],
        "sgemv_1728x2250_eff_gbs": sgemv_bw_gbs,
        "rfft_6x17x512_np_ms": rfft_np["median_ms"],
        "rfft_6x17x512_scipy_ms": rfft_sp["median_ms"],
        "irfft_15x4096_scipy_ms": irfft_sp["median_ms"],
    }


def run_worker(quick: bool, label: str, only_ref_config: bool) -> dict:
    pos = geometry.from_json(ROOT / "configs" / "geometry_pent10.json")
    rng = np.random.default_rng(42)
    warmup = 3 if quick else 6
    repeats = 10 if quick else 30

    if only_ref_config:
        configs = [(48, 36, 512, 100)]
    elif quick:
        configs = [
            (32, 24, 512, 100),
            (48, 36, 512, 50),
            (48, 36, 512, 100),
            (64, 48, 512, 100),
            (48, 36, 1024, 100),
        ]
    else:
        configs = [
            (w, h, nfft, fms)
            for fms in (50, 100)
            for nfft in (256, 512, 1024)
            for (w, h) in ((32, 24), (48, 36), (64, 48))
        ]

    # Sinyalleri bir kez üret (gerçekçi kaynak + gürültü)
    signals = {}
    for fms in (50, 100):
        n_samp = int(FS * fms / 1000)
        s = band_noise(n_samp, FS, BAND[0], BAND[1], rng)
        signals[fms] = simulate_free_field(s, 2.0 * direction(12.0, -5.0), pos, FS, Impairments(snr_db=20.0), rng=rng).astype(np.float32)

    rows = []
    profiles = {}
    for w, h, nfft, fms in configs:
        x = signals[fms]
        cfg = BeamformerConfig(
            mic_pos=pos, fs=FS, nfft=nfft, f_lo=BAND[0], f_hi=BAND[1],
            weighting="phat", grid=GridConfig(width=w, height=h),
        )
        ref_bf = Beamformer(cfg)
        h_ref = ref_bf.process(x)
        ref_scale = max(float(np.max(np.abs(h_ref))), 1e-12)

        orig_med = None
        for vname, method, fft_be, L in VARIANTS:
            # Tam matriste sadece ana yöntemleri çalıştır, referans konfigürasyonda tüm varyantları çalıştır
            is_ref = (w, h, nfft, fms) == (48, 36, 512, 100)
            if not is_ref and vname in ("fft_csm_only", "hermitian_gemv_npfft", "gcc_ifft_L4"):
                continue
            bf = _make_bf(cfg, vname, method, fft_be, L)
            h_got = bf.process(x)
            abs_err = float(np.max(np.abs(h_ref - h_got)))
            rel_err = abs_err / ref_scale

            stats = _time_fn(lambda b=bf, d=x: b.process(d), warmup, repeats)
            if vname == "orig":
                orig_med = stats["median_ms"]
            speedup = round(orig_med / stats["median_ms"], 2) if orig_med else 1.0

            # Bellek ayak izi (ön-hesaplanan tablolar, KB)
            mem_kb = 0.0
            if isinstance(bf, FastBeamformer):
                if bf.method == "hermitian_gemv":
                    mem_kb = bf._W.nbytes / 1024.0
                elif bf.method == "gcc_ifft":
                    mem_kb = sum(a.nbytes for a in (bf._w0, bf._w1, bf._w2, bf._w3, bf._idx, bf._z_buf, bf._gcc_pad)) / 1024.0
                elif bf.method == "blas_complex":
                    mem_kb = (bf._A_fgm.nbytes + bf._A_conj_fgm.nbytes) / 1024.0
                elif bf.A is not None:
                    mem_kb = bf.A.nbytes / 1024.0
            else:
                mem_kb = bf.A.nbytes / 1024.0

            rows.append({
                "thread_mode": label,
                "variant": vname,
                "grid": f"{w}x{h}",
                "G": w * h,
                "nfft": nfft,
                "F": int(ref_bf.bins.size),
                "frame_ms": fms,
                **stats,
                "speedup": speedup,
                "max_abs_err": float(f"{abs_err:.3e}"),
                "max_rel_err": float(f"{rel_err:.3e}"),
                "precomp_kb": round(mem_kb, 1),
            })

            if is_ref and isinstance(bf, FastBeamformer) and vname in ("hermitian_gemv", "gcc_ifft_L8", "blas_complex"):
                profiles[vname] = _profile_fast(bf, x, 10 if quick else 25)

    micro = _host_microbench(quick) if not only_ref_config else {}
    return {"thread_mode": label, "rows": rows, "profiles_ref": profiles, "microbench": micro}


def write_summary(results: list[dict], out_md: Path) -> None:
    lines = ["# Optimizasyon Karşılaştırması ve Hızlanma (Speedup) Sonuçları", ""]

    for res in results:
        label = res["thread_mode"]
        lines.append(f"## Mod: `{label}`")
        lines.append("")
        if res.get("microbench"):
            m = res["microbench"]
            lines.append(
                f"- **Mikro-benchmark:** SGEMM 512×512 = `{m['sgemm_512_ms']} ms` (`{m['sgemm_512_gflops']} GFLOPS`), "
                f"SGEMV 1728×2250 = `{m['sgemv_1728x2250_ms']} ms` (`{m['sgemv_1728x2250_eff_gbs']} GB/s`), "
                f"rfft(6×17×512) np/scipy = `{m['rfft_6x17x512_np_ms']}` / `{m['rfft_6x17x512_scipy_ms']} ms`, "
                f"irfft(15×4096) scipy = `{m['irfft_15x4096_scipy_ms']} ms`"
            )
            lines.append("")

        lines.append("| Kare | nfft (F) | Izgara | Yöntem | Medyan (ms) | p95 (ms) | Hızlanma | Bağıl Hata | Tablo (KB) |")
        lines.append("|---|---|---|---|---|---|---|---|---|")
        for r in res["rows"]:
            lines.append(
                f"| {r['frame_ms']} ms | {r['nfft']} ({r['F']}) | {r['grid']} | `{r['variant']}` "
                f"| **{r['median_ms']:.3f}** | {r['p95_ms']:.3f} | **{r['speedup']:.2f}×** "
                f"| {r['max_rel_err']:.2e} | {r['precomp_kb']:.1f} |"
            )
        lines.append("")

        if res.get("profiles_ref"):
            lines.append("### Adım Profili (`48×36`, `nfft=512`, `100 ms`)")
            lines.append("")
            lines.append("| Yöntem | STFT (ms) | CSM (ms) | PHAT (ms) | Eval/BF (ms) |")
            lines.append("|---|---|---|---|---|")
            for k, p in res["profiles_ref"].items():
                lines.append(f"| `{k}` | {p['stft_ms']:.3f} | {p['csm_ms']:.3f} | {p['phat_ms']:.3f} | {p['eval_ms']:.3f} |")
            lines.append("")

    out_md.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="Hızlı doğrulama modu")
    ap.add_argument("--worker", default=None)
    ap.add_argument("--only-ref", action="store_true")
    args = ap.parse_args()

    if args.worker is not None:
        data = run_worker(args.quick, args.worker, args.only_ref)
        print(json.dumps(data))
        return

    LOG_DIR.mkdir(parents=True, exist_ok=True)
    # 1 thread ve varsayılan MT tüm konfigürasyonlar; 2 ve 4 thread referans konfigürasyon için
    runs = [
        ("1_thread", {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}, False),
        ("default_mt", {}, False),
        ("2_threads", {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2"}, True),
        ("4_threads", {"OMP_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "4", "MKL_NUM_THREADS": "4"}, True),
    ]
    all_results = []
    for label, extra_env, only_ref in runs:
        env = os.environ.copy()
        for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            env.pop(k, None)
        env.update(extra_env)
        cmd = [sys.executable, str(Path(__file__).resolve()), "--worker", label]
        if args.quick:
            cmd.append("--quick")
        if only_ref:
            cmd.append("--only-ref")
        proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=True)
        res = json.loads(proc.stdout)
        all_results.append(res)
        print(f"[{label}] {len(res['rows'])} ölçüm tamamlandı.", flush=True)

    suffix = "_quick" if args.quick else ""
    out_json = LOG_DIR / f"compare{suffix}_results.json"
    out_md = LOG_DIR / f"compare{suffix}_summary.md"
    out_json.write_text(json.dumps({"quick": args.quick, "results": all_results}, indent=2, ensure_ascii=False), encoding="utf-8")
    write_summary(all_results, out_md)
    print(f"Kaydedildi: {out_json} ve {out_md}")


if __name__ == "__main__":
    main()
