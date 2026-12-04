"""Mevcut `acam.Beamformer.process` sistematik benchmark ve adım profili betiği.

Kullanım:
    .venv/bin/python research/perf/bench_baseline.py
    .venv/bin/python research/perf/bench_baseline.py --quick

Çıktılar:
    research/perf/logs/baseline_results.json
    research/perf/logs/baseline_summary.md
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from acam import Beamformer, BeamformerConfig, GridConfig, geometry  # noqa: E402

FS = 48000
BAND = (3000.0, 10000.0)
GRIDS = [(32, 24), (48, 36), (64, 48)]
NFFTS = [256, 512, 1024]
FRAME_MS = [50, 100]
LOG_DIR = Path(__file__).resolve().parent / "logs"


def collect_hw_info() -> dict:
    info: dict = {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "cpu_count_logical": os.cpu_count(),
        "loadavg_start": [round(x, 2) for x in os.getloadavg()],
    }
    try:
        out = subprocess.check_output(["lscpu"], text=True, stderr=subprocess.DEVNULL)
        for line in out.splitlines():
            for key in ("Model name:", "Core(s) per socket:", "CPU(s):", "CPU max MHz:", "L1d:", "L2:", "L3:"):
                if line.strip().startswith(key):
                    info[key.rstrip(":")] = line.split(":", 1)[1].strip()
    except Exception:
        pass
    try:
        with open("/proc/meminfo", encoding="utf-8") as f:
            for line in f:
                if line.startswith("MemTotal:"):
                    kb = int(line.split()[1])
                    info["ram_gib"] = round(kb / (1024 * 1024), 2)
                    break
    except Exception:
        pass
    try:
        cfg = np.show_config(mode="dicts")
        blas = cfg.get("Build Dependencies", {}).get("blas", {})
        info["blas_name"] = blas.get("name", "unknown")
        info["blas_version"] = blas.get("version", "unknown")
        info["blas_config"] = blas.get("openblas configuration", "")
        info["simd_found"] = cfg.get("SIMD Extensions", {}).get("found", [])
    except Exception:
        pass
    return info


def profile_once(bf: Beamformer, frame: np.ndarray) -> tuple[float, float, float, float]:
    """Orijinal `Beamformer.process` adımlarını birebir zamanlar (ms)."""
    nfft, hop = bf.cfg.nfft, bf.cfg.nfft // 2

    t0 = time.perf_counter()
    f32 = np.asarray(frame, dtype=np.float32)
    n_blocks = 1 + (f32.shape[1] - nfft) // hop
    idx = np.arange(nfft)[None, :] + hop * np.arange(n_blocks)[:, None]
    blocks = f32[:, idx] * bf.window
    X = np.fft.rfft(blocks, axis=-1)[..., bf.bins]
    t1 = time.perf_counter()

    R = (np.einsum("mbf,nbf->fmn", X, X.conj()) / n_blocks).astype(np.complex64)
    t2 = time.perf_counter()

    Rw = R.copy()
    if bf.cfg.weighting == "phat":
        Rw /= np.abs(Rw) + 1e-12
    if bf.cfg.remove_diag:
        didx = np.arange(bf.M)
        Rw[:, didx, didx] = 0
    t3 = time.perf_counter()

    P = np.einsum("gfm,fmn,gfn->g", bf.A.conj(), Rw, bf.A, optimize=True).real
    g = bf.cfg.grid
    _ = np.maximum(P, 0).reshape(g.height, g.width)
    t4 = time.perf_counter()

    return (
        (t1 - t0) * 1e3,
        (t2 - t1) * 1e3,
        (t3 - t2) * 1e3,
        (t4 - t3) * 1e3,
    )


def run_worker(quick: bool, label: str) -> dict:
    pos = geometry.from_json(ROOT / "configs" / "geometry_pent10.json")
    rng = np.random.default_rng(123)
    warmup = 2 if quick else 5
    repeats = 8 if quick else 25
    prof_repeats = 5 if quick else 15

    grids = [(48, 36), (64, 48)] if quick else GRIDS
    nffts = [512, 1024] if quick else NFFTS
    frames = [50, 100]

    rows = []
    for fms in frames:
        n_samp = int(FS * fms / 1000)
        x = rng.standard_normal((pos.shape[0], n_samp)).astype(np.float32)
        for nfft in nffts:
            for w, h in grids:
                cfg = BeamformerConfig(
                    mic_pos=pos, fs=FS, nfft=nfft,
                    f_lo=BAND[0], f_hi=BAND[1], weighting="phat",
                    grid=GridConfig(width=w, height=h),
                )
                bf = Beamformer(cfg)
                for _ in range(warmup):
                    bf.process(x)

                times_ms = []
                for _ in range(repeats):
                    t0 = time.perf_counter()
                    bf.process(x)
                    times_ms.append((time.perf_counter() - t0) * 1e3)
                arr = np.asarray(times_ms)

                # Adım bazlı profil
                p_stft, p_csm, p_phat, p_bf = [], [], [], []
                for _ in range(prof_repeats):
                    s0, s1, s2, s3 = profile_once(bf, x)
                    p_stft.append(s0)
                    p_csm.append(s1)
                    p_phat.append(s2)
                    p_bf.append(s3)

                rows.append({
                    "thread_mode": label,
                    "grid": f"{w}x{h}",
                    "G": w * h,
                    "nfft": nfft,
                    "F": int(bf.bins.size),
                    "frame_ms": fms,
                    "n_samples": n_samp,
                    "n_blocks": 1 + (n_samp - nfft) // (nfft // 2),
                    "repeats": repeats,
                    "median_ms": round(float(np.median(arr)), 4),
                    "mean_ms": round(float(np.mean(arr)), 4),
                    "std_ms": round(float(np.std(arr)), 4),
                    "p95_ms": round(float(np.percentile(arr, 95)), 4),
                    "prof_stft_ms": round(float(np.median(p_stft)), 4),
                    "prof_csm_ms": round(float(np.median(p_csm)), 4),
                    "prof_phat_ms": round(float(np.median(p_phat)), 4),
                    "prof_bf_ms": round(float(np.median(p_bf)), 4),
                })
    return {
        "thread_mode": label,
        "env": {k: os.environ.get(k, "default") for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")},
        "rows": rows,
    }


def write_summary(hw: dict, results: list[dict], out_md: Path) -> None:
    lines = [
        "# Mevcut `acam.Beamformer.process` Benchmark Sonuçları",
        "",
        "## Donanım ve Yazılım Ortamı",
        "",
    ]
    for k, v in hw.items():
        lines.append(f"- **{k}**: `{v}`")
    lines.append("")

    for res in results:
        lines.append(f"## Mod: `{res['thread_mode']}` (`OMP_NUM_THREADS={res['env']['OMP_NUM_THREADS']}`, `OPENBLAS_NUM_THREADS={res['env']['OPENBLAS_NUM_THREADS']}`)")
        lines.append("")
        lines.append("| Kare | nfft (F) | Izgara (G) | Medyan (ms) | Ort (ms) | Std (ms) | p95 (ms) | STFT (ms) | CSM (ms) | PHAT (ms) | BF matmul (ms) | BF payı (%) |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in res["rows"]:
            prof_tot = r["prof_stft_ms"] + r["prof_csm_ms"] + r["prof_phat_ms"] + r["prof_bf_ms"]
            bf_pct = 100.0 * r["prof_bf_ms"] / prof_tot if prof_tot > 0 else 0.0
            lines.append(
                f"| {r['frame_ms']} ms | {r['nfft']} ({r['F']}) | {r['grid']} ({r['G']}) "
                f"| **{r['median_ms']:.3f}** | {r['mean_ms']:.3f} | {r['std_ms']:.3f} | {r['p95_ms']:.3f} "
                f"| {r['prof_stft_ms']:.3f} | {r['prof_csm_ms']:.3f} | {r['prof_phat_ms']:.3f} | {r['prof_bf_ms']:.3f} | {bf_pct:.1f}% |"
            )
        lines.append("")
    out_md.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="Hızlı doğrulama modu (az tekrar ve alt küme)")
    ap.add_argument("--worker", choices=["1_thread", "default_mt"], default=None)
    args = ap.parse_args()

    if args.worker is not None:
        data = run_worker(args.quick, args.worker)
        print(json.dumps(data))
        return

    LOG_DIR.mkdir(parents=True, exist_ok=True)
    hw = collect_hw_info()
    modes = [
        ("1_thread", {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}),
        ("default_mt", {}),
    ]
    all_results = []
    for label, extra_env in modes:
        env = os.environ.copy()
        for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            env.pop(k, None)
        env.update(extra_env)
        cmd = [sys.executable, str(Path(__file__).resolve()), "--worker", label]
        if args.quick:
            cmd.append("--quick")
        proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=True)
        res = json.loads(proc.stdout)
        all_results.append(res)
        print(f"[{label}] {len(res['rows'])} konfigürasyon tamamlandı.", flush=True)

    payload = {"quick": args.quick, "band_hz": list(BAND), "fs": FS, "hardware": hw, "results": all_results}
    suffix = "_quick" if args.quick else ""
    out_json = LOG_DIR / f"baseline{suffix}_results.json"
    out_md = LOG_DIR / f"baseline{suffix}_summary.md"
    out_json.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    write_summary(hw, all_results, out_md)
    print(f"Kaydedildi: {out_json} ve {out_md}")


if __name__ == "__main__":
    main()
