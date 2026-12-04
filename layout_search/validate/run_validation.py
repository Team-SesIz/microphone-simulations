"""Tur 2 Finalist Dizi Doğrulama Betiği (`@validate`).

Sabit tohumlu, birebir eşleştirilmiş `SceneSuite(n_trials=200, seed=2026)` üzerinde:
  1. Tüm referans + `@families` (+ varsa `@optimizer`) adaylarını `verify_candidate_json` ile doğrular.
  2. Her adayı disk önbellekli olarak `3–10 kHz @ 48 kHz` (ve `3.3`/seçili adaylar için `3–14 kHz @ 32 kHz`)
     koşusundan geçirir (S1–S8, z ±1/±2 mm, I2S 1-örnek tüm çiftler/bölmeler).
  3. Maliyet (`gcc_ifft` L=8 + UNO Q `(tahmin)`) ölçümünü paralel havuz dışında tek iş parçacığıyla yapar.
  4. Eşleştirilmiş McNemar testi & bootstrap fark %95 GA + 3.1–3.4 başarı tanımı EVET/HAYIR tablosunu
     `results.json` ve `logs/` altına yazar.

Kullanım:
  .venv/bin/python layout_search/validate/run_validation.py --quick
  .venv/bin/python layout_search/validate/run_validation.py --workers 4
  .venv/bin/python layout_search/validate/run_validation.py --workers 4 --include-optimizer
"""
from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import sys
import time
from pathlib import Path
from typing import Any

# BLAS/OpenMP tek iş parçacığı (paralel işçilerde çekişmeyi önler)
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from layout_search.harness import SceneSuite, benchmark_cost, load_candidate_json  # noqa: E402
from layout_search.validate.eval_engine import (  # noqa: E402
    OPTIMIZER_CAND_DIR,
    VALIDATE_DIR,
    CandidateSpec,
    build_default_phase1_candidates,
    evaluate_candidate_cached,
    evaluate_success_criteria,
    mcnemar_paired_binary,
    paired_bootstrap_median_diff,
    unpaired_bootstrap_binary_diff,
    unpaired_bootstrap_median_diff,
    verify_and_load_candidate,
)

# İşçi süreç başına sahne kümesi önbelleği (serileştirme yükünü sıfırlar)
_WORKER_SUITES: dict[tuple[str, int, int], SceneSuite] = {}


def _get_worker_suite(band_key: str, n_trials: int, seed: int) -> SceneSuite:
    key = (band_key, n_trials, seed)
    if key not in _WORKER_SUITES:
        if band_key == "band_3_10":
            _WORKER_SUITES[key] = SceneSuite(n_trials=n_trials, fs=48000, band=(3000.0, 10000.0), seed=seed)
        elif band_key == "band_3_14":
            _WORKER_SUITES[key] = SceneSuite(n_trials=n_trials, fs=32000, band=(3000.0, 14000.0), seed=seed)
        else:
            raise ValueError(f"Bilinmeyen bant anahtarı: {band_key}")
    return _WORKER_SUITES[key]


def _worker_eval_job(job: tuple[dict[str, Any], str, int, int, str, bool]) -> tuple[str, str, dict[str, Any]]:
    loaded, band_key, n_trials, seed, cache_root_str, force = job
    suite = _get_worker_suite(band_key, n_trials, seed)
    rec = evaluate_candidate_cached(
        loaded=loaded,
        suite=suite,
        band_key=band_key,
        cache_root=Path(cache_root_str),
        include_cost=False,
        force=force,
    )
    return loaded["spec"]["cid"], band_key, rec


def discover_optimizer_candidates(
    optimizer_files: list[str] | None = None,
    max_total: int = 16,
) -> list[CandidateSpec]:
    """`layout_search/optimizer/candidates/*.json` içinden en iyi adayları okur."""
    paths: list[Path] = []
    if optimizer_files:
        for f in optimizer_files:
            p = Path(f)
            if not p.is_absolute():
                p = OPTIMIZER_CAND_DIR / f
            if p.exists():
                paths.append(p)
            else:
                raise FileNotFoundError(f"İstenen optimizer adayı bulunamadı: {p}")
    elif OPTIMIZER_CAND_DIR.exists():
        paths = sorted(OPTIMIZER_CAND_DIR.glob("*.json"))[:max_total]

    specs: list[CandidateSpec] = []
    for p in paths:
        data = load_candidate_json(p)
        m = len(data.get("holes_col_row") or data.get("mics_m") or [])
        cam = str(data.get("camera_mode", "top"))
        stem = p.stem
        metrics = data.get("metrics") or {}
        ometa = metrics.get("optimizer_meta") or {}
        if "r_max_m" in ometa:
            r_max_m = float(ometa["r_max_m"])
        else:
            r_cm = metrics.get("r_class_cm") or metrics.get("r_max_cm")
            if r_cm is None:
                low = stem.lower()
                if "r6" in low or "r60" in low:
                    r_cm = 6
                elif "r7p5" in low:
                    r_cm = 7.5
                elif "r7" in low or "r70" in low:
                    r_cm = 7
                elif "r8" in low or "r80" in low:
                    r_cm = 8
                elif "r9" in low or "r90" in low:
                    r_cm = 9
                else:
                    r_cm = 10
            r_max_m = float(r_cm) / 100.0
        low = stem.lower()
        if m == 4 or "3_4_" in low or "34_" in low or "m4" in low:
            target = "3.4"
            eval_3_14 = False
        elif "3_2_" in low or "32_" in low:
            target = "3.2"
            eval_3_14 = False
        elif "3_3_" in low or "33_" in low or "3_14" in low:
            target = "3.3"
            eval_3_14 = True
        elif r_max_m <= 0.0701:
            target = "3.3"
            eval_3_14 = True
        elif r_max_m <= 0.0801:
            target = "3.2"
            eval_3_14 = False
        else:
            target = "3.1"
            eval_3_14 = "3_14" in low
        cid = stem if stem.startswith("opt_") else f"opt_{stem}"
        specs.append(
            CandidateSpec(
                cid=cid,
                label=cid,
                source="optimizer",
                target=target,
                r_max_m=r_max_m,
                expected_m=m if m > 0 else 6,
                camera_mode=cam,
                json_path=str(p),
                eval_3_14=eval_3_14,
                note=str(ometa.get("goal_tag") or metrics.get("role_tr") or "@optimizer finalisti"),
            )
        )
    return specs


def _fmt_ci(ci: list[float], pct: bool = False) -> str:
    if pct:
        return f"[%{ci[0]*100:.1f}–%{ci[1]*100:.1f}]"
    return f"[{ci[0]:.2f}–{ci[1]:.2f}]"


def _fmt_diff(d: dict[str, Any], pct: bool = False) -> str:
    if not d:
        return "—"
    if pct:
        val = d["diff_rate"] * 100.0
        lo, hi = d["diff_ci95"][0] * 100.0, d["diff_ci95"][1] * 100.0
        sig = "*" if d["ci_excludes_zero"] else ""
        return f"{val:+.1f}p [{lo:+.1f}, {hi:+.1f}] p={d['p_value']:.4f}{sig}"
    val = d["diff_deg"]
    lo, hi = d["diff_ci95_deg"][0], d["diff_ci95_deg"][1]
    sig = "*" if d["ci_excludes_zero"] else ""
    return f"{val:+.2f}° [{lo:+.2f}, {hi:+.2f}]{sig}"


def run_all(
    n_trials: int = 200,
    seed: int = 2026,
    workers: int = 4,
    quick: bool = False,
    include_optimizer: bool = False,
    optimizer_files: list[str] | None = None,
    force: bool = False,
    skip_cost: bool = False,
) -> dict[str, Any]:
    t_start = time.perf_counter()
    if quick:
        n_trials = 24
        out_dir = VALIDATE_DIR / "logs" / "quick_check"
        cache_root = VALIDATE_DIR / "cache" / "quick"
        results_path = out_dir / "results_quick.json"
    else:
        out_dir = VALIDATE_DIR / "logs"
        cache_root = VALIDATE_DIR / "cache" / "full"
        results_path = VALIDATE_DIR / "results.json"

    out_dir.mkdir(parents=True, exist_ok=True)
    cache_root.mkdir(parents=True, exist_ok=True)

    specs = build_default_phase1_candidates()
    if include_optimizer or optimizer_files:
        opt_specs = discover_optimizer_candidates(optimizer_files=optimizer_files)
        existing = {s.cid for s in specs}
        for s in opt_specs:
            if s.cid not in existing:
                specs.append(s)

    # 1) Tüm adayları verify_candidate_json / check_constraints ile doğrula
    verify_lines: list[str] = [
        "=" * 96,
        f"ADAY DOĞRULAMA LOGU (n_trials={n_trials}, seed={seed}, quick={quick})",
        "=" * 96,
    ]
    loaded_map: dict[str, dict[str, Any]] = {}
    for spec in specs:
        loaded = verify_and_load_candidate(spec)
        loaded_map[spec.cid] = loaded
        v = loaded["verify"]
        c = loaded["constraints"]
        psf310 = loaded["psf"]["bands"]["band_3_10"]
        psf314 = loaded["psf"]["bands"]["band_3_14"]
        yk = loaded["yapim_kolayligi"]
        status = "PASS" if v["valid"] else "FAIL"
        verify_lines.append(
            f"[{status}] {spec.cid:34s} | src={spec.source:9s} | hedef={spec.target:6s} | M={c['M']} "
            f"| R={c['r_max_actual_m']*1e3:5.2f}/{spec.r_max_m*1e3:4.0f}mm | d_min={c['min_spacing_actual_m']*1e3:5.2f}mm "
            f"| cam={spec.camera_mode:6s}({c['camera']['parallax_offset_m']*1e3:4.1f}mm) "
            f"| yapim={yk['sinif']}({yk['puan']}/10) "
            f"| pos_diff={v['max_pos_diff_from_holes_m']:.2e}m | met_diff={v['max_metric_diff']:.2e} "
            f"| 3-10k: w={psf310['mainlobe_width_true_deg']:5.2f}° PSL={psf310['psl_worst_true_db']:6.2f}dB "
            f"| 3-14k: w={psf314['mainlobe_width_true_deg']:5.2f}° PSL={psf314['psl_worst_true_db']:6.2f}dB"
        )
        if v["violations"]:
            verify_lines.append(f"       İHLALLER: {v['violations']}")

    verify_log_path = out_dir / "verify_candidates.log"
    verify_log_path.write_text("\n".join(verify_lines) + "\n", encoding="utf-8")
    print("\n".join(verify_lines), flush=True)

    # 2) İş listesini oluştur (3–10 kHz tüm adaylar + 3–14 kHz seçili adaylar)
    jobs: list[tuple[dict[str, Any], str, int, int, str, bool]] = []
    for spec in specs:
        loaded = loaded_map[spec.cid]
        jobs.append((loaded, "band_3_10", n_trials, seed, str(cache_root), force))
        if spec.eval_3_14:
            jobs.append((loaded, "band_3_14", n_trials, seed, str(cache_root), force))

    print(
        f"\n>>> Eşleştirilmiş oda değerlendirmesi başlıyor: {len(jobs)} iş "
        f"(n_trials={n_trials}, seed={seed}, workers={workers})...",
        flush=True,
    )

    eval_results: dict[tuple[str, str], dict[str, Any]] = {}
    if workers <= 1:
        for idx, job in enumerate(jobs, 1):
            cid, bkey, rec = _worker_eval_job(job)
            eval_results[(cid, bkey)] = rec
            src_tag = "CACHE" if rec.get("from_cache") else f"{rec['scenarios']['meta']['elapsed_s']:.1f}s"
            print(
                f"  [{idx:02d}/{len(jobs):02d}] {cid:34s} | {bkey} | {src_tag} "
                f"| S1={rec['scenarios']['S1_snr20']['median_deg']:.2f}° "
                f"| S3=%{rec['scenarios']['S3_two_src_3d']['hit_rate']*100:.1f} "
                f"| S4=%{rec['scenarios']['S4_out_of_fov']['hit_rate']*100:.1f}",
                flush=True,
            )
    else:
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
            futs = {ex.submit(_worker_eval_job, job): job for job in jobs}
            done_cnt = 0
            for fut in concurrent.futures.as_completed(futs):
                done_cnt += 1
                cid, bkey, rec = fut.result()
                eval_results[(cid, bkey)] = rec
                src_tag = "CACHE" if rec.get("from_cache") else f"{rec['scenarios']['meta']['elapsed_s']:.1f}s"
                print(
                    f"  [{done_cnt:02d}/{len(jobs):02d}] {cid:34s} | {bkey} | {src_tag} "
                    f"| S1={rec['scenarios']['S1_snr20']['median_deg']:.2f}° "
                    f"| S3=%{rec['scenarios']['S3_two_src_3d']['hit_rate']*100:.1f} "
                    f"| S4=%{rec['scenarios']['S4_out_of_fov']['hit_rate']*100:.1f}",
                    flush=True,
                )

    # 3) Maliyet ölçümü (havuz kapandıktan sonra tek çekirdek, çekişmesiz)
    cost_310: dict[str, dict[str, Any]] = {}
    cost_314: dict[str, dict[str, Any]] = {}
    if not skip_cost:
        print("\n>>> Maliyet ölçümü (1T sıralı, gcc_ifft L=8 + UNO Q tahmin)...", flush=True)
        n_runs_cost = 15 if quick else 40
        for spec in specs:
            pos = np.asarray(loaded_map[spec.cid]["mics_m"], dtype=np.float64)
            cost_310[spec.cid] = benchmark_cost(
                pos, fs=48000, band=(3000.0, 10000.0), weighting="stft_phat", remove_diag=False, n_runs=n_runs_cost
            )
            if spec.eval_3_14:
                cost_314[spec.cid] = benchmark_cost(
                    pos, fs=32000, band=(3000.0, 14000.0), weighting="stft_phat", remove_diag=False, n_runs=n_runs_cost
                )

    # 4) Birleştirme, eşleştirilmiş istatistikler ve 3.1–3.4 başarı tanımı kontrolleri
    p10_raw_310 = eval_results[("pent10_perfboard", "band_3_10")]["scenarios"]["raw"]
    p10_raw_314 = eval_results[("pent10_perfboard", "band_3_14")]["scenarios"]["raw"]
    t8_raw_310 = eval_results[("tri8_perfboard", "band_3_10")]["scenarios"]["raw"]

    entries: dict[str, dict[str, Any]] = {}
    n_boot_stat = 1000 if quick else 4000

    for spec in specs:
        cid = spec.cid
        base = dict(loaded_map[cid])
        sc_310 = dict(eval_results[(cid, "band_3_10")]["scenarios"])
        raw_310 = sc_310.pop("raw")
        if cid in cost_310:
            sc_310["cost"] = cost_310[cid]
        base["scenarios_3_10"] = sc_310

        # Eşleştirilmiş istatistikler (3–10 kHz)
        if cid != "pent10_perfboard" and spec.expected_m == 6:
            base["paired_vs_pent10_3_10"] = {
                "S1": paired_bootstrap_median_diff(raw_310["s1_errs"], p10_raw_310["s1_errs"], n_boot=n_boot_stat),
                "S2": paired_bootstrap_median_diff(raw_310["s2_errs"], p10_raw_310["s2_errs"], n_boot=n_boot_stat),
                "S3": mcnemar_paired_binary(raw_310["s3_3d_hits"], p10_raw_310["s3_3d_hits"], n_boot=n_boot_stat),
                "S4": mcnemar_paired_binary(raw_310["s4_hits"], p10_raw_310["s4_hits"], n_boot=n_boot_stat),
            }
        else:
            base["paired_vs_pent10_3_10"] = None

        if cid != "tri8_perfboard" and spec.expected_m == 4:
            base["paired_vs_tri8_3_10"] = {
                "S1": paired_bootstrap_median_diff(raw_310["s1_errs"], t8_raw_310["s1_errs"], n_boot=n_boot_stat),
                "S2": paired_bootstrap_median_diff(raw_310["s2_errs"], t8_raw_310["s2_errs"], n_boot=n_boot_stat),
                "S3": mcnemar_paired_binary(raw_310["s3_3d_hits"], t8_raw_310["s3_3d_hits"], n_boot=n_boot_stat),
                "S4": mcnemar_paired_binary(raw_310["s4_hits"], t8_raw_310["s4_hits"], n_boot=n_boot_stat),
            }
        else:
            base["paired_vs_tri8_3_10"] = None

        # 3–14 kHz @ 32 kHz varsa
        if spec.eval_3_14 and (cid, "band_3_14") in eval_results:
            sc_314 = dict(eval_results[(cid, "band_3_14")]["scenarios"])
            raw_314 = sc_314.pop("raw")
            if cid in cost_314:
                sc_314["cost"] = cost_314[cid]
            base["scenarios_3_14"] = sc_314

            # Çapraz bant karşılaştırması: aday @ 3–14 kHz (32 kHz) vs pent10_perfboard @ 3–10 kHz (48 kHz)
            base["cross_3_14_vs_pent10_3_10"] = {
                "note": "Farklı bant/fs (3–14 kHz @ 32 kHz vs 3–10 kHz @ 48 kHz); bağımsız iki-örneklemli test",
                "S1": unpaired_bootstrap_median_diff(raw_314["s1_errs"], p10_raw_310["s1_errs"], n_boot=n_boot_stat),
                "S2": unpaired_bootstrap_median_diff(raw_314["s2_errs"], p10_raw_310["s2_errs"], n_boot=n_boot_stat),
                "S3": unpaired_bootstrap_binary_diff(raw_314["s3_3d_hits"], p10_raw_310["s3_3d_hits"], n_boot=n_boot_stat),
                "S4": unpaired_bootstrap_binary_diff(raw_314["s4_hits"], p10_raw_310["s4_hits"], n_boot=n_boot_stat),
            }
            # Aynı bant eşleştirilmiş: aday @ 3–14 kHz vs pent10_perfboard @ 3–14 kHz
            if cid != "pent10_perfboard":
                base["paired_vs_pent10_3_14"] = {
                    "S1": paired_bootstrap_median_diff(raw_314["s1_errs"], p10_raw_314["s1_errs"], n_boot=n_boot_stat),
                    "S2": paired_bootstrap_median_diff(raw_314["s2_errs"], p10_raw_314["s2_errs"], n_boot=n_boot_stat),
                    "S3": mcnemar_paired_binary(raw_314["s3_3d_hits"], p10_raw_314["s3_3d_hits"], n_boot=n_boot_stat),
                    "S4": mcnemar_paired_binary(raw_314["s4_hits"], p10_raw_314["s4_hits"], n_boot=n_boot_stat),
                }
            else:
                base["paired_vs_pent10_3_14"] = None
        else:
            base["scenarios_3_14"] = None
            base["cross_3_14_vs_pent10_3_10"] = None
            base["paired_vs_pent10_3_14"] = None

        entries[cid] = base

    # Başarı tanımı denetimleri
    ref_p10 = entries["pent10_perfboard"]
    ref_t8 = entries["tri8_perfboard"]
    for cid, entry in entries.items():
        entry["success_criteria"] = evaluate_success_criteria(entry, ref_p10, ref_t8)

    # 5) Özet log & JSON kaydı
    summary_lines: list[str] = [
        "=" * 120,
        f"EŞLEŞTİRİLMİŞ DOĞRULAMA ÖZETİ (N={n_trials}, seed={seed}, bant=3–10 kHz @ 48 kHz + 3–14 kHz @ 32 kHz)",
        "=" * 120,
        "",
        "[A] 3–10 kHz @ 48 kHz — S1–S8 & Dayanıklılık & Başarı Tanımı",
        "-" * 120,
    ]
    for spec in specs:
        e = entries[spec.cid]
        sc = e["scenarios_3_10"]
        psf = e["psf"]["bands"]["band_3_10"]
        rob_z = sc["robustness_z"]
        rob_i2s = sc["robustness_i2s"]
        bp = rob_i2s.get("best_partition") or {}
        wp = rob_i2s.get("worst_partition") or {}
        cost_g = (sc.get("cost") or {}).get("methods", {}).get("gcc_ifft", {})
        verdicts_str = ", ".join(f"{k}:{v['label']}" for k, v in e["success_criteria"].items()) or "REF"
        summary_lines.append(
            f"{spec.cid:34s} | R={e['constraints']['r_max_actual_m']*1e3:5.1f}mm | Yapım={e['yapim_kolayligi']['sinif']}({e['yapim_kolayligi']['puan']}) "
            f"| PSF w={psf['mainlobe_width_true_deg']:5.2f}° PSL={psf['psl_worst_true_db']:6.2f}dB "
            f"| S1={sc['S1_snr20']['median_deg']:.2f}°(p90 {sc['S1_snr20']['p90_deg']:.2f}°) "
            f"| S2={sc['S2_snr0']['median_deg']:.2f}° "
            f"| S3=%{sc['S3_two_src_3d']['hit_rate']*100:4.1f}{_fmt_ci(sc['S3_two_src_3d']['wilson_ci95'], True)} "
            f"| S4=%{sc['S4_out_of_fov']['hit_rate']*100:4.1f}{_fmt_ci(sc['S4_out_of_fov']['wilson_ci95'], True)} "
            f"| S5={sc['S5_near_0p6m']['far_field']['median_deg']:.2f}°/{sc['S5_near_0p6m']['focused_0p6m']['median_deg']:.2f}° "
            f"| S8(ch{sc['S8_dead_mic']['worst_channel']})={sc['S8_dead_mic']['worst']['median_deg']:.2f}° "
            f"| z±1/±2={rob_z['z_pm_1mm']['median_deg']:.2f}°/{rob_z['z_pm_2mm']['median_deg']:.2f}° "
            f"| I2S(en iyi/kötü bölme)={bp.get('worst_pair_median_deg', 0):.2f}°/{wp.get('worst_pair_median_deg', 0):.2f}° "
            f"| UNOQ(tahmin)={cost_g.get('unoq_1c_ms_est', {}).get('beklenen_tahmin', '-')}ms "
            f"| Başarı=[{verdicts_str}]"
        )

    summary_lines.extend(["", "[B] Eşleştirilmiş İstatistikler (3–10 kHz @ 48 kHz; * = %95 GA sıfırı içermiyor)", "-" * 120])
    for spec in specs:
        e = entries[spec.cid]
        pv = e["paired_vs_pent10_3_10"]
        ref_lbl = "pent10_perfboard"
        if pv is None and e["paired_vs_tri8_3_10"] is not None:
            pv = e["paired_vs_tri8_3_10"]
            ref_lbl = "tri8_perfboard"
        if pv is None:
            continue
        summary_lines.append(
            f"{spec.cid:34s} vs {ref_lbl:16s} "
            f"| dS1={_fmt_diff(pv['S1'])} | dS2={_fmt_diff(pv['S2'])} "
            f"| dS3={_fmt_diff(pv['S3'], True)} (n10={pv['S3']['n10_cand_only']},n01={pv['S3']['n01_ref_only']}) "
            f"| dS4={_fmt_diff(pv['S4'], True)} (n10={pv['S4']['n10_cand_only']},n01={pv['S4']['n01_ref_only']})"
        )

    summary_lines.extend(["", "[C] 3–14 kHz @ 32 kHz Yüksek Bant (vs pent10_perfboard @ 3–10 kHz @ 48 kHz)", "-" * 120])
    for spec in specs:
        e = entries[spec.cid]
        if e["scenarios_3_14"] is None:
            continue
        sc = e["scenarios_3_14"]
        psf = e["psf"]["bands"]["band_3_14"]
        cr = e["cross_3_14_vs_pent10_3_10"]
        v33 = (e["success_criteria"].get("3.3") or {}).get("label", "—")
        summary_lines.append(
            f"{spec.cid:34s} @3-14k | PSF w={psf['mainlobe_width_true_deg']:5.2f}° PSL={psf['psl_worst_true_db']:6.2f}dB "
            f"| S1={sc['S1_snr20']['median_deg']:.2f}° | S2={sc['S2_snr0']['median_deg']:.2f}° "
            f"| S3=%{sc['S3_two_src_3d']['hit_rate']*100:4.1f}{_fmt_ci(sc['S3_two_src_3d']['wilson_ci95'], True)} "
            f"| S4=%{sc['S4_out_of_fov']['hit_rate']*100:4.1f}{_fmt_ci(sc['S4_out_of_fov']['wilson_ci95'], True)} "
            f"| vs pent10@3-10k: dS3={_fmt_diff(cr['S3'], True)} | dS4={_fmt_diff(cr['S4'], True)} | 3.3={v33}"
        )

    summary_lines.append(f"\nToplam süre: {time.perf_counter() - t_start:.1f} s")
    summary_text = "\n".join(summary_lines) + "\n"
    (out_dir / "validation_summary.log").write_text(summary_text, encoding="utf-8")
    print("\n" + summary_text, flush=True)

    payload = {
        "meta": {
            "n_trials": n_trials,
            "seed": seed,
            "quick": quick,
            "include_optimizer": include_optimizer,
            "candidate_order": [s.cid for s in specs],
            "elapsed_s": round(time.perf_counter() - t_start, 2),
        },
        "candidates": entries,
    }
    results_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f">>> Sonuçlar yazıldı: {results_path}", flush=True)
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description="Tur 2 finalist dizi doğrulaması (eşleştirilmiş N=200)")
    parser.add_argument("--quick", action="store_true", help="Hızlı doğrulama modu (n_trials=24, logs/quick_check/)")
    parser.add_argument("--n-trials", type=int, default=200, help="Deneme sayısı (varsayılan 200)")
    parser.add_argument("--seed", type=int, default=2026, help="Sabit sahne tohumu (varsayılan 2026)")
    parser.add_argument("--workers", type=int, default=4, help="Paralel işçi sayısı (varsayılan 4)")
    parser.add_argument("--include-optimizer", action="store_true", help="@optimizer/candidates/*.json adaylarını ekle")
    parser.add_argument("--optimizer-files", nargs="*", default=None, help="Belirli @optimizer JSON dosyalarını ekle")
    parser.add_argument("--force", action="store_true", help="Önbelleği yoksay ve yeniden hesapla")
    parser.add_argument("--skip-cost", action="store_true", help="Maliyet benchmark'ını atla")
    args = parser.parse_args()

    run_all(
        n_trials=args.n_trials,
        seed=args.seed,
        workers=args.workers,
        quick=args.quick,
        include_optimizer=args.include_optimizer,
        optimizer_files=args.optimizer_files,
        force=args.force,
        skip_cost=args.skip_cost,
    )


if __name__ == "__main__":
    main()
