"""Eşleştirilmiş (paired) N=200 doğrulama motoru, önbellek ve istatistiksel testler.

Tüm değerlendirmeler salt-okunur `layout_search.harness` bileşenlerini kullanır:
    - Sabit tohumlu `SceneSuite(n_trials=200, seed=2026)` (3–10 kHz @ 48 kHz ve 3–14 kHz @ 32 kHz)
    - `evaluate_scenarios` ile birebir özdeş simülasyon akışı + deneme bazlı ham vektörler
    - Aynı bant içinde eşleştirilmiş McNemar testi & eşleştirilmiş bootstrap fark %95 GA
    - Farklı bant karşılaştırmalarında (3.3 @ 3–14 kHz vs pent10 @ 3–10 kHz) iki örneklemli
      Fisher kesin testi & bootstrap fark %95 GA (bant/fs farkı açıkça işaretlenir)
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

import numpy as np
from scipy.stats import binomtest, fisher_exact

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from acam.beamformer import GridConfig, angle_between_deg  # noqa: E402
from layout_search.families.generators import compute_buildability  # noqa: E402
from layout_search.harness import (  # noqa: E402
    PITCH_M,
    PRIMARY_GRID,
    SceneSuite,
    benchmark_cost,
    check_constraints,
    evaluate_i2s_pairings,
    evaluate_psf,
    evaluate_z_robustness,
    get_reference,
    holes_to_pos,
    load_candidate_json,
    summarize_errors,
    verify_candidate_json,
    wilson_ci,
)
from layout_search.harness.beamforming import WeightingType  # noqa: E402
from layout_search.harness.scenarios import (  # noqa: E402
    _add_noise_and_gain,
    _make_bf,
    _match_two_peaks,
    _simulate_room_raw,
)

FAMILIES_CAND_DIR = REPO_ROOT / "layout_search" / "families" / "candidates"
OPTIMIZER_CAND_DIR = REPO_ROOT / "layout_search" / "optimizer" / "candidates"
VALIDATE_DIR = REPO_ROOT / "layout_search" / "validate"


@dataclass(frozen=True)
class CandidateSpec:
    """Doğrulanacak bir referans veya aday yerleşimin tanımı."""

    cid: str
    label: str
    source: str  # "reference", "families", "optimizer"
    target: str  # "ref", "3.1", "3.2", "3.3", "3.4"
    r_max_m: float
    expected_m: int
    camera_mode: str  # "top" | "center"
    ref_name: str | None = None
    json_path: str | None = None
    eval_3_14: bool = False
    note: str = ""


def build_default_phase1_candidates() -> list[CandidateSpec]:
    """Faz 1: 4 standart referans + @families finalist adayları."""
    return [
        # ---- Referanslar (4) ----
        CandidateSpec(
            cid="pent10_perfboard",
            label="pent10_perfboard (Ref R≤10)",
            source="reference",
            target="ref",
            r_max_m=0.10,
            expected_m=6,
            camera_mode="top",
            ref_name="pent10_perfboard",
            eval_3_14=True,
            note="Ana 6-mik referansı (188×180 mm, R≤10 cm)",
        ),
        CandidateSpec(
            cid="tur1_pareto_perfboard",
            label="tur1_pareto_perfboard (Ref Tur1)",
            source="reference",
            target="ref",
            r_max_m=0.10,
            expected_m=6,
            camera_mode="top",
            ref_name="tur1_pareto_perfboard",
            eval_3_14=False,
            note="Tur 1 kesin Pareto kazananı (2,54 mm oturtulmuş)",
        ),
        CandidateSpec(
            cid="pent8_perfboard",
            label="pent8_perfboard (Ref R≤8)",
            source="reference",
            target="3.2",
            r_max_m=0.08,
            expected_m=6,
            camera_mode="top",
            json_path=str(FAMILIES_CAND_DIR / "32_r8_top_yuksek_yapim.json"),
            eval_3_14=False,
            note="Kompakt düzenli beşgen+merkez R≤8 cm referansı (32_r8_top_yuksek_yapim)",
        ),
        CandidateSpec(
            cid="tri8_perfboard",
            label="tri8_perfboard (Ref 4-mik)",
            source="reference",
            target="ref_m4",
            r_max_m=0.08,
            expected_m=4,
            camera_mode="top",
            ref_name="tri8_perfboard",
            eval_3_14=False,
            note="4-mikrofon yedek planı referansı (R≤8 cm)",
        ),
        # ---- @families adayları (7) ----
        CandidateSpec(
            cid="fam_31_r10_center_yuksek_yapim",
            label="fam 31_r10_center_yuksek_yapim (5c_yildiz_6)",
            source="families",
            target="3.1",
            r_max_m=0.10,
            expected_m=6,
            camera_mode="center",
            json_path=str(FAMILIES_CAND_DIR / "31_r10_center_yuksek_yapim.json"),
            eval_3_14=True,
            note="Sıfır paralaks + Yüksek yapım (7/10), 3–14 kHz'de güçlü",
        ),
        CandidateSpec(
            cid="fam_31_r10_center_en_iyi",
            label="fam 31_r10_center_en_iyi (2b_golomb_halka)",
            source="families",
            target="3.1",
            r_max_m=0.10,
            expected_m=6,
            camera_mode="center",
            json_path=str(FAMILIES_CAND_DIR / "31_r10_center_en_iyi.json"),
            eval_3_14=False,
            note="Sıfır paralaks, dar hüzme (w=12,00°)",
        ),
        CandidateSpec(
            cid="fam_32_r8_top_kompakt",
            label="fam 32_r8_top_kompakt (5b_yildiz_1_5)",
            source="families",
            target="3.2",
            r_max_m=0.08,
            expected_m=6,
            camera_mode="top",
            json_path=str(FAMILIES_CAND_DIR / "32_r8_top_kompakt.json"),
            eval_3_14=False,
            note="R≤8 cm top, düşük yan lob/sızıntı (-6,14/-6,11 dB)",
        ),
        CandidateSpec(
            cid="fam_32_r8_center_kompakt",
            label="fam 32_r8_center_kompakt (2b_golomb_halka)",
            source="families",
            target="3.2",
            r_max_m=0.08,
            expected_m=6,
            camera_mode="center",
            json_path=str(FAMILIES_CAND_DIR / "32_r8_center_kompakt.json"),
            eval_3_14=False,
            note="R≤8 cm sıfır paralaks, dar hüzme (w=14,86°)",
        ),
        CandidateSpec(
            cid="fam_33_r7_top_3_14khz",
            label="fam 33_r7_top_3_14khz (5c_yildiz_6)",
            source="families",
            target="3.3",
            r_max_m=0.07,
            expected_m=6,
            camera_mode="top",
            json_path=str(FAMILIES_CAND_DIR / "33_r7_top_3_14khz.json"),
            eval_3_14=True,
            note="R≤7 cm 3–14 kHz adayı (Orta 6/10, 149×152 mm)",
        ),
        CandidateSpec(
            cid="fam_33_r7_center_3_14khz",
            label="fam 33_r7_center_3_14khz (2b_golomb_halka)",
            source="families",
            target="3.3",
            r_max_m=0.07,
            expected_m=6,
            camera_mode="center",
            json_path=str(FAMILIES_CAND_DIR / "33_r7_center_3_14khz.json"),
            eval_3_14=True,
            note="R≤7 cm 3–14 kHz sıfır paralaks adayı (157×152 mm)",
        ),
        CandidateSpec(
            cid="fam_34_m4_r8_center_yedek",
            label="fam 34_m4_r8_center_yedek (7e_duzensiz_halka_4)",
            source="families",
            target="3.4",
            r_max_m=0.08,
            expected_m=4,
            camera_mode="center",
            json_path=str(FAMILIES_CAND_DIR / "34_m4_r8_center_yedek.json"),
            eval_3_14=False,
            note="4-mik R≤8 cm sıfır paralaks yedek planı (w=14,84°)",
        ),
    ]


def _geometry_fingerprint(holes_col_row: Sequence[Sequence[int]], pos_m: np.ndarray) -> str:
    payload = json.dumps(
        {
            "holes": [[int(c), int(r)] for c, r in holes_col_row],
            "pos": np.round(pos_m, 6).tolist(),
        },
        sort_keys=True,
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:16]


def verify_and_load_candidate(spec: CandidateSpec) -> dict[str, Any]:
    """Adayı yükler; JSON ise `verify_candidate_json`, referans ise `check_constraints`+PSF ile doğrular."""
    if spec.ref_name is not None:
        ref = get_reference(spec.ref_name)
        assert ref.holes_col_row is not None, f"Referans ızgarada olmalı: {spec.ref_name}"
        holes = np.asarray(ref.holes_col_row, dtype=np.int64)
        pos = holes_to_pos(holes, pitch_m=PITCH_M)
        max_pos_diff = float(np.max(np.abs(pos - ref.mics_m)))
        constraints = check_constraints(
            pos,
            r_max_m=spec.r_max_m,
            camera_mode=spec.camera_mode,  # type: ignore[arg-type]
            expected_m=spec.expected_m,
            require_grid=True,
        )
        psf = evaluate_psf(pos)
        build = compute_buildability(holes)
        verify_info = {
            "source_type": "harness_reference",
            "ref_name": spec.ref_name,
            "valid": bool(constraints["valid"] and max_pos_diff <= 1e-6),
            "constraints_valid": bool(constraints["valid"]),
            "violations": constraints["violations"],
            "pos_matches_holes": bool(max_pos_diff <= 1e-6),
            "max_pos_diff_from_holes_m": max_pos_diff,
            "metrics_match": True,
            "max_metric_diff": 0.0,
        }
        stored_i2s = None
    elif spec.json_path is not None:
        p = Path(spec.json_path)
        raw_json = load_candidate_json(p)
        v = verify_candidate_json(
            p,
            r_max_m=spec.r_max_m,
            camera_mode=spec.camera_mode,  # type: ignore[arg-type]
            expected_m=spec.expected_m,
        )
        holes = np.asarray(raw_json["holes_col_row"], dtype=np.int64)
        pos = holes_to_pos(holes, pitch_m=PITCH_M)
        constraints = v["constraints"]
        psf = v["recomputed_psf"]
        build = compute_buildability(holes)
        max_mdiff = max(v["metric_diffs"].values()) if v["metric_diffs"] else 0.0
        verify_info = {
            "source_type": "candidate_json",
            "json_path": str(p),
            "json_name": raw_json.get("name", p.stem),
            "valid": bool(v["valid"]),
            "constraints_valid": bool(v["constraints_valid"]),
            "violations": v["violations"],
            "pos_matches_holes": bool(v["pos_matches_holes"]),
            "max_pos_diff_from_holes_m": float(v["max_pos_diff_from_holes_m"]),
            "metrics_match": bool(v["metrics_match"]),
            "max_metric_diff": float(max_mdiff),
        }
        stored_i2s = raw_json.get("i2s_pairs")
    else:
        raise ValueError(f"Ne ref_name ne json_path verilmiş: {spec.cid}")

    return {
        "spec": {
            "cid": spec.cid,
            "label": spec.label,
            "source": spec.source,
            "target": spec.target,
            "r_max_m": spec.r_max_m,
            "expected_m": spec.expected_m,
            "camera_mode": spec.camera_mode,
            "ref_name": spec.ref_name,
            "json_path": spec.json_path,
            "eval_3_14": spec.eval_3_14,
            "note": spec.note,
        },
        "holes_col_row": holes.tolist(),
        "mics_m": pos.tolist(),
        "fingerprint": _geometry_fingerprint(holes.tolist(), pos),
        "verify": verify_info,
        "constraints": constraints,
        "psf": psf,
        "yapim_kolayligi": build,
        "stored_i2s_pairs": stored_i2s,
    }


# ------------------------------------------------------------------ Eşleştirilmiş senaryo + ham vektör motoru
def evaluate_scenarios_with_raw(
    pos_m: np.ndarray,
    suite: SceneSuite,
    weighting: WeightingType = "stft_phat",
    remove_diag: bool = False,
    gain_mismatch_db: float = 1.0,
    pos_error_m: float = 0.001,
    include_s3_az: bool = False,
    include_robustness: bool = True,
    include_cost: bool = False,
    grid: GridConfig = PRIMARY_GRID,
) -> dict[str, Any]:
    """`layout_search.harness.evaluate_scenarios` ile birebir özdeş koşu + eşleştirilmiş ham vektörler."""
    t0 = time.perf_counter()
    pos = np.asarray(pos_m, dtype=np.float64)
    M = int(pos.shape[0])

    # ---- S1, S2, S8 ----
    bf = _make_bf(pos, suite, weighting=weighting, remove_diag=remove_diag, grid=grid)
    bfs_dead = [
        _make_bf(np.delete(pos, m, axis=0), suite, weighting=weighting, remove_diag=remove_diag, grid=grid)
        for m in range(M)
    ]

    e1: list[float] = []
    e2: list[float] = []
    e8_per_ch: list[list[float]] = [[] for _ in range(M)]

    for u, sig, seed in zip(suite.s1_dirs, suite.s1_sigs, suite.s1_seeds):
        rng = np.random.default_rng(seed)
        if pos_error_m > 0.0:
            d = rng.standard_normal(pos.shape)
            d[:, 2] = 0.0
            true_pos = pos + (pos_error_m / np.sqrt(2.0)) * d
        else:
            true_pos = pos

        x_raw = _simulate_room_raw(
            sig, 2.0 * u, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        x1 = _add_noise_and_gain(
            x_raw, snr_db=20.0, gain_mismatch_db=gain_mismatch_db, rng=np.random.default_rng(seed + 1)
        )
        e1.append(float(angle_between_deg(bf.peak(bf.process(x1))["dir"], u)))

        x2 = _add_noise_and_gain(
            x_raw, snr_db=0.0, gain_mismatch_db=gain_mismatch_db, rng=np.random.default_rng(seed + 2)
        )
        e2.append(float(angle_between_deg(bf.peak(bf.process(x2))["dir"], u)))

        for m in range(M):
            xm = np.delete(x1, m, axis=0)
            e8_per_ch[m].append(float(angle_between_deg(bfs_dead[m].peak(bfs_dead[m].process(xm))["dir"], u)))

    per_ch_summary = {f"ch{m}": summarize_errors(e8_per_ch[m]) for m in range(M)}
    worst_m = max(range(M), key=lambda m: per_ch_summary[f"ch{m}"]["median_deg"])
    s8_dict = {
        "worst_channel": int(worst_m),
        "worst": per_ch_summary[f"ch{worst_m}"],
        "per_channel": per_ch_summary,
    }

    # ---- S3 (3B 12–20°) ----
    def _run_s3(sep_mode: str) -> tuple[dict, list[bool], list[float]]:
        items = suite.s3_3d if sep_mode == "true_3d" else suite.s3_az
        hits: list[bool] = []
        max_errs: list[float] = []
        seps: list[float] = []
        for u1, u2, s1, s2, sep, seed in items:
            rng = np.random.default_rng(seed)
            if pos_error_m > 0.0:
                d = rng.standard_normal(pos.shape)
                d[:, 2] = 0.0
                true_pos = pos + (pos_error_m / np.sqrt(2.0)) * d
            else:
                true_pos = pos
            x1 = _simulate_room_raw(
                s1, 2.0 * u1, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
            )
            x2 = _simulate_room_raw(
                s2, 2.5 * u2, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
            )
            x_mix = x1 + np.float32(0.5) * x2
            x = _add_noise_and_gain(
                x_mix, snr_db=20.0, gain_mismatch_db=gain_mismatch_db, rng=np.random.default_rng(seed + 11)
            )
            h = bf.process(x)
            pks = bf.top_peaks(h, k=2, min_sep_deg=6.0)
            hit, max_err = _match_two_peaks(pks, u1, u2, thresh_deg=5.0)
            hits.append(bool(hit))
            if np.isfinite(max_err):
                max_errs.append(float(max_err))
            seps.append(float(sep))
        k = int(sum(hits))
        n = len(hits)
        rate, lo, hi = wilson_ci(k, n)
        summary = {
            "sep_mode": sep_mode,
            "k": k,
            "n": n,
            "hit_rate": round(rate, 4),
            "wilson_ci95": [round(lo, 4), round(hi, 4)],
            "mean_sep3d_deg": round(float(np.mean(seps)), 2),
            "matched_pair_max_err": summarize_errors(max_errs) if max_errs else None,
        }
        return summary, hits, max_errs

    s3_3d_dict, s3_3d_hits, s3_3d_max_errs = _run_s3("true_3d")

    # ---- S4 (FOV dışı güçlü + içeride -6 dB) ----
    s4_hits: list[bool] = []
    s4_errs: list[float] = []
    for u_out, u_in, s_out, s_in, seed in suite.s4:
        rng = np.random.default_rng(seed)
        if pos_error_m > 0.0:
            d = rng.standard_normal(pos.shape)
            d[:, 2] = 0.0
            true_pos = pos + (pos_error_m / np.sqrt(2.0)) * d
        else:
            true_pos = pos
        x_out = _simulate_room_raw(
            s_out, 2.0 * u_out, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        x_in = _simulate_room_raw(
            s_in, 2.0 * u_in, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        x_mix = x_out + np.float32(0.5) * x_in
        x = _add_noise_and_gain(
            x_mix, snr_db=20.0, gain_mismatch_db=gain_mismatch_db, rng=np.random.default_rng(seed + 17)
        )
        err = float(angle_between_deg(bf.peak(bf.process(x))["dir"], u_in))
        s4_errs.append(err)
        s4_hits.append(bool(err < 5.0))

    s4_k = int(sum(s4_hits))
    s4_n = len(s4_hits)
    s4_rate, s4_lo, s4_hi = wilson_ci(s4_k, s4_n)
    s4_dict = {
        "k": s4_k,
        "n": s4_n,
        "hit_rate": round(s4_rate, 4),
        "wilson_ci95": [round(s4_lo, 4), round(s4_hi, 4)],
        "error": summarize_errors(s4_errs),
    }

    # ---- S5 (0,6 m yakın alan) ----
    bf_near = _make_bf(pos, suite, weighting=weighting, remove_diag=remove_diag, focus_distance=0.6, grid=grid)
    e5_far: list[float] = []
    e5_near: list[float] = []
    for u, sig, seed in zip(suite.s5_dirs, suite.s5_sigs, suite.s5_seeds):
        rng = np.random.default_rng(seed)
        if pos_error_m > 0.0:
            d = rng.standard_normal(pos.shape)
            d[:, 2] = 0.0
            true_pos = pos + (pos_error_m / np.sqrt(2.0)) * d
        else:
            true_pos = pos
        x_raw = _simulate_room_raw(
            sig, 0.6 * u, true_pos, suite.fs, suite.room_dim, suite.array_center, suite.e_abs, suite.max_order
        )
        x = _add_noise_and_gain(
            x_raw, snr_db=20.0, gain_mismatch_db=gain_mismatch_db, rng=np.random.default_rng(seed + 23)
        )
        e5_far.append(float(angle_between_deg(bf.peak(bf.process(x))["dir"], u)))
        e5_near.append(float(angle_between_deg(bf_near.peak(bf_near.process(x))["dir"], u)))

    s5_dict = {
        "far_field": summarize_errors(e5_far),
        "focused_0p6m": summarize_errors(e5_near),
    }

    out: dict[str, Any] = {
        "meta": {
            "n_trials": suite.n_trials,
            "fs": suite.fs,
            "band_hz": list(suite.band),
            "rt60_s": suite.rt60,
            "room_dim_m": list(suite.room_dim),
            "array_center_m": list(suite.array_center),
            "weighting": weighting,
            "remove_diag": remove_diag,
            "seed": suite.seed,
        },
        "S1_snr20": summarize_errors(e1),
        "S2_snr0": summarize_errors(e2),
        "S3_two_src_3d": s3_3d_dict,
        "S4_out_of_fov": s4_dict,
        "S5_near_0p6m": s5_dict,
        "S8_dead_mic": s8_dict,
        "raw": {
            "s1_errs": [round(x, 5) for x in e1],
            "s2_errs": [round(x, 5) for x in e2],
            "s3_3d_hits": [int(x) for x in s3_3d_hits],
            "s4_hits": [int(x) for x in s4_hits],
            "s4_errs": [round(x, 5) for x in s4_errs],
            "s5_far_errs": [round(x, 5) for x in e5_far],
            "s5_near_errs": [round(x, 5) for x in e5_near],
            "s8_worst_errs": [round(x, 5) for x in e8_per_ch[worst_m]],
        },
    }

    if include_s3_az:
        s3_az_dict, s3_az_hits, _ = _run_s3("az_only")
        out["S3_two_src_az"] = s3_az_dict
        out["raw"]["s3_az_hits"] = [int(x) for x in s3_az_hits]

    if include_robustness:
        out["robustness_z"] = evaluate_z_robustness(
            pos, suite, dz_mm_list=(1.0, 2.0), weighting=weighting, remove_diag=remove_diag, grid=grid
        )
        out["robustness_i2s"] = evaluate_i2s_pairings(
            pos, suite, k_samples=1, weighting=weighting, remove_diag=remove_diag, grid=grid
        )

    if include_cost:
        out["cost"] = benchmark_cost(
            pos, fs=suite.fs, band=suite.band, weighting=weighting, remove_diag=remove_diag, grid=grid
        )

    out["meta"]["elapsed_s"] = round(time.perf_counter() - t0, 2)
    return out


def cache_path_for(
    cache_root: Path,
    cid: str,
    band_key: str,
    n_trials: int,
    seed: int,
) -> Path:
    return cache_root / f"{band_key}_n{n_trials}_s{seed}" / f"{cid}.json"


def evaluate_candidate_cached(
    loaded: dict[str, Any],
    suite: SceneSuite,
    band_key: str,
    cache_root: Path,
    include_cost: bool = False,
    force: bool = False,
) -> dict[str, Any]:
    """Adayı disk önbelleğinden okur veya önbellek yoksa/geometri değiştiyse hesaplayıp kaydeder."""
    cid = loaded["spec"]["cid"]
    fp = loaded["fingerprint"]
    cpath = cache_path_for(cache_root, cid, band_key, suite.n_trials, suite.seed)
    if not force and cpath.exists():
        cached = json.loads(cpath.read_text(encoding="utf-8"))
        if cached.get("fingerprint") == fp and cached.get("band_key") == band_key:
            cached["from_cache"] = True
            return cached

    pos = np.asarray(loaded["mics_m"], dtype=np.float64)
    sc = evaluate_scenarios_with_raw(
        pos,
        suite=suite,
        weighting="stft_phat",
        remove_diag=False,
        include_s3_az=False,
        include_robustness=True,
        include_cost=include_cost,
    )
    record = {
        "cid": cid,
        "band_key": band_key,
        "fingerprint": fp,
        "from_cache": False,
        "scenarios": sc,
    }
    cpath.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = cpath.with_suffix(".json.tmp")
    tmp_path.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    os.replace(tmp_path, cpath)
    return record


# ------------------------------------------------------------------ Eşleştirilmiş & İki-Örneklemli İstatistikler
def mcnemar_paired_binary(
    cand_hits: Sequence[int | bool],
    ref_hits: Sequence[int | bool],
    n_boot: int = 4000,
    alpha: float = 0.05,
    seed: int = 2026,
) -> dict[str, Any]:
    """Aynı N sahnede ikili (0/1) başarı için kesin McNemar testi + eşleştirilmiş bootstrap fark GA."""
    c = np.asarray(cand_hits, dtype=np.int8)
    r = np.asarray(ref_hits, dtype=np.int8)
    if c.shape != r.shape or c.ndim != 1 or c.size == 0:
        raise ValueError(f"Eşleştirilmiş vektörler aynı uzunlukta olmalı: {c.shape} vs {r.shape}")
    n = int(c.size)
    n11 = int(np.sum((c == 1) & (r == 1)))
    n10 = int(np.sum((c == 1) & (r == 0)))  # aday başarılı, referans başarısız
    n01 = int(np.sum((c == 0) & (r == 1)))  # aday başarısız, referans başarılı
    n00 = int(np.sum((c == 0) & (r == 0)))
    discordant = n10 + n01
    p_val = float(binomtest(min(n10, n01), discordant, 0.5, alternative="two-sided").pvalue) if discordant > 0 else 1.0

    diff_vec = (c - r).astype(np.float64)
    delta = float(np.mean(diff_vec))
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    boots = np.mean(diff_vec[idx], axis=1)
    lo, hi = np.percentile(boots, [100.0 * alpha / 2.0, 100.0 * (1.0 - alpha / 2.0)])
    ci_excludes_zero = bool(lo > 0.0 or hi < 0.0)
    return {
        "test": "mcnemar_exact_paired",
        "paired": True,
        "n": n,
        "n11": n11,
        "n10_cand_only": n10,
        "n01_ref_only": n01,
        "n00": n00,
        "cand_rate": round(float(np.mean(c)), 4),
        "ref_rate": round(float(np.mean(r)), 4),
        "diff_rate": round(delta, 4),
        "diff_ci95": [round(float(lo), 4), round(float(hi), 4)],
        "p_value": round(p_val, 6),
        "ci_excludes_zero": ci_excludes_zero,
        "statistically_better": bool(lo > 0.0),
        "statistically_worse": bool(hi < 0.0),
    }


def paired_bootstrap_median_diff(
    cand_errs: Sequence[float],
    ref_errs: Sequence[float],
    n_boot: int = 4000,
    alpha: float = 0.05,
    seed: int = 2026,
) -> dict[str, Any]:
    """Aynı N sahnede medyan açı hatası farkı (cand - ref) için eşleştirilmiş bootstrap %95 GA.

    Negatif fark adayın daha küçük hata (daha iyi) ürettiğini gösterir.
    """
    c = np.asarray(cand_errs, dtype=np.float64)
    r = np.asarray(ref_errs, dtype=np.float64)
    if c.shape != r.shape or c.ndim != 1 or c.size == 0:
        raise ValueError(f"Eşleştirilmiş vektörler aynı uzunlukta olmalı: {c.shape} vs {r.shape}")
    n = int(c.size)
    med_c = float(np.median(c))
    med_r = float(np.median(r))
    diff = med_c - med_r
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    boots = np.median(c[idx], axis=1) - np.median(r[idx], axis=1)
    lo, hi = np.percentile(boots, [100.0 * alpha / 2.0, 100.0 * (1.0 - alpha / 2.0)])
    ci_excludes_zero = bool(lo > 0.0 or hi < 0.0)
    return {
        "test": "paired_bootstrap_median_diff",
        "paired": True,
        "n": n,
        "cand_median_deg": round(med_c, 4),
        "ref_median_deg": round(med_r, 4),
        "diff_deg": round(diff, 4),
        "diff_ci95_deg": [round(float(lo), 4), round(float(hi), 4)],
        "ci_excludes_zero": ci_excludes_zero,
        "statistically_better": bool(hi < 0.0),
        "statistically_worse": bool(lo > 0.0),
    }


def unpaired_bootstrap_binary_diff(
    cand_hits: Sequence[int | bool],
    ref_hits: Sequence[int | bool],
    n_boot: int = 4000,
    alpha: float = 0.05,
    seed: int = 2026,
) -> dict[str, Any]:
    """Farklı bant/fs (ör. 3–14 kHz @ 32 kHz vs 3–10 kHz @ 48 kHz) için bağımsız Fisher + bootstrap fark GA."""
    c = np.asarray(cand_hits, dtype=np.int8)
    r = np.asarray(ref_hits, dtype=np.int8)
    nc, nr = int(c.size), int(r.size)
    kc, kr = int(np.sum(c)), int(np.sum(r))
    _, p_val = fisher_exact([[kc, nc - kc], [kr, nr - kr]], alternative="two-sided")
    diff = float(np.mean(c) - np.mean(r))
    rng = np.random.default_rng(seed)
    bc = np.mean(c[rng.integers(0, nc, size=(n_boot, nc))], axis=1)
    br = np.mean(r[rng.integers(0, nr, size=(n_boot, nr))], axis=1)
    boots = bc - br
    lo, hi = np.percentile(boots, [100.0 * alpha / 2.0, 100.0 * (1.0 - alpha / 2.0)])
    return {
        "test": "fisher_exact_unpaired_cross_band",
        "paired": False,
        "n_cand": nc,
        "n_ref": nr,
        "cand_rate": round(float(np.mean(c)), 4),
        "ref_rate": round(float(np.mean(r)), 4),
        "diff_rate": round(diff, 4),
        "diff_ci95": [round(float(lo), 4), round(float(hi), 4)],
        "p_value": round(float(p_val), 6),
        "ci_excludes_zero": bool(lo > 0.0 or hi < 0.0),
        "statistically_better": bool(lo > 0.0),
        "statistically_worse": bool(hi < 0.0),
    }


def unpaired_bootstrap_median_diff(
    cand_errs: Sequence[float],
    ref_errs: Sequence[float],
    n_boot: int = 4000,
    alpha: float = 0.05,
    seed: int = 2026,
) -> dict[str, Any]:
    """Farklı bant/fs için iki örneklemli medyan farkı bootstrap %95 GA."""
    c = np.asarray(cand_errs, dtype=np.float64)
    r = np.asarray(ref_errs, dtype=np.float64)
    nc, nr = int(c.size), int(r.size)
    med_c, med_r = float(np.median(c)), float(np.median(r))
    diff = med_c - med_r
    rng = np.random.default_rng(seed)
    bc = np.median(c[rng.integers(0, nc, size=(n_boot, nc))], axis=1)
    br = np.median(r[rng.integers(0, nr, size=(n_boot, nr))], axis=1)
    boots = bc - br
    lo, hi = np.percentile(boots, [100.0 * alpha / 2.0, 100.0 * (1.0 - alpha / 2.0)])
    return {
        "test": "unpaired_bootstrap_median_diff_cross_band",
        "paired": False,
        "n_cand": nc,
        "n_ref": nr,
        "cand_median_deg": round(med_c, 4),
        "ref_median_deg": round(med_r, 4),
        "diff_deg": round(diff, 4),
        "diff_ci95_deg": [round(float(lo), 4), round(float(hi), 4)],
        "ci_excludes_zero": bool(lo > 0.0 or hi < 0.0),
        "statistically_better": bool(hi < 0.0),
        "statistically_worse": bool(lo > 0.0),
    }


# ------------------------------------------------------------------ Başarı Tanımları (3.1 – 3.4)
def evaluate_success_criteria(
    entry: dict[str, Any],
    ref_pent10_3_10: dict[str, Any],
    ref_tri8_3_10: dict[str, Any],
) -> dict[str, Any]:
    """Aday için 3.1, 3.2, 3.3, 3.4 başarı tanımlarını nesnel EVET/HAYIR olarak denetler."""
    spec = entry["spec"]
    c = entry["constraints"]
    psf_310 = entry["psf"]["bands"]["band_3_10"]
    psf_314 = entry["psf"]["bands"]["band_3_14"]
    sc_310 = entry["scenarios_3_10"]
    sc_314 = entry.get("scenarios_3_14")
    p10_psf = ref_pent10_3_10["psf"]["bands"]["band_3_10"]
    p10_sc = ref_pent10_3_10["scenarios_3_10"]
    t8_psf = ref_tri8_3_10["psf"]["bands"]["band_3_10"]
    t8_sc = ref_tri8_3_10["scenarios_3_10"]

    M = int(c["M"])
    r_mm = float(c["r_max_actual_m"]) * 1e3
    valid_geom = bool(entry["verify"]["valid"])
    paired_vs_p10 = entry.get("paired_vs_pent10_3_10") or {}
    paired_vs_t8 = entry.get("paired_vs_tri8_3_10") or {}
    cross_vs_p10 = entry.get("cross_3_14_vs_pent10_3_10") or {}

    verdicts: dict[str, Any] = {}

    # ---- 3.1: R <= 10, tüm PSF ölçütlerinde pent10'u geçer + (gerçek PSL >= 1 dB iyi VEYA S3/S4 GA çakışmasız iyi) ----
    if M == 6 and r_mm <= 100.0 + 1e-6 and spec["cid"] != "pent10_perfboard":
        tol = 1e-6
        beats_w = psf_310["mainlobe_width_true_deg"] <= p10_psf["mainlobe_width_true_deg"] + tol
        beats_psl_w = psf_310["psl_worst_true_db"] <= p10_psf["psl_worst_true_db"] + tol
        beats_psl_m = psf_310["psl_mean_true_db"] <= p10_psf["psl_mean_true_db"] + tol
        beats_leak = psf_310["fov_leak_worst_true_db"] <= p10_psf["fov_leak_worst_true_db"] + tol
        strict_any = (
            psf_310["mainlobe_width_true_deg"] < p10_psf["mainlobe_width_true_deg"] - 1e-4
            or psf_310["psl_worst_true_db"] < p10_psf["psl_worst_true_db"] - 1e-4
            or psf_310["fov_leak_worst_true_db"] < p10_psf["fov_leak_worst_true_db"] - 1e-4
        )
        all_psf_better = bool(beats_w and beats_psl_w and beats_psl_m and beats_leak and strict_any)
        psl_gain_db = float(p10_psf["psl_worst_true_db"] - psf_310["psl_worst_true_db"])
        psl_1db = bool(psl_gain_db >= 1.0)
        s3_ci_nonoverlap = bool(
            sc_310["S3_two_src_3d"]["wilson_ci95"][0] > p10_sc["S3_two_src_3d"]["wilson_ci95"][1]
        )
        s4_ci_nonoverlap = bool(
            sc_310["S4_out_of_fov"]["wilson_ci95"][0] > p10_sc["S4_out_of_fov"]["wilson_ci95"][1]
        )
        s3_paired_better = bool((paired_vs_p10.get("S3") or {}).get("statistically_better", False))
        s4_paired_better = bool((paired_vs_p10.get("S4") or {}).get("statistically_better", False))
        pass_31_strict = bool(valid_geom and all_psf_better and (psl_1db or s3_ci_nonoverlap or s4_ci_nonoverlap))
        pass_31_paired = bool(valid_geom and all_psf_better and (psl_1db or s3_paired_better or s4_paired_better))
        verdicts["3.1"] = {
            "pass": pass_31_strict,
            "pass_with_paired_diff": pass_31_paired,
            "label": "EVET" if pass_31_strict else "HAYIR",
            "checks": {
                "valid_geom": valid_geom,
                "all_psf_better": all_psf_better,
                "beats_w": beats_w,
                "beats_psl_worst": beats_psl_w,
                "beats_psl_mean": beats_psl_m,
                "beats_leak": beats_leak,
                "psl_gain_db": round(psl_gain_db, 3),
                "psl_gain_ge_1db": psl_1db,
                "s3_wilson_nonoverlap_better": s3_ci_nonoverlap,
                "s4_wilson_nonoverlap_better": s4_ci_nonoverlap,
                "s3_paired_better": s3_paired_better,
                "s4_paired_better": s4_paired_better,
            },
        }

    # ---- 3.2: R <= 8, leke <= 16° (3–10 kHz), S1 medyan <= 1°, S4 >= pent10 S4 Wilson alt sınırı ----
    if M == 6 and r_mm <= 80.0 + 1e-6:
        w_ok = bool(psf_310["mainlobe_width_true_deg"] <= 16.0)
        s1_ok = bool(sc_310["S1_snr20"]["median_deg"] <= 1.0)
        p10_s4_lo = float(p10_sc["S4_out_of_fov"]["wilson_ci95"][0])
        s4_ok = bool(sc_310["S4_out_of_fov"]["hit_rate"] >= p10_s4_lo)
        pass_32 = bool(valid_geom and w_ok and s1_ok and s4_ok)
        verdicts["3.2"] = {
            "pass": pass_32,
            "label": "EVET" if pass_32 else "HAYIR",
            "checks": {
                "valid_geom": valid_geom,
                "r_max_mm": round(r_mm, 2),
                "w_3_10_le_16": w_ok,
                "w_3_10_deg": round(psf_310["mainlobe_width_true_deg"], 2),
                "s1_med_le_1": s1_ok,
                "s1_med_deg": sc_310["S1_snr20"]["median_deg"],
                "s4_ge_pent10_wilson_lo": s4_ok,
                "s4_rate": sc_310["S4_out_of_fov"]["hit_rate"],
                "pent10_s4_wilson_lo": p10_s4_lo,
            },
        }

    # ---- 3.3: R <= 7 @ 3–14 kHz vs pent10 @ 3–10 kHz (denk veya iyi) ----
    if M == 6 and r_mm <= 70.0 + 1e-6 and sc_314 is not None:
        # "Denk veya iyi": S1 <= 1.0° (veya pent10 üst sınırından kötü değil), S3 ve S4 pent10 Wilson alt sınırında veya üstünde,
        # ve 3–14 kHz PSF'de PSL <= pent10 3–10 kHz PSL + 0.1 dB ve w <= pent10 3–10 kHz w + 1.0° (açıkça alt-kontroller verilir)
        p10_s3_lo = float(p10_sc["S3_two_src_3d"]["wilson_ci95"][0])
        p10_s4_lo = float(p10_sc["S4_out_of_fov"]["wilson_ci95"][0])
        s1_ok = bool(sc_314["S1_snr20"]["median_deg"] <= max(1.0, float(p10_sc["S1_snr20"]["median_ci95_deg"][1])))
        s3_ok = bool(sc_314["S3_two_src_3d"]["hit_rate"] >= p10_s3_lo)
        s4_ok = bool(sc_314["S4_out_of_fov"]["hit_rate"] >= p10_s4_lo)
        psl_ok = bool(psf_314["psl_worst_true_db"] <= p10_psf["psl_worst_true_db"] + 0.1)
        w_strict = bool(psf_314["mainlobe_width_true_deg"] <= p10_psf["mainlobe_width_true_deg"])
        w_equiv = bool(psf_314["mainlobe_width_true_deg"] <= p10_psf["mainlobe_width_true_deg"] + 1.0)
        # Oda senaryolarında (S1, S3, S4) denk/iyi + PSF PSL denk/iyi + leke denk (<= +1.0°)
        pass_33 = bool(valid_geom and s1_ok and s3_ok and s4_ok and psl_ok and w_equiv)
        verdicts["3.3"] = {
            "pass": pass_33,
            "label": "EVET" if pass_33 else "HAYIR",
            "band_note": "Aday 3–14 kHz @ 32 kHz vs pent10_perfboard 3–10 kHz @ 48 kHz",
            "checks": {
                "valid_geom": valid_geom,
                "r_max_mm": round(r_mm, 2),
                "w_3_14_deg": round(psf_314["mainlobe_width_true_deg"], 2),
                "pent10_w_3_10_deg": round(p10_psf["mainlobe_width_true_deg"], 2),
                "w_strict_le_pent10": w_strict,
                "w_within_1deg": w_equiv,
                "psl_3_14_db": round(psf_314["psl_worst_true_db"], 2),
                "pent10_psl_3_10_db": round(p10_psf["psl_worst_true_db"], 2),
                "psl_ok": psl_ok,
                "s1_3_14_med": sc_314["S1_snr20"]["median_deg"],
                "s1_ok": s1_ok,
                "s3_3_14_rate": sc_314["S3_two_src_3d"]["hit_rate"],
                "pent10_s3_wilson_lo": p10_s3_lo,
                "s3_ok": s3_ok,
                "s4_3_14_rate": sc_314["S4_out_of_fov"]["hit_rate"],
                "pent10_s4_wilson_lo": p10_s4_lo,
                "s4_ok": s4_ok,
                "cross_S3_better": bool((cross_vs_p10.get("S3") or {}).get("statistically_better", False)),
                "cross_S4_better": bool((cross_vs_p10.get("S4") or {}).get("statistically_better", False)),
            },
        }

    # ---- 3.4: M = 4, R <= 8 vs tri8_perfboard ----
    if M == 4 and r_mm <= 80.0 + 1e-6 and spec["cid"] != "tri8_perfboard":
        s1_not_worse = not bool((paired_vs_t8.get("S1") or {}).get("statistically_worse", False))
        s3_not_worse = not bool((paired_vs_t8.get("S3") or {}).get("statistically_worse", False))
        s4_not_worse = not bool((paired_vs_t8.get("S4") or {}).get("statistically_worse", False))
        any_stat_better = bool(
            (paired_vs_t8.get("S1") or {}).get("statistically_better", False)
            or (paired_vs_t8.get("S2") or {}).get("statistically_better", False)
            or (paired_vs_t8.get("S3") or {}).get("statistically_better", False)
            or (paired_vs_t8.get("S4") or {}).get("statistically_better", False)
        )
        psf_w_better = bool(psf_310["mainlobe_width_true_deg"] < t8_psf["mainlobe_width_true_deg"] - 0.5)
        psf_leak_better = bool(psf_310["fov_leak_worst_true_db"] < t8_psf["fov_leak_worst_true_db"] - 0.1)
        pass_34 = bool(
            valid_geom
            and s1_not_worse
            and s3_not_worse
            and s4_not_worse
            and (any_stat_better or (psf_w_better and psf_leak_better))
        )
        verdicts["3.4"] = {
            "pass": pass_34,
            "label": "EVET" if pass_34 else "HAYIR",
            "checks": {
                "valid_geom": valid_geom,
                "r_max_mm": round(r_mm, 2),
                "w_3_10_deg": round(psf_310["mainlobe_width_true_deg"], 2),
                "tri8_w_3_10_deg": round(t8_psf["mainlobe_width_true_deg"], 2),
                "leak_3_10_db": round(psf_310["fov_leak_worst_true_db"], 2),
                "tri8_leak_3_10_db": round(t8_psf["fov_leak_worst_true_db"], 2),
                "s1_not_worse": s1_not_worse,
                "s3_not_worse": s3_not_worse,
                "s4_not_worse": s4_not_worse,
                "any_stat_better": any_stat_better,
                "tri8_s4_rate": t8_sc["S4_out_of_fov"]["hit_rate"],
                "cand_s4_rate": sc_310["S4_out_of_fov"]["hit_rate"],
            },
        }

    return verdicts
