"""Çoklu-algoritmalı sürekli optimizasyon (CMA-ES, Diferansiyel Evrim, Benzetimli Tavlama)
ve çoklu-başlangıçlı paralel çalıştırıcı.

Her sürekli aday son adımda `snap_to_grid_within_radius` + `discrete_grid_local_search`
ile 2,54 mm delikli karta oturtulup tam sayı deliklerde iyileştirilir.
"""
from __future__ import annotations

import multiprocessing as mp
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field
from typing import Any, Literal, Sequence

import numpy as np
from scipy.optimize import differential_evolution

from layout_search.harness import (
    DEFAULT_MIN_SPACING_M,
    PITCH_M,
    CameraMode,
    PSFEvaluator,
    check_constraints,
    evaluate_psf,
    evaluate_psf_batch,
    holes_to_pos,
    snap_to_grid_within_radius,
)

from .core import (
    BandName,
    FastConstraintEvaluator,
    ObjectiveSpec,
    canonical_holes,
    deduplicate_candidates,
    discrete_grid_local_search,
    generate_reference_seeds,
    make_feasible_random_layout,
    make_single_band_evaluator,
    score_psf_band,
)

AlgoName = Literal["cmaes", "de", "sa"]


@dataclass
class OptimizationResult:
    algorithm: str
    start_id: int
    seed_label: str
    spec_label: str
    M: int
    r_max_m: float
    min_spacing_m: float
    camera_mode: CameraMode
    band: BandName
    # Sürekli (tanı amaçlı — asla nihai metrik olarak raporlanmaz!)
    cont_xy_m: np.ndarray
    cont_score: float
    cont_band_metrics: dict[str, float]
    # 2,54 mm oturtma sonrası (yerel arama öncesi)
    snapped_score: float
    snapped_band_metrics: dict[str, float]
    # 2,54 mm ayrık yerel arama sonrası (NİHAİ DOĞRULANMIŞ)
    holes_col_row: np.ndarray
    pos_m: np.ndarray
    final_score: float
    final_band_metrics: dict[str, float]
    valid: bool
    n_evals_cont: int
    n_evals_local: int
    elapsed_s: float
    convergence_curve: list[tuple[int, float]] = field(default_factory=list)


def _eval_continuous_vec(
    x_flat: np.ndarray,
    M: int,
    checker: FastConstraintEvaluator,
    ev: PSFEvaluator,
    spec: ObjectiveSpec,
) -> tuple[float, dict[str, float] | None]:
    """Düz [2*M] vektörü değerlendirir. Büyük kısıt ihlalinde PSF çağrısını atlayarak hızlanır."""
    xy = np.asarray(x_flat, dtype=np.float64).reshape(M, 2)
    pen = checker.penalty(xy)
    if pen > 25.0:
        # Çok ağır kısıt ihlali: PSF hesaplamadan yumuşak yüksek ceza döndür
        return float(10.0 + pen), None
    pos3 = np.column_stack([xy, np.zeros(M, dtype=np.float64)])
    bm = ev.evaluate_band(pos3, spec.band)
    return float(score_psf_band(bm, spec) + pen), bm


# ---------------------------------------------------------------------------
# Algoritma 1: Saf NumPy (μ/μ_w, λ) CMA-ES
# ---------------------------------------------------------------------------


def run_cmaes(
    init_xy: np.ndarray,
    r_max_m: float,
    spec: ObjectiveSpec,
    min_spacing_m: float = DEFAULT_MIN_SPACING_M,
    camera_mode: CameraMode = "top",
    max_evals: int = 600,
    sigma0: float | None = None,
    popsize: int | None = None,
    seed: int = 0,
    evaluator: PSFEvaluator | None = None,
) -> dict[str, Any]:
    """Saf NumPy `(μ/μ_w, λ)` Kovaryans Matrisi Uyarlamalı Evrim Stratejisi (CMA-ES).

    Hansen (2016) standart parametreleri: kümülatif adım boyu kontrolü (CSA),
    rank-1 + rank-μ kovaryans güncellemesi ve özdeğer ayrıştırması.
    """
    rng = np.random.default_rng(seed)
    ev = evaluator if evaluator is not None else make_single_band_evaluator(spec.band)
    checker = FastConstraintEvaluator(
        r_max_m=r_max_m, min_spacing_m=min_spacing_m, camera_mode=camera_mode
    )

    xy0 = checker.project_continuous(np.asarray(init_xy, dtype=np.float64))
    M = xy0.shape[0]
    dim = 2 * M

    lam = int(popsize) if popsize is not None else max(10, int(4 + np.floor(3 * np.log(dim))))
    mu = lam // 2
    raw_w = np.log(mu + 0.5) - np.log(np.arange(1, mu + 1, dtype=np.float64))
    weights = raw_w / np.sum(raw_w)
    mu_eff = float(1.0 / np.sum(weights * weights))

    # Strateji sabitleri (Hansen 2016)
    cc = (4.0 + mu_eff / dim) / (dim + 4.0 + 2.0 * mu_eff / dim)
    cs = (mu_eff + 2.0) / (dim + mu_eff + 5.0)
    c1 = 2.0 / ((dim + 1.3) ** 2 + mu_eff)
    cmu = min(1.0 - c1, 2.0 * (mu_eff - 2.0 + 1.0 / mu_eff) / ((dim + 2.0) ** 2 + mu_eff))
    damps = 1.0 + 2.0 * max(0.0, np.sqrt((mu_eff - 1.0) / (dim + 1.0)) - 1.0) + cs
    chi_n = np.sqrt(dim) * (1.0 - 1.0 / (4.0 * dim) + 1.0 / (21.0 * dim * dim))

    mean = xy0.reshape(-1).copy()
    sigma = float(sigma0) if sigma0 is not None else 0.16 * r_max_m
    pc = np.zeros(dim, dtype=np.float64)
    ps = np.zeros(dim, dtype=np.float64)
    C = np.eye(dim, dtype=np.float64)
    eigvals = np.ones(dim, dtype=np.float64)
    B = np.eye(dim, dtype=np.float64)
    inv_sqrt_C = np.eye(dim, dtype=np.float64)

    best_score, best_bm = _eval_continuous_vec(mean, M, checker, ev, spec)
    best_xy = xy0.copy()
    n_evals = 1
    curve: list[tuple[int, float]] = [(1, best_score)]

    gen = 0
    max_gens = max(5, int(np.ceil(max_evals / max(lam, 1))) * 2)
    eig_update_period = max(1, int(dim / (10.0 * (c1 + cmu) * lam)))

    while n_evals < max_evals and gen < max_gens:
        gen += 1
        # Aday popülasyonu örnekle
        z = rng.standard_normal((lam, dim))
        y = (z * np.sqrt(np.maximum(eigvals, 1e-16))[None, :]) @ B.T
        xs = mean[None, :] + sigma * y

        # Yumuşak yarıçap izdüşümü (aşırı taşmaları içeri çek)
        xs_eval = np.empty_like(xs)
        penalties = np.empty(lam, dtype=np.float64)
        to_eval_idx: list[int] = []
        to_eval_pos: list[np.ndarray] = []

        for k in range(lam):
            xy_k = checker.project_continuous(xs[k].reshape(M, 2))
            xs_eval[k] = xy_k.reshape(-1)
            pen = checker.penalty(xy_k)
            penalties[k] = pen
            if pen <= 25.0:
                to_eval_idx.append(k)
                to_eval_pos.append(np.column_stack([xy_k, np.zeros(M, dtype=np.float64)]))

        fit = np.full(lam, 1e3, dtype=np.float64)
        bm_list: list[dict[str, float] | None] = [None] * lam
        if to_eval_pos:
            batch_res = evaluate_psf_batch(to_eval_pos, evaluator=ev)
            n_evals += len(batch_res)
            for idx_b, k in enumerate(to_eval_idx):
                bm = batch_res[idx_b]["bands"][spec.band]
                bm_list[k] = bm
                fit[k] = score_psf_band(bm, spec) + penalties[k]
        for k in range(lam):
            if bm_list[k] is None:
                fit[k] = 10.0 + penalties[k]

        order = np.argsort(fit)
        k_best = int(order[0])
        if fit[k_best] < best_score and bm_list[k_best] is not None:
            best_score = float(fit[k_best])
            best_xy = xs_eval[k_best].reshape(M, 2).copy()
            best_bm = bm_list[k_best]
        curve.append((n_evals, best_score))

        # Rekombinasyon
        old_mean = mean.copy()
        sel = order[:mu]
        mean = weights @ xs_eval[sel]
        mean_diff = (mean - old_mean) / max(sigma, 1e-12)

        # Evrim yolları
        ps = (1.0 - cs) * ps + np.sqrt(cs * (2.0 - cs) * mu_eff) * (inv_sqrt_C @ mean_diff)
        ps_norm = float(np.linalg.norm(ps))
        hsig = float(
            ps_norm / np.sqrt(max(1.0 - (1.0 - cs) ** (2 * gen), 1e-12)) < (1.4 + 2.0 / (dim + 1.0)) * chi_n
        )
        pc = (1.0 - cc) * pc + hsig * np.sqrt(cc * (2.0 - cc) * mu_eff) * mean_diff

        # Kovaryans güncellemesi
        artmp = (xs_eval[sel] - old_mean[None, :]) / max(sigma, 1e-12)
        C = (
            (1.0 - c1 - cmu) * C
            + c1 * (np.outer(pc, pc) + (1.0 - hsig) * cc * (2.0 - cc) * C)
            + cmu * (artmp.T * weights[None, :]) @ artmp
        )
        C = 0.5 * (C + C.T)

        # Adım boyu güncellemesi
        sigma *= float(np.exp((cs / damps) * (ps_norm / chi_n - 1.0)))
        sigma = float(np.clip(sigma, 2e-4, 0.45 * r_max_m))

        if gen % eig_update_period == 0:
            evals_raw, evecs = np.linalg.eigh(C)
            eigvals = np.maximum(evals_raw, 1e-12)
            # Aşırı kondisyon sayısını engelle
            max_e = float(np.max(eigvals))
            eigvals = np.maximum(eigvals, max_e * 1e-8)
            B = evecs
            inv_sqrt_C = (B * (1.0 / np.sqrt(eigvals))[None, :]) @ B.T

        if sigma < 3e-4:
            break

    if best_bm is None:
        best_xy = checker.project_continuous(best_xy)
        best_score, best_bm = _eval_continuous_vec(best_xy.reshape(-1), M, checker, ev, spec)
    return {
        "xy_m": best_xy,
        "score": float(best_score),
        "band_metrics": best_bm,
        "n_evals": int(n_evals),
        "curve": curve,
    }


# ---------------------------------------------------------------------------
# Algoritma 2: Diferansiyel Evrim (SciPy `differential_evolution`)
# ---------------------------------------------------------------------------


def run_de(
    init_xy: np.ndarray,
    r_max_m: float,
    spec: ObjectiveSpec,
    min_spacing_m: float = DEFAULT_MIN_SPACING_M,
    camera_mode: CameraMode = "top",
    max_evals: int = 700,
    pop_n: int = 18,
    seed: int = 0,
    evaluator: PSFEvaluator | None = None,
) -> dict[str, Any]:
    """SciPy `differential_evolution` ile sürekli optimizasyon (tohumlu başlangıç popülasyonu)."""
    rng = np.random.default_rng(seed)
    ev = evaluator if evaluator is not None else make_single_band_evaluator(spec.band)
    checker = FastConstraintEvaluator(
        r_max_m=r_max_m, min_spacing_m=min_spacing_m, camera_mode=camera_mode
    )

    xy0 = checker.project_continuous(np.asarray(init_xy, dtype=np.float64))
    M = xy0.shape[0]
    dim = 2 * M
    bounds = [(-r_max_m, r_max_m)] * dim

    # Başlangıç popülasyonu: verilen tohum + etrafında pertürbasyonlar + geçerli rastgele yerleşimler
    init_pop = np.empty((pop_n, dim), dtype=np.float64)
    init_pop[0] = xy0.reshape(-1)
    for k in range(1, pop_n):
        if k <= pop_n // 3:
            pert = xy0 + rng.normal(0.0, 0.12 * r_max_m, size=(M, 2))
            pert = checker.project_continuous(pert)
            init_pop[k] = np.clip(pert.reshape(-1), -r_max_m, r_max_m)
        else:
            rxy = make_feasible_random_layout(
                M, r_max_m=r_max_m, min_spacing_m=min_spacing_m, camera_mode=camera_mode, rng=rng
            )
            init_pop[k] = np.clip(rxy.reshape(-1), -r_max_m, r_max_m)

    n_evals = 0
    best_score = float("inf")
    best_xy = xy0.copy()
    best_bm: dict[str, float] | None = None
    curve: list[tuple[int, float]] = []

    def _obj(x: np.ndarray) -> float:
        nonlocal n_evals, best_score, best_xy, best_bm
        val, bm = _eval_continuous_vec(x, M, checker, ev, spec)
        n_evals += 1
        if val < best_score and bm is not None:
            best_score = val
            best_xy = np.asarray(x, dtype=np.float64).reshape(M, 2).copy()
            best_bm = bm
        if n_evals == 1 or n_evals % max(pop_n, 10) == 0:
            curve.append((n_evals, best_score))
        return val

    maxiter = max(5, (max_evals - pop_n) // pop_n)
    res = differential_evolution(
        _obj,
        bounds=bounds,
        init=init_pop,
        maxiter=maxiter,
        strategy="best1bin",
        mutation=(0.5, 1.0),
        recombination=0.75,
        tol=1e-4,
        polish=False,
        seed=int(seed),
        updating="immediate",
        workers=1,
    )
    if best_bm is None:
        best_xy = checker.project_continuous(res.x.reshape(M, 2))
        best_score, best_bm = _eval_continuous_vec(best_xy.reshape(-1), M, checker, ev, spec)
    curve.append((n_evals, best_score))
    return {
        "xy_m": best_xy,
        "score": float(best_score),
        "band_metrics": best_bm,
        "n_evals": int(n_evals),
        "curve": curve,
    }


# ---------------------------------------------------------------------------
# Algoritma 3: Uyarlamalı Çoklu-Başlangıçlı Benzetimli Tavlama (SA)
# ---------------------------------------------------------------------------


def run_sa(
    init_xy: np.ndarray,
    r_max_m: float,
    spec: ObjectiveSpec,
    min_spacing_m: float = DEFAULT_MIN_SPACING_M,
    camera_mode: CameraMode = "top",
    max_evals: int = 600,
    seed: int = 0,
    evaluator: PSFEvaluator | None = None,
) -> dict[str, Any]:
    """Tek-mikrofon ve toplu-döndürme/ölçekleme hamleli Benzetimli Tavlama (SA)."""
    rng = np.random.default_rng(seed)
    ev = evaluator if evaluator is not None else make_single_band_evaluator(spec.band)
    checker = FastConstraintEvaluator(
        r_max_m=r_max_m, min_spacing_m=min_spacing_m, camera_mode=camera_mode
    )

    cur_xy = checker.project_continuous(np.asarray(init_xy, dtype=np.float64))
    M = cur_xy.shape[0]
    cur_score, cur_bm = _eval_continuous_vec(cur_xy.reshape(-1), M, checker, ev, spec)
    best_xy = cur_xy.copy()
    best_score = float(cur_score)
    best_bm = cur_bm
    n_evals = 1
    curve: list[tuple[int, float]] = [(1, best_score)]

    t_start = 0.65
    t_end = 0.008
    step_start = 0.22 * r_max_m
    step_end = 0.012 * r_max_m

    for it in range(1, max_evals):
        frac = it / max(max_evals - 1, 1)
        temp = t_start * ((t_end / t_start) ** frac)
        step = step_start * ((step_end / step_start) ** frac)

        prop = cur_xy.copy()
        move_type = rng.random()
        if move_type < 0.68:
            # Tek mikrofon hareketi
            idx = int(rng.integers(0, M))
            prop[idx] += rng.normal(0.0, step, size=2)
        elif move_type < 0.88:
            # İki mikrofon eşzamanlı hareketi
            idxs = rng.choice(M, size=min(2, M), replace=False)
            prop[idxs] += rng.normal(0.0, 0.7 * step, size=(len(idxs), 2))
        else:
            # Küçük küresel döndürme + radyal titreme (dikdörtgen FOV hizalaması için)
            theta = float(rng.normal(0.0, 0.25 * (1.0 - 0.7 * frac)))
            ct, st = np.cos(theta), np.sin(theta)
            rot = np.array([[ct, -st], [st, ct]])
            prop = prop @ rot.T + rng.normal(0.0, 0.25 * step, size=(M, 2))

        prop = checker.project_continuous(prop)
        val, bm = _eval_continuous_vec(prop.reshape(-1), M, checker, ev, spec)
        n_evals += 1

        delta = val - cur_score
        if delta < 0.0 or rng.random() < np.exp(-min(delta / max(temp, 1e-9), 50.0)):
            cur_xy = prop
            cur_score = val
            if val < best_score and bm is not None:
                best_score = float(val)
                best_xy = prop.copy()
                best_bm = bm

        if n_evals % 15 == 0 or it == max_evals - 1:
            curve.append((n_evals, best_score))

    if best_bm is None:
        best_score, best_bm = _eval_continuous_vec(best_xy.reshape(-1), M, checker, ev, spec)
    return {
        "xy_m": best_xy,
        "score": float(best_score),
        "band_metrics": best_bm,
        "n_evals": int(n_evals),
        "curve": curve,
    }


# ---------------------------------------------------------------------------
# Tek Başlangıç Çalıştırıcı (ProcessPoolExecutor uyumlu üst-düzey fonksiyon)
# ---------------------------------------------------------------------------


def _run_single_start_worker(job: dict[str, Any]) -> OptimizationResult:
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

    t0 = time.perf_counter()
    algo: AlgoName = job["algorithm"]
    M: int = int(job["M"])
    r_max_m: float = float(job["r_max_m"])
    min_spacing_m: float = float(job["min_spacing_m"])
    camera_mode: CameraMode = job["camera_mode"]
    spec: ObjectiveSpec = job["spec"]
    init_xy: np.ndarray = np.asarray(job["init_xy"], dtype=np.float64)
    seed: int = int(job["seed"])
    max_evals: int = int(job["max_evals"])
    local_sweeps: int = int(job["local_sweeps"])
    tabu_restarts: int = int(job["tabu_restarts"])

    ev_coarse = make_single_band_evaluator(spec.band, coarse=True)
    ev_exact = make_single_band_evaluator(spec.band, coarse=False)

    if algo == "cmaes":
        out = run_cmaes(
            init_xy,
            r_max_m=r_max_m,
            spec=spec,
            min_spacing_m=min_spacing_m,
            camera_mode=camera_mode,
            max_evals=max_evals,
            seed=seed,
            evaluator=ev_coarse,
        )
    elif algo == "de":
        out = run_de(
            init_xy,
            r_max_m=r_max_m,
            spec=spec,
            min_spacing_m=min_spacing_m,
            camera_mode=camera_mode,
            max_evals=max_evals,
            seed=seed,
            evaluator=ev_coarse,
        )
    elif algo == "sa":
        out = run_sa(
            init_xy,
            r_max_m=r_max_m,
            spec=spec,
            min_spacing_m=min_spacing_m,
            camera_mode=camera_mode,
            max_evals=max_evals,
            seed=seed,
            evaluator=ev_coarse,
        )
    else:
        raise ValueError(f"Bilinmeyen algoritma: {algo!r}")

    # Sürekli sonucu da kesin 48×36 üzerinde tanı amaçlı ölç (elma-elma oturtma kaybı kıyaslaması için)
    cont_pos3 = np.column_stack([out["xy_m"], np.zeros(M, dtype=np.float64)])
    cont_bm_exact = ev_exact.evaluate_band(cont_pos3, spec.band)
    cont_score_exact = score_psf_band(cont_bm_exact, spec)

    # Zorunlu son-işleme: 2,54 mm ızgaraya oturt + tam sayı delik yerel araması
    # (Hızlı 24×18 tarama sonrası son konum kesin 48×36 ile yeniden değerlendirilir;
    # en iyi adaylar ek olarak kesin 48×36 derin parlatma adımından geçer.)
    ls = discrete_grid_local_search(
        out["xy_m"],
        r_max_m=r_max_m,
        spec=spec,
        min_spacing_m=min_spacing_m,
        camera_mode=camera_mode,
        neighborhood_radius=2,
        max_sweeps=local_sweeps,
        tabu_restarts=tabu_restarts,
        is_holes=False,
        evaluator=ev_coarse,
        prescreen_evaluator=None,
        rng=np.random.default_rng(seed + 99991),
        pitch_m=PITCH_M,
    )
    # ALTIN KURAL: oturtulmuş başlangıç ve yerel-arama sonu metriklerini KESİN 48×36 üzerinde ölç
    snap_pos_exact = holes_to_pos(ls["init_holes_col_row"], pitch_m=PITCH_M)
    snap_bm_exact = ev_exact.evaluate_band(snap_pos_exact, spec.band)
    snap_score_exact = score_psf_band(snap_bm_exact, spec)

    final_bm_exact = ev_exact.evaluate_band(ls["pos_m"], spec.band)
    final_score_exact = score_psf_band(final_bm_exact, spec)

    # Eğer 24×18 -> 48×36 farkından dolayı hamle kesin 48×36'yı kötüleştirdiyse tek kesin 48×36 geçişi yap
    if final_score_exact > snap_score_exact + 1e-6:
        ls = discrete_grid_local_search(
            ls["init_holes_col_row"],
            r_max_m=r_max_m,
            spec=spec,
            min_spacing_m=min_spacing_m,
            camera_mode=camera_mode,
            neighborhood_radius=2,
            max_sweeps=1,
            tabu_restarts=0,
            is_holes=True,
            evaluator=ev_exact,
            prescreen_evaluator=ev_coarse,
            prescreen_top_k=2,
            rng=np.random.default_rng(seed + 77771),
            pitch_m=PITCH_M,
        )
        final_bm_exact = ls["band_metrics"]
        final_score_exact = float(ls["score"])

    elapsed = time.perf_counter() - t0
    return OptimizationResult(
        algorithm=algo,
        start_id=int(job["start_id"]),
        seed_label=str(job["seed_label"]),
        spec_label=spec.label,
        M=M,
        r_max_m=r_max_m,
        min_spacing_m=min_spacing_m,
        camera_mode=camera_mode,
        band=spec.band,
        cont_xy_m=out["xy_m"],
        cont_score=float(cont_score_exact),
        cont_band_metrics=dict(cont_bm_exact),
        snapped_score=float(snap_score_exact),
        snapped_band_metrics=dict(snap_bm_exact),
        holes_col_row=ls["holes_col_row"],
        pos_m=ls["pos_m"],
        final_score=float(final_score_exact),
        final_band_metrics=dict(final_bm_exact),
        valid=bool(ls["valid"]),
        n_evals_cont=int(out["n_evals"]),
        n_evals_local=int(ls["n_evals"]),
        elapsed_s=float(elapsed),
        convergence_curve=list(out["curve"]),
    )


def run_multistart_suite(
    M: int,
    r_max_m: float,
    camera_mode: CameraMode,
    specs: Sequence[ObjectiveSpec],
    algorithms: Sequence[AlgoName] = ("cmaes", "de", "sa"),
    n_random_starts: int = 16,
    min_spacing_m: float = DEFAULT_MIN_SPACING_M,
    max_evals_per_start: int = 500,
    local_sweeps: int = 10,
    tabu_restarts: int = 1,
    base_seed: int = 2026,
    n_workers: int | None = None,
    include_reference_seeds: bool = True,
    executor: ProcessPoolExecutor | None = None,
) -> list[OptimizationResult]:
    """Çoklu algoritma, çoklu ağırlık/amaç ve ≥16 başlangıçlı paralel optimizasyon paketi."""
    rng = np.random.default_rng(base_seed)
    ref_seeds = (
        generate_reference_seeds(
            M, r_max_m=r_max_m, min_spacing_m=min_spacing_m, camera_mode=camera_mode
        )
        if include_reference_seeds
        else []
    )

    # Ortak rastgele geçerli başlangıç havuzu (tüm algoritmalar aynı adil başlangıçları görür)
    rand_inits = [
        (
            f"rand_{i:02d}",
            make_feasible_random_layout(
                M, r_max_m=r_max_m, min_spacing_m=min_spacing_m, camera_mode=camera_mode, rng=rng
            ),
        )
        for i in range(n_random_starts)
    ]

    all_inits = list(ref_seeds) + rand_inits
    jobs: list[dict[str, Any]] = []
    job_id = 0
    for a_idx, algo in enumerate(algorithms):
        for s_idx, (s_label, xy0) in enumerate(all_inits):
            spec = specs[s_idx % len(specs)]
            jobs.append({
                "algorithm": algo,
                "start_id": s_idx,
                "seed_label": s_label,
                "M": M,
                "r_max_m": r_max_m,
                "min_spacing_m": min_spacing_m,
                "camera_mode": camera_mode,
                "spec": spec,
                "init_xy": xy0,
                "seed": base_seed + 10000 * a_idx + 37 * s_idx + 7,
                "max_evals": max_evals_per_start,
                "local_sweeps": local_sweeps,
                "tabu_restarts": tabu_restarts,
            })
            job_id += 1

    workers = n_workers if n_workers is not None else max(1, min(os.cpu_count() or 4, len(jobs)))
    results: list[OptimizationResult] = []
    if executor is not None:
        futs = [executor.submit(_run_single_start_worker, j) for j in jobs]
        for f in as_completed(futs):
            results.append(f.result())
    elif workers <= 1 or len(jobs) <= 1:
        for job in jobs:
            results.append(_run_single_start_worker(job))
    else:
        with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn")) as ex:
            futs = [ex.submit(_run_single_start_worker, j) for j in jobs]
            for f in as_completed(futs):
                results.append(f.result())

    results.sort(key=lambda r: (r.algorithm, r.start_id))
    return results
