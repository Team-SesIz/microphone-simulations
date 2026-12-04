"""`layout_search.optimizer` birim testleri.

Denetlenen özellikler:
1. Simetri tekilleştirme:
   - `camera_mode="top"` için `x -> -x` (sol-sağ ayna) PSF ve kısıtlarda tam eşdeğerdir;
     `y -> -y` üst kamera kısıtını bozabilir ve ayrı sınıf olarak korunur.
   - `camera_mode="center"` için Klein 4-grubu `{I, Rx, Ry, R180}` tam eşdeğerdir.
   - `60°×45°` dikdörtgen FOV altında 90° döndürme eşdeğer DEĞİLDİR (sayısal kanıt).
2. Ayrık 2,54 mm delik ızgarası yerel araması:
   - Her adımda `check_constraints(..., require_grid=True)` geçerlidir.
   - Amaç fonksiyonu tekdüze iyileşir veya korunur (`final_score <= init_score`).
   - Sürekli oturtmadan sonra gelen kaybı geri kazanır.
3. Çoklu algoritmalar (CMA-ES, DE, SA):
   - Deterministik tohumlarla geçerli delikli kart yerleşimi üretir.
4. Kaydedilen aday JSON doğrulaması (`verify_candidate_json`):
   - Sentetik roundtrip ve varsa `candidates/*.json` dosyalarının tamamı geçer.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from layout_search.harness import (
    PITCH_M,
    check_constraints,
    evaluate_psf,
    get_reference,
    holes_to_pos,
    save_candidate_json,
    verify_candidate_json,
)
from layout_search.optimizer.algorithms import (
    run_cmaes,
    run_de,
    run_multistart_suite,
    run_sa,
)
from layout_search.optimizer.core import (
    ObjectiveSpec,
    canonical_holes,
    deduplicate_candidates,
    discrete_grid_local_search,
    extract_pareto_front,
    generate_reference_seeds,
    make_feasible_random_layout,
    theoretical_planar_sidelobe_bounds,
)


def test_symmetry_top_mode_mirror_exact_equivalence():
    """`camera_mode='top'` altında x -> -x aynası hem PSF hem kamera kısıtında eşdeğerdir."""
    holes = np.array(
        [[4, 2], [-1, 38], [-35, 10], [-20, -31], [27, -26], [36, 15]],
        dtype=np.int64,
    )
    holes_mx = np.column_stack([-holes[:, 0], holes[:, 1]])
    holes_my = np.column_stack([holes[:, 0], -holes[:, 1]])

    assert canonical_holes(holes, "top") == canonical_holes(holes_mx, "top")
    assert canonical_holes(holes, "top") != canonical_holes(holes_my, "top")

    p0 = holes_to_pos(holes)
    px = holes_to_pos(holes_mx)
    c0 = check_constraints(p0, r_max_m=0.10, camera_mode="top", require_grid=True)
    cx = check_constraints(px, r_max_m=0.10, camera_mode="top", require_grid=True)
    assert c0["valid"] == cx["valid"]

    psf0 = evaluate_psf(p0)["bands"]["band_3_10"]
    psfx = evaluate_psf(px)["bands"]["band_3_10"]
    for k in ("mainlobe_width_deg", "psl_worst_true_db", "fov_leak_worst_true_db"):
        assert abs(psf0[k] - psfx[k]) < 1e-4, f"{k} farkı: {psf0[k]} vs {psfx[k]}"


def test_symmetry_center_mode_klein4_and_rot90_not_equivalent():
    """`camera_mode='center'` altında Klein 4-grubu eşdeğerdir; 90° döndürme DEĞİLDİR."""
    # Merkezde 30x30+7 mm boşluk bırakan asimetrik 6'lı yerleşim
    holes = np.array(
        [[30, 5], [16, 25], [-12, 24], [-31, 4], [-18, -22], [20, -18]],
        dtype=np.int64,
    )
    h_rx = np.column_stack([-holes[:, 0], holes[:, 1]])
    h_ry = np.column_stack([holes[:, 0], -holes[:, 1]])
    h_180 = np.column_stack([-holes[:, 0], -holes[:, 1]])
    h_rot90 = np.column_stack([-holes[:, 1], holes[:, 0]])

    # Klein 4-grubu tek kanonik anahtara düşer
    k0 = canonical_holes(holes, "center")
    assert canonical_holes(h_rx, "center") == k0
    assert canonical_holes(h_ry, "center") == k0
    assert canonical_holes(h_180, "center") == k0
    # 90° döndürme ayrı anahtardır
    assert canonical_holes(h_rot90, "center") != k0

    # PSF Klein 4-grubu boyunca özdeş
    p0 = holes_to_pos(holes)
    psf0 = evaluate_psf(p0)["bands"]["band_3_10"]
    for h_eq in (h_rx, h_ry, h_180):
        pe = holes_to_pos(h_eq)
        ce = check_constraints(pe, r_max_m=0.09, camera_mode="center", require_grid=True)
        assert ce["valid"]
        psfe = evaluate_psf(pe)["bands"]["band_3_10"]
        for k in ("mainlobe_width_deg", "psl_worst_true_db", "fov_leak_worst_true_db"):
            assert abs(psf0[k] - psfe[k]) < 1e-4

    # 90° döndürme 60°×45° dikdörtgen FOV altında farklı PSF üretir
    p90 = holes_to_pos(h_rot90)
    psf90 = evaluate_psf(p90)["bands"]["band_3_10"]
    max_diff = max(
        abs(psf0[k] - psf90[k])
        for k in ("mainlobe_width_deg", "psl_worst_true_db", "fov_leak_worst_true_db")
    )
    assert max_diff > 0.05, f"90° döndürme farkı beklenenden küçük: {max_diff}"


def test_deduplicate_candidates_keeps_best_score():
    holes = np.array([[0, 0], [0, 39], [-37, 12], [-22, -32], [22, -32], [37, 12]])
    holes_asym = np.array([[2, 1], [0, 39], [-37, 12], [-22, -32], [22, -32], [37, 12]])
    holes_asym_mx = np.column_stack([-holes_asym[:, 0], holes_asym[:, 1]])
    cands = [
        {"name": "a", "holes_col_row": holes_asym.tolist(), "score": -8.1},
        {"name": "a_mirror_better", "holes_col_row": holes_asym_mx.tolist(), "score": -8.5},
        {"name": "b", "holes_col_row": holes.tolist(), "score": -7.9},
    ]
    dedup = deduplicate_candidates(cands, camera_mode="top", score_key="score")
    assert len(dedup) == 2
    assert dedup[0]["name"] == "a_mirror_better"
    assert dedup[1]["name"] == "b"


def test_discrete_grid_local_search_monotone_and_valid():
    """Ayrık 2,54 mm yerel arama amaç değerini iyileştirir/korur ve tüm kısıtları sağlar."""
    rng = np.random.default_rng(123)
    init_xy = make_feasible_random_layout(6, r_max_m=0.08, camera_mode="top", rng=rng)
    spec = ObjectiveSpec(band="band_3_10", w_max_deg=16.5, alpha_leak=0.45)

    res = discrete_grid_local_search(
        init_xy,
        r_max_m=0.08,
        spec=spec,
        min_spacing_m=0.018,
        camera_mode="top",
        neighborhood_radius=2,
        max_sweeps=4,
        tabu_restarts=0,
        is_holes=False,
        rng=rng,
    )
    assert res["valid"] is True
    assert res["score"] <= res["init_score"] + 1e-9
    # Kısıtları sıfırdan holes_to_pos ile bağımsız kontrol et
    rebuilt = holes_to_pos(res["holes_col_row"], pitch_m=PITCH_M)
    chk = check_constraints(rebuilt, r_max_m=0.08, min_spacing_m=0.018, camera_mode="top", require_grid=True)
    assert chk["valid"] is True


@pytest.mark.parametrize("algo", ["cmaes", "de", "sa"])
def test_algorithms_produce_valid_refined_candidates(algo: str):
    """CMA-ES, DE ve SA geçerli delikli kart yerleşimi üretir ve yakınsama eğrisi kaydeder."""
    spec = ObjectiveSpec(band="band_3_10", w_max_deg=16.5, alpha_leak=0.4)
    seeds = generate_reference_seeds(6, r_max_m=0.08, camera_mode="top")
    init_xy = seeds[0][1]

    if algo == "cmaes":
        out = run_cmaes(init_xy, r_max_m=0.08, spec=spec, camera_mode="top", max_evals=48, seed=7)
    elif algo == "de":
        out = run_de(init_xy, r_max_m=0.08, spec=spec, camera_mode="top", max_evals=60, pop_n=10, seed=7)
    else:
        out = run_sa(init_xy, r_max_m=0.08, spec=spec, camera_mode="top", max_evals=48, seed=7)

    assert out["xy_m"].shape == (6, 2)
    assert len(out["curve"]) >= 2
    ls = discrete_grid_local_search(
        out["xy_m"], r_max_m=0.08, spec=spec, camera_mode="top", max_sweeps=2, is_holes=False
    )
    assert ls["valid"] is True


def test_multistart_suite_and_json_verification(tmp_path: Path):
    """Paralel çoklu-başlangıç akışı + JSON kayıt + `verify_candidate_json` bütünlük testi."""
    specs = [ObjectiveSpec(band="band_3_10", w_max_deg=16.0, alpha_leak=0.45, label="w16")]
    res = run_multistart_suite(
        M=4,
        r_max_m=0.08,
        camera_mode="center",
        specs=specs,
        algorithms=("cmaes", "sa"),
        n_random_starts=2,
        max_evals_per_start=36,
        local_sweeps=2,
        tabu_restarts=0,
        base_seed=42,
        n_workers=2,
    )
    assert len(res) >= 6
    valid_res = [r for r in res if r.valid]
    assert len(valid_res) == len(res)

    best = min(valid_res, key=lambda r: r.final_score)
    psf_full = evaluate_psf(best.pos_m)
    chk = check_constraints(best.pos_m, r_max_m=0.08, camera_mode="center", expected_m=4, require_grid=True)
    assert chk["valid"]

    out_json = tmp_path / "test_cand_m4_r8_center.json"
    save_candidate_json(
        out_json,
        name="test_cand",
        holes_col_row=best.holes_col_row,
        camera_mode="center",
        camera_center_m=chk["camera"]["camera_center_m"],
        metrics={"psf": psf_full},
    )
    ver = verify_candidate_json(out_json, r_max_m=0.08, camera_mode="center", expected_m=4)
    assert ver["valid"] is True
    assert ver["pos_matches_holes"] is True
    assert ver["metrics_match"] is True


def test_pareto_front_and_theoretical_bounds():
    items = [
        {"w": 12.0, "psl": -6.0, "leak": -5.0},
        {"w": 12.5, "psl": -5.5, "leak": -4.5},  # baskınlanmış
        {"w": 13.0, "psl": -6.5, "leak": -5.2},
    ]
    front = extract_pareto_front(items, objectives=(("w", 1.0), ("psl", 1.0), ("leak", 1.0)))
    assert len(front) == 2
    assert front[0]["w"] == 12.0
    assert front[1]["w"] == 13.0

    b6 = theoretical_planar_sidelobe_bounds(
        M=6, r_max_m=0.10, band="band_3_10", sample_pos_m=get_reference("pent10_perfboard").mics_m
    )
    assert abs(b6["asymptotic_1_over_M_db"] - (-7.7815)) < 0.01
    assert b6["sample_hemi_mean_sidelobe_db"] < -6.5


def test_saved_optimizer_candidates_pass_verify():
    """Eğer `layout_search/optimizer/candidates/*.json` üretildiyse tamamı doğrulanır."""
    cand_dir = Path(__file__).resolve().parent / "candidates"
    if not cand_dir.exists():
        pytest.skip("candidates klasörü henüz üretilmedi")
    json_files = sorted(cand_dir.glob("*.json"))
    if not json_files:
        pytest.skip("candidates altında henüz JSON yok")

    import json

    for jf in json_files:
        data = json.loads(jf.read_text(encoding="utf-8"))
        meta = (data.get("metrics") or {}).get("optimizer_meta") or {}
        r_max_m = float(meta.get("r_max_m", 0.10))
        min_spacing_m = float(meta.get("min_spacing_m", 0.018))
        expected_m = int(meta.get("M", len(data["mics_m"])))
        cam_mode = data.get("camera_mode", "top")
        ver = verify_candidate_json(
            jf,
            r_max_m=r_max_m,
            min_spacing_m=min_spacing_m,
            camera_mode=cam_mode,
            expected_m=expected_m,
        )
        assert ver["valid"], f"{jf.name} doğrulama başarısız: {ver['violations']} / {ver['metric_diffs']}"
