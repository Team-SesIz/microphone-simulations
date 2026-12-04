"""`layout_search/validate/` doğrulama motoru ve istatistik birim testleri."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from layout_search.harness import SceneSuite, evaluate_scenarios, get_reference  # noqa: E402
from layout_search.validate.eval_engine import (  # noqa: E402
    build_default_phase1_candidates,
    evaluate_scenarios_with_raw,
    mcnemar_paired_binary,
    paired_bootstrap_median_diff,
    verify_and_load_candidate,
)


def test_paired_wrapper_matches_harness_exact() -> None:
    """`evaluate_scenarios_with_raw` çıktısı `harness.evaluate_scenarios` ile birebir özdeş olmalı."""
    suite = SceneSuite(n_trials=6, seed=2026)
    pos = get_reference("pent10_perfboard").mics_m
    ref = evaluate_scenarios(pos, suite=suite, include_robustness=True, include_cost=False)
    got = evaluate_scenarios_with_raw(pos, suite=suite, include_robustness=True, include_cost=False)

    assert got["S1_snr20"] == ref["S1_snr20"]
    assert got["S2_snr0"] == ref["S2_snr0"]
    assert got["S3_two_src_3d"] == ref["S3_two_src_3d"]
    assert got["S4_out_of_fov"] == ref["S4_out_of_fov"]
    assert got["S5_near_0p6m"] == ref["S5_near_0p6m"]
    assert got["S8_dead_mic"] == ref["S8_dead_mic"]
    assert got["robustness_z"] == ref["robustness_z"]
    assert got["robustness_i2s"] == ref["robustness_i2s"]
    assert len(got["raw"]["s1_errs"]) == 6
    assert len(got["raw"]["s3_3d_hits"]) == 6
    assert len(got["raw"]["s4_hits"]) == 6


def test_scene_suite_3_14khz_32khz_supported() -> None:
    """Harness `SceneSuite(fs=32000, band=(3000, 14000))` koşusunu sorunsuz desteklemeli."""
    suite = SceneSuite(n_trials=4, fs=32000, band=(3000.0, 14000.0), seed=2026)
    pos = get_reference("pent10_perfboard").mics_m
    got = evaluate_scenarios_with_raw(pos, suite=suite, include_robustness=False, include_cost=False)
    assert got["meta"]["fs"] == 32000
    assert got["meta"]["band_hz"] == [3000.0, 14000.0]
    assert np.isfinite(got["S1_snr20"]["median_deg"])


def test_mcnemar_and_paired_bootstrap() -> None:
    """McNemar ve eşleştirilmiş bootstrap fark GA sınır durumları."""
    ref_hits = [1] * 100 + [0] * 100
    cand_hits = [1] * 100 + [1] * 30 + [0] * 70
    m = mcnemar_paired_binary(cand_hits, ref_hits, n_boot=1000, seed=42)
    assert m["n10_cand_only"] == 30
    assert m["n01_ref_only"] == 0
    assert m["statistically_better"] is True
    assert m["p_value"] < 1e-6

    rng = np.random.default_rng(7)
    ref_e = rng.uniform(0.8, 1.4, size=100)
    cand_e = ref_e - 0.3
    d = paired_bootstrap_median_diff(cand_e, ref_e, n_boot=1000, seed=42)
    assert d["statistically_better"] is True
    assert d["diff_ci95_deg"][1] < 0.0


def test_all_phase1_candidates_verify() -> None:
    """Tüm Faz 1 referans ve @families adayları kısıt & yeniden hesaplama testini geçmeli."""
    specs = build_default_phase1_candidates()
    assert len(specs) == 11
    for s in specs:
        loaded = verify_and_load_candidate(s)
        assert loaded["verify"]["valid"], f"{s.cid} geçemedi: {loaded['verify']}"
        assert loaded["verify"]["max_pos_diff_from_holes_m"] <= 1e-5


def test_template_pdf_exact_a4_1to1(tmp_path: Path) -> None:
    """1:1 PDF şablonu kesin A4 yatay (297×210 mm), 1.000000 ölçek ve 0 JSON farkı vermeli."""
    from layout_search.validate.generate_templates import render_template_pdf

    spec = [s for s in build_default_phase1_candidates() if s.cid == "fam_31_r10_center_yuksek_yapim"][0]
    loaded = verify_and_load_candidate(spec)
    out_pdf = tmp_path / "test_template.pdf"
    rep = render_template_pdf(loaded, out_pdf)
    assert out_pdf.exists()
    assert rep["valid"] is True
    assert abs(rep["pdf_mediabox_mm"][0] - 297.0) <= 0.1
    assert abs(rep["pdf_mediabox_mm"][1] - 210.0) <= 0.1
    assert abs(rep["scale_ratio_xy"][0] - 1.0) <= 1e-6
    assert abs(rep["scale_ratio_xy"][1] - 1.0) <= 1e-6
    assert rep["json_max_hole_diff"] == 0
    assert rep["json_max_mm_diff"] <= 1e-5

