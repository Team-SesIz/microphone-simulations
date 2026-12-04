"""Tur 2 ortak değerlendirme kütüphanesi (`layout_search.harness`).

Tüm worker'lar (`@families`, `@optimizer`, `@algo`, `@validate`) için ortak:
    - 2,54 mm delikli kart (perfboard) ızgara oturtma ve kısıt denetimi (`constraints`)
    - Standart referans yerleşimler (`references`)
    - Gerçek ve eski ölçekli vektörize/toplu PSF değerlendiricisi (`psf`)
    - STFT-PHAT + CSM-PHAT + DAS hızlı beamformer (`beamforming`)
    - Eşleştirilmiş oda senaryoları S1–S8, dayanıklılık ve maliyet (`scenarios`)
    - Standart JSON şeması ve yeniden hesaplama doğrulaması (`io`)
"""
from .beamforming import (
    HarnessBeamformer,
    HarnessBeamformerConfig,
    MethodType,
    WeightingType,
)
from .constraints import (
    DEFAULT_BOARD_MARGIN_M,
    DEFAULT_CAMERA_HALF_BOX_M,
    DEFAULT_MIC_RADIUS_M,
    DEFAULT_MIN_SPACING_M,
    PITCH_M,
    R_MAX_CLASSES_M,
    CameraMode,
    board_size_estimate,
    check_camera_region,
    check_constraints,
    holes_to_pos,
    is_on_grid,
    pairwise_distances,
    pos_to_holes,
    snap_to_grid,
    snap_to_grid_within_radius,
)
from .io import (
    evaluate_json,
    load_candidate_json,
    save_candidate_json,
    verify_candidate_json,
)
from .psf import (
    IN_DIRS,
    LEGACY_GRID,
    OUT_DIRS_LEGACY,
    OUT_DIRS_STANDARD,
    PRIMARY_GRID,
    STANDARD_BAND_SPECS,
    PSFEvaluator,
    evaluate_psf,
    evaluate_psf_batch,
    evaluate_psf_legacy_compat,
    fft_band_freqs,
    get_default_psf_evaluator,
    get_legacy_compat_evaluator,
    pixel_solid_angle_deg2,
    standard_band_freqs,
)
from .references import (
    PENT10_PERFBOARD_HOLES,
    PENT10_PERFBOARD_NAIVE_ROUND_HOLES,
    REFERENCES,
    TUR1_PARETO_CM,
    ReferenceLayout,
    get_reference,
    list_references,
    pent_continuous,
    pent_perfboard,
)
from .scenarios import (
    SceneSuite,
    benchmark_cost,
    bootstrap_ci,
    bootstrap_median_ci,
    evaluate_i2s_pairings,
    evaluate_s1_s2_s8,
    evaluate_s3,
    evaluate_s4,
    evaluate_s5,
    evaluate_scenarios,
    evaluate_z_robustness,
    summarize_errors,
    wilson_ci,
)

__all__ = [
    # constraints
    "PITCH_M",
    "DEFAULT_MIN_SPACING_M",
    "DEFAULT_MIC_RADIUS_M",
    "DEFAULT_CAMERA_HALF_BOX_M",
    "DEFAULT_BOARD_MARGIN_M",
    "R_MAX_CLASSES_M",
    "CameraMode",
    "holes_to_pos",
    "pos_to_holes",
    "snap_to_grid",
    "snap_to_grid_within_radius",
    "is_on_grid",
    "pairwise_distances",
    "board_size_estimate",
    "check_camera_region",
    "check_constraints",
    # references
    "PENT10_PERFBOARD_HOLES",
    "PENT10_PERFBOARD_NAIVE_ROUND_HOLES",
    "TUR1_PARETO_CM",
    "REFERENCES",
    "ReferenceLayout",
    "get_reference",
    "list_references",
    "pent_continuous",
    "pent_perfboard",
    # psf
    "PRIMARY_GRID",
    "LEGACY_GRID",
    "IN_DIRS",
    "OUT_DIRS_LEGACY",
    "OUT_DIRS_STANDARD",
    "STANDARD_BAND_SPECS",
    "PSFEvaluator",
    "fft_band_freqs",
    "standard_band_freqs",
    "pixel_solid_angle_deg2",
    "get_default_psf_evaluator",
    "get_legacy_compat_evaluator",
    "evaluate_psf",
    "evaluate_psf_batch",
    "evaluate_psf_legacy_compat",
    # beamforming
    "WeightingType",
    "MethodType",
    "HarnessBeamformerConfig",
    "HarnessBeamformer",
    # scenarios
    "SceneSuite",
    "wilson_ci",
    "bootstrap_ci",
    "bootstrap_median_ci",
    "summarize_errors",
    "evaluate_s1_s2_s8",
    "evaluate_s3",
    "evaluate_s4",
    "evaluate_s5",
    "evaluate_z_robustness",
    "evaluate_i2s_pairings",
    "benchmark_cost",
    "evaluate_scenarios",
    # io
    "save_candidate_json",
    "load_candidate_json",
    "evaluate_json",
    "verify_candidate_json",
]
