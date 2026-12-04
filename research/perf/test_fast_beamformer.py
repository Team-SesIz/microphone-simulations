"""FastBeamformer sayısal denklik ve doğruluk testleri.

Çalıştırma:
    .venv/bin/python -m pytest research/perf -q
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from acam import Beamformer, BeamformerConfig, GridConfig, angle_between_deg, direction, geometry  # noqa: E402
from acam.sim import Impairments, band_noise, simulate_free_field  # noqa: E402
from research.perf.fast_beamformer import FastBeamformer  # noqa: E402

FS = 48000
CONFIGS = ROOT / "configs"
POS6 = geometry.from_json(CONFIGS / "geometry_pent10.json")
POS4 = geometry.from_json(CONFIGS / "geometry_tri8.json")
METHODS = ["hermitian_gemv", "gcc_ifft", "blas_complex", "fft_csm_only"]


def _make_signal(pos: np.ndarray, n_samples: int, f_lo: float, f_hi: float, az: float = 14.0, el: float = -6.0, seed: int = 42) -> np.ndarray:
    rng = np.random.default_rng(seed)
    s = band_noise(n_samples, FS, f_lo, f_hi, rng)
    return simulate_free_field(s, 2.0 * direction(az, el), pos, FS, Impairments(snr_db=20.0), rng=rng).astype(np.float32)


def _rel_error(ref: np.ndarray, got: np.ndarray) -> tuple[float, float]:
    abs_err = float(np.max(np.abs(ref - got)))
    scale = max(float(np.max(np.abs(ref))), 1e-12)
    return abs_err, abs_err / scale


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("weighting", ["phat", "none"])
@pytest.mark.parametrize("remove_diag", [True, False])
def test_equivalence_weighting_and_diag(method, weighting, remove_diag):
    cfg = BeamformerConfig(
        mic_pos=POS6, fs=FS, nfft=512, f_lo=3000.0, f_hi=10000.0,
        weighting=weighting, remove_diag=remove_diag,
        grid=GridConfig(width=48, height=36),
    )
    ref_bf = Beamformer(cfg)
    fast_bf = FastBeamformer(cfg, method=method)
    x = _make_signal(POS6, 4800, 3000.0, 10000.0)

    h_ref = ref_bf.process(x)
    h_fast = fast_bf.process(x)
    assert h_fast.shape == h_ref.shape

    abs_err, rel_err = _rel_error(h_ref, h_fast)
    assert rel_err <= 1e-4, f"{method} w={weighting} rd={remove_diag}: abs={abs_err:.3e}, rel={rel_err:.3e}"

    ang = angle_between_deg(ref_bf.peak(h_ref)["dir"], fast_bf.peak(h_fast)["dir"])
    assert ang < 0.05, f"Tepe açısı farkı büyük: {ang:.4f} deg"


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("focus_distance", [None, 0.6, 1.5])
def test_equivalence_far_and_near_field(method, focus_distance):
    cfg = BeamformerConfig(
        mic_pos=POS6, fs=FS, nfft=512, f_lo=3000.0, f_hi=10000.0,
        weighting="phat", focus_distance=focus_distance,
        grid=GridConfig(width=48, height=36),
    )
    ref_bf = Beamformer(cfg)
    fast_bf = FastBeamformer(cfg, method=method)
    x = _make_signal(POS6, 4800, 3000.0, 10000.0, az=-18.0, el=9.0, seed=7)

    h_ref = ref_bf.process(x)
    h_fast = fast_bf.process(x)
    abs_err, rel_err = _rel_error(h_ref, h_fast)
    assert rel_err <= 1e-4, f"{method} focus={focus_distance}: abs={abs_err:.3e}, rel={rel_err:.3e}"


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("width,height", [(32, 24), (48, 36), (64, 48)])
@pytest.mark.parametrize("nfft", [256, 512, 1024])
def test_equivalence_grids_and_nfft(method, width, height, nfft):
    cfg = BeamformerConfig(
        mic_pos=POS6, fs=FS, nfft=nfft, f_lo=3000.0, f_hi=10000.0,
        weighting="phat", grid=GridConfig(width=width, height=height),
    )
    ref_bf = Beamformer(cfg)
    fast_bf = FastBeamformer(cfg, method=method)
    x = _make_signal(POS6, 2400, 3000.0, 10000.0, az=10.0, el=8.0, seed=11)

    h_ref = ref_bf.process(x)
    h_fast = fast_bf.process(x)
    abs_err, rel_err = _rel_error(h_ref, h_fast)
    assert rel_err <= 1e-4, f"{method} {width}x{height} nfft={nfft}: abs={abs_err:.3e}, rel={rel_err:.3e}"


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("pos", [POS6, POS4], ids=["6mik", "4mik"])
@pytest.mark.parametrize("f_lo,f_hi", [(500.0, 6000.0), (3000.0, 10000.0)])
def test_equivalence_arrays_and_bands(method, pos, f_lo, f_hi):
    cfg = BeamformerConfig(
        mic_pos=pos, fs=FS, nfft=512, f_lo=f_lo, f_hi=f_hi,
        weighting="phat", grid=GridConfig(width=32, height=24),
    )
    ref_bf = Beamformer(cfg)
    fast_bf = FastBeamformer(cfg, method=method)
    x = _make_signal(pos, 4800, f_lo, f_hi, az=-12.0, el=-5.0, seed=19)

    h_ref = ref_bf.process(x)
    h_fast = fast_bf.process(x)
    abs_err, rel_err = _rel_error(h_ref, h_fast)
    assert rel_err <= 1e-4, f"{method} band={f_lo}-{f_hi}: abs={abs_err:.3e}, rel={rel_err:.3e}"


@pytest.mark.parametrize("method", METHODS)
def test_from_csm_path_equivalence(method):
    cfg = BeamformerConfig(
        mic_pos=POS6, fs=FS, nfft=512, f_lo=3000.0, f_hi=10000.0,
        weighting="phat", remove_diag=False, grid=GridConfig(width=32, height=24),
    )
    ref_bf = Beamformer(cfg)
    fast_bf = FastBeamformer(cfg, method=method)
    x = _make_signal(POS6, 4800, 3000.0, 10000.0, seed=23)

    R_ref = ref_bf.csm(x)
    R_fast = fast_bf.csm(x)
    csm_abs, csm_rel = _rel_error(R_ref, R_fast)
    assert csm_rel <= 1e-4, f"CSM farkı: abs={csm_abs:.3e}, rel={csm_rel:.3e}"

    h_ref = ref_bf.from_csm(R_ref)
    h_fast = fast_bf.from_csm(R_ref)
    abs_err, rel_err = _rel_error(h_ref, h_fast)
    assert rel_err <= 1e-4, f"{method} from_csm: abs={abs_err:.3e}, rel={rel_err:.3e}"


@pytest.mark.parametrize("method", METHODS)
def test_input_validation(method):
    cfg = BeamformerConfig(mic_pos=POS6, fs=FS, nfft=512)
    bf = FastBeamformer(cfg, method=method)
    with pytest.raises(ValueError):
        bf.process(np.zeros((4, 4800), dtype=np.float32))
    with pytest.raises(ValueError):
        bf.process(np.zeros((6, 256), dtype=np.float32))
