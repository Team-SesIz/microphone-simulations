"""pytest ile çalışır: python -m pytest tests -q"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from acam import Beamformer, BeamformerConfig, GridConfig, angle_between_deg, direction, geometry  # noqa: E402
from acam.sim import Impairments, band_noise, simulate_free_field  # noqa: E402

FS = 48000
CONFIGS = Path(__file__).resolve().parents[1] / "configs"
POS = geometry.from_json(CONFIGS / "geometry_pent10.json")   # 6 mikrofon
POS4 = geometry.from_json(CONFIGS / "geometry_tri8.json")    # 4 mikrofon


@pytest.mark.parametrize("pos", [POS, POS4], ids=["6mik", "4mik"])
@pytest.mark.parametrize("weighting", ["none", "phat"])
@pytest.mark.parametrize("az,el", [(0, 0), (20, 0), (-15, 10), (10, -12)])
def test_finds_single_source(pos, weighting, az, el):
    bf = Beamformer(BeamformerConfig(mic_pos=pos, fs=FS, f_lo=3000, f_hi=10000, weighting=weighting))
    u = direction(az, el)
    x = simulate_free_field(band_noise(4800, FS, 3000, 10000, 1), 2 * u, pos, FS, Impairments(snr_db=20), rng=2)
    assert angle_between_deg(bf.peak(bf.process(x))["dir"], u) < 1.0


def test_heatmap_shape_and_orientation():
    grid = GridConfig(width=40, height=30)
    bf = Beamformer(BeamformerConfig(mic_pos=POS, fs=FS, f_lo=3000, f_hi=10000, grid=grid))
    # sağ-üstteki kaynak haritanın sağ-üst çeyreğinde görünmeli (satır 0 = üst)
    x = simulate_free_field(band_noise(4800, FS, 3000, 10000, 1), 2 * direction(20, 12), POS, FS, rng=2)
    h = bf.process(x)
    assert h.shape == (30, 40)
    r, c = np.unravel_index(np.argmax(h), h.shape)
    assert r < 15 and c > 20


def test_two_sources():
    bf = Beamformer(BeamformerConfig(mic_pos=POS, fs=FS, f_lo=3000, f_hi=10000))
    rng = np.random.default_rng(0)
    s1, s2 = band_noise(4800, FS, 3000, 10000, rng), band_noise(4800, FS, 3000, 10000, rng)
    u1, u2 = direction(-20, 0), direction(20, 0)
    h = bf.process(simulate_free_field([s1, s2], [2 * u1, 2 * u2], POS, FS, rng=rng))
    W = h.shape[1]
    left, right = h[:, : W // 2].max(), h[:, W // 2:].max()
    assert min(left, right) / max(left, right) > 0.3   # iki kaynak da görünür


def test_wrong_channel_count_raises():
    bf = Beamformer(BeamformerConfig(mic_pos=POS, fs=FS))
    with pytest.raises(ValueError):
        bf.process(np.zeros((4, 4800)))
