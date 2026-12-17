import numpy as np
import pytest

import sunpy.map

import aiapy.psf
from aiapy.tests.helpers import history, make_aia_map
from aiapy.utils import AIApyUserWarning


def test_deconvolve(aia_171_map) -> None:
    pytest.importorskip(modname="jax", reason="Cannot import jax. Skipping deconvolution test with full PSF")
    map_decon = aiapy.psf.deconvolve(aia_171_map)
    assert isinstance(map_decon, sunpy.map.GenericMap)
    assert map_decon.data.shape == aia_171_map.data.shape


@pytest.mark.parametrize(("ny", "nx"), [(128, 128), (127, 128), (128, 127)])
def test_deconvolve_delta_psf(aia_171_positive_map, ny, nx) -> None:
    # A delta-function PSF centered like calculate_psf leaves the image unchanged
    smap = make_aia_map(aia_171_positive_map.data[:ny, :nx])
    psf = np.zeros((ny, nx))
    psf[ny // 2, nx // 2] = 1
    map_decon = aiapy.psf.deconvolve(smap, psf=psf.tolist(), iterations=5)
    np.testing.assert_allclose(map_decon.data, smap.data, rtol=1e-10)
    assert history(map_decon).endswith(
        ": deconvolve(psf=<supplied>, iterations=5, clip_negative=True, method='richardson_lucy')"
    )


def test_deconvolve_matches_idl(aia_171_positive_map, psf_128) -> None:
    # Reference values from SSW: aia_deconvolve_richardsonlucy(image, psf, niter=25)
    # See test_idl.py::test_deconvolve_consistent for the full comparison.
    map_decon = aiapy.psf.deconvolve(aia_171_positive_map, psf=psf_128, iterations=25)
    np.testing.assert_allclose(
        [map_decon.data[50, 70], map_decon.data[64, 64], map_decon.data[100, 40]],
        [11721.527399200102, 130.73597027588772, 365.912288319648],
        rtol=1e-10,
    )


@pytest.mark.parametrize("value", [0, -1])
def test_deconvolve_non_positive_image(aia_171_test_map, psf_128, value) -> None:
    # After clipping the image and every estimate are zero, which must not become NaN
    smap = aia_171_test_map._new_instance(np.full((128, 128), value, dtype=float), aia_171_test_map.meta)
    np.testing.assert_array_equal(aiapy.psf.deconvolve(smap, psf=psf_128, iterations=2).data, 0)


def test_deconvolve_negative_pixels(aia_171_test_map, psf_128) -> None:
    negative = aia_171_test_map.data < 0
    assert negative.any()
    # Clipped pixels start at zero and the multiplicative update keeps them there
    map_decon = aiapy.psf.deconvolve(aia_171_test_map, psf=psf_128, iterations=5)
    np.testing.assert_array_equal(map_decon.data[negative], 0)
    with pytest.warns(AIApyUserWarning, match="Image contains negative intensity values."):
        aiapy.psf.deconvolve(aia_171_test_map, psf=psf_128, iterations=1, clip_negative=False)


@pytest.mark.parametrize(("size", "psf_size"), [(16, 16), (16, 32), (18, 18), (15, 30)])
def test_deconvolve_bid_recovers_light_scattered_out_of_the_field(size, psf_size) -> None:
    # A bright source at the edge of the field and a PSF that spreads 40% of the light evenly
    truth = np.ones((size, size))
    truth[0, 2] = 1000
    psf = np.full((psf_size, psf_size), 0.4 / psf_size**2)
    psf[psf_size // 2, psf_size // 2] += 0.6
    # What the detector records: every pixel of the truth puts a shifted copy of the PSF on it
    psf_field = np.pad(psf, size - psf_size // 2)
    observed = np.zeros_like(truth)
    for (y, x), value in np.ndenumerate(truth):
        observed += value * psf_field[size - y : 2 * size - y, size - x : 2 * size - x]
    # Part of the light left the field, which Richardson-Lucy cannot give back
    assert observed.sum() < 0.9 * truth.sum()
    map_decon = aiapy.psf.deconvolve(make_aia_map(observed, 171), psf=psf, method="bid", iterations=40)
    np.testing.assert_allclose(map_decon.data, truth, rtol=1e-8)


def test_deconvolve_bid_missing_pixels() -> None:
    data = np.zeros((8, 8))
    data[2, 1:4] = [np.nan, 4, 100]
    smap = make_aia_map(data)
    smap.mask = data == 100
    psf = np.zeros_like(data)
    psf[4, 4:6] = [0.75, 0.25]
    # Only the 4 is observed. Its estimate rises to 5, then 5.25, without light from the masked pixel.
    expected = data.copy()
    expected[2, 2] = 5.25
    result = aiapy.psf.deconvolve(smap, psf=psf, method="bid", iterations=2, clip_negative=False)
    np.testing.assert_allclose(result.data, expected, atol=1e-12)
    np.testing.assert_array_equal(result.mask, data == 100)


def test_deconvolve_bid_negative_pixels(aia_171_test_map) -> None:
    # With a delta-function PSF the result is the image, with or without its negative pixels
    psf = np.zeros(aia_171_test_map.data.shape)
    psf[64, 64] = 1
    assert (aia_171_test_map.data < 0).any()
    clipped = aiapy.psf.deconvolve(aia_171_test_map, psf=psf.tolist(), method="bid", iterations=2)
    np.testing.assert_allclose(clipped.data, np.clip(aia_171_test_map.data, 0, None), atol=1e-9)
    assert history(clipped).endswith(": deconvolve(psf=<supplied>, iterations=2, clip_negative=True, method='bid')")
    kept = aiapy.psf.deconvolve(aia_171_test_map, psf=psf, method="bid", iterations=2, clip_negative=False)
    np.testing.assert_allclose(kept.data, aia_171_test_map.data, atol=1e-9)


def test_deconvolve_invalid_input(aia_171_test_map, psf_128) -> None:
    with pytest.raises(ValueError, match='method must be "richardson_lucy" or "bid"'):
        aiapy.psf.deconvolve(aia_171_test_map, psf=psf_128, method="landweber")
    with pytest.raises(ValueError, match="The PSF must have the shape of the image"):
        aiapy.psf.deconvolve(aia_171_test_map, psf=psf_128[:64, :64], method="bid")
    # Richardson-Lucy takes only a PSF of the shape of the image
    with pytest.raises(ValueError, match='Only method="bid" takes a PSF of twice that shape'):
        aiapy.psf.deconvolve(aia_171_test_map, psf=np.zeros((256, 256)))
