import numpy as np
import pytest
from scipy import signal

import astropy.units as u

from aiapy.calibrate import desaturate
from aiapy.tests.helpers import make_aia_map

FULL_WELL = 16383.0
SATURATION_LEVEL = 15000.0


def _psf(size=257, spacing=16.26, fraction=0.2):
    """
    A narrow core and four arms of diffraction orders, like the PSF of the 171
    Å channel.
    """
    yy, xx = np.mgrid[:size, :size] - size // 2
    core = np.exp(-(xx**2 + yy**2) / (2 * 0.6**2))
    arms = np.zeros_like(core)
    for angle in np.radians([49.8, 40.2, -40.3, -49.9]):
        for order in range(-7, 8):
            if order:
                x, y = order * spacing * np.cos(angle), order * spacing * np.sin(angle)
                arms += np.sinc(order / 10.7) ** 2 * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * 0.6**2))
    return (1 - fraction) * core / core.sum() + fraction * arms / arms.sum()


def _bloom(image):
    """
    Clip at the full well and move the excess charge of each column to the
    nearest pixels that have room.
    """
    recorded = np.minimum(image, FULL_WELL)
    for x in np.flatnonzero((image > FULL_WELL).any(axis=0)):
        excess = (image[:, x] - recorded[:, x]).sum()
        for y in np.argsort(np.abs(np.arange(image.shape[0]) - image[:, x].argmax()), kind="stable"):
            moved = min(excess, FULL_WELL - recorded[y, x])
            recorded[y, x] += moved
            excess -= moved
    return recorded


@pytest.fixture(scope="module")
def flare():
    """
    A flare of two kernels on a background that is not flat: the image without
    saturation, the image as recorded, the PSF and the background.
    """
    yy, xx = np.mgrid[:320, :320]
    background = 200 + 0.5 * xx + 100 * np.sin(yy / 40) ** 2
    kernels = 3e5 * np.exp(-((xx - 150) ** 2 / (2 * 3**2) + (yy - 165) ** 2 / (2 * 5**2)))
    kernels += 1.5e5 * np.exp(-((xx - 160) ** 2 + (yy - 150) ** 2) / (2 * 2**2))
    psf = _psf()
    # The 171 Å channel records one DN for about 17.7 electrons
    unsaturated = (
        np.random.default_rng(1).poisson(signal.fftconvolve(background + kernels, psf, mode="same") * 17.7) / 17.7
    )
    return unsaturated, _bloom(unsaturated), psf, signal.fftconvolve(background, psf, mode="same")


@pytest.mark.parametrize("give_background", [False, True])
def test_desaturate(flare, give_background):
    unsaturated, recorded, psf, background = flare
    saturated = recorded >= SATURATION_LEVEL
    primary = saturated & (unsaturated >= SATURATION_LEVEL)
    smap = make_aia_map(recorded, unit=u.DN, level=1)
    # A pixel that was masked before stays masked
    smap = smap._new_instance(smap.data, smap.meta, mask=np.arange(recorded.size).reshape(recorded.shape) == 0)

    result = desaturate(smap, psf=psf, background=background if give_background else None)

    assert np.array_equal(result.data[~saturated], recorded[~saturated])
    # Blooming moves charge along a column, so the saturated pixels of each column keep their charge
    assert u.allclose(np.where(saturated, result.data, 0).sum(axis=0), np.where(saturated, recorded, 0).sum(axis=0))

    def misplaced(image):
        return np.abs(image - unsaturated)[saturated].sum() / (2 * unsaturated[saturated].sum())

    # Most of the charge was recorded in the wrong pixel, and is put back where the light fell
    assert misplaced(recorded) > 0.7
    assert misplaced(result.data) < 0.08
    assert u.isclose(result.data.max(), unsaturated.max(), rtol=0.03)
    # The saturated pixels that blooming filled are masked
    bloomed = saturated & ~primary
    bloomed[0, 0] = True
    assert (result.mask != bloomed).sum() < 0.03 * saturated.sum()
    assert result.mask[0, 0]


def test_desaturate_nothing_saturated():
    smap = make_aia_map(np.full((16, 16), 100.0), unit=u.DN, level=1)
    assert desaturate(smap) is smap


def test_desaturate_needs_level_1():
    smap = make_aia_map(np.full((16, 16), 20000.0), unit=u.DN)
    with pytest.raises(ValueError, match="Can only desaturate level 1 data"):
        desaturate(smap)
