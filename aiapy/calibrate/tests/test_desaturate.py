import numpy as np
import pytest
from scipy import ndimage, signal

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time

from aiapy.calibrate import desaturate
from aiapy.tests.helpers import make_aia_map

FULL_WELL = 16383.0
SATURATION_LEVEL = 15000.0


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


def _frame(rate, seconds, exposure):
    """
    The level 1 image of an exposure, taken some seconds into 2020.
    """
    coordinate = SkyCoord(
        0 * u.arcsec,
        0 * u.arcsec,
        frame="helioprojective",
        observer="earth",
        obstime=Time("2020-01-01") + seconds * u.s,
    )
    return make_aia_map(_bloom(rate * exposure), unit=u.DN, level=1, exptime=exposure, coordinate=coordinate)


def _error(image, truth, pixels):
    return np.abs(image - truth)[pixels].sum() / truth[pixels].sum()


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


def test_desaturate_from_other_frames():
    # A flare that brightens steadily, seen in long exposures that saturate and short ones that do not
    yy, xx = np.mgrid[:96, :96]
    flare = 6e4 * np.exp(-((xx - 40) ** 2 / (2 * 2**2) + (yy - 50) ** 2 / (2 * 3**2)))
    seconds = [0, 12, 24, 36, 48]
    exposures = [0.1, 2, 0.1, 2, 0.1]
    rates = [100 + xx + flare * (1 + 0.02 * time) for time in seconds]
    maps = [_frame(*frame) for frame in zip(rates, seconds, exposures, strict=True)]

    result = desaturate(maps)

    for frame in (0, 2, 4):
        assert result[frame] is maps[frame]
    for frame in (1, 3):
        assert (maps[frame].data >= SATURATION_LEVEL).sum() > 300
        # The rate of each pixel is linear in time, so the short exposures before and after give it exactly
        assert u.allclose(result[frame].data, rates[frame] * exposures[frame])
        assert not result[frame].mask.any()

    # A frame taken more than a minute away is not used, so all of it comes from the fringes
    late = _frame(rates[0], 100, 0.1)
    assert desaturate([maps[1], late], psf=_psf())[0].mask.sum() > 300


def test_desaturate_from_fringes():
    # A flare that does not change, whose brightest pixels are saturated in the short exposures too
    yy, xx = np.mgrid[:320, :320]
    background = 200 + 0.5 * xx + 100 * np.sin(yy / 40) ** 2
    kernels = 3e5 * np.exp(-((xx - 150) ** 2 / (2 * 3**2) + (yy - 165) ** 2 / (2 * 5**2)))
    kernels += 1.5e5 * np.exp(-((xx - 160) ** 2 + (yy - 150) ** 2) / (2 * 2**2))
    psf = _psf()
    truth = signal.fftconvolve(background + kernels, psf, mode="same")
    rng = np.random.default_rng(1)
    exposures = [0.3, 2, 0.3]
    # The 171 Å channel records one DN for about 17.7 electrons
    maps = [
        _frame(rng.poisson(truth / 2 * exposure * 17.7) / 17.7 / exposure, seconds, exposure)
        for seconds, exposure in zip([0, 12, 24], exposures, strict=True)
    ]
    recorded = maps[1].data
    # A pixel that was masked before stays masked
    maps[1] = maps[1]._new_instance(recorded, maps[1].meta, mask=np.arange(recorded.size).reshape(recorded.shape) == 0)
    saturated = recorded >= SATURATION_LEVEL
    no_neighbour = (maps[0].data >= SATURATION_LEVEL) & (maps[2].data >= SATURATION_LEVEL)

    result = desaturate(maps, psf=psf)[1]

    # Pixels away from the saturated ones and the ends of their bleeding columns are not touched
    far = ~ndimage.binary_dilation(recorded >= 10000, iterations=4)
    assert np.array_equal(result.data[far], recorded[far])
    assert result.mask[0, 0]
    result.mask[0, 0] = False
    # Only the pixels that are saturated in the short exposures, and their bleed, come from the fringes
    assert result.mask[no_neighbour].all()
    assert no_neighbour.sum() > 100
    assert result.mask.sum() < 2 * no_neighbour.sum()
    assert _error(recorded, truth, result.mask) > 0.8
    assert _error(result.data, truth, result.mask) < 0.1
    assert _error(result.data, truth, saturated & ~result.mask) < 0.01

    # Without the short exposures, all of it comes from the fringes
    alone = desaturate(maps[1], psf=psf)[0]
    assert alone.mask[saturated].all()
    assert _error(recorded, truth, saturated) > 0.5
    assert _error(alone.data, truth, saturated) < 0.3


def test_desaturate_needs_one_channel():
    maps = [make_aia_map(np.zeros((16, 16)), wavelength, unit=u.DN, level=1) for wavelength in (171, 193)]
    with pytest.raises(ValueError, match="Can only desaturate images of one channel together"):
        desaturate(maps)


def test_desaturate_needs_level_1():
    smap = make_aia_map(np.full((16, 16), 20000.0), unit=u.DN)
    with pytest.raises(ValueError, match="Can only desaturate level 1 data"):
        desaturate(smap)
