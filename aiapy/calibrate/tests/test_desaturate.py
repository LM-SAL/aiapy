import numpy as np
import pytest

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.utils.data import download_file

import sunpy.map

from aiapy.calibrate import desaturate
from aiapy.calibrate.desaturate import _affected
from aiapy.tests.helpers import history, make_aia_map

FLARE = "https://github.com/LM-SAL/aiapy-data/releases/download/v1/aia.lev1_euv_12s.2012-07-12T{}Z.131.image_lev1.fits"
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


def test_desaturate_from_other_frames():
    # A flare that brightens steadily, seen in long exposures that saturate and short ones that do not
    yy, xx = np.mgrid[:96, :96]
    flare = 6e4 * np.exp(-((xx - 40) ** 2 / (2 * 2**2) + (yy - 50) ** 2 / (2 * 3**2)))
    seconds = [0, 12, 24, 36, 48]
    exposures = [0.1, 2, 0.1, 2, 0.1]
    rates = [100 + xx + flare * (1 + 0.02 * time) for time in seconds]
    maps = [_frame(*frame) for frame in zip(rates, seconds, exposures, strict=True)]
    maps[1].meta["blank"] = -32768

    result = desaturate(maps)

    # BLANK is for integers, and the rebuilt image is floating point
    assert "blank" not in result[1].meta
    for frame in (0, 2, 4):
        assert result[frame] is maps[frame]
    for frame in (1, 3):
        assert (maps[frame].data >= SATURATION_LEVEL).sum() > 300
        # The rate of each pixel is linear in time, so the short exposures before and after give it exactly
        assert u.allclose(result[frame].data, rates[frame] * exposures[frame])
        assert not result[frame].mask.any()
        assert result[frame].meta["nsatpix"] == 0
        rebuilt = _affected(maps[frame].data, SATURATION_LEVEL).sum()
        assert history(result[frame]).endswith(f": desaturate(saturation_level=15000.0 DN), {rebuilt} pixels rebuilt")
        # The line is written to the new map only
        assert "history" not in maps[frame].meta


@pytest.mark.parametrize("no_exposure", [0, -0.1])
def test_desaturate_ignores_what_gives_no_rate(no_exposure):
    # A frame whose exposure time is zero or negative, and NaN and a masked pixel in the short exposure nearest to the long one
    yy, xx = np.mgrid[:96, :96]
    flare = 6e4 * np.exp(-((xx - 40) ** 2 / (2 * 2**2) + (yy - 50) ** 2 / (2 * 3**2)))
    seconds = [0, 12, 18, 24, 36]
    exposures = [0.1, 0.1, 0.1, 2, 0.1]
    rates = [100 + xx + flare * (1 + 0.02 * time) for time in seconds]
    maps = [_frame(*frame) for frame in zip(rates, seconds, exposures, strict=True)]
    maps[2].meta["exptime"] = no_exposure
    maps[1].data[45:55, 38:43] = np.nan
    maps[1].data[50, 44] = 9999
    maps[1] = maps[1]._new_instance(maps[1].data, maps[1].meta, mask=maps[1].data == 9999)

    result = desaturate(maps)[3]

    # The rate is linear in time, so the short exposure further away gives it exactly
    assert u.allclose(result.data, rates[3] * exposures[3])
    assert not result.mask.any()


def test_desaturate_masks_what_no_frame_has():
    # A flare that does not change, whose brightest pixels are saturated in the short exposures too
    yy, xx = np.mgrid[:96, :96]
    rate = 100 + xx + 2e5 * np.exp(-((xx - 40) ** 2 / (2 * 2**2) + (yy - 50) ** 2 / (2 * 3**2)))
    exposures = [0.3, 2, 0.3]
    maps = [_frame(rate, seconds, exposure) for seconds, exposure in zip([0, 12, 24], exposures, strict=True)]
    recorded = maps[1].data
    # A pixel that was masked before stays masked
    maps[1] = maps[1]._new_instance(recorded, maps[1].meta, mask=np.arange(recorded.size).reshape(recorded.shape) == 0)
    no_neighbour = _affected(maps[0].data, SATURATION_LEVEL)

    result = desaturate(maps)[1]

    assert result.mask[0, 0]
    result.mask[0, 0] = False
    assert 10 < no_neighbour.sum() < (recorded >= SATURATION_LEVEL).sum() / 2
    assert np.array_equal(result.mask, no_neighbour)
    assert np.array_equal(result.data[no_neighbour], recorded[no_neighbour])
    # NSATPIX counts the saturated pixels that are left
    assert result.meta["nsatpix"] == (recorded[no_neighbour] >= SATURATION_LEVEL).sum() > 10
    rebuilt = _affected(recorded, SATURATION_LEVEL).sum() - no_neighbour.sum()
    assert history(result).endswith(f", {rebuilt} pixels rebuilt, {no_neighbour.sum()} left as recorded")
    assert u.allclose(result.data[~no_neighbour], rate[~no_neighbour] * exposures[1])

    # A frame taken more than a minute away is not used
    late = desaturate([maps[1], _frame(rate, 100, 0.3)])[0]
    assert np.array_equal(late.data, recorded)
    assert late.mask.sum() > (recorded >= SATURATION_LEVEL).sum()


@pytest.mark.parametrize("exposure", [2, 1.9])
def test_desaturate_needs_a_shorter_exposure(exposure):
    # A flare that brightens between exposures of the same length, as in the 171 Å images of 2024-03-19
    yy, xx = np.mgrid[:96, :96]
    flare = 6e4 * np.exp(-((xx - 40) ** 2 / (2 * 2**2) + (yy - 50) ** 2 / (2 * 3**2)))
    maps = [_frame(100 + xx + 0.05 * flare, 0, exposure), _frame(100 + xx + flare, 12, 2)]
    recorded = maps[1].data
    affected = _affected(recorded, SATURATION_LEVEL)
    assert not _affected(maps[0].data, SATURATION_LEVEL).any()

    result = desaturate(maps)[1]

    # The frame before read these pixels when they were faint, which is not what they held when they saturated
    assert np.array_equal(result.data, recorded)
    assert np.array_equal(result.mask, affected)
    assert result.meta["nsatpix"] == (recorded >= SATURATION_LEVEL).sum() > 200
    assert history(result).endswith(f", 0 pixels rebuilt, {affected.sum()} left as recorded")


@pytest.mark.remote_data
def test_desaturate_real_flare():
    # The X1.4 flare of 2012-07-12 at 131 Å: short, long, short, long, short, long and short exposures
    times = ["163436", "163446", "163500", "163510", "163524", "163534", "163548"]
    maps = sunpy.map.Map([download_file(FLARE.format(time), cache=True) for time in times])
    # The short exposures either side of the middle long one have no saturated pixels: they give the truth and are withheld
    before, target, after = maps[2:5]
    rates = [smap.data / smap.exposure_time.to_value(u.s) for smap in (before, after)]
    weight = (target.reference_date - before.reference_date) / (after.reference_date - before.reference_date)
    truth = ((1 - weight) * rates[0] + weight * rates[1]) * target.exposure_time.to_value(u.s)
    pixels = _affected(target.data, SATURATION_LEVEL)

    result = desaturate([*maps[:2], target, *maps[5:]])[2]

    assert not result.mask.any()
    assert target.meta["nsatpix"] > 6000
    assert result.meta["nsatpix"] == 0
    assert np.abs(target.data - truth)[pixels].sum() > 0.5 * truth[pixels].sum()
    assert np.abs(result.data - truth)[pixels].sum() < 0.05 * truth[pixels].sum()


def test_desaturate_needs_the_same_pixels():
    maps = [make_aia_map(np.zeros((16, 16)), unit=u.DN, level=1, crpix1=crpix1) for crpix1 in (8, 9)]
    with pytest.raises(ValueError, match="same pixels of the detector"):
        desaturate(maps)


def test_desaturate_needs_one_channel():
    maps = [make_aia_map(np.zeros((16, 16)), wavelength, unit=u.DN, level=1) for wavelength in (171, 193)]
    with pytest.raises(ValueError, match="Can only desaturate images of one channel together"):
        desaturate(maps)


def test_desaturate_needs_level_1():
    smap = make_aia_map(np.full((16, 16), 20000.0), unit=u.DN)
    with pytest.raises(ValueError, match="Can only desaturate level 1 data"):
        desaturate(smap)
    # A header without the keyword is not known to be level 1
    del smap.meta["lvl_num"]
    with pytest.raises(ValueError, match="Can only desaturate level 1 data"):
        desaturate(smap)
