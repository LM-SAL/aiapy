"""
Rebuild the saturated pixels of AIA images.
"""

import copy

import numpy as np
from scipy import ndimage

import astropy.units as u

from sunpy.map import GenericMap

from aiapy.utils.utils import _add_history

__all__ = ["desaturate"]

# The charge that a pixel cannot hold bleeds along its detector column, the first axis of a level 1 image
_ALONG_COLUMN = np.array([[0, 1, 0]] * 3)
# The pixels at the ends of a bleeding column read under the saturation level, down to this share of it (10000 DN,
# under which DESAT takes a pixel as good), and the charge fades out over a few pixels more.
_BLEED_LEVEL = 2 / 3
_BLEED_MARGIN = 3
# A frame says how bright a pixel is in another frame only if it was taken this close to it
_LONGEST_GAP = 60 * u.s
# And only if it was this much shorter: an equally long frame has the pixel clean only when the pixel was fainter
_SHORTER = 0.9


def _affected(image, level):
    """
    Saturated pixels and the pixels above and below them that hold their
    charge.
    """
    runs, count = ndimage.label(image >= _BLEED_LEVEL * level, structure=_ALONG_COLUMN)
    saturated = ndimage.maximum(image, runs, np.arange(1, count + 1)) >= level
    return ndimage.binary_dilation(np.append(False, saturated)[runs], structure=_ALONG_COLUMN, iterations=_BLEED_MARGIN)


def _from_other_frames(rates, clean, seconds):
    """
    Rate of each pixel at time zero: linear in time between the nearest frames
    before and after in which the pixel is clean, or the nearest one if there
    is only one.

    NaN where there is none.
    """
    value = np.full((2, rates.shape[1]), np.nan)
    when = np.full((2, rates.shape[1]), np.nan)
    # From the furthest frame to the nearest, so that the nearest is written last
    for frame in np.argsort(-np.abs(seconds)):
        side = int(seconds[frame] > 0)
        value[side, clean[frame]] = rates[frame, clean[frame]]
        when[side, clean[frame]] = seconds[frame]
    between = value[0] + (value[1] - value[0]) * when[0] / (when[0] - when[1])
    return np.where(np.isnan(between), np.where(np.isnan(value[0]), value[1], value[0]), between)


@u.quantity_input
def desaturate(maps, *, saturation_level: u.DN = 15000 * u.DN):
    """
    Rebuild the saturated pixels of a series of level 1 AIA images.

    In a flare, the brightest pixels receive more light than they can hold.
    They saturate, and the charge that they cannot hold bleeds along the
    detector column into pixels that the flare did not saturate ("blooming").
    During a flare, the automatic exposure control alternates the normal
    exposure with much shorter ones, in which few or none of these pixels are
    saturated.

    Each affected pixel of an image is rebuilt from the shorter exposures
    taken just before and after it in which that pixel is not affected: its
    count rate is interpolated linearly in time and multiplied by the exposure
    time, as :cite:t:`kazachenko2017` do for the 1600 Å channel. This uses the
    short exposures where they are good, as DESAT does for its background
    :cite:p:`schwartz2014`.

    A pixel that is affected or masked in all shorter exposures within a
    minute is left as it was recorded and is set in the mask of the map. In a
    series without shorter exposures, such as the 171 Å images of some flares,
    that is every affected pixel: those can only be rebuilt from the
    diffraction pattern, as Adaptive SE-DESAT does :cite:p:`guastavino2026`.

    .. note::

        Apply this to level 1 images only (before `aiapy.calibrate.register`),
        where the columns of the detector are the columns of the image.

    Parameters
    ----------
    maps : sequence of `~sunpy.map.sources.AIAMap`
        Level 1 AIA images of one channel, in DN, all with the same pixels of
        the detector (full frames, or the same cutout of each, and not
        cutouts that follow the Sun). Include the
        short exposures, and the images just before and after those of
        interest.
    saturation_level : `~astropy.units.Quantity`, optional
        Pixels at or above this value are saturated. The default of 15000 DN
        is the one that the ``NSATPIX`` keyword of level 1 images counts with.

    Returns
    -------
    `list` of `~sunpy.map.sources.AIAMap`
        The images in the order they were given, with their affected pixels
        rebuilt and all other pixels unchanged. The affected pixels that could
        not be rebuilt are set in the mask of the map, and ``NSATPIX`` is the
        number of them at or above ``saturation_level``. ``HISTORY`` gains a
        line with the number of pixels rebuilt. An image without saturated
        pixels is returned as it is.

    Notes
    -----
    An exposure is shorter if it lasted under 0.9 of the exposure time of the
    image that is rebuilt.

    The affected pixels of an image are its saturated pixels and the pixels
    above and below them in their column, as long as these read over two
    thirds of the saturation level, and three pixels more. The ends of a
    bleeding column read under the saturation level: in the images that the
    method was checked on, up to 20 pixels beyond a saturated run read between
    13600 and 15000 DN where a few hundred DN of light fell.

    A pixel that is rebuilt from a short exposure has the noise of that
    exposure, scaled up by the ratio of the exposure times (100 to 200 for
    exposures of 0.015 to 0.03 s), so a few rebuilt pixels can come out
    negative.

    How close the rebuilt pixels come to withheld short exposures and to
    DESAT, and how often an image cannot be rebuilt, is in
    :ref:`aiapy-desaturate-validation`.
    """
    maps = [maps] if isinstance(maps, GenericMap) else list(maps)
    if any(smap.meta.get("lvl_num") != 1 for smap in maps):
        msg = (
            "Can only desaturate level 1 data (LVL_NUM of 1), "
            "where the columns of the detector are the columns of the image."
        )
        raise ValueError(msg)
    if len({smap.wavelength for smap in maps}) > 1:
        msg = "Can only desaturate images of one channel together."
        raise ValueError(msg)
    # Cutouts that follow the Sun move across the detector a whole pixel at a time
    frames = [[*smap.data.shape, smap.meta["crpix1"], smap.meta["crpix2"]] for smap in maps]
    if np.ptp(frames, axis=0).max() >= 0.5:
        msg = (
            "Can only desaturate images of the same pixels of the detector, which cutouts that follow the Sun are not."
        )
        raise ValueError(msg)
    level = saturation_level.to_value(maps[0].unit)
    affected = [_affected(smap.data, level) for smap in maps]
    # A masked pixel says nothing about that pixel in another frame
    unusable = [
        pixels if smap.mask is None else pixels | smap.mask for pixels, smap in zip(affected, maps, strict=True)
    ]
    seconds = np.array([(smap.reference_date - maps[0].reference_date).to_value(u.s) for smap in maps])
    exposures = np.array([smap.exposure_time.to_value(u.s) for smap in maps])
    desaturated = []
    for this, smap in enumerate(maps):
        pixels = affected[this]
        if not pixels.any():
            desaturated.append(smap)
            continue
        gap = np.abs(seconds - seconds[this])
        # A frame without an exposure time, or with a negative one, gives no count rate
        shorter = (exposures > 0) & (exposures < _SHORTER * exposures[this])
        near = np.flatnonzero(shorter & (gap <= _LONGEST_GAP.to_value(u.s)))
        # The reshape gives the arrays their second axis when no frame is near
        shape = (near.size, pixels.sum())
        rates = np.array([maps[frame].data[pixels] / exposures[frame] for frame in near]).reshape(shape)
        # NaN says nothing about a pixel either
        clean = np.array([~unusable[frame][pixels] for frame in near], dtype=bool).reshape(shape) & np.isfinite(rates)
        flux = exposures[this] * _from_other_frames(rates, clean, seconds[near] - seconds[this])
        image = smap.data.astype(float)
        # A pixel that no nearby frame has clean keeps what it read
        unknown = np.zeros(image.shape, dtype=bool)
        unknown[pixels] = np.isnan(flux)
        image[pixels] = np.where(np.isnan(flux), image[pixels], flux)
        meta = copy.deepcopy(smap.meta)
        # BLANK only applies to integer data, and astropy warns when a floating point image is saved with it
        meta.pop("blank", None)
        # The saturated pixels that are left are those that could not be rebuilt
        meta["nsatpix"] = int((unknown & (smap.data >= level)).sum())
        left = f", {unknown.sum()} left as recorded" if unknown.any() else ""
        _add_history(
            meta,
            f"desaturate(saturation_level={saturation_level}), {pixels.sum() - unknown.sum()} pixels rebuilt{left}",
        )
        desaturated.append(
            smap._new_instance(
                image,
                meta,
                plot_settings=copy.deepcopy(smap.plot_settings),
                mask=unknown if smap.mask is None else smap.mask | unknown,
            )
        )
    return desaturated
