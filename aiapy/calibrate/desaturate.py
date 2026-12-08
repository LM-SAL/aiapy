"""
Rebuild the saturated pixels of AIA images.
"""

import copy

import numpy as np
from scipy import ndimage

import astropy.units as u

from sunpy.map import GenericMap

__all__ = ["desaturate"]

# The charge that a pixel cannot hold bleeds along its detector column, the first axis of a level 1 image
_ALONG_COLUMN = np.array([[0, 1, 0]] * 3)
# The pixels at the ends of a bleeding column read under the saturation level, down to this share of it (10000 DN,
# under which DESAT takes a pixel as good), and the charge fades out over a few pixels more.
_BLEED_LEVEL = 2 / 3
_BLEED_MARGIN = 3
# A frame says how bright a pixel is in another frame only if it was taken this close to it
_LONGEST_GAP = 60 * u.s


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

    Each affected pixel of an image is rebuilt from the images taken just
    before and after it in which that pixel is not affected: its count rate is
    interpolated linearly in time and multiplied by the exposure time. This
    uses the short exposures where they are good, as DESAT does for its
    background :cite:p:`schwartz2014`.

    A pixel that is affected in all images within a minute is left as it was
    recorded and is set in the mask of the map.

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
        not be rebuilt are set in the mask of the map. An image without
        saturated pixels is returned as it is.

    Notes
    -----
    The affected pixels of an image are its saturated pixels and the pixels
    above and below them in their column, as long as these read over two
    thirds of the saturation level, and three pixels more. The ends of a
    bleeding column read under the saturation level: in the images used for
    the check below, up to 20 pixels beyond a saturated run read between
    13600 and 15000 DN where a few hundred DN of light fell.

    The method was checked on 24 saturated images of 13 flares from 2011 to
    2017 (GOES class C9.7 to X9.3), in all seven EUV channels. Each has a
    short exposure without saturated pixels 12 s before and after it. These
    two, interpolated to the time of the image, were taken as the truth and
    withheld, so the nearest images left were 24 to 40 s away, two to three
    times further than in use. The error is the sum of the absolute
    differences from the truth over the affected pixels and 40 pixels of their
    columns, divided by the light there.

    Rebuilt from the other images, 22 images had an error of 0.02 to 0.24,
    against 0.21 to 1.45 as recorded. The other two, at the peak of an
    impulsive flare, had 0.49 and 0.72. The error was 1.0 to 2.5 times that of
    the truth itself (median 1.5), taken as half the difference between the two
    short exposures. A rebuild whose only error is the scatter between short
    exposures would have about 1.4 times. With all images given, as in use,
    every affected pixel of the 24 series was rebuilt.

    The rebuilt pixels are not scaled to the charge that was recorded: in
    these images it was 75% to 101% of the light that fell on the affected
    pixels (87% in the median image).

    In use, the short exposures are 12 s away. This was checked at pixels that
    are good in every image, where the long exposure is its own truth. Over
    3000 DN and within 10 pixels of the affected ones, the short exposures
    gave the long one with an error of 0.02 to 0.31 (0.07 in the median
    image). The long exposure read 0.7% to 1.1% more than the short ones far
    from the flare, in the 11 images with enough bright pixels there, and
    about 4% more (100 DN or so) up to 20 pixels beyond the affected pixels
    along their columns. Neither is corrected: the rebuilt pixels are likely
    too faint by about 1%, and the pixels beyond the affected ones keep that
    excess.

    Not every saturated image can be rebuilt. In the header keywords of 20
    flares, 5% of the saturated normal exposures had no short exposure within
    a minute, because the exposure control was not alternating in that
    channel, and in 7% every short exposure within a minute had saturated
    pixels of its own (0.1% as many, in the median).

    A pixel that is rebuilt from a short exposure has the noise of that
    exposure, scaled up by the ratio of the exposure times. For exposures of
    0.015 to 0.03 s this ratio is 100 to 200, and about 1% of the rebuilt
    pixels of three of the series came out negative, by up to 480 DN.
    """
    maps = [maps] if isinstance(maps, GenericMap) else list(maps)
    if any(smap.meta["lvl_num"] != 1 for smap in maps):
        msg = "Can only desaturate level 1 data, where the columns of the detector are the columns of the image."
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
    seconds = np.array([(smap.reference_date - maps[0].reference_date).to_value(u.s) for smap in maps])
    exposures = [smap.exposure_time.to_value(u.s) for smap in maps]
    desaturated = []
    for this, smap in enumerate(maps):
        pixels = affected[this]
        if not pixels.any():
            desaturated.append(smap)
            continue
        gap = np.abs(seconds - seconds[this])
        near = np.flatnonzero((np.arange(len(maps)) != this) & (gap <= _LONGEST_GAP.to_value(u.s)))
        # The reshape gives the arrays their second axis when no frame is near
        shape = (near.size, pixels.sum())
        flux = exposures[this] * _from_other_frames(
            np.array([maps[frame].data[pixels] / exposures[frame] for frame in near]).reshape(shape),
            np.array([~affected[frame][pixels] for frame in near], dtype=bool).reshape(shape),
            seconds[near] - seconds[this],
        )
        image = smap.data.astype(float)
        # A pixel that no nearby frame has clean keeps what it read
        unknown = np.zeros(image.shape, dtype=bool)
        unknown[pixels] = np.isnan(flux)
        image[pixels] = np.where(np.isnan(flux), image[pixels], flux)
        desaturated.append(
            smap._new_instance(
                image,
                copy.deepcopy(smap.meta),
                plot_settings=copy.deepcopy(smap.plot_settings),
                mask=unknown if smap.mask is None else smap.mask | unknown,
            )
        )
    return desaturated
