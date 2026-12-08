"""
Rebuild the saturated pixels of AIA images.
"""

import copy

import numpy as np
from scipy import fft, ndimage

import astropy.units as u

from sunpy.map import GenericMap

from aiapy.psf import calculate_psf, filter_mesh_parameters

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


def _convolve(image, kernel):
    return fft.irfft2(fft.rfft2(image, workers=-1) * kernel, s=image.shape, workers=-1)


def _fringe_kernel(psf, shape, radius):
    """
    Fourier transform of the PSF without its core, for an image of the given
    shape.

    The kernel is per unit of light in the core, so it turns what a
    pixel would record into the fringes that the same light makes
    elsewhere.
    """
    offsets = [
        np.arange(size) - centre
        for size, centre in zip(psf.shape, np.unravel_index(psf.argmax(), psf.shape), strict=True)
    ]
    core = np.hypot(*np.ix_(*offsets)) < radius
    fringes = np.where(core, 0, psf) / psf[core].sum()
    # The parts of the PSF further than half the image from its center would come back in on the other side
    keep = [(offset >= -(size // 2)) & (offset < size - size // 2) for offset, size in zip(offsets, shape, strict=True)]
    kernel = np.zeros(shape)
    kernel[np.ix_(*[offset[inside] % size for offset, inside, size in zip(offsets, keep, shape, strict=True)])] = (
        fringes[np.ix_(*keep)]
    )
    return fft.rfft2(kernel, workers=-1)


def _local_mean(image, valid, size):
    """
    Mean of the valid pixels in a box around each valid pixel.
    """
    total = ndimage.uniform_filter(np.where(valid, image, 0.0), size)
    return np.divide(total, ndimage.uniform_filter(valid.astype(float), size), out=np.ones_like(total), where=valid)


def _from_fringes(image, affected, flux, psf, spacing, level, iterations):
    """
    Fill the affected pixels that have no flux (NaN) with the light that best
    explains the diffraction fringes of the image.

    This is the expectation-maximization of :cite:t:`schwartz2014`, with
    the light in each bleeding run of a column kept equal to the charge
    recorded there.
    """
    unknown = np.isnan(flux)
    kernel = _fringe_kernel(psf, image.shape, spacing / 2)
    # The fringes are read where the detector is good, and further from an affected pixel than the core of the PSF
    good = (ndimage.distance_transform_edt(~affected) > spacing / 2) & (image < _BLEED_LEVEL * level)
    data = np.where(good, np.clip(image, 0, None), 0)
    # How much of the fringes of each pixel falls on good pixels
    reach = _convolve(good.astype(float), kernel.conj())[affected]
    runs, count = ndimage.label(affected, structure=_ALONG_COLUMN)
    run = runs[affected] - 1
    # Blooming moves charge along a column: what the known pixels of a run do not hold is taken to be in the others.
    # Those are the brightest of the run, where the charge came from, so they get no less than they read. Without
    # this floor they can be left with nothing, since a run records up to a quarter less charge than the light it got.
    left = np.bincount(run, weights=image[affected] - np.where(unknown, 0, flux), minlength=count)
    charge = np.maximum(left, np.bincount(run, weights=np.where(unknown, image[affected], 0), minlength=count))
    flux = np.where(unknown, image[affected], flux)
    light = np.zeros(image.shape)
    for _ in range(iterations):
        light[affected] = flux
        fringes = _convolve(light, kernel)
        # What is left of the image without the fringes, averaged over four diffraction orders.
        # The read noise is about 1 DN, and a background of zero leaves 0 / 0 where there are no fringes.
        background = np.clip(_local_mean(image - fringes, good, round(4 * spacing)), 1, None)
        fitted = flux * _convolve(data / (fringes + background), kernel.conj())[affected] / reach
        total = np.bincount(run, weights=np.where(unknown, fitted, 0), minlength=count)
        scale = np.divide(charge, total, out=np.zeros(count), where=total > 0)
        flux = np.where(unknown, fitted * scale[run], flux)
    return flux


@u.quantity_input
def desaturate(maps, *, psf=None, saturation_level: u.DN = 15000 * u.DN, iterations=10):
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

    A pixel that is affected in all images within a minute is rebuilt from
    the image itself. The mesh of the entrance filter diffracts a known share
    of the light that falls on a pixel into fringes far from it, which do not
    saturate. The light that best explains these fringes is found with the
    expectation-maximization of :cite:t:`schwartz2014`, with the light in each
    bleeding run of a column kept equal to the charge that was recorded there,
    as in :cite:t:`guastavino2019`. These pixels are far less certain and are
    set in the mask of the map.

    .. note::

        Apply this to level 1 images only (before `aiapy.calibrate.register`),
        where the columns of the detector are the columns of the image.

    Parameters
    ----------
    maps : sequence of `~sunpy.map.sources.AIAMap`
        Level 1 AIA images of one channel, in DN, all with the same pixels of
        the detector (full frames, or the same cutout of each). Include the
        short exposures, and the images just before and after those of
        interest. A single map is taken as a series of one, which is rebuilt
        from its fringes.
    psf : array-like, optional
        The point spread function, with its peak at its center. It is only
        used for pixels that are affected in all nearby images.
        Defaults to `None` and it will be calculated with `aiapy.psf.calculate_psf`.
    saturation_level : `~astropy.units.Quantity`, optional
        Pixels at or above this value are saturated. The default of 15000 DN
        is the one that the ``NSATPIX`` keyword of level 1 images counts with.
    iterations : `int`, optional
        Number of iterations of the expectation-maximization, defaults to 10.
        More iterations do better when the saturation is heavy and the fringes
        are bright, and worse when it is light.

    Returns
    -------
    `list` of `~sunpy.map.sources.AIAMap`
        The images in the order they were given, with their affected pixels
        rebuilt and all other pixels unchanged. The pixels that were rebuilt
        from the fringes are set in the mask of the map. An image without
        saturated pixels is returned as it is.

    See Also
    --------
    aiapy.psf.calculate_psf
    aiapy.psf.deconvolve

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

    * Rebuilt from the other images, 22 images had an error of 0.02 to 0.24,
      against 0.21 to 1.45 as recorded. The other two, at the peak of an
      impulsive flare, had 0.49 and 0.72. The error was 1.0 to 2.4 times that
      of the truth itself (median 1.5), taken as half the difference between
      the two short exposures. A rebuild whose only error is the scatter
      between short exposures would have about 1.4 times.
    * With all images given, as in use, no pixel of the 24 series needed the
      fringes.
    * Rebuilt from the fringes alone, the error was 0.17 to 0.81. That is
      better than the recorded image in 16 images, within 0.03 of it in 5 and
      worse in 3 (by up to 0.09).
    * When only the brightest 3% of the affected pixels were rebuilt from the
      fringes, the error on those pixels was 0.16 to 0.54, against 0.41 to
      0.96 as recorded.

    The charge recorded in the affected pixels was 75% to 101% of the light
    that fell on them (87% in the median image). The pixels that are rebuilt
    from the fringes are too faint by as much.

    A pixel that is rebuilt from a short exposure has the noise of that
    exposure, scaled up by the ratio of the exposure times. For exposures of
    0.015 to 0.03 s this ratio is 100 to 200, and about 1% of the rebuilt
    pixels of three of the series came out negative, by up to 480 DN.

    The convolutions of the fringe fit are periodic, so fringes that leave one
    edge of the image come back in on the other. In a cutout, leave a few
    hundred pixels around the flare.
    """
    maps = [maps] if isinstance(maps, GenericMap) else list(maps)
    if any(smap.meta["lvl_num"] != 1 for smap in maps):
        msg = "Can only desaturate level 1 data, where the columns of the detector are the columns of the image."
        raise ValueError(msg)
    if len({smap.wavelength for smap in maps}) > 1:
        msg = "Can only desaturate images of one channel together."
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
        uncertain = np.zeros(image.shape, dtype=bool)
        uncertain[pixels] = np.isnan(flux)
        if uncertain.any():
            if psf is None:
                psf = calculate_psf(smap.wavelength)
            spacing = filter_mesh_parameters()[smap.wavelength]["spacing_e"].to_value(u.pixel)
            flux = _from_fringes(image, pixels, flux, np.asarray(psf), spacing, level, iterations)
        image[pixels] = flux
        desaturated.append(
            smap._new_instance(
                image,
                copy.deepcopy(smap.meta),
                plot_settings=copy.deepcopy(smap.plot_settings),
                mask=uncertain if smap.mask is None else smap.mask | uncertain,
            )
        )
    return desaturated
