"""
Rebuild the saturated pixels of AIA images.
"""

import copy

import numpy as np
from scipy import fft, ndimage

import astropy.units as u

from aiapy.psf import calculate_psf, filter_mesh_parameters

__all__ = ["desaturate"]

# The charge that a pixel cannot hold bleeds along its detector column, the first axis of a level 1 image
_ALONG_COLUMN = np.array([[0, 1, 0]] * 3)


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


@u.quantity_input
def desaturate(smap, *, psf=None, background=None, saturation_level: u.DN = 15000 * u.DN, iterations=25):
    """
    Rebuild the saturated pixels of a level 1 AIA image from its diffraction
    fringes.

    In a flare, the brightest pixels receive more light than they can hold.
    They saturate, and the charge that they cannot hold bleeds along the
    detector column into pixels that the flare did not saturate ("blooming").
    The image still records where the light fell, because the mesh of the
    entrance filter diffracts a known share of it into fringes, far from the
    flare, that do not saturate :cite:p:`schwartz2014`.

    This function finds the light in the saturated pixels that best explains
    the fringes, with the same expectation-maximization as
    :cite:t:`schwartz2014`. As blooming moves charge but does not lose it,
    the light in each saturated run of a column is kept equal to the charge
    recorded there, as in :cite:t:`guastavino2019`. The fringes therefore
    decide where in each run the light fell, and the recorded charge decides
    how much there was.

    .. note::

        Apply this to level 1 images only (before `aiapy.calibrate.register`),
        where the columns of the detector are the columns of the image.

    .. note::

        The result is as good as the background under the fringes. By default
        it is the local mean of what is left of the image without the fringes,
        which cannot follow structure of the corona smaller than about four
        diffraction orders. For a flare in front of bright loops, the fringes
        are fainter than this structure and the rebuilt pixels are uncertain.
        See the notes below.

    Parameters
    ----------
    smap : `~sunpy.map.sources.AIAMap`
        Level 1 AIA image, in DN. This can be a cutout or a full-frame image.
        In a cutout, leave a few hundred pixels around the flare, as only the
        fringes inside the image can be used.
    psf : array-like, optional
        The point spread function, with its peak at its center.
        Defaults to `None` and it will be calculated with `aiapy.psf.calculate_psf`.
    background : array-like, optional
        The image without the fringes of the saturated pixels, with the same
        shape and unit as ``smap``. Only its values away from the saturated
        pixels are used. Defaults to `None` and it is estimated from the image.
    saturation_level : `~astropy.units.Quantity`, optional
        Pixels at or above this value are saturated. The default of 15000 DN
        is the one that the ``NSATPIX`` keyword of level 1 images counts with.
    iterations : `int`, optional
        Number of iterations of the expectation-maximization, defaults to 25.

    Returns
    -------
    `~sunpy.map.sources.AIAMap`
        ``smap`` with the saturated pixels rebuilt. All other pixels are
        unchanged, so the image still has its fringes and can be passed to
        `aiapy.psf.deconvolve`. Saturated pixels that are rebuilt below
        ``saturation_level`` were filled by blooming. They are set in the
        mask of the map, as fringes this faint say little about their value.
        If no pixel is saturated, ``smap`` itself is returned.

    See Also
    --------
    aiapy.psf.calculate_psf
    aiapy.psf.deconvolve

    Notes
    -----
    The point spread function is split in two at half the distance between two
    diffraction orders of the entrance filter. The core inside is what a pixel
    records of the light that falls on it. The rest are the fringes. Pixels
    closer to a saturated pixel than this distance are not used, as they hold
    light of its core.

    The method was checked on two 2 s exposures of the X4.9 flare of
    2014-02-25 (171 Å, 00:46:47 and 00:47:11 UT) against the unsaturated
    0.04 s exposure taken between them. The charge recorded in the saturated
    pixels was 82% and 95% of the light that the short exposure has there.
    This is why the recorded charge is kept: the fringes alone do not say
    how much light there was, as a small error in the background, summed over
    the many pixels that the fringes cover, is a large error in the light.
    The rebuilt peaks were 15% and 11% above the short exposure. Of the light,
    36% and 39% was in the wrong pixel, against 53% and 54% in the recorded
    images, and two thirds of the pixels that the short exposure has above the
    saturation level were rebuilt above it. The flare changed in the 12 s
    between the exposures, so some of this difference is not an error.

    The convolutions are periodic, so fringes that leave one edge of the image
    come back in on the other.
    """
    if smap.meta["lvl_num"] != 1:
        msg = "Can only desaturate level 1 data, where the columns of the detector are the columns of the image."
        raise ValueError(msg)
    image = smap.data.astype(float)
    level = saturation_level.to_value(smap.unit)
    saturated = image >= level
    if not saturated.any():
        return smap
    if psf is None:
        psf = calculate_psf(smap.wavelength)
    spacing = filter_mesh_parameters()[smap.wavelength]["spacing_e"].to_value(u.pixel)
    kernel = _fringe_kernel(np.asarray(psf), image.shape, spacing / 2)
    fit = ndimage.distance_transform_edt(~saturated) > spacing / 2
    data = np.where(fit, np.clip(image, 0, None), 0)
    runs, _ = ndimage.label(saturated, structure=_ALONG_COLUMN)
    run = runs[saturated] - 1
    charge = np.bincount(run, weights=image[saturated])
    # How much of the fringes of each saturated pixel falls on pixels that are used
    reach = _convolve(fit.astype(float), kernel.conj())[saturated]
    flux = image[saturated]
    light = np.zeros(image.shape)
    for _ in range(iterations):
        light[saturated] = flux
        fringes = _convolve(light, kernel)
        # What is left of the image without the fringes, averaged over four diffraction orders.
        # The read noise is about 1 DN, and a background of zero leaves 0 / 0 where there are no fringes.
        local = _local_mean(image - fringes, fit, round(4 * spacing)) if background is None else background
        flux = flux * _convolve(data / (fringes + np.clip(local, 1, None)), kernel.conj())[saturated] / reach
        flux *= (charge / np.bincount(run, weights=flux))[run]
    image[saturated] = flux
    bloomed = saturated & (image < level)
    return smap._new_instance(
        image,
        copy.deepcopy(smap.meta),
        plot_settings=copy.deepcopy(smap.plot_settings),
        mask=bloomed if smap.mask is None else smap.mask | bloomed,
    )
