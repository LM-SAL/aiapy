"""
Deconvolve an AIA image with the channel point spread function.
"""

import copy
import warnings
from math import ceil

from numpy import asarray

from aiapy.psf import _jit_over_iterations, lax, np
from aiapy.psf.psf import calculate_psf
from aiapy.utils import AIApyUserWarning
from aiapy.utils.utils import _add_history

__all__ = ["deconvolve"]


@_jit_over_iterations
def _rl_deconvolve(img, psf_fft, psf_conj, *, iterations: int):
    def body(_, current):
        est = np.fft.irfft2(np.fft.rfft2(current) * psf_fft)
        # Where the estimate is zero (e.g. an all-zero image) use a zero ratio rather than 0/0,
        # whose NaN the next FFT would spread to every pixel
        ratio = img / np.where(est == 0, np.inf, est)
        update = np.fft.irfft2(np.fft.rfft2(ratio) * psf_conj)
        return current * update

    return lax.fori_loop(0, iterations, body, img)


@_jit_over_iterations
def _bid_deconvolve(img, psf_fft, observed, floor, *, iterations: int):
    def body(_, current):
        est = np.fft.irfft2(np.fft.rfft2(current) * psf_fft, s=img.shape)
        # Keep missing pixels and the padding at zero throughout the iteration.
        return np.maximum(current - np.where(observed, est - img, 0), floor)

    return lax.fori_loop(0, iterations, body, img)


def _bid(img, psf, mask, *, iterations, clip_negative):
    """
    Pad the image with zeros, run the Basic Iterative Deconvolution and cut the padding off again.
    """
    ny, nx = img.shape
    if psf.shape == (2 * ny, 2 * nx):
        padding = tuple((n // 2, n - n // 2) for n in img.shape)
    elif psf.shape == img.shape:
        # Round up to keep light from wrapping around to the opposite edge.
        padding = tuple((ceil(n / 4),) * 2 for n in img.shape)
        psf = np.pad(psf, padding)
    else:
        msg = f"The PSF must have the shape of the image, {img.shape}, or twice that shape, not {psf.shape}."
        raise ValueError(msg)
    img = np.asarray(img, dtype=np.float64)
    valid = np.isfinite(img)
    if mask is not None:
        valid &= ~mask
    padded = np.pad(np.where(valid, img, 0), padding)
    # Center PSF at pixel (0,0)
    psf_fft = np.fft.rfft2(np.fft.ifftshift(psf))
    floor = 0.0 if clip_negative else -np.inf
    img_decon = _bid_deconvolve(padded, psf_fft, np.pad(valid, padding), floor, iterations=iterations)
    (y, _), (x, _) = padding
    return np.where(valid, img_decon[y : y + ny, x : x + nx], img)


def deconvolve(
    smap,
    *,
    psf: np.ndarray | None = None,
    iterations: int = 25,
    clip_negative: bool = True,
    method: str = "richardson_lucy",
):
    """
    Deconvolve an AIA image with the point spread function.

    Richardson-Lucy :cite:p:`richardson1972,lucy1974` conserves the total intensity of the image.
    Basic Iterative Deconvolution (BID) :cite:p:`hofmeister2024` can recover light scattered
    out of the field of view. Use ``method="bid"`` with the revised PSF from
    ``calculate_psf(channel, model="hofmeister2025")``. A full image with this PSF needs
    about 5 GiB of memory.

    .. note::

        If the jax package is installed it will be used to accelerate the computation.
        jax can use CPUs or GPUs, `see their documentation for instructions <https://docs.jax.dev/en/latest/installation.html>`__.
        For more information on PSF deconvolution on a GPU, see :cite:t:`cheung2015`.

    Parameters
    ----------
    smap : `~sunpy.map.Map`
        An AIA image. BID excludes masked and non-finite pixels from the calculation
        and keeps their original values and the input mask.
    psf : array-like, optional
        The point spread function, centered on the pixel at half its size along each axis.
        Defaults to `None` and it will be calculated with `aiapy.psf.calculate_psf`.
        It must have the shape of the image or, for ``method="bid"`` only, twice that shape.
    iterations : `int`, optional
        Number of iterations of the algorithm, defaults to 25.
    clip_negative : `bool`, optional
        Set negative values to zero. Defaults to `True`.
        BID clips the estimate after each iteration. Richardson-Lucy clips the input
        and those pixels stay zero. The SSW routine ``aia_deconvolve_richardsonlucy``
        keeps negative pixels and returns the absolute value of the result.
        For non-negative images the two Richardson-Lucy routines agree to numerical precision.
    method : `str`, optional
        ``"richardson_lucy"`` (the default) or ``"bid"``.

    Returns
    -------
    `~sunpy.map.Map`
        Deconvolved AIA image

    See Also
    --------
    calculate_psf
    """
    if method not in ("richardson_lucy", "bid"):
        msg = f'method must be "richardson_lucy" or "bid", not {method!r}'
        raise ValueError(msg)
    supplied = "" if psf is None else "psf=<supplied>, "
    psf = calculate_psf(smap.wavelength) if psf is None else np.asarray(psf)
    if method == "bid":
        img_decon = _bid(smap.data, psf, smap.mask, iterations=iterations, clip_negative=clip_negative)
    else:
        # We need to promote to float64 for JAX only
        img = smap.data.astype(np.float64) if np.__name__ == "jax.numpy" else smap.data
        if psf.shape != img.shape:
            msg = (
                f"The PSF must have the shape of the image, {img.shape}, not {psf.shape}. "
                'Only method="bid" takes a PSF of twice that shape, as the "hofmeister2025" one is.'
            )
            raise ValueError(msg)
        if clip_negative:
            img = np.where(img < 0, 0, img)
        if np.any(img < 0):
            warnings.warn(
                "Image contains negative intensity values. Consider setting clip_negative to True",
                AIApyUserWarning,
                stacklevel=2,
            )
        # Center PSF at pixel (0,0)
        psf = np.fft.fftshift(psf)
        # Convolution requires FFT of the PSF
        psf = np.fft.rfft2(psf)
        psf_conj = np.conj(psf)
        img_decon = _rl_deconvolve(img, psf, psf_conj, iterations=iterations)
    new_meta = copy.deepcopy(smap.meta)
    _add_history(
        new_meta,
        f"deconvolve({supplied}iterations={iterations}, clip_negative={clip_negative}, method={method!r})",
    )
    return smap._new_instance(
        # Always convert back to numpy array
        asarray(img_decon),
        new_meta,
        plot_settings=copy.deepcopy(smap.plot_settings),
        mask=smap.mask,
    )
