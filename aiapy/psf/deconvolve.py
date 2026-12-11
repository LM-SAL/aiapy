"""
Deconvolve an AIA image with the channel point spread function.
"""

import copy
import warnings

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
        # Only the observed pixels correct the estimate, so the padding around them stays zero
        return np.maximum(current - np.where(observed, est - img, 0), floor)

    return lax.fori_loop(0, iterations, body, img)


def _bid(img, psf, *, iterations, clip_negative):
    """
    Pad the image with zeros, run the Basic Iterative Deconvolution and cut the padding off again.
    """
    ny, nx = img.shape
    if psf.shape == (2 * ny, 2 * nx):
        pad_y, pad_x = ny // 2, nx // 2
    elif psf.shape == (ny, nx):
        # A quarter on each side keeps light that wraps around an edge out of the image
        pad_y, pad_x = ny // 4, nx // 4
        psf = np.pad(np.asarray(psf), ((pad_y, pad_y), (pad_x, pad_x)))
    else:
        msg = f"The PSF must have the shape of the image, {img.shape}, or twice that shape, not {psf.shape}."
        raise ValueError(msg)
    padding = ((pad_y, pad_y), (pad_x, pad_x))
    observed = np.pad(np.ones(img.shape, dtype=bool), padding)
    img = np.pad(np.asarray(img, dtype=np.float64), padding)
    # Center PSF at pixel (0,0)
    psf_fft = np.fft.rfft2(np.fft.ifftshift(psf))
    floor = 0.0 if clip_negative else -np.inf
    img_decon = _bid_deconvolve(img, psf_fft, observed, floor, iterations=iterations)
    return img_decon[pad_y : pad_y + ny, pad_x : pad_x + nx]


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

    Perform image deconvolution on an AIA image with the instrument
    point spread function using the Richardson-Lucy deconvolution algorithm :cite:p:`richardson1972,lucy1974`
    or the Basic Iterative Deconvolution (BID) of :cite:t:`hofmeister2024`.

    Richardson-Lucy keeps the total intensity of the image, so it cannot give back the light
    that the telescope scattered out of the field of view.
    BID treats the image as part of a larger, zero-padded one, so it can, and it works with a
    PSF that is twice the size of the image, such as ``calculate_psf(channel, model="hofmeister2025")``.
    That PSF should not be used with Richardson-Lucy.
    With it, deconvolving a full image needs about 4 GB of memory.

    .. note::

        If the jax package is installed it will be used to accelerate the computation.
        jax can use CPUs or GPUs, `see their documentation for instructions <https://docs.jax.dev/en/latest/installation.html>`__.
        For more information on PSF deconvolution on a GPU, see :cite:t:`cheung2015`.

    Parameters
    ----------
    smap : `~sunpy.map.Map`
        An AIA image.
    psf : array-like, optional
        The point spread function, centered on the pixel at half its size along each axis.
        Defaults to `None` and it will be calculated with `aiapy.psf.calculate_psf`.
        It must have the shape of the image or, for ``method="bid"`` only, twice that shape.
    iterations : `int`, optional
        Number of iterations of the algorithm, defaults to 25.
    clip_negative : `bool`, optional
        If the image has negative intensity values, set them to zero.
        Defaults to `True`.
        Clipped pixels stay zero in the output because each Richardson-Lucy
        iteration multiplies the current estimate. The SSW routine
        ``aia_deconvolve_richardsonlucy`` does not clip; it keeps negative pixels
        and returns the absolute value of the result, so the two differ at and
        near negative pixels. For non-negative images they agree to numerical precision.
        With ``method="bid"`` the image is used as it is, and it is the result that is
        kept from going negative, at every iteration. Set this to `False` to allow
        negative intensities in the result, which can show that the image or the PSF is off.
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
    # TODO: Should check to make sure this is a full-frame image?
    # We need to promote to float64 for JAX only
    img = smap.data.astype(np.float64) if np.__name__ == "jax.numpy" else smap.data
    supplied = "" if psf is None else "psf=<supplied>, "
    if psf is None:
        psf = calculate_psf(smap.wavelength)
    if method == "bid":
        img_decon = _bid(img, psf, iterations=iterations, clip_negative=clip_negative)
    else:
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
