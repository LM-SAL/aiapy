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
        est = np.fft.irfft2(np.fft.rfft2(current) * psf_fft, s=img.shape)
        # Where the estimate is zero (e.g. an all-zero image) use a zero ratio rather than 0/0,
        # whose NaN the next FFT would spread to every pixel
        ratio = img / np.where(est == 0, np.inf, est)
        update = np.fft.irfft2(np.fft.rfft2(ratio) * psf_conj, s=img.shape)
        return current * update

    return lax.fori_loop(0, iterations, body, img)


def deconvolve(
    smap,
    *,
    psf: np.ndarray | None = None,
    iterations: int = 25,
    clip_negative: bool = True,
):
    """
    Deconvolve an AIA image with the point spread function.

    Perform image deconvolution on an AIA image with the instrument
    point spread function using the Richardson-Lucy deconvolution algorithm :cite:p:`richardson1972,lucy1974`.

    .. note::

        If the jax package is installed it will be used to accelerate the computation.
        jax can use CPUs or GPUs, `see their documentation for instructions <https://docs.jax.dev/en/latest/installation.html>`__.
        For more information on PSF deconvolution on a GPU, see :cite:t:`cheung2015`.

    Parameters
    ----------
    smap : `~sunpy.map.Map`
        An AIA image.
    psf : array-like, optional
        The point spread function, centered at pixel ``[ny // 2, nx // 2]`` for shape ``(ny, nx)``.
        Defaults to `None` and it will be calculated with `aiapy.psf.calculate_psf`.
    iterations : `int`, optional
        Number of iterations in the Richardson-Lucy algorithm, defaults to 25.
    clip_negative : `bool`, optional
        If the image has negative intensity values, set them to zero.
        Defaults to `True`.
        Clipped pixels stay zero in the output because each Richardson-Lucy
        iteration multiplies the current estimate. The SSW routine
        ``aia_deconvolve_richardsonlucy`` does not clip; it keeps negative pixels
        and returns the absolute value of the result, so the two differ at and
        near negative pixels. For non-negative images with even dimensions and
        a normalized PSF they agree to numerical precision.

    Returns
    -------
    `~sunpy.map.Map`
        Deconvolved AIA image

    See Also
    --------
    calculate_psf
    """
    # TODO: Should check to make sure this is a full-frame image?
    # We need to promote to float64 for JAX only
    img = smap.data.astype(np.float64) if np.__name__ == "jax.numpy" else smap.data
    if clip_negative:
        img = np.where(img < 0, 0, img)
    if np.any(img < 0):
        warnings.warn(
            "Image contains negative intensity values. Consider setting clip_negative to True",
            AIApyUserWarning,
            stacklevel=2,
        )
    supplied = "" if psf is None else "psf=<supplied>, "
    if psf is None:
        psf = calculate_psf(smap.wavelength)
    # Center PSF at pixel (0,0)
    psf = np.fft.ifftshift(psf)
    # Convolution requires FFT of the PSF
    psf = np.fft.rfft2(psf)
    psf_conj = np.conj(psf)
    img_decon = _rl_deconvolve(img, psf, psf_conj, iterations=iterations)
    new_meta = copy.deepcopy(smap.meta)
    _add_history(new_meta, f"deconvolve({supplied}iterations={iterations}, clip_negative={clip_negative})")
    return smap._new_instance(
        # Always convert back to numpy array
        asarray(img_decon),
        new_meta,
        plot_settings=copy.deepcopy(smap.plot_settings),
        mask=smap.mask,
    )
