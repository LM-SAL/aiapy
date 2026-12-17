"""
This package contains functions for deconvolving AIA images with the instrument
point spread function (PSF).
"""

from sunpy import log

try:
    from functools import partial

    import jax
    import jax.numpy as np
    from jax import jit
    from jax.lax import fori_loop

    # The PSF calculation needs double precision.
    jax.config.update("jax_enable_x64", True)  # NOQA: FBT003
    _jit_over_iterations = partial(jit, static_argnames=("iterations",))
    log.debug("Using jax for the PSF module.")
except ImportError:
    import numpy as np  # NOQA: F401

    def fori_loop(lower, upper, body_fun, acc):
        for i in range(lower, upper):
            acc = body_fun(i, acc)
        return acc

    def jit(func):
        return func

    _jit_over_iterations = jit
    log.debug("Using numpy for the PSF module.")

from .deconvolve import *
from .psf import *
from .utils import *

__all__ = ["calculate_psf", "deconvolve", "filter_mesh_parameters"]  # NOQA: F405
