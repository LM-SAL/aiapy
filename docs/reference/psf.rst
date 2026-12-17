======================================
Point Spread Functions (``aiapy.psf``)
======================================

.. automodapi:: aiapy.psf
    :no-inheritance-diagram:
    :no-heading:

See :ref:`citing-aia-psfs` for the papers, data and reference code to cite.

.. _psf-jax-device:

Choosing a JAX device
---------------------

With JAX installed, ``aiapy`` uses its default device for the Grigis PSF calculation and for both deconvolution methods.
JAX normally selects a GPU when available and otherwise uses the CPU.
Without JAX, ``aiapy`` uses NumPy.
The Hofmeister PSFs are read from FITS files on the CPU.

To run on the CPU even when a GPU is available, use `jax.default_device` with a full-frame level 1 AIA map named ``aia_map``.

.. code-block:: python

    import jax

    from aiapy.psf import calculate_psf, deconvolve

    with jax.default_device(jax.devices("cpu")[0]):
        psf = calculate_psf(aia_map.wavelength)
        result = deconvolve(aia_map, psf=psf)

With `GPU support <https://docs.jax.dev/en/latest/installation.html>`__ installed, use ``jax.devices("gpu")[0]`` to select the first GPU.
The previous device setting is restored when the block ends.
