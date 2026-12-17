.. include:: ../aiapy/CITATION.rst

.. _citing-aia-psfs:

Revised AIA point spread functions and deconvolution
----------------------------------------------------

If you use ``model="hofmeister2025"`` in `aiapy.psf.calculate_psf`, cite :cite:t:`hofmeister2025` and the Harvard Dataverse dataset :cite:p:`hofmeister_psfs`.
The dataset covers all seven EUV channels.

If you use ``method="bid"`` in `aiapy.psf.deconvolve`, cite :cite:t:`hofmeister2024` for Basic Iterative Deconvolution.
We checked the results against the Python implementation in PSF-Tools :cite:p:`hofmeister_psf_tools`.

For background on deriving point spread functions from partially occulted images, see :cite:t:`hofmeister2022` and the authors' `derivation code <https://github.com/stefanhofmeister/Deriving-PSFs-from-partially-occulted-images>`__.
