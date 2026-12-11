"""
Estimate uncertainty on intensities.
"""

import numpy as np

import astropy.units as u

from aiapy.calibrate.utils import get_error_table
from aiapy.utils import telescope_number
from aiapy.utils.decorators import validate_channel

__all__ = ["estimate_error"]


@u.quantity_input
@validate_channel("channel")
def estimate_error(
    counts: u.DN / u.pix,
    channel: u.angstrom,
    *,
    n_sample=1,
    include_preflight=False,
    include_eve=False,
    include_chianti=False,
    error_table=None,
    **kwargs,
) -> u.DN / u.pix:
    """
    Given an observed number of counts estimate the associated errors.

    Calculate the error for a given set of counts for a given channel. This
    calculation includes errors from the shot noise, read noise, quantization, and
    onboard compression. The calculation can also optionally include
    contributions from the photometric calibration and errors in the atomic data.

    .. note::

        This function is adapted directly from the
        `aia_bp_estimate_error.pro <https://sohoftp.nascom.nasa.gov/solarsoft/sdo/aia/idl/response/aia_bp_estimate_error.pro>`__
        routine in SolarSoft.

    Parameters
    ----------
    counts : `~astropy.units.Quantity`
        Observed counts. These should NOT be divided by the exposure time.
        Negative counts are given no shot noise.
    channel : `~astropy.units.Quantity`
        The corresponding channel for the observed counts.
        The error table has one row for each wavelength, so an image taken through the
        thick focal-plane filter gets the same errors as one taken through the thin filter.
    n_sample : `int`, optional
        How many measurements (adjacent pixels, or consecutive images) were
        averaged to produce the measured counts.
    include_preflight : `bool`, optional
        Use the preflight photometric calibration. If True, ``include_eve`` must be False.
    include_eve : `bool`, optional
        Use the EVE photometric calibration. If True, ``include_preflight`` must be False.
    include_chianti : `bool`, optional
        If True, include the atomic data errors from CHIANTI in the uncertainty.
    error_table : `~astropy.table.QTable`
        Error table to use. Use `~aiapy.calibrate.utils.get_error_table` to get the
        appropriate error table.

    Returns
    -------
    `~astropy.units.Quantity`

    See Also
    --------
    aiapy.calibrate.utils.get_error_table
    """
    counts = np.atleast_1d(counts)
    if error_table is None:
        error_table = get_error_table()
    error_table = error_table[error_table["WAVELNTH"] == channel]
    # Shot noise
    # NOTE: pixel and photon are "unitless" so we multiply/divide by these
    # units such that the shot noise has the same units as counts
    pix_per_photon = 1 * u.pixel / u.photon  # use this to get units right
    # Level 1 images have negative pixels: these detected no photons, and the square root of one is NaN
    n_photon = np.clip(counts, 0, None) / error_table["DNPERPHT"] * pix_per_photon
    shot = np.sqrt(n_photon) * error_table["DNPERPHT"] / np.sqrt(n_sample) / pix_per_photon
    # Dark noise
    # NOTE: The dark error of 0.18 is from an analysis of long-term trends in the residual
    # dark error from 2015.
    dark = 0.18 * u.DN / u.pix
    # Read noise
    if kwargs.get("compare_idl", False):
        # The IDL version hardcodes the read noise as 1.15 DN / pixel so we
        # want to use this when comparing against that code and not at any
        # other time. This is why this option is not documented.
        read_noise = 1.15 * u.DN / u.pix
    else:
        # NOTE: This lookup table comes from Table 6 of Boerner et al. (2012)
        # (http://adsabs.harvard.edu/abs/2012SoPh..275...41B). Each
        # channel is attached to one of the four cameras such that the
        # read noise for a given channel depends on what camera it is on.
        read_noise = {
            1: 1.18 * u.DN / u.pix,
            2: 1.20 * u.DN / u.pix,
            3: 1.15 * u.DN / u.pix,
            4: 1.14 * u.DN / u.pix,
        }[telescope_number(channel)]
    read = read_noise / np.sqrt(n_sample)
    # Quantization
    # NOTE: The 1/sqrt(12) factor is the RMS error due to quantization. Under the assumption that the
    # signal is much larger than the least significant bit (LSB), the quantization is not correlated
    # with the signal and has an approximately uniform distribution. The RMS value is thus the
    # standard deviation of this distribution, approximately 1/sqrt(12) LSB.
    # See https://en.wikipedia.org/wiki/Quantization_(signal_processing)
    quant_rms = (1 / np.sqrt(12)) * u.DN / u.pix
    quant = quant_rms / np.sqrt(n_sample)
    # Onboard compression
    compress = shot / error_table["COMPRESS"]
    compress[compress < quant_rms] = quant_rms
    compress[counts < 25 * counts.unit] = 0 * counts.unit
    compress /= np.sqrt(n_sample)
    # Photometric calibration
    if include_eve and include_preflight:
        msg = "Cannot include both EVE and pre-flight correction."
        raise ValueError(msg)
    calib = 0
    if include_eve:
        calib = error_table["EVEERR"]
    elif include_preflight:
        calib = error_table["CALERR"]
    calib = calib * counts
    # CHIANTI atomic errors
    chianti = error_table["CHIANTI"] if include_chianti else 0
    chianti = chianti * counts
    return np.sqrt(shot**2 + dark**2 + read**2 + quant**2 + compress**2 + chianti**2 + calib**2)
