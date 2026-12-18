"""
Temperature response functions for the AIA EUV channels.
"""

import warnings
from copy import copy
from threading import Lock

import numpy as np
from sunkit_instruments.response import SourceSpectra

import astropy.units as u
from astropy.io import fits

from aiapy.data._manager import manager
from aiapy.response.channel import Channel
from aiapy.utils import AIApyUserWarning

__all__ = ["get_source_spectra", "get_temperature_response"]

_EMISSIVITY_URL = "https://raw.githubusercontent.com/LM-SAL/backup-files/refs/heads/aia/static/aiapy/"
_EMISSIVITY_LOCK = Lock()


@manager.require(
    "emissivity_v9",
    [_EMISSIVITY_URL + "aia_V9_emissivity.fits"],
    "b926fe19f7daabd596f5b42d8997114223ebf7a5f434ba09d086a9f8cf2bd24b",
)
def _get_solarsoft_file():
    return manager.get("emissivity_v9")


@manager.require(
    "emissivity_chianti11",
    [_EMISSIVITY_URL + "aia_chianti11_emissivity.fits"],
    "90dbd44f455a8a6e9c2f0aca2f32474ad5dd8ea8167851aad6f751ed546c252f",
)
def _get_chianti11_file():
    return manager.get("emissivity_chianti11")


_EMISSIVITY_FILES = {"solarsoft": _get_solarsoft_file, "chianti11": _get_chianti11_file}


def get_source_spectra(source="solarsoft"):
    """
    Load precomputed line and continuum emissivities for AIA temperature responses.

    The first call for each source downloads and caches its FITS file.

    Parameters
    ----------
    source : `str`, optional
        ``"solarsoft"`` (default) uses SolarSoft's ``aia_V9_fullemiss.genx``
        (CHIANTI 9.0.1). Only this source supports ``chiantifix``.
        ``"chianti11"`` uses CHIANTI 11.0.2 spectra computed with fiasco.

    Returns
    -------
    `sunkit_instruments.response.SourceSpectra`
        Emissivity from 1 to 901 Å in 0.1 Å steps. The ``meta`` attribute records
        the plasma model, abundances and empirical corrections.

    Notes
    -----
    Use care when interpreting 94 Å alone between log T = 6.1 and 6.4.
    The Fe XIV line near 93.6 Å moved out of the passband in CHIANTI 11.
    Its 94 Å response is 18% to 56% of SolarSoft's with ``chiantifix`` in this range.
    At log T = 4.9 the 304 Å response is about 2.7 times SolarSoft's because
    the CHIANTI 11 file boosts both He II lines and SolarSoft V9 boosts only one.
    """
    if source not in _EMISSIVITY_FILES:
        msg = f"source must be one of {', '.join(map(repr, _EMISSIVITY_FILES))}, not {source!r}"
        raise ValueError(msg)
    get_file = _EMISSIVITY_FILES[source]
    # SunPy shares the active namespace between require and get across threads.
    with _EMISSIVITY_LOCK:
        path = get_file()
    with fits.open(path) as hdul:
        header = hdul[0].header
        # astype gives native byte order, which xarray needs
        temperature = 10 ** hdul["TEMPERATURE"].data["logte"].astype(float) * u.K
        wavelength = hdul["WAVELENGTH"].data["wavelength"].astype(float) * u.angstrom
        emissivity = hdul["EMISSIVITY"].data.astype(float) * u.Unit("ph cm3 s-1 sr-1 Angstrom-1")
        meta = {
            "chianti_version": header["CHIANTI"],
            "abundance": header["ABUNDANC"],
            "ioneq": header["IONEQ"],
            "pressure": header["PRESSURE"] * u.K / u.cm**3,
            "fixes": list(header["HISTORY"]),
        }
        if "CHIANTIFIX" in hdul:
            chiantifix = hdul["CHIANTIFIX"].data
            meta["source"] = header["EMISFILE"]
            meta["chiantifix"] = {
                str(channel): row.astype(float) * u.Unit("cm5 DN / (pix s)")
                for channel, row in zip(chiantifix["channel"], chiantifix["chiantifix"], strict=True)
            }
        else:
            meta["source"] = f"fiasco {header['FIASCO']}"
    return SourceSpectra(temperature, wavelength, emissivity, density=meta["pressure"] / temperature, meta=meta)


def _check_wavelength_coverage(channel, wavelength):
    lower, upper = wavelength.min(), wavelength.max()
    if not lower <= channel.channel <= upper:
        msg = f"The spectra cover {lower:.0f} to {upper:.0f}, which leaves out the {channel.name} Å channel"
        raise ValueError(msg)

    grid = channel.wavelength
    outside = (grid < lower) | (grid > upper)
    if outside.any() and np.any(channel.wavelength_response()[outside] != 0):
        warnings.warn(
            f"The spectra cover only part of the {channel.name} Å channel response. "
            "The temperature response may be underestimated.",
            AIApyUserWarning,
            stacklevel=3,
        )


def get_temperature_response(channel, spectra, obstime=None, *, chiantifix=False):
    """
    Return the temperature grid and response of an AIA EUV channel.

    Parameters
    ----------
    channel : `aiapy.response.Channel`
        An EUV channel with the desired calibration and filter settings.
    spectra : `sunkit_instruments.response.SourceSpectra`
        Emissivity from `get_source_spectra` or custom spectra covering the
        channel. Supply wavelengths in Å when constructing custom spectra.
        If the spectra include the nominal wavelength but omit part of the
        response, the calculation returns the partial response with a warning.
    obstime : `~astropy.time.Time`, optional
        Observation time or array of times. If omitted, no time-dependent
        degradation is applied and EVE normalization uses the first epoch.
    chiantifix : `bool`, optional
        Apply SolarSoft's empirical 94 Å correction. Requires a thin filter,
        ``include_eve_correction=True`` and ``get_source_spectra("solarsoft")``.
        The correction is zero for other EUV channels.

    Returns
    -------
    temperature : `~astropy.units.Quantity`
        One-dimensional temperature grid in K.
    response : `~astropy.units.Quantity`
        Response in ``cm5 DN / (pix s)``. The last axis corresponds to
        ``temperature``. Any leading axes match the shape of ``obstime``.
    """
    if not isinstance(channel, Channel):
        msg = f"channel must be an aiapy.response.Channel, not {type(channel).__name__}"
        raise TypeError(msg)
    # Use one set of calibration settings even if the caller reconfigures the channel.
    channel = copy(channel)
    include_eve = channel.include_eve_correction
    channel.include_eve_correction = False
    _check_wavelength_coverage(channel, spectra.wavelength)
    if chiantifix:
        if channel.focal_plane_filter == "thick":
            msg = "chiantifix requires a thin focal-plane filter"
            raise ValueError(msg)
        if "chiantifix" not in spectra.meta:
            msg = 'chiantifix only applies to the SolarSoft emissivity from get_source_spectra("solarsoft")'
            raise ValueError(msg)
        if not include_eve:
            msg = "chiantifix was derived for the EVE-normalized response; use include_eve_correction=True"
            raise ValueError(msg)

    # Integrate once for all times. The chiantifix scales with degradation alone.
    response = spectra.temperature_response(channel)
    eve, degradation = channel._correction_factors(obstime, include_eve=include_eve)
    if include_eve:
        response = response * eve[..., np.newaxis]
    if chiantifix:
        response = response + spectra.meta["chiantifix"][channel.name]
    if obstime is not None:
        response = response * degradation[..., np.newaxis]
    return spectra.temperature, response
