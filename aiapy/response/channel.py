"""
Class for accessing response function data from each channel.
"""

from pathlib import Path
from functools import cached_property
from urllib.parse import urljoin
from collections.abc import Mapping

import numpy as np
from sunkit_instruments.response.abstractions import AbstractChannel

import astropy.units as u

from sunpy.io.special import read_genx
from sunpy.time import parse_time
from sunpy.util.metadata import MetaDict

import aiapy.calibrate
from aiapy import _SSW_MIRRORS
from aiapy.calibrate.utils import LATEST_CORRECTION_VERSION, _select_epoch_from_correction_table, get_correction_table
from aiapy.data._manager import manager
from aiapy.utils import FUV_CHANNELS, telescope_number
from aiapy.utils.decorators import validate_channel

__all__ = ["Channel", "get_wavelength_response"]

AIA_INSTRUMENT_FILE = "sdo/aia/response/aia_V{}_{}_fullinst.genx"
# Most recent version number for instrument response data, there is 9 but its the same as V8.
VERSION_NUMBER = 8
URL_HASH = {
    8: {
        "fuv": (
            [urljoin(mirror, AIA_INSTRUMENT_FILE.format(VERSION_NUMBER, "fuv")) for mirror in _SSW_MIRRORS],
            "8635166d8f6dde48da4f135925f4e8f48a0574f129c2c2ca24da6628550f5430",
        ),
        "euv": (
            [urljoin(mirror, AIA_INSTRUMENT_FILE.format(VERSION_NUMBER, "all")) for mirror in _SSW_MIRRORS],
            "3940648e6b02876c45a9893f40806bbcc50baa994ae3fa2d95148916988426dd",
        ),
    },
}


class _CorrectionTable:
    def __init__(self, source) -> None:
        self.source = source

    @cached_property
    def table(self):
        if self.source is None:
            return get_correction_table()
        if isinstance(self.source, str | Path):
            return get_correction_table(source=self.source)
        return self.source


class Channel(AbstractChannel):
    """
    Interface to AIA channel properties and response functions.

    This class provides an interface to the AIA channels and methods
    for calculating the effective area and wavelength response functions
    as a function of wavelength.

    Parameters
    ----------
    channel : `~astropy.units.Quantity`
        Wavelength of AIA channel.
    instrument_file : `str` or `dict`, optional
        Path to AIA instrument file or the already-parsed contents of one
        (as returned by ``sunpy.io.special.read_genx``).
        If not specified, the latest version will be downloaded from SolarSoft.
    include_eve_correction : `bool`, optional
        If true, include correction to EVE calibration in effective area.
    include_crosstalk : `bool`, optional
        If true, include the effect of crosstalk between channels that share a telescope
    focal_plane_filter : `str`, optional
        Use ``"thin"`` (default) or ``"thick"`` to match the image's ``WAVE_STR`` keyword
        (for example, ``94_THICK``). Only EUV channels have a thick filter.
        Both filters use the thin filter's degradation and EVE correction, as in SolarSoft.
        For the 131 Å channel, the SolarSoft instrument file gives a thick-to-thin
        effective area ratio of 0.1061 at 131.2 Å. The JSOC ``aia.response`` table
        gives 0.0832, consistent with ``EFF_AREA`` in level 1 headers.
    correction_table : `~astropy.table.Table` or `str`, optional
        Table of correction parameters or path to correction table file.
        If not specified, the latest version is fetched from SSW.
    calibration_version : `int`, optional
        The version of the calibration to use when calculating the
        degradation. Defaults to the latest version defined in aiapy
        (``aiapy.calibrate.utils.LATEST_CORRECTION_VERSION``). If you pass
        your own correction table, give a version that the table holds.

    Examples
    --------
    >>> import astropy.units as u
    >>> from aiapy.response import Channel
    >>> c = Channel(171 * u.angstrom)  # doctest: +REMOTE_DATA
    >>> c.telescope_number  # doctest: +REMOTE_DATA
    3
    >>> c.name  # doctest: +REMOTE_DATA
    '171'
    >>> c.channel  # doctest: +REMOTE_DATA
    <Quantity 171. Angstrom>
    """

    @u.quantity_input
    @validate_channel("channel")
    def __init__(
        self,
        channel: u.angstrom,
        *,
        instrument_file=None,
        include_eve_correction=False,
        include_crosstalk=True,
        focal_plane_filter="thin",
        correction_table=None,
        calibration_version=None,
    ) -> None:
        self._channel = channel
        if focal_plane_filter not in ("thin", "thick"):
            msg = f'focal_plane_filter must be "thin" or "thick", not {focal_plane_filter!r}'
            raise ValueError(msg)
        if focal_plane_filter == "thick" and self.is_fuv:
            msg = f"The {self.name} Å channel has no thick focal-plane filter"
            raise ValueError(msg)
        self._focal_plane_filter = focal_plane_filter
        self._instrument_data = self._get_instrument_data(instrument_file)
        self.include_eve_correction = include_eve_correction
        self.include_crosstalk = include_crosstalk
        self.correction_table = correction_table
        self.calibration_version = calibration_version

    @property
    def is_fuv(self):
        """
        Returns True for UV and visible channels 1600, 1700, 4500 Å.
        """
        return self.channel in FUV_CHANNELS

    def _get_instrument_data(self, instrument_file):
        """
        Read the raw instrument data for all channels from the ``.genx`` files
        in SSW.
        """
        if isinstance(instrument_file, Mapping):
            return instrument_file
        if instrument_file is None:
            instrument_file = self._get_fuv_instrument_file() if self.is_fuv else self._get_euv_instrument_file()
        return read_genx(instrument_file)

    @manager.require("instrument_file_euv", *URL_HASH[VERSION_NUMBER]["euv"])
    def _get_euv_instrument_file(self):
        return manager.get("instrument_file_euv")

    @manager.require("instrument_file_fuv", *URL_HASH[VERSION_NUMBER]["fuv"])
    def _get_fuv_instrument_file(self):
        return manager.get("instrument_file_fuv")

    @property
    def _data(
        self,
    ):
        """
        Instrument data for this channel.
        """
        thick = "_THICK" if self.focal_plane_filter == "thick" else ""
        return MetaDict(self._instrument_data[f"A{self.name}{thick}_FULL"])

    @property
    def focal_plane_filter(self) -> str:
        """
        The focal-plane filter of the channel, ``"thin"`` or ``"thick"``.
        """
        return self._focal_plane_filter

    @property
    @u.quantity_input
    def channel(
        self,
    ) -> u.angstrom:
        """
        Nominal wavelength at which the bandpass of the channel is centered.
        """
        return self._channel

    @property
    def name(
        self,
    ) -> str:
        return f"{self.channel.to(u.angstrom).value:.0f}"

    @property
    def telescope_number(
        self,
    ):
        """
        Label denoting the telescope to which the given channel is assigned.

        See `effective_area` for why this matters.
        """
        return telescope_number(self.channel)

    @property
    @u.quantity_input
    def wavelength(
        self,
    ) -> u.angstrom:
        """
        Array of wavelengths over which channel properties are calculated.
        """
        return u.Quantity(self._data["wave"], u.angstrom)

    @property
    @u.quantity_input
    def primary_mirror_reflectance(
        self,
    ) -> u.dimensionless_unscaled:
        return u.Quantity(self._data["primary"])

    @property
    @u.quantity_input
    def secondary_mirror_reflectance(
        self,
    ) -> u.dimensionless_unscaled:
        return u.Quantity(self._data["secondary"])

    @property
    def mirror_reflectance(self):
        """
        Combined reflectance of the primary and secondary mirrors.
        """
        return self.primary_mirror_reflectance * self.secondary_mirror_reflectance

    @property
    @u.quantity_input
    def focal_plane_filter_transmittance(
        self,
    ) -> u.dimensionless_unscaled:
        return u.Quantity(self._data["fp_filter"])

    @property
    @u.quantity_input
    def entrance_filter_transmittance(
        self,
    ) -> u.dimensionless_unscaled:
        return u.Quantity(self._data["ent_filter"])

    @property
    def filter_transmittance(self):
        """
        Combined transmittance of the focal plane and entrance filters.
        """
        return self.entrance_filter_transmittance * self.focal_plane_filter_transmittance

    @property
    @u.quantity_input
    def geometrical_area(
        self,
    ) -> u.cm**2:
        return u.Quantity(self._data["geoarea"], u.cm**2)

    @property
    @u.quantity_input
    def effective_quantum_efficiency(
        self,
    ) -> u.dimensionless_unscaled:
        return u.Quantity(self._data["ccd"])

    @property
    def _preflight_contamination(self):
        # NOTE: Preflight contamination calibration data missing for FUV channels
        return u.Quantity(self._data.get("contam", np.ones(self.wavelength.shape)))

    @property
    @u.quantity_input
    def energy_per_electron(self) -> u.eV / u.electron:
        return 1 / self._data["elecperev"] * u.eV / u.electron

    @property
    @u.quantity_input
    def camera_gain(self) -> u.DN / u.electron:
        return 1 / self._data["elecperdn"] * u.DN / u.electron

    @property
    @u.quantity_input
    def gain(self) -> u.DN / u.photon:
        """
        CCD camera gain in DN per detected photon.

        Each detected photon frees at least one electron, as in SolarSoft.
        """
        electrons = np.maximum(self.energy_per_photon / self.energy_per_electron, 1 * u.electron / u.photon)
        return electrons * self.camera_gain

    @property
    @u.quantity_input
    def pixel_solid_angle(
        self,
    ) -> u.steradian / u.pixel:
        return u.Quantity(self._data["platescale"], u.steradian / u.pixel)

    @property
    def correction_table(self):
        """
        The correction table as given, which is a table, a path or `None`.
        """
        return self._table_source.source

    @correction_table.setter
    def correction_table(self, value):
        # An in-flight read can only populate the cache for its original source.
        self._table_source = _CorrectionTable(value)

    @property
    def _correction_table(self):
        return self._table_source.table

    @property
    def _calibration_version(self):
        version = self.calibration_version
        return LATEST_CORRECTION_VERSION if version is None else version

    @u.quantity_input
    def eve_correction(self, obstime=None) -> u.dimensionless_unscaled:
        r"""
        Correct effective area to give good agreement with full-disk EVE data.

        The EVE correction factor is given by,

        .. math::

            C_e(t) = \frac{A_{eff}(\lambda_n,t_0)}{A_{eff}(\lambda_E,t_e)}

        where :math:`A_{eff}(\lambda_n,t_0)` is the effective area at the
        nominal wavelength of the channel (:math:`\lambda_n`) at the first
        calibration epoch and :math:`A_{eff}(\lambda_E,t_e)` is the effective
        area before degradation and crosstalk, interpolated to the effective
        wavelength (:math:`\lambda_E`) for the epoch containing ``obstime``.

        .. note::

            This function is adapted directly from the
            `aia_bp_corrections.pro <https://sohoftp.nascom.nasa.gov/solarsoft/sdo/aia/idl/response/aia_bp_corrections.pro>`__
            routine in SolarSoft.

        Parameters
        ----------
        obstime : `~astropy.time.Time`, optional
            The observation time or array of times.
            Defaults to the first calibration epoch.

        Returns
        -------
        `~astropy.units.Quantity`
            The correction factor with the shape of ``obstime``.

        See Also
        --------
        aiapy.calibrate.utils.get_correction_table
        """
        if obstime is not None:
            obstime = parse_time(obstime)
        return self._eve_correction(obstime, self._calibration_version, self._correction_table)

    def _eve_correction(self, obstime, calibration_version, correction_table):
        if obstime is None:
            times, shape = (None,), ()
        else:
            times, shape = obstime.ravel(), obstime.shape
        # SolarSoft calibrates both filters against the thin effective area.
        thin = self
        if self.focal_plane_filter == "thick":
            thin = type(self)(self.channel, instrument_file=self._instrument_data)
        wavelength = thin.wavelength
        area = thin._pristine_effective_area
        factors = []
        for t in times:
            table = _select_epoch_from_correction_table(
                self.channel, t, correction_table, calibration_version=calibration_version
            )
            factors.append(table["EFF_AREA"][0] / np.interp(table["EFF_WVLN"][-1], wavelength, area))
        return u.Quantity(factors).reshape(shape)

    @u.quantity_input
    def degradation(self, obstime=None) -> u.dimensionless_unscaled:
        r"""
        Time-dependent degradation factor.

        The AIA time-dependent degradation is modeled as,

        .. math::

            D(t) = C_e(t)C_d(t)

        where :math:`C_e(t)` is the EVE cross-calibration correction factor
        from `eve_correction`, applied when ``include_eve_correction`` is true,
        and :math:`C_d(t)` is the time-varying telescope degradation computed
        by `aiapy.calibrate.estimate_degradation`. The time-independent pre-flight
        contamination model :math:`D_c(\lambda)` (Section 2.1.6 of :cite:t:`boerner2012`)
        is part of the static effective area, see `effective_area`.

        Parameters
        ----------
        obstime : `~astropy.time.Time`, optional
            The time, or times, of the observation. If `None` (the default),
            only :math:`C_e` at the first calibration epoch is applied.

        Returns
        -------
        `~astropy.units.Quantity`
            With the shape of ``obstime``.

        See Also
        --------
        aiapy.calibrate.estimate_degradation
        """
        if obstime is None:
            return self.eve_correction() if self.include_eve_correction else u.Quantity(1.0)
        obstime = parse_time(obstime)
        # Both factors must use the same calibration, even if the channel is reconfigured.
        include_eve = self.include_eve_correction
        version = self._calibration_version
        table = self._correction_table
        degradation = aiapy.calibrate.estimate_degradation(
            self.channel, obstime, correction_table=table, calibration_version=version
        ).reshape(obstime.shape)
        if include_eve:
            degradation = degradation * self._eve_correction(obstime, version, table)
        return degradation

    @property
    @u.quantity_input
    def _pristine_effective_area(self) -> u.cm**2:
        """
        Nominal effective area with no crosstalk or time-dependent
        degradation.
        """
        return (
            self.geometrical_area
            * self.mirror_reflectance
            * self.filter_transmittance
            * self.effective_quantum_efficiency
            * self._preflight_contamination
        )

    @property
    @u.quantity_input
    def _crosstalk(self) -> u.cm**2:
        """
        Pristine cross-talk component of the effective area.
        """
        crosstalk_lookup = {
            94 * u.angstrom: 304 * u.angstrom,
            304 * u.angstrom: 94 * u.angstrom,
            131 * u.angstrom: 335 * u.angstrom,
            335 * u.angstrom: 131 * u.angstrom,
        }
        if self.channel not in crosstalk_lookup:
            return u.Quantity(np.zeros(self.wavelength.shape), u.cm**2)
        cross = type(self)(crosstalk_lookup[self.channel], instrument_file=self._instrument_data)
        return (
            cross.geometrical_area
            * cross.mirror_reflectance
            * self.focal_plane_filter_transmittance
            * cross.entrance_filter_transmittance
            * cross.effective_quantum_efficiency
            * cross._preflight_contamination
        )

    @u.quantity_input
    def wavelength_response(self, obstime=None) -> u.cm**2 * u.DN * u.sr / (u.photon * u.pixel):
        """
        Wavelength response including the pixel solid angle.

        Divide by ``channel.pixel_solid_angle`` for the units used in aiapy 0.12.

        Parameters
        ----------
        obstime : `~astropy.time.Time`, optional
            Observation time or array of times, as in `effective_area`.
        """
        return self.effective_area(obstime=obstime) * self.gain * self.pixel_solid_angle

    @u.quantity_input
    def effective_area(self, obstime=None) -> u.cm**2:
        r"""
        Effective area as a function of wavelength.

        According to Section 2 of :cite:t:`boerner2012`, the effective area is given by,

        .. math::

            A_{eff}(\lambda) = A_{geo}R_P(\lambda)R_S(\lambda)T_E(\lambda)T_F(\lambda)Q(\lambda)D_c(\lambda)D(t),

        where,

        - :math:`A_{geo}`: geometrical collecting area
        - :math:`R_P`, :math:`R_S`: reflectance of primary and secondary mirrors, respectively
        - :math:`T_E`, :math:`T_F`: transmittance of the entrance and focal-plane filters, respectively
        - :math:`Q`: effective quantum efficiency of the CCD
        - :math:`D_c`: preflight contaminant transmittance of the optics
        - :math:`D`: time-dependent degradation at ``obstime``
          (only the EVE correction if ``obstime`` is `None`)

        The effective area contains information about the efficiency of the telescope optics and its sensitivity
        as a function of wavelength.
        All of the telescope properties are read from the AIA instrument files available in SolarSoft.

        On telescopes 1, 3, and 4, both channels are always illuminated.
        This can lead to contamination in a channel from the channel with which it shares a telescope.
        This impacts the 94 and 304 Å channels as well as 131 and 335 Å.
        For these channels, an additional component is added to the effective area to model the cross-talk
        between these channels.
        See Section 2.2.1 of :cite:t:`boerner2012` for more details.

        Parameters
        ----------
        obstime : `~astropy.time.Time`, optional
            The time, or times, of the observation. If `None` (the default), no
            time-dependent degradation is applied.
            An array of times adds a leading time axis to the result.

        See Also
        --------
        degradation
        """
        effective_area = self._pristine_effective_area
        if self.include_crosstalk:
            effective_area = effective_area + self._crosstalk
        # Postflight calibration measures the whole channel, including crosstalk.
        return effective_area * self.degradation(obstime=obstime)[..., np.newaxis]


def get_wavelength_response(channel, obstime=None, **kwargs):
    """
    Return the wavelength grid and response of an AIA channel.

    For repeated calls with the same settings, reuse an `aiapy.response.Channel`
    to avoid rereading the instrument file.

    Parameters
    ----------
    channel : `~astropy.units.Quantity`
        Nominal wavelength of the AIA channel.
    obstime : `~astropy.time.Time`, optional
        Observation time or array of times. If omitted, no time-dependent
        degradation is applied.
    **kwargs
        Passed to `aiapy.response.Channel`, for example ``include_crosstalk=False``.

    Returns
    -------
    wavelength : `~astropy.units.Quantity`
        One-dimensional wavelength grid in Å.
    response : `~astropy.units.Quantity`
        Response in ``cm2 DN sr / (ph pix)``. The last axis corresponds to
        ``wavelength``. Any leading axes match the shape of ``obstime``.

    Examples
    --------
    >>> import astropy.units as u
    >>> from aiapy.response import get_wavelength_response
    >>> wavelength, response = get_wavelength_response(
    ...     171 * u.angstrom
    ... )  # doctest: +REMOTE_DATA
    >>> response.unit  # doctest: +REMOTE_DATA
    Unit("cm2 DN sr / (ph pix)")
    """
    channel = Channel(channel, **kwargs)
    return channel.wavelength, channel.wavelength_response(obstime=obstime)
