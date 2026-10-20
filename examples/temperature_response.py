"""
========================================
Computing temperature response functions
========================================

This example shows how to compute the temperature response functions of the
AIA EUV channels, as SolarSoft's ``aia_get_response(/temperature, /dn)`` does.
"""

import matplotlib.pyplot as plt

import astropy.time
import astropy.units as u

from aiapy.response import Channel, get_source_spectra, get_temperature_response

###############################################################################
# The temperature response combines the plasma emissivity with the channel's
# wavelength response. Load SolarSoft's precomputed CHIANTI spectra once and
# reuse them for all six channels.

spectra = get_source_spectra()
print(spectra.meta["chianti_version"], spectra.meta["abundance"])

###############################################################################
# These are the responses of the six channels usually used for DEM analysis,
# normalized to EVE and corrected for the degradation at a given time.

obstime = astropy.time.Time("2024-05-10T00:00:00", scale="utc")

fig, ax = plt.subplots()
for wavelength in [94, 131, 171, 193, 211, 335] * u.angstrom:
    channel = Channel(wavelength, include_eve_correction=True)
    temperature, response = get_temperature_response(channel, spectra, obstime)
    ax.loglog(temperature, response, label=f"{wavelength.value:.0f} Å")
xlabel = f"$T$ [{temperature.unit.to_string('latex')}]"
ylabel = f"$R(T)$ [{response.unit.to_string('latex')}]"
ax.set(xlim=(1e5, 1e8), ylim=(1e-28, 1e-23), xlabel=xlabel, ylabel=ylabel)
ax.legend(frameon=False)

###############################################################################
# SolarSoft's empirical correction for missing 94 Å emission, the "chiantifix",
# applies to the EVE-normalized response with the thin filter.

channel = Channel(94 * u.angstrom, include_eve_correction=True)
temperature, response = get_temperature_response(channel, spectra, obstime)
_, response_chiantifix = get_temperature_response(channel, spectra, obstime, chiantifix=True)

###############################################################################
# The emissivity can also come from CHIANTI 11, computed with fiasco. Between
# CHIANTI 9 and 11 the Fe XIV line at 93.6 Å moved out of the 94 Å passband,
# so the warm 94 Å response is lower still. The chiantifix does not apply to it.

spectra_chianti11 = get_source_spectra("chianti11")
_, response_chianti11 = get_temperature_response(channel, spectra_chianti11, obstime)

fig, ax = plt.subplots()
ax.loglog(temperature, response, label="94 Å, SolarSoft (CHIANTI 9)")
ax.loglog(temperature, response_chiantifix, label="94 Å, SolarSoft with chiantifix")
ax.loglog(temperature, response_chianti11, label="94 Å, CHIANTI 11")
ax.set(xlim=(1e5, 1e8), ylim=(1e-30, 1e-26), xlabel=xlabel, ylabel=ylabel)
ax.legend(frameon=False)

###############################################################################
# An array of times gives one response per time, here showing how the
# 335 Å channel has degraded.

obstimes = astropy.time.Time([f"{year}-01-01T00:00:00" for year in range(2011, 2026, 2)], scale="utc")
channel = Channel(335 * u.angstrom, include_eve_correction=True)
temperature, response = get_temperature_response(channel, spectra, obstimes)

fig, ax = plt.subplots()
for t, row in zip(obstimes, response, strict=True):
    ax.loglog(temperature, row, label=t.strftime("%Y"))
ax.set(xlim=(1e5, 1e8), ylim=(1e-29, 1e-26), xlabel=xlabel, ylabel=ylabel)
ax.legend(frameon=False)

plt.show()
