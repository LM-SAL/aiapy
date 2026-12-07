"""
Functions for the visible light that leaks into the 94 Å channel.
"""

import numpy as np
import scipy.special

import astropy.units as u
from astropy.coordinates import SkyCoord

from aiapy.calibrate.utils import get_light_leak_table

__all__ = ["correct_light_leak", "light_leak"]

# Gauss-Legendre nodes of the integral over the disk in _wing
_NODES = 64
# Spacing, in solar radii, of the distances _wing computes the wing at and interpolates between
_STEP = 1e-3
# Standard deviations beyond the limb past which the wing is below exp(-50) of its value at the limb
_REACH = 10


def light_leak(smap, *, light_leak_table=None, version=None):
    r"""
    Calculate the visible light that leaks into an AIA image.

    At a distance :math:`r` from disk center, in solar radii, the leak is a
    limb-darkened disk seen through the point spread function,

    .. math::

        L(r) = A \left[1 + p_1 (t - t_0)\right] \left[(1 - \eta)\, D(r) + \eta\, (D * G)(r)\right],

    where :math:`D(r) = 1 - u \left(1 - \sqrt{1 - r^2}\right)` on the disk and
    zero beyond it, and :math:`G` is a Gaussian of unit integral and standard
    deviation :math:`\sigma`. :math:`A`, :math:`p_1`, :math:`u`, :math:`\eta`
    and :math:`\sigma` are the columns ``LEAK``, ``LEAK_P1``, ``LIMB``,
    ``PSF_ETA`` and ``PSF_SIG`` of the row of the table for the map's
    ``WAVE_STR`` that holds its time, and :math:`t_0` is the row's ``T_START``.
    :math:`L` is in DN/s of level 1; for a map in DN, it is multiplied by the
    exposure time.

    The leak is visible light, not EUV, so subtract it (`correct_light_leak`)
    before correcting for degradation (`aiapy.calibrate.correct_degradation`).

    Parameters
    ----------
    smap : `~sunpy.map.sources.AIAMap`
        Map of the 94 Å channel.
    light_leak_table : `~astropy.table.QTable`, optional
        Table of the leak.
        Defaults to None, which uses the table returned by `aiapy.calibrate.utils.get_light_leak_table`.
    version : `int`, optional
        The version of the table, ``VER_NUM``.
        Defaults to None, which uses the highest version in the table.

    Returns
    -------
    `~sunpy.map.sources.AIAMap`
        Map of the leak, on the pixels of ``smap`` and in its units.

    Raises
    ------
    ValueError
        If the table has no row for the map's ``WAVE_STR`` (the thin filter
        if it has none) at its time, or if the row is for a flat field other
        than the map's ``FLAT_REC``: level 1 has taken up a flat field the
        table does not know, and a newer version of the table is needed.

    See Also
    --------
    correct_light_leak
    aiapy.calibrate.utils.get_light_leak_table
    """
    if light_leak_table is None:
        light_leak_table = get_light_leak_table()
    wave_str = smap.meta.get("wave_str", f"{smap.wavelength.to_value(u.angstrom):.0f}_THIN")
    rows = light_leak_table[light_leak_table["WAVE_STR"] == wave_str]
    if len(rows) == 0:
        msg = f"The leak table has no rows for {wave_str}, only for {', '.join(sorted(set(light_leak_table['WAVE_STR'])))}."
        raise ValueError(msg)
    if version is None:
        version = np.max(rows["VER_NUM"])
    rows = rows[rows["VER_NUM"] == version]
    time = smap.date
    within = (rows["T_START"] <= time) & (time < rows["T_STOP"])
    if np.count_nonzero(within) != 1:
        msg = f"Version {version} of the leak table has {np.count_nonzero(within)} rows for {wave_str} at {time.isot}, not one."
        raise ValueError(msg)
    row = rows[within][0]
    flat_record = smap.meta.get("flat_rec")
    if flat_record is not None and flat_record != row["FLAT_REC"]:
        msg = (
            f"The map is divided by the flat field {flat_record}, but version {version} of the leak table "
            f"by {row['FLAT_REC']} at {time.isot}: a newer version of the table is needed."
        )
        raise ValueError(msg)
    amplitude = row["LEAK"] * (1 + (row["LEAK_P1"] * (time - row["T_START"]).to(u.day)).to_value(u.one))
    # Distance from disk center in pixels, as the leak was fit, which is much faster than the coordinates of every pixel
    center = smap.world_to_pixel(SkyCoord(0 * u.arcsec, 0 * u.arcsec, frame=smap.coordinate_frame))
    rsun_obs = smap.rsun_obs.to_value(u.arcsec)
    y, x = np.ogrid[: smap.data.shape[0], : smap.data.shape[1]]
    r = np.hypot(
        (x - center.x.to_value(u.pix)) * smap.scale.axis1.to_value(u.arcsec / u.pix) / rsun_obs,
        (y - center.y.to_value(u.pix)) * smap.scale.axis2.to_value(u.arcsec / u.pix) / rsun_obs,
    )
    limb = row["LIMB"]
    eta = row["PSF_ETA"]
    disk = np.where(r < 1, 1 - limb * (1 - np.sqrt(np.clip(1 - r**2, 0, None))), 0)
    rate = amplitude * ((1 - eta) * disk + eta * _wing(r, limb, row["PSF_SIG"].to_value(u.R_sun)))
    image = rate * smap.exposure_time if smap.unit.is_equivalent(u.DN) else rate
    return smap._new_instance(image.to_value(smap.unit), smap.meta, plot_settings=smap.plot_settings)


def correct_light_leak(smap, *, light_leak_table=None, version=None):
    """
    Subtract the visible light that leaks into an AIA image.

    Parameters
    ----------
    smap : `~sunpy.map.sources.AIAMap`
        Map of the 94 Å channel.
    light_leak_table : `~astropy.table.QTable`, optional
        Table of the leak.
        Defaults to None, which uses the table returned by `aiapy.calibrate.utils.get_light_leak_table`.
    version : `int`, optional
        The version of the table, ``VER_NUM``.
        Defaults to None, which uses the highest version in the table.

    Returns
    -------
    `~sunpy.map.sources.AIAMap`
        The map less its leak.

    See Also
    --------
    light_leak
    """
    return smap - light_leak(smap, light_leak_table=light_leak_table, version=version).quantity


def _wing(r, limb_darkening, sigma):
    r"""
    The limb-darkened disk of unit amplitude, convolved with a Gaussian of unit
    integral and standard deviation ``sigma``, at distances ``r`` from disk
    center, all in solar radii.

    The convolution is a single integral over the radius :math:`\rho` of the disk,

    .. math::

        (D * G)(r) = \int_0^1 D(\rho)\, \frac{\rho}{\sigma^2}
            e^{-(r - \rho)^2 / 2\sigma^2}\, I_0^{(e)}\!\left(\frac{r \rho}{\sigma^2}\right) d\rho,

    with :math:`I_0^{(e)}` the exponentially scaled modified Bessel function of
    order zero.
    """
    # rho = sin(theta) makes the integrand smooth at the limb
    x, weight = np.polynomial.legendre.leggauss(_NODES)
    theta = (x + 1) * np.pi / 4
    rho, mu = np.sin(theta), np.cos(theta)
    disk = 1 - limb_darkening * (1 - mu)
    grid = np.arange(0, min(np.max(r), 1 + _REACH * sigma) + 2 * _STEP, _STEP)[..., np.newaxis]
    kernel = np.exp(-np.square(grid - rho) / (2 * sigma**2)) * scipy.special.i0e(grid * rho / sigma**2) / sigma**2
    wing = np.sum(weight * np.pi / 4 * disk * kernel * rho * mu, axis=-1)
    return np.interp(r, grid[..., 0], wing, right=0)
