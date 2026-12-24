"""
Functions for the visible light that leaks into the 94 Å channel.
"""

import numpy as np
import scipy.special

import astropy.units as u
from astropy.coordinates import SkyCoord

from aiapy.calibrate.utils import get_light_leak_table
from aiapy.utils.utils import _add_history

__all__ = ["correct_light_leak", "estimate_light_leak"]

# Gauss-Legendre nodes of the integral over the disk in _wing
_NODES = 64
# Spacing, in solar radii, of the distances _wing computes the wing at and interpolates between
_STEP = 1e-3


def estimate_light_leak(smap, *, light_leak_table=None):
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
    :math:`L` is in DN/s in one pixel of level 1; for a map in DN, it is
    multiplied by the exposure time.

    The leak is visible light, not EUV, so correct for it (`correct_light_leak`)
    before correcting for degradation (`aiapy.calibrate.correct_degradation`).
    It does not scale with the size of the map's pixels, so correct for it
    before rebinning the map too.

    .. warning::

        Beyond about 2450 pixels from detector center (1.5 solar radii),
        version 2 of the table overestimates the leak in observations since
        2023. Subtraction can leave a negative signal in the corners.

    Parameters
    ----------
    smap : `~sunpy.map.sources.AIAMap`
        Map of the 94 Å channel.
    light_leak_table : `~astropy.table.QTable`, optional
        Table of the leak.
        Defaults to None, which uses the table returned by `aiapy.calibrate.utils.get_light_leak_table`.

    Returns
    -------
    `~sunpy.map.sources.AIAMap`
        Map of the leak, on the pixels of ``smap`` and in its units.

    Raises
    ------
    ValueError
        If the pixels of the map are not those of level 1 (0.6 arcsec, to within 1%), as after rebinning.
        If the header lacks ``WAVE_STR`` or ``FLAT_REC``, the table has no unique
        row for the filter and observation time, or the flat fields differ.

    See Also
    --------
    correct_light_leak
    aiapy.calibrate.utils.get_light_leak_table
    """
    # The leak is that of one level 1 pixel, and a rebinned map does not say whether its pixels were summed or averaged
    level_1_scale = 0.6 * u.arcsec / u.pix
    if not u.allclose(u.Quantity(smap.scale), level_1_scale, rtol=0.01):
        msg = (
            f"The map has pixels of {u.Quantity(smap.scale)}, not the {level_1_scale} of level 1. "
            "The leak is that of one level 1 pixel, so correct for it before rebinning the map."
        )
        raise ValueError(msg)
    for key in ("WAVE_STR", "FLAT_REC"):
        if key not in smap.meta:
            msg = f"The map is missing {key}, which is required to estimate the light leak."
            raise ValueError(msg)
    if light_leak_table is None:
        light_leak_table = get_light_leak_table()
    wave_str = smap.meta["wave_str"]
    time = smap.date
    channel = light_leak_table[light_leak_table["WAVE_STR"] == wave_str]
    rows = channel[(channel["T_START"] <= time) & (time < channel["T_STOP"])]
    if len(rows) != 1:
        msg = f"The leak table has {len(rows)} rows for {wave_str} at {time.isot}."
        if len(channel) and time >= channel["T_STOP"].max():
            msg += " For dates beyond its coverage, a newer version of the table is needed."
        raise ValueError(msg)
    row = rows[0]
    if smap.meta["flat_rec"] != row["FLAT_REC"]:
        msg = (
            f"The map is divided by the flat field {smap.meta['flat_rec']}, but the leak table "
            f"by {row['FLAT_REC']} at {time.isot}: a newer version of the table is needed."
        )
        raise ValueError(msg)
    amplitude = row["LEAK"] * (1 + (row["LEAK_P1"] * (time - row["T_START"]).to(u.day)).to_value(u.one))
    # Distance from disk center in pixels, as the leak was fit, which is much faster than the coordinates of every pixel
    center_x, center_y = smap.wcs.world_to_pixel(SkyCoord(0 * u.arcsec, 0 * u.arcsec, frame=smap.coordinate_frame))
    rsun_obs = smap.rsun_obs.to_value(u.arcsec)
    y, x = np.ogrid[: smap.data.shape[0], : smap.data.shape[1]]
    r = np.hypot(
        (x - center_x) * smap.scale.axis1.to_value(u.arcsec / u.pix) / rsun_obs,
        (y - center_y) * smap.scale.axis2.to_value(u.arcsec / u.pix) / rsun_obs,
    )
    limb = row["LIMB"]
    eta = row["PSF_ETA"]
    disk = np.where(r < 1, 1 - limb * (1 - np.sqrt(np.clip(1 - r**2, 0, None))), 0)
    rate = amplitude * ((1 - eta) * disk + eta * _wing(r, limb, row["PSF_SIG"].to_value(u.R_sun)))
    image = rate * smap.exposure_time if smap.unit.is_equivalent(u.DN) else rate
    return _light_leak_map(smap, image.to_value(smap.unit))


def correct_light_leak(smap, *, light_leak_table=None):
    """
    Subtract the visible light that leaks into an AIA image.

    Apply it before rebinning the map and before
    `aiapy.calibrate.correct_degradation`, as `estimate_light_leak` explains.
    The correction is recorded in the returned map's ``HISTORY`` keyword.

    Parameters
    ----------
    smap : `~sunpy.map.sources.AIAMap`
        Map of the 94 Å channel.
    light_leak_table : `~astropy.table.QTable`, optional
        Table of the leak.
        Defaults to None, which uses the table returned by `aiapy.calibrate.utils.get_light_leak_table`.

    Returns
    -------
    `~sunpy.map.sources.AIAMap`
        The map less its leak.

    See Also
    --------
    estimate_light_leak
    """
    leak = estimate_light_leak(smap, light_leak_table=light_leak_table)
    # SunPy map arithmetic drops the mask. The leak already has the input map's units.
    corrected = _light_leak_map(smap, smap.data - leak.data)
    supplied = "" if light_leak_table is None else "light_leak_table=<supplied>"
    _add_history(corrected.meta, f"correct_light_leak({supplied})")
    return corrected


def _light_leak_map(smap, data):
    meta = smap.meta.copy()
    # BLANK is only valid for integer FITS images. Both outputs are floating point.
    meta.pop("blank", None)
    meta["bitpix"] = -8 * data.dtype.itemsize
    return smap._new_instance(data, meta, plot_settings=smap.plot_settings, mask=smap.mask)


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
    grid = np.arange(0, np.max(r) + 2 * _STEP, _STEP)[..., np.newaxis]
    kernel = np.exp(-np.square(grid - rho) / (2 * sigma**2)) * scipy.special.i0e(grid * rho / sigma**2) / sigma**2
    wing = np.sum(weight * np.pi / 4 * disk * kernel * rho * mu, axis=-1)
    return np.interp(r, grid[..., 0], wing)
