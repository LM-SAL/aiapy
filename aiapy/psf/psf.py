"""
Calculate the point spread function (PSF) for the AIA telescopes.
"""

from threading import Lock

from numpy import asarray

import astropy.units as u
from astropy.io import fits

from aiapy.data._manager import manager
from aiapy.psf import jit, lax, np
from aiapy.psf.utils import filter_mesh_parameters
from aiapy.utils import EUV_CHANNELS, detector_dimensions
from aiapy.utils.decorators import validate_channel

__all__ = ["calculate_psf"]

_HOFMEISTER_PSF_LOCK = Lock()

# SHA-256 hashes of the revised PSFs of Hofmeister et al. (2025), https://doi.org/10.7910/DVN/DYT4ZL.
# The Harvard Dataverse refuses the client that the data manager downloads with, so the
# files are downloaded from unchanged copies in LM-SAL/aiapy-data.
# The authors' get_diffraction_pattern_aia_revised.py reproduces them to 6e-13 of the light with
# psf(channel, superres_1d=21, superres_2d=3, replace_grid_parameters={"size": [8192, 8192]}).
_HOFMEISTER_PSF_URL = "https://github.com/LM-SAL/aiapy-data/releases/download/hofmeister2025-psf/psf_aia_{channel}.fits"
_HOFMEISTER_PSF_SHA256 = {
    94: "ed2572831cc1ffa244d75cd6328bd5195b5d634a0c0adfa851e55ad43dd2f141",
    131: "641d0eb4ac9f1551f2d1d2f0a951565b2f0e5f137103ad0b43dce3ffc20fe6d3",
    171: "04602406c4f8f849ce7dfdeb323d329816183d2f2782b28f1ea6d6c63afa80cd",
    193: "7fe704b1fa1a3bd7d063322778684c31ba2647b66403733f76883cdf8ba10207",
    211: "a7203a42c11d20e3aac2574ae06b4ac113b65e12eeeb724f903698d1f36828de",
    304: "a3f62d5f351a16e07537c12438382c8d868e791ef5150d383d4c3ae258cbb306",
    335: "5f703fe49926c0349e83730654751652f0e0183d6bfcbe76ff09effed7f057b5",
}


def _hofmeister_psf_file(channel):
    """
    Path to the revised PSF of a channel, which is downloaded the first time it is asked for.
    """
    channel = round(channel.to_value(u.angstrom))
    name = f"psf_hofmeister2025_{channel}"

    @manager.require(name, _HOFMEISTER_PSF_URL.format(channel=channel), _HOFMEISTER_PSF_SHA256[channel])
    def get_file():
        return manager.get(name)

    # Serialize the manager's cache lookup and download, leaving FITS reads concurrent.
    with _HOFMEISTER_PSF_LOCK:
        return get_file()


@u.quantity_input
@validate_channel("channel", valid_channels=EUV_CHANNELS)
def calculate_psf(channel: u.angstrom, *, model="grigis2012", use_preflightcore=False, diffraction_orders=None):
    r"""
    Calculate the composite PSF for a given channel, including diffraction and
    core effects.

    There are two models of the PSF:

    - ``"grigis2012"`` (the default) is the PSF of the AIA team :cite:p:`grigis2012`, which is
      calculated here as described below. It has the diffraction pattern of the filter meshes
      and a Gaussian core, on the 4096 by 4096 pixels of the detector.
    - ``"hofmeister2025"`` is the revised PSF of :cite:t:`hofmeister2025`. It has a refitted
      diffraction pattern and adds the light that the mirrors scatter diffusely over long
      distances. It is not calculated: the PSF published by the authors is
      `downloaded <https://doi.org/10.7910/DVN/DYT4ZL>`__, which is a file of 537 MB for each
      channel. It has 8192 by 8192 pixels, twice the detector, so that it describes scattering
      over the whole field of view. Use it with ``aiapy.psf.deconvolve(..., method="bid")``
      and not with the Richardson-Lucy algorithm.

    Both are normalized to a sum of one and centered on the pixel at half their size along each axis.

    .. note::

        The ``"grigis2012"`` model has been adapted from
        `aia_calc_psf.pro <https://sohoftp.nascom.nasa.gov/solarsoft/sdo/aia/idl/psf/PRO/aia_calc_psf.pro>`__.

    .. note::

        JAX can accelerate the ``"grigis2012"`` calculation on a CPU or GPU.
        See :ref:`psf-jax-device`.

    The point spread function (PSF) can be modeled as a 2D Gaussian function
    of the radial distance :math:`r` from the center,

    .. math::

        I(r, \theta) = I_0 \exp\left(\frac{-r^2}{2\sigma^2}\right)

    where,

    - :math:`I_0` : the intensity of a diffraction spike
    - :math:`r` : the radial distance from the center
    - :math:`\theta = m\lambda/d`
    - :math:`m` : diffraction order
    - :math:`\lambda` : the wavelength of light
    - :math:`\sigma` : width of Gaussian

    The intensity of a particular diffraction spike, :math:`I_0`, is given by,

    .. math::

        I_0 = \mathrm{sinc}^2\left(\frac{\theta w}{\lambda}\right)

    where,

    - :math:`w` : the width of the mesh wires
    - :math:`d` : spacing between two consecutive mesh wires

    The PSF for a given filter can then be calculated as,

    .. math::

        \mathrm{PSF} = \sum_{m=-\infty}^{+\infty}I_m(r,\theta)

    where, in practice, one can approximate the summation by simply summing
    over a sufficiently large number of diffraction orders. In this case, we
    sum from :math:`m=-100` to :math:`m=100`.

    Finally, the composite PSF of the entrance and focal plane filters is
    given by,

    .. math::

        \mathrm{PSF}_c = \left|\mathcal{F}\left\{
                            \mathcal{F}\{\mathrm{PSF}_f\}
                            \mathcal{F}\{\mathrm{PSF}_e\}
                          \right\}\right|

    where :math:`\mathcal{F}` denotes the Fourier transform,
    :math:`\mathrm{PSF}_f` is the PSF of the focal plane filter, and
    :math:`\mathrm{PSF}_e` is the PSF of the entrance filter. For a more
    detailed explanation of the PSF and the above calculation, see :cite:t:`grigis2012`.

    Parameters
    ----------
    channel : `~astropy.units.Quantity`
        Wavelength of channel
    model : `str`, optional
        ``"grigis2012"`` (the default) or ``"hofmeister2025"``, see above.
    use_preflightcore : `bool`, optional
        If True, use the pre-flight values of the mesh width.
        Only used by the ``"grigis2012"`` model.
    diffraction_orders : array-like, optional
        The diffraction orders to sum over, including at least one nonzero order.
        Defaults to all orders from -100 to +100.
        Only used by the ``"grigis2012"`` model.

    Returns
    -------
    `~numpy.ndarray`
        The PSF: for ``"grigis2012"``, the composite PSF of the entrance and focal plane filters.

    See Also
    --------
    filter_mesh_parameters
    deconvolve
    """
    if model == "hofmeister2025":
        # The file is big-endian; JAX needs the byte order of the machine
        return fits.getdata(_hofmeister_psf_file(channel)).astype(float)
    if model != "grigis2012":
        msg = f'model must be "grigis2012" or "hofmeister2025", not {model!r}'
        raise ValueError(msg)
    if diffraction_orders is None:
        diffraction_orders = np.arange(-100, 101)
    else:
        diffraction_orders = np.asarray(diffraction_orders)
        if not np.any(diffraction_orders):
            msg = "Specify at least one nonzero diffraction order."
            raise ValueError(msg)
    mesh_info = filter_mesh_parameters(use_preflightcore=use_preflightcore)[channel]
    psf_entrance = _psf(mesh_info, mesh_info["angle_arm"], diffraction_orders, focal_plane=False)
    psf_focal_plane = _psf(mesh_info, u.Quantity([45.0, -45.0], "deg"), diffraction_orders, focal_plane=True)
    # Composite PSF of entrance and focal plane PSFs
    psf = np.abs(np.fft.fft2(np.fft.fft2(psf_entrance) * np.fft.fft2(psf_focal_plane)))
    # Center PSF at pixel (0,0)
    psf = np.fft.fftshift(psf)
    # Normalize by total number of pixels and always return a numpy array
    return asarray(psf / (psf.shape[0] * psf.shape[1]))


@jit
def _calculate_mesh_spikes(x, y, dxs, dys, orders, width, mesh_ratio, cx0, cy0):
    psf0 = np.zeros((y.shape[0], x.shape[0]), dtype=x.dtype)

    def order_body(i, acc):
        m = orders[i]
        i0 = (np.sinc(m / mesh_ratio) ** 2) * (m != 0)

        def angle_body(j, inner):
            dx, dy = dxs[j], dys[j]
            gx = np.exp(-width * (x - (cx0 + dx * m)) ** 2)
            gy = np.exp(-width * (y - (cy0 + dy * m)) ** 2)
            return inner + i0 * (gy[:, None] * gx[None, :])

        return lax.fori_loop(0, dxs.shape[0], angle_body, acc)

    return lax.fori_loop(0, orders.shape[0], order_body, psf0)


def _psf(meshinfo, angles, diffraction_orders, *, focal_plane=False):
    ny, nx = detector_dimensions().value
    width = meshinfo["width"].to_value("pixel")
    spacing = (meshinfo["spacing_fp"] if focal_plane else meshinfo["spacing_e"]).to_value("pixel")
    mesh_ratio = (meshinfo["mesh_pitch"] / meshinfo["mesh_width"]).decompose().value
    # Fractional area not covered by the mesh
    # Sourced from AIA Instrument Paper
    # Table 3 Multilayer and filter properties.
    # The metal filters are supported on a 82% transmitting nickel mesh
    area_not_mesh = 0.82
    # 1-D coordinates and image center
    x = np.arange(nx) + 0.5
    y = np.arange(ny) + 0.5
    cx0 = 0.5 * nx + 0.5
    cy0 = 0.5 * ny + 0.5
    # Per-angle pixel offsets
    ang = np.asarray(angles.to_value(u.rad))
    dxs = spacing * np.cos(ang)
    dys = spacing * np.sin(ang)
    orders = np.asarray(diffraction_orders)
    psf_spikes = _calculate_mesh_spikes(x, y, dxs, dys, orders, width, mesh_ratio, cx0, cy0)
    # Gaussian core
    psf_core = np.exp(-width * (x - cx0) ** 2)[:, None] * np.exp(-width * (y - cy0) ** 2)[None, :]
    psf_spikes = psf_spikes / psf_spikes.sum()
    psf_core = psf_core / psf_core.sum()
    return (1.0 - area_not_mesh) * psf_spikes + area_not_mesh * psf_core
