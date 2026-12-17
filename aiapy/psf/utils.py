"""
Contains utility functions for the AIA PSF calculations.
"""

import astropy.units as u

__all__ = ["filter_mesh_parameters"]


def filter_mesh_parameters(*, use_preflightcore=False):
    """
    Geometric parameters for meshes in AIA filters used to calculate the point
    spread function.

    Parameters
    ----------
    use_preflightcore : `bool`, optional
        If True, use the pre-flight values for the filter mesh parameters

    Returns
    -------
    meshinfo : `dict`
        Dictionary with filter mesh information for each channel. Each channel
        entry then contains another dictionary with the following keys
        describing filter mesh properties of that channel
        (see Table 2 of :cite:t:`grigis2012`):

        * ``angle_arm``: Angles of the four entrance filter arms
        * ``error_angle_arm``: Error in angle of the four entrance filter arms
        * ``spacing_e``: Distance between diffraction spikes from entrance filter
        * ``spacing_fp``: Distance between diffraction spikes from focal plane filter
        * ``mesh_pitch``: Pitch of the mesh
        * ``mesh_width``: Width of the mesh
        * ``width``: Width applied to the Gaussian such that *after*
          convolution we have the proper width
          (:math:`4/3` at :math:`1/e` of max)

    See Also
    --------
    `calculate_psf` : Calculate the composite point spread function

    Notes
    -----
    These parameters were calculated from the following images and
    reference background images.

    94:

    * image: 'AIA20101016_191039_0094.fits'
    * reference: 'AIA20101016_190903_0094.fits'

    131:

    * image: 'AIA20101016_191035_0131.fits'
    * reference: 'AIA20101016_190911_0131.fits'

    171:

    * image: 'AIA20101016_191037_0171.fits'
    * reference: 'AIA20101016_190901_0171.fits'

    193:

    * image: 'AIA20101016_191056_0193.fits'
    * reference: 'AIA20101016_190844_0193.fits'

    211:

    * image: 'AIA20101016_191038_0211.fits'
    * reference: 'AIA20101016_190902_0211.fits'

    304:

    * image: 'AIA20101016_191021_0304.fits'
    * reference: 'AIA20101016_190845_0304.fits'

    335:

    * image: 'AIA20101016_191041_0335.fits'
    * reference: 'AIA20101016_190905_0335.fits'
    """

    def mesh(angles, spacing_e, spacing_fp, preflight_width, cdelt, *, errors=(0.02,) * 4):
        return {
            "angle_arm": angles * u.degree,
            "error_angle_arm": errors * u.degree,
            "spacing_e": spacing_e * u.pixel,
            "mesh_pitch": 363.0 * u.um,
            "mesh_width": 34.0 * u.um,
            "spacing_fp": spacing_fp * u.pixel,
            "width": (preflight_width if use_preflightcore else 4.5) * u.pixel,
            "CDELT": [cdelt, cdelt] * u.arcsec,
        }

    return {
        94 * u.angstrom: mesh([49.81, 40.16, -40.28, -49.92], 8.99, 0.207, 0.951, 0.600109),
        131 * u.angstrom: mesh([50.27, 40.17, -39.70, -49.95], 12.37, 0.289, 1.033, 0.600698),
        171 * u.angstrom: mesh([49.81, 39.57, -40.13, -50.38], 16.26, 0.377, 0.962, 0.599489),
        193 * u.angstrom: mesh(
            [49.82, 39.57, -40.12, -50.37], 18.39, 0.425, 1.512, 0.600758, errors=[0.02, 0.02, 0.03, 0.04]
        ),
        211 * u.angstrom: mesh([49.78, 40.08, -40.34, -49.95], 19.97, 0.465, 1.199, 0.600758),
        304 * u.angstrom: mesh([49.76, 40.18, -40.14, -49.90], 28.87, 0.670, 1.247, 0.600165),
        335 * u.angstrom: mesh([50.40, 39.80, -39.64, -50.25], 31.83, 0.738, 0.962, 0.600737),
    }
