"""
===============================================
Computing a Differential Emission Measure (DEM)
===============================================

This example shows how to prepare the six optically thin EUV channels of AIA
for a Differential Emission Measure (DEM) inversion, and how to pass them to
a solver.

aiapy does not solve for the DEM itself. Here we use
`demregpy <https://demregpy.readthedocs.io/en/stable/>`__ :cite:p:`demregpy`,
which implements the regularized inversion of :cite:t:`hannah2012`. Any solver
that takes images, their uncertainties and the temperature responses of the
channels can take its place.

This example needs sunpy 8.1 or later, which lets maps go in an
`ndcube.NDCollection`.

``demregpy`` solves the pixels in several worker processes.
On Windows, on macOS, and on Linux from Python 3.14, this code re-imports itself.
Therefore the imports and every step are under ``if __name__ == "__main__":``,
so that those processes do not repeat them.
In a notebook, you can leave that line out.
"""

if __name__ == "__main__":
    import matplotlib.pyplot as plt
    import numpy as np
    import pooch
    from demregpy import dn2dem
    from matplotlib.colors import LogNorm
    from ndcube import NDCollection

    import astropy.units as u
    from astropy.coordinates import SkyCoord

    import sunpy.map

    from aiapy.calibrate import estimate_error, register, update_pointing
    from aiapy.calibrate.utils import get_error_table, get_pointing_table
    from aiapy.response import Channel, get_source_spectra, get_temperature_response

###############################################################################
# The DEM says how much plasma there is along the line of sight at each
# temperature: :math:`\mathrm{DEM}(T) = n_e n_\mathrm{H}\,\mathrm{d}h/\mathrm{d}T`,
# where :math:`n_e` and :math:`n_\mathrm{H}` are the electron and hydrogen
# densities and :math:`h` is the distance along the line of sight. For
# optically thin plasma, the count rate :math:`g_i` of channel :math:`i` is
#
# .. math::
#
#     g_i = \int K_i(T)\,\mathrm{DEM}(T)\,\mathrm{d}T
#
# where :math:`K_i` is the temperature response of the channel.
# :cite:t:`delzanna2018` review the DEM and the diagnostics built on it.
#
# Each EUV channel of AIA responds to a different range of temperatures, so
# six images taken at nearly the same time constrain the DEM. They do not
# determine it: the responses are broad and overlap, so many DEMs give the
# same six count rates within their uncertainties :cite:p:`guennou2012`.
# A solver therefore adds a condition, such as smoothness, to choose one.
#
# We will use six full-disk level 1 images from 2011 November 8, taken within
# 12 seconds of each other. They are hosted online for this example.
# For other dates, you can download the images with ``sunpy.net.Fido``.

if __name__ == "__main__":
    base_url = "https://github.com/LM-SAL/aiapy-data/releases/download/v1/aia.lev1_euv_12s.2011-11-08T"
    files = [
        pooch.retrieve(f"{base_url}{name}.image_lev1.fits", known_hash=known_hash)
        for name, known_hash in [
            ("163404Z.94", "913aaa3b16fe74f524efffa40ab03df8a6d299243d974be32531c3b63f40e01e"),
            ("163411Z.131", "8137655ffff61082d44da66d3824a029fa8e5754352b3ed8fe417975c51d7644"),
            ("163413Z.171", "41810a805a30507d16417a8ccd36758a1a268671124912b7260264e91a6960d3"),
            ("163409Z.193", "715b42cb8097de0c0003e5ff79eaef16d0fcbb3817f2920844b6a0abf36088cd"),
            ("163402Z.211", "712d202cd2c2b546c574040f2d86ffa72268fda1c4be9c37cb2fe6b2a312cdba"),
            ("163405Z.335", "8d723924951887df52bf78c9ed6a3fbd0e240ce3d801cf023aaf4987ad1a4315"),
        ]
    ]

###############################################################################
# The six images have to be on the same pixel grid, so we update the pointing
# of each one and register it. We do not correct the images for the
# degradation of the instrument, because the temperature responses that we
# compute below are for the time of the observation and already include it.

if __name__ == "__main__":
    pointing_table = get_pointing_table("lmsal")

    aia_maps = {}
    for level_1_map in sunpy.map.Map(files):
        aia_map = register(update_pointing(level_1_map, pointing_table=pointing_table))
        aia_maps[f"{aia_map.wavelength.value:.0f}"] = aia_map

###############################################################################
# The six maps now share a pixel grid, so we can put them in an
# `ndcube.NDCollection` with both axes aligned. Slicing the collection then
# slices all six images at once. We cut out an active region just north of
# disk center.

if __name__ == "__main__":
    aia_collection = NDCollection(aia_maps, aligned_axes=(0, 1))

    bottom_left = SkyCoord(-102 * u.arcsec, 130 * u.arcsec, frame=aia_maps["171"].coordinate_frame)
    y0, x0 = aia_maps["171"].wcs.world_to_array_index(bottom_left)
    region = aia_collection[y0 : y0 + 400, x0 : x0 + 400]

    fig = plt.figure(figsize=(12, 8), layout="compressed")
    for i, (wavelength, aia_map) in enumerate(region.items()):
        ax = fig.add_subplot(2, 3, i + 1, projection=aia_map)
        aia_map.plot(axes=ax, annotate=False, clip_interval=(1, 99.9) * u.percent)
        ax.set_title(f"AIA {wavelength} Å")
        ax.set_axis_off()

###############################################################################
# The solver needs three things for each channel: the count rate in each
# pixel, its uncertainty, and the temperature response of the channel.
#
# `aiapy.calibrate.estimate_error` computes the uncertainty from the counts.
# It treats each pixel as one detector pixel, which is an approximation here,
# because registering an image interpolates between its pixels. The solver
# does not accept negative counts, which the dark subtraction and the
# interpolation leave in faint pixels, so we set them to zero.
#
# We compute each temperature response at the time of its image, from the
# CHIANTI 11 emissivities :cite:p:`dufresne2024`. These assume coronal
# abundances, ionization equilibrium and a constant pressure of
# :math:`10^{15}\,\mathrm{K\,cm^{-3}}`, and the DEM depends on those choices.
# `demregpy.dn2dem` takes arrays with the channel as the last axis, so we then
# stack the six count rates, uncertainties and responses.

if __name__ == "__main__":
    error_table = get_error_table()
    spectra = get_source_spectra("chianti11")

    count_rates, errors, responses = [], [], []
    for aia_map in region.values():
        counts = np.clip(aia_map.quantity / u.pix, 0 * u.DN / u.pix, None)
        error = estimate_error(counts, aia_map.wavelength, error_table=error_table)
        count_rates.append(counts / aia_map.exposure_time)
        errors.append(error / aia_map.exposure_time)
        channel = Channel(aia_map.wavelength, include_eve_correction=True)
        temperature, response = get_temperature_response(channel, spectra, aia_map.reference_date)
        responses.append(response)

    count_rates = np.stack(count_rates, axis=-1).to_value("DN / (pix s)")
    errors = np.stack(errors, axis=-1).to_value("DN / (pix s)")
    response_matrix = np.stack(responses, axis=-1).to_value("cm5 DN / (pix s)")

###############################################################################
# Now we can solve for the DEM in temperature bins of 0.1 dex between
# 0.5 MK and 10 MK.

if __name__ == "__main__":
    temperature_edges = 10 ** np.arange(5.7, 7.05, 0.1) * u.K
    dem, _, _, chi_squared, _ = dn2dem(
        count_rates,
        errors,
        response_matrix,
        np.log10(temperature.to_value("K")),
        temperature_edges.to_value("K"),
    )
    print(dem.shape)

###############################################################################
# The result holds the DEM of each pixel in each temperature bin, in units of
# :math:`\mathrm{cm^{-5}\,K^{-1}}`. When the solver finds no solution without
# a negative value, it returns its last attempt, so we blank the few pixels
# where that happened and print their fraction. It also returns the
# :math:`\chi^2` of each pixel divided by the number of channels, which says
# how well the DEM reproduces the six count rates. We print its median over
# the pixels that we keep.

if __name__ == "__main__":
    no_solution = (dem < 0).any(axis=-1)
    dem[no_solution] = np.nan
    print(no_solution.mean())
    print(np.median(chi_squared[~no_solution]))

###############################################################################
# Multiplying the DEM by the width of the bins gives the emission measure in
# each bin. Finally, let's plot the emission measure in six of the bins. The
# loops that fan out from the active region show up below 1 MK, and its core
# is brightest between 2.5 MK and 5 MK.

if __name__ == "__main__":
    emission_measure = dem * np.diff(temperature_edges.to_value("K"))

    fig = plt.figure(figsize=(12, 8.5), layout="compressed")
    axes = []
    for i, i_bin in enumerate([1, 3, 5, 6, 7, 9]):
        ax = fig.add_subplot(2, 3, i + 1, projection=region["171"])
        image = ax.imshow(emission_measure[..., i_bin], norm=LogNorm(1e25, 3e28), cmap="inferno")
        low, high = temperature_edges[i_bin : i_bin + 2].to_value("MK")
        ax.set_title(f"{low:.1f} to {high:.1f} MK")
        ax.set_axis_off()
        axes.append(ax)

    fig.colorbar(image, ax=axes, location="bottom", shrink=0.7, pad=0.03, label=r"Emission measure [cm$^{-5}$]")
    plt.show()

###############################################################################
# The bins above 5 MK, which are not shown, are the least constrained. Only
# the 94 Å channel is most sensitive to plasma that hot, and it is also
# sensitive to plasma near 1 MK, so the solver cannot separate the two well.
# Those bins should be read with care.
