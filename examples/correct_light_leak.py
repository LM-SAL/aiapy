"""
=========================================================
Correcting for the visible light leak in the 94 Å channel
=========================================================

This example demonstrates how to estimate the visible light that leaks into
the 94 Å channel and subtract it from a level 1 image.
"""

# sphinx_gallery_thumbnail_number = 2

import matplotlib.pyplot as plt
import numpy as np
import pooch

import astropy.units as u
from astropy.visualization import AsinhStretch, ImageNormalize, time_support

import sunpy.map

from aiapy.calibrate import correct_light_leak, estimate_light_leak
from aiapy.calibrate.utils import get_light_leak_table

# This lets you pass `astropy.time.Time` objects directly to matplotlib
time_support(format="jyear")

###############################################################################
# Visible light leaks into the 94 Å channel and adds a faint, smooth image of
# the solar disk to every exposure. The leak has grown steadily since about
# 2016, and by late 2026 it was about two thirds of the 94 Å signal on the disk.
#
# First, let's read a level 1 94 Å AIA image from 10 November 2026 into a
# `~sunpy.map.Map` object. This example uses a hosted image.
# For other dates, download the images with ``sunpy.net.Fido``.

aia_map = sunpy.map.Map(
    pooch.retrieve(
        "https://github.com/LM-SAL/aiapy-data/releases/download/v1/aia.lev1_euv_12s.2026-11-10T120013Z.94.image_lev1.fits",
        known_hash="2ff6cd10ba5bf6d3dad9391ed6d83b80a3bc7cd7d7f100af36922a082280be72",
    )
)

###############################################################################
# Next, let's fetch the table of the leak using the
# `aiapy.calibrate.utils.get_light_leak_table` function. Each row holds the
# leak through one focal-plane filter (``WAVE_STR``) from ``T_START`` to
# ``T_STOP``, and ``LEAK`` is its amplitude at ``T_START``.

light_leak_table = get_light_leak_table()

###############################################################################
# Plotting the amplitude of the leak through the thin filter as a function of
# time, we can see how it has grown.

thin_filter = light_leak_table[light_leak_table["WAVE_STR"] == "94_THIN"]

fig = plt.figure()
ax = fig.gca()
ax.plot(thin_filter["T_START"], thin_filter["LEAK"])
ax.axvline(aia_map.date.jyear, color="black", linestyle=":", label="Date of the image")
ax.set_xlabel("Time")
ax.set_ylabel("Amplitude of the leak [DN/s]")
ax.legend(frameon=False)

###############################################################################
# We can use the `aiapy.calibrate.estimate_light_leak` function to calculate
# the leak as a map on the pixels of the image and in its units, and the
# `aiapy.calibrate.correct_light_leak` function to subtract it from the image.
#
# Note that the leak is visible light, not EUV, so it should be subtracted
# before correcting for degradation with `aiapy.calibrate.correct_degradation`.
# It does not scale with the size of the pixels, so it should be subtracted
# before rebinning the image too.

leak_map = estimate_light_leak(aia_map, light_leak_table=light_leak_table)
aia_map_corrected = correct_light_leak(aia_map, light_leak_table=light_leak_table)

###############################################################################
# Now let's plot the observed image, the leak and the corrected image.
# The leak is a limb-darkened disk with a wide wing from the point spread
# function. To see it above the noise of a single exposure, we average blocks
# of 16 by 16 pixels and divide by the exposure time. This is only for
# display, after the correction.

maps = {"Observed": aia_map, "Leak": leak_map, "Corrected": aia_map_corrected}
maps = {title: smap.superpixel([16, 16] * u.pix, func=np.mean) / aia_map.exposure_time for title, smap in maps.items()}

fig = plt.figure(figsize=(12, 4.5), layout="compressed")
norm = ImageNormalize(vmin=0, vmax=10, stretch=AsinhStretch(0.1))
axes = []
for i, (title, smap) in enumerate(maps.items()):
    ax = fig.add_subplot(1, 3, i + 1, projection=smap)
    image = smap.plot(axes=ax, annotate=False, norm=norm)
    ax.set_title(title)
    ax.set_axis_off()
    axes.append(ax)

fig.colorbar(image, ax=axes, location="bottom", shrink=0.7, pad=0.03, label="Intensity [DN/s]", extend="max")

###############################################################################
# Finally, we can see how much of the signal from the quiet Sun was the leak
# by plotting the median of the three images in rings around disk center.
# The median leaves out the active regions.

coords = sunpy.map.all_coordinates_from_map(maps["Observed"])
radius = (np.hypot(coords.Tx, coords.Ty) / aia_map.rsun_obs).to_value(u.one)
ring_width = 0.025
ring = (radius / ring_width).astype(int)
ring_radius = (np.arange(52) + 0.5) * ring_width

fig = plt.figure()
ax = fig.gca()
for title, smap in maps.items():
    ax.plot(ring_radius, [np.median(smap.data[ring == i]) for i in range(ring_radius.size)], label=title)
ax.set_ylim(0, None)
ax.set_xlabel("Distance from disk center [solar radii]")
ax.set_ylabel("Median intensity [DN/s]")
ax.legend(frameon=False)

plt.show()
