"""
=========================================================
Correcting for the visible light leak in the 94 Å channel
=========================================================

This example demonstrates how to estimate the visible light that leaks into
the 94 Å channel and subtract it from a level 1 image.
"""

import matplotlib.pyplot as plt
import numpy as np

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.visualization import AsinhStretch, ImageNormalize, time_support

import sunpy.map

import aiapy.data.sample as sample_data
from aiapy.calibrate import correct_light_leak, estimate_light_leak
from aiapy.calibrate.utils import get_light_leak_table

# This lets you pass `astropy.time.Time` objects directly to matplotlib
time_support(format="jyear")

###############################################################################
# Visible light leaks into the 94 Å channel and adds a faint, smooth image of
# the solar disk to every exposure. The leak has grown steadily since about
# 2016, and by late 2026 it was about two thirds of the 94 Å signal on the disk.
#
# First, let's fetch the table of the leak using the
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
ax.set_xlabel("Time")
ax.set_ylabel(f"Amplitude of the leak [{thin_filter['LEAK'].unit:latex}]")

plt.show()

###############################################################################
# Next, let's read a level 1 94 Å AIA image from the aiapy sample data into
# a `~sunpy.map.Map` object. It was taken on 1 January 2019.

aia_map = sunpy.map.Map(sample_data.AIA_094_IMAGE)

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
# of 16 by 16 pixels. This is only for display, after the correction.

maps = {"Observed": aia_map, "Leak": leak_map, "Corrected": aia_map_corrected}
maps = {title: smap.superpixel([16, 16] * u.pix, func=np.mean) for title, smap in maps.items()}

fig = plt.figure(figsize=(12, 4), layout="compressed")
norm = ImageNormalize(vmin=0, vmax=5, stretch=AsinhStretch(0.1))
axes = []
for i, (title, smap) in enumerate(maps.items()):
    ax = fig.add_subplot(1, 3, i + 1, projection=smap)
    image = smap.plot(axes=ax, annotate=False, norm=norm)
    ax.set_title(title)
    ax.set_axis_off()
    axes.append(ax)

fig.colorbar(image, ax=axes, location="bottom", shrink=0.7, pad=0.03, label=f"Intensity [{aia_map.unit}]", extend="max")

plt.show()

###############################################################################
# Finally, we can see how much of the signal from the quiet Sun was the leak
# by plotting the intensity of the three images along a line through disk
# center.

line_coords = SkyCoord([-1200, 1200], [0, 0], unit=(u.arcsec, u.arcsec), frame=aia_map.coordinate_frame)

fig = plt.figure()
ax = fig.gca()
for title, smap in maps.items():
    intensity_coords = sunpy.map.pixelate_coord_path(smap, line_coords)
    ax.plot(intensity_coords.Tx.to(u.arcsec), sunpy.map.sample_at_coords(smap, intensity_coords), label=title)
ax.set_ylim(0, 3)
ax.set_xlabel("Solar-X [arcsec]")
ax.set_ylabel(f"Intensity [{aia_map.unit}]")
ax.legend(frameon=False)

plt.show()
