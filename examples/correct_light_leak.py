"""
=====================================================
Correcting the visible light leak in the 94 Å channel
=====================================================

This example demonstrates how to estimate the visible light that leaks into
the 94 Å channel and subtract it from a level 1 image.
"""

import matplotlib.pyplot as plt
import numpy as np

import astropy.units as u
from astropy.visualization import AsinhStretch, ImageNormalize, time_support

import sunpy.map

import aiapy.data.sample as sample_data
from aiapy.calibrate import correct_light_leak, estimate_light_leak
from aiapy.calibrate.utils import get_light_leak_table

###############################################################################
# Visible light leaks into the 94 Å channel and adds a faint, smooth image of
# the solar disk to every exposure. The leak has grown steadily since about
# 2016, and by late 2026 it was about two thirds of the 94 Å signal on the disk.
#
# `aiapy.calibrate.utils.get_light_leak_table` downloads a table of the leak.
# Each row holds the leak through one focal-plane filter (``WAVE_STR``) from
# ``T_START`` to ``T_STOP``, and ``LEAK`` is its amplitude at ``T_START``.

light_leak_table = get_light_leak_table()
thin_filter = light_leak_table[light_leak_table["WAVE_STR"] == "94_THIN"]

time_support(format="jyear")
fig, ax = plt.subplots()
ax.plot(thin_filter["T_START"], thin_filter["LEAK"].to_value(u.DN / u.s))
ax.set_xlabel("Time")
ax.set_ylabel("Amplitude of the leak [DN/s]")

plt.show()

###############################################################################
# Next, let's read a level 1 94 Å image from the aiapy sample data, taken on
# 2019 January 1, into a `~sunpy.map.Map` object.

aia_map = sunpy.map.Map(sample_data.AIA_094_IMAGE)

###############################################################################
# `aiapy.calibrate.estimate_light_leak` returns the leak as a map on the pixels
# of the image and in its units, and `aiapy.calibrate.correct_light_leak`
# returns the image less its leak.
#
# The leak is visible light, not EUV, so subtract it before correcting for
# degradation with `aiapy.calibrate.correct_degradation`. It does not scale
# with the size of the pixels, so subtract it before rebinning the image too.

leak_map = estimate_light_leak(aia_map, light_leak_table=light_leak_table)
corrected_map = correct_light_leak(aia_map, light_leak_table=light_leak_table)

###############################################################################
# The leak is a limb-darkened disk with a wide wing from the point spread
# function. To see it above the noise of a single exposure, we average blocks
# of 16 by 16 pixels. This is only for display, after the correction.

maps = {"Observed": aia_map, "Leak": leak_map, "Corrected": corrected_map}
maps = {title: smap.superpixel([16, 16] * u.pix, func=np.mean) for title, smap in maps.items()}

fig = plt.figure(figsize=(12, 4), layout="compressed")
norm = ImageNormalize(vmin=0, vmax=5, stretch=AsinhStretch(0.1))
for i, (title, smap) in enumerate(maps.items()):
    ax = fig.add_subplot(1, 3, i + 1, projection=smap)
    smap.plot(axes=ax, norm=norm, title=title)

plt.show()

###############################################################################
# A cut through the middle of the disk shows how much of the signal from the
# quiet Sun was the leak.

fig, ax = plt.subplots()
for title, smap in maps.items():
    middle = smap.data.shape[0] // 2
    solar_x = smap.wcs.pixel_to_world(np.arange(smap.data.shape[1]), middle).Tx
    ax.plot(solar_x.to_value(u.arcsec), smap.data[middle - 4 : middle + 4].mean(axis=0), label=title)
ax.set_ylim(0, 3)
ax.set_xlabel("Solar-X [arcsec]")
ax.set_ylabel("Intensity [DN]")
ax.legend(frameon=False)

plt.show()
