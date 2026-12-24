"""
======================================
Desaturating level 1 images of a flare
======================================

This example demonstrates how to rebuild the saturated pixels of a level 1
AIA image of a flare with `aiapy.calibrate.desaturate`.
"""

import matplotlib.pyplot as plt
import numpy as np
import pooch

import astropy.units as u
from astropy.visualization import ImageNormalize, LogStretch

import sunpy.map

from aiapy.calibrate import desaturate

###############################################################################
# In a flare, the brightest pixels of the detector receive more light than
# they can hold. They saturate, and the charge that they cannot hold bleeds
# along the detector column into the pixels above and below them
# ("blooming"). During a flare, the automatic exposure control of AIA
# alternates the normal exposure with much shorter ones, in which these
# pixels are not saturated. `aiapy.calibrate.desaturate` rebuilds the saturated
# and bloomed pixels of an image from the shorter exposures taken just before
# and after it.
#
# This example uses three hosted level 1 131 Å images of the X1.4 flare of
# 2012 July 12: a normal exposure, and the short exposures taken 10 s before
# and 14 s after it. For other dates, download the images with
# ``sunpy.net.Fido``, and include the short exposures.

base_url = "https://github.com/LM-SAL/aiapy-data/releases/download/v1/"
file_before = pooch.retrieve(
    base_url + "aia.lev1_euv_12s.2012-07-12T163500Z.131.image_lev1.fits",
    known_hash="e7738375cfa555c81d1d8cef0f5d190e670f06bfaf79fe405fa6b8b86aee9913",
)
file_saturated = pooch.retrieve(
    base_url + "aia.lev1_euv_12s.2012-07-12T163510Z.131.image_lev1.fits",
    known_hash="b8c1fe22d194b9c122617cd82a1930be5218b678fcda4e248cead1d6b6234519",
)
file_after = pooch.retrieve(
    base_url + "aia.lev1_euv_12s.2012-07-12T163524Z.131.image_lev1.fits",
    known_hash="a928f8a177d682febc2a03f075a1e46d05301f04b6d91d9108c770471d8e1484",
)

aia_maps = sunpy.map.Map([file_before, file_saturated, file_after])

###############################################################################
# The ``NSATPIX`` keyword of a level 1 image is the number of its pixels at or
# above 15000 DN. Only the normal exposure has any.

for aia_map in aia_maps:
    print(f"{aia_map.date}: exposure time {aia_map.exposure_time:.3f}, {aia_map.meta['nsatpix']} saturated pixels")

###############################################################################
# `aiapy.calibrate.desaturate` takes all the images of a channel in one call
# and returns them in the same order. For each saturated or bloomed pixel of
# an image, it interpolates the count rate of the shorter exposures before and
# after in which that pixel is good to the time of the image, and multiplies it
# by the exposure time. An image without saturated pixels is returned as it is.
#
# The images have to be level 1, before `aiapy.calibrate.register`, since the
# charge bleeds along the columns of the detector, which are the columns of a
# level 1 image.

aia_maps_desaturated = desaturate(aia_maps)

aia_map = aia_maps[1]
aia_map_desaturated = aia_maps_desaturated[1]

###############################################################################
# A pixel that is saturated or bloomed in all the shorter exposures within a
# minute cannot be rebuilt. It keeps the value that was recorded and is set in
# the mask of the map. Here, the short exposures have every pixel.

print(f"{aia_map_desaturated.mask.sum()} pixels could not be rebuilt")

###############################################################################
# Now let's create cutouts of the level 1 and desaturated images around the
# flare and plot them with the same scaling. In the level 1 image, the flare
# is a flat patch whose ragged upper and lower edges are the ends of the
# bleeding columns.

bottom_left = [1950, 1420] * u.pixel
top_right = [2250, 1720] * u.pixel
aia_map_cutout = aia_map.submap(bottom_left, top_right=top_right)
aia_map_desaturated_cutout = aia_map_desaturated.submap(bottom_left, top_right=top_right)

norm = ImageNormalize(vmin=10, vmax=np.max(aia_map_desaturated_cutout.data), stretch=LogStretch())
fig = plt.figure(figsize=(10, 5))
ax = fig.add_subplot(121, projection=aia_map_cutout)
aia_map_cutout.plot(axes=ax, norm=norm, title="Level 1")
lon, lat = ax.coords
lon.set_axislabel("HPC Longitude")
lat.set_axislabel("HPC Latitude")
ax = fig.add_subplot(122, projection=aia_map_desaturated_cutout)
aia_map_desaturated_cutout.plot(axes=ax, norm=norm, title="Desaturated")
lon, lat = ax.coords
lon.set_axislabel("HPC Longitude")
lat.set_axislabel(" ")
lat.set_ticklabel_visible(visible=False)

###############################################################################
# Finally, let's plot both images along the detector column of the brightest
# pixel. The level 1 image is flat near 16000 DN over 130 pixels, far more
# than the flare kernel covers: the charge of the kernel has spread along the
# column. The desaturated image has the kernel, over five times brighter than
# a pixel can record, and the fainter loops on either side that the bleeding
# charge had covered.

row, column = np.unravel_index(np.argmax(aia_map_desaturated_cutout.data), aia_map_desaturated_cutout.data.shape)

fig = plt.figure()
ax = fig.gca()
ax.plot(aia_map_cutout.data[:, column], label="Level 1")
ax.plot(aia_map_desaturated_cutout.data[:, column], label="Desaturated")
ax.set_yscale("log")
ax.set_xlabel("Pixel along the detector column")
ax.set_ylabel(f"Intensity [{aia_map_cutout.unit}]")
ax.legend(frameon=False)

plt.show()
