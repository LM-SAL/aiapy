"""
=============================================
Overlaying an HMI magnetogram on an AIA image
=============================================

This example shows how to put an HMI magnetogram on the same pixel grid as an
AIA image with `aiapy.calibrate.register`, so that the two can be compared
pixel by pixel.

To align images from other instruments, see the sunpy example
`Aligning AIA and HMI Data with Reproject <https://docs.sunpy.org/en/stable/generated/gallery/map_transformations/reprojection_align_aia_hmi.html>`__,
which this one is adapted from.
"""

import matplotlib.pyplot as plt
import numpy as np
import pooch

import astropy.units as u
from astropy.coordinates import SkyCoord

import sunpy.map

from aiapy.calibrate import register, update_pointing
from aiapy.calibrate.utils import get_pointing_table

###############################################################################
# We will use a level 1 AIA 171 Å image and an HMI line-of-sight magnetogram
# from 2011 November 8, taken 22 seconds apart. They are hosted online for
# this example. For other dates, you can download both with
# ``sunpy.net.Fido``.

base_url = "https://github.com/LM-SAL/aiapy-data/releases/download/v1/"
aia_file = pooch.retrieve(
    base_url + "aia.lev1_euv_12s.2011-11-08T163413Z.171.image_lev1.fits",
    known_hash="41810a805a30507d16417a8ccd36758a1a268671124912b7260264e91a6960d3",
)
hmi_file = pooch.retrieve(
    base_url + "hmi.m_45s.20111108_163430_TAI.2.magnetogram.fits",
    known_hash="974b60282a7d7f613c0a65a50c2b541ccd35ece15761ed5cff36a368490c2786",
)
aia_level_1, hmi_level_1 = sunpy.map.Map([aia_file, hmi_file])

###############################################################################
# The two instruments record the Sun differently. The HMI image is rotated
# by 180 degrees, so solar north points down, and its pixels are smaller.

print(aia_level_1.scale.axis1, aia_level_1.meta["crota2"])
print(hmi_level_1.scale.axis1, hmi_level_1.meta["crota2"])

###############################################################################
# `aiapy.calibrate.register` takes both kinds of image. It rotates each one so
# that solar north is up, rescales it to pixels of 0.6 arcsec, and puts the
# center of the Sun at the center of the image. For the AIA image, we update
# the pointing first.
#
# The registered image is wider than the HMI image. By default the pixels
# outside the input are filled with its smallest value, which for a
# magnetogram is a strong negative field, so we ask for NaN instead.

aia_map = register(update_pointing(aia_level_1, pointing_table=get_pointing_table("lmsal")))
hmi_map = register(hmi_level_1, missing=np.nan)

print(aia_map.scale.axis1, aia_map.reference_pixel)
print(hmi_map.scale.axis1, hmi_map.reference_pixel)

###############################################################################
# Let's plot the two registered images side by side. For the magnetogram, we
# use the HMI color map, which expects the plotted range to be -1500 to
# 1500 G.

hmi_map.plot_settings["cmap"] = "hmimag"
hmi_map.plot_settings["norm"] = plt.Normalize(-1500, 1500)

fig = plt.figure(figsize=(12, 5))
ax = fig.add_subplot(121, projection=aia_map)
aia_map.plot(axes=ax, clip_interval=(1, 99.9) * u.percent)
ax = fig.add_subplot(122, projection=hmi_map)
hmi_map.plot(axes=ax)

###############################################################################
# The two images are now on the same pixel grid. The Sun rotates by only a
# tenth of a pixel in the 22 seconds between them, so the same pixels show the
# same part of the Sun in both. We find the pixel at the corner of an active
# region just north of disk center once, and cut the same pixels out of both
# images.
#
# We do not pass the coordinate itself to both maps, because the two headers
# give the position of SDO in different ways, which differ by 0.08 degrees in
# longitude here. The same coordinate would land two pixels apart.
#
# We then draw the contours of the magnetic field at 500 G over the AIA image,
# in blue for the positive polarity and in red for the negative one, as in
# the HMI color map.

bottom_left = SkyCoord(-285 * u.arcsec, 19 * u.arcsec, frame=aia_map.coordinate_frame)
y0, x0 = aia_map.wcs.world_to_array_index(bottom_left)
aia_region = aia_map.submap([x0, y0] * u.pix, width=900 * u.pix, height=900 * u.pix)
hmi_region = hmi_map.submap([x0, y0] * u.pix, width=900 * u.pix, height=900 * u.pix)

fig = plt.figure()
ax = fig.add_subplot(projection=aia_region)
aia_region.plot(axes=ax, clip_interval=(1, 99.9) * u.percent)
ax.contour(hmi_region.data, levels=[-500, 500], colors=["tab:red", "tab:blue"], linewidths=0.8)
ax.set_title("HMI magnetogram contours on AIA 171 Å")

###############################################################################
# Sharing a pixel grid also lets us use one image to select pixels of the
# other. Here we compare the median 171 Å intensity where the field is
# stronger than 500 G with the median in the rest of the region.

field_strength = np.abs(hmi_region.data)
print(np.median(aia_region.data[field_strength > 500]), np.median(aia_region.data[field_strength <= 500]))

plt.show()
