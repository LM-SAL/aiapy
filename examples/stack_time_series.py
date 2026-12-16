"""
===============================================
Stacking a time series of images into an NDCube
===============================================

This example demonstrates how to prepare a series of level 1 AIA images
and stack them into one `~ndcube.NDCube` with a time axis.
"""

import matplotlib.pyplot as plt
import numpy as np
import pooch
from ndcube import NDCube
from ndcube.extra_coords import TimeTableCoordinate
from ndcube.wcs.wrappers import CompoundLowLevelWCS

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time

import sunpy.map

from aiapy.calibrate import register, update_pointing
from aiapy.calibrate.utils import get_pointing_table

###############################################################################
# This example uses five hosted level 1 171 Å images, taken one after another.
# For other times, download the images with ``sunpy.net.Fido``.

base_url = "https://github.com/LM-SAL/aiapy-data/releases/download/v1/aia.lev1_euv_12s.2011-11-08T"
files = [
    pooch.retrieve(f"{base_url}{time}Z.171.image_lev1.fits", known_hash=known_hash)
    for time, known_hash in [
        ("163413", "41810a805a30507d16417a8ccd36758a1a268671124912b7260264e91a6960d3"),
        ("163425", "e6778811085e9617f8342b7491c45172e6a972de3e828bec51b47c0e6e4faa85"),
        ("163437", "2afeca26f4969e126a752d235abb4ef76e532b43f3c1c7e23514cb3d9404e219"),
        ("163449", "629ee6841592feaff1c91e499bdcb4e656b5f644fb18dc2d8287af82b6b684f0"),
        ("163501", "57c21d7ba51050a8b0e6177af784e07b6d7acc9fb97b4a540ad0f59513e82d46"),
    ]
]
aia_maps = sunpy.map.Map(files)

###############################################################################
# AIA takes an image in each EUV channel every 12 seconds, but only nominally.
# Here the spacing differs by a hundredth of a second, and a missing image or
# a shorter exposure during a flare changes it by far more.
# This matters below, as a time axis that is not evenly spaced cannot be
# written as a start time and a step.

times = Time([aia_map.reference_date for aia_map in aia_maps])
print((times[1:] - times[:-1]).to(u.s))

###############################################################################
# Before the images can be stacked, they have to share one pixel grid, which is
# what level 1.5 provides (see :ref:`sphx_glr_generated_gallery_prepping_level_1_data.py`).
# The pointing table covers the whole mission, so we fetch it once and use it
# for every image, rather than fetching it inside the loop.

pointing_table = get_pointing_table()

###############################################################################
# For each image, we update the pointing, register it and divide it by its
# exposure time. A registered full-disk image is 4096 by 4096 in double precision,
# so we keep only the region we are interested in: an active region
# near disk center. Every level 1.5 image has the center of the Sun on the same
# pixel at the same scale, so the same corners select the same pixels in each.

aia_maps_cutout = []
for aia_map in aia_maps:
    aia_map_registered = register(update_pointing(aia_map, pointing_table=pointing_table))
    aia_map_normalized = aia_map_registered / aia_map_registered.exposure_time
    bottom_left = SkyCoord(-285 * u.arcsec, 19 * u.arcsec, frame=aia_map_normalized.coordinate_frame)
    top_right = SkyCoord(265 * u.arcsec, 569 * u.arcsec, frame=aia_map_normalized.coordinate_frame)
    aia_maps_cutout.append(aia_map_normalized.submap(bottom_left, top_right=top_right))

###############################################################################
# Now we can stack the images. The cube needs a WCS with three axes: the two
# spatial axes of the images and time. The spatial part is the WCS of the first
# cutout. We name its two axes, as the cube uses these names to label its plots.
# For the time axis, `~ndcube.extra_coords.TimeTableCoordinate` makes a
# WCS that looks the time of each image up in a table, so the times need not be
# evenly spaced. `~ndcube.wcs.wrappers.CompoundLowLevelWCS` joins the two.
# A WCS lists its axes in the reverse order of the array, so the spatial WCS
# goes first and time is the first axis of the array.

spatial_wcs = aia_maps_cutout[0].wcs
spatial_wcs.wcs.cname = ["Helioprojective Longitude (Solar-X)", "Helioprojective Latitude (Solar-Y)"]
time_wcs = TimeTableCoordinate(times, physical_types="time", names="time").wcs
cube_wcs = CompoundLowLevelWCS(spatial_wcs, time_wcs)
aia_cube = NDCube(
    np.stack([aia_map.data for aia_map in aia_maps_cutout]),
    wcs=cube_wcs,
    unit=aia_maps_cutout[0].unit,
)
print(aia_cube)

###############################################################################
# The cube knows the time of each image, and slicing it keeps the coordinates
# of what is left: one index along the first axis gives an image, and one pixel
# gives its time series.

(cube_times,) = aia_cube.axis_world_coords("time")
print(cube_times)
print(aia_cube[0])
print(aia_cube[:, 400, 400])

###############################################################################
# Finally, let's animate the cube. For a cube with three axes,
# `~ndcube.NDCube.plot` returns an animator: it shows the two spatial axes as
# an image and adds a slider for the time axis, which reads the time since the
# first image. The ``get_animation`` method of the animator then makes a
# matplotlib animation that steps through the images.
#
# The cube has one spatial WCS, so it treats the Sun as fixed over the series.
# That is fine for one minute, in which the Sun rotates by about a fifth of a
# pixel at disk center. Over a longer series the region drifts across the
# cutout, and the images should be reprojected to follow it: see
# :ref:`sunpy:sphx_glr_generated_gallery_map_track_active_region.py`.

animator = aia_cube.plot(**aia_maps_cutout[0].plot_settings)
ani = animator.get_animation()

plt.show()
