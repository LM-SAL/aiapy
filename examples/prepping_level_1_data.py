"""
=====================================
Registering and aligning level 1 data
=====================================

This example demonstrates how to convert AIA images to a common pointing,
rescale them to a common plate scale, and remove the roll angle.
This process is often referred to as "aia_prep" and the resulting data are typically referred to as level 1.5 data.
In this example, we will demonstrate how to do this with `aiapy`.
This corresponds to the ``aia_prep.pro`` procedure as described in the `SDO Analysis Guide <https://www.lmsal.com/sdodocs/doc/dcur/SDOD0060.zip/zip/entry/index.html>`__.
It also shows how to save the result to a compressed FITS file.
"""

import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import astropy.units as u
from astropy.io.fits import CompImageHDU

import sunpy.map

import aiapy.data.sample as sample_data
from aiapy.calibrate import register, update_pointing
from aiapy.calibrate.utils import get_pointing_table

###############################################################################
# Performing multi-wavelength analysis on level 1 data can be problematic as
# each of the AIA channels have slightly different spatial scales and roll
# angles. Furthermore, the estimates of the pointing keywords (``CDELT1``, ``CDELT2``, ``CRPIX1``,
# ``CRPIX2``, ``CROTA2``) may have been improved due to limb fitting procedures after
# the level 1 file has been created.
# The `Joint Science Operations Center (JSOC) <http://jsoc.stanford.edu/>`__ stores
# AIA image data and metadata separately; when users download AIA data, these
# two data types are combined to produce a FITS file. While metadata are
# continuously updated at the JSOC, previously downloaded FITS files will not
# contain the most recent information.
#
# Thus, before performing any multi-wavelength analyses, level 1 data
# should be updated to the most recent and accurate pointing and interpolated
# to a common grid in which the y-axis of the image is aligned
# with solar North.
#
# First, let's read a level 1 94 Å AIA image from the ``aiapy`` sample data into
# a `~sunpy.map.Map` object.

aia_map = sunpy.map.Map(sample_data.AIA_094_IMAGE)

###############################################################################
# The first step in this process is to update the metadata of the map to the
# most recent pointing using  the `aiapy.calibrate.update_pointing` function.
# One needs to get the pointing information from the JSOC using the
# `aiapy.calibrate.utils.get_pointing_table` function.

# Make range wide enough to get closest 3-hour pointing
pointing_table = get_pointing_table("JSOC", time_range=(aia_map.date - 12 * u.h, aia_map.date + 12 * u.h))
aia_map_updated_pointing = update_pointing(aia_map, pointing_table=pointing_table)

###############################################################################
# If we take a look at the plate scale and rotation matrix of the map, we
# find that the scale is slightly off from the expected value of :math:`0.6''` per
# pixel and that the rotation matrix has off-diagonal entries.

print(aia_map_updated_pointing.scale)
print(aia_map_updated_pointing.rotation_matrix)

###############################################################################
# We can use the `aiapy.calibrate.register` function to scale the image to
# the :math:`0.6''` per pixel and derotate the image such that the y-axis is aligned
# with solar North.

aia_map_registered = register(aia_map_updated_pointing)

###############################################################################
# If we look again at the plate scale and rotation matrix, we
# should find that the plate scale in each direction is :math:`0.6''`
# per pixel and that the rotation matrix is diagonalized.
# The image in ``aia_map_registered`` is now a level 1.5 data product.

print(aia_map_registered.scale)
print(aia_map_registered.rotation_matrix)

###############################################################################
# We can now plot the level 1.5 map.
# Note that small negative pixel values are possible because
# CCD images were taken with a pedestal set at ~100 DN.
# This pedestal is then subtracted when the JSOC pipeline
# performs dark (+ pedestal) subtraction and flat fielding
# to generate level 1 files.

fig = plt.figure()
ax = fig.add_subplot(projection=aia_map_registered)
aia_map_registered.plot(axes=ax)

###############################################################################
# Finally, we can save the level 1.5 map to a FITS file.
# A level 1 file stores the image as compressed 16-bit integers and is about 10 MB.
# `~aiapy.calibrate.register` returns the image as double precision floating
# point numbers, which make a file of 134 MB if they are saved as they are.
#
# The data do not need double precision, so we first convert them to single
# precision, which halves the size of the file.
# We also remove the ``BLANK`` keyword, which marks missing pixels in integer
# data and is not valid for floating point data.

print(aia_map_registered.data.dtype)
aia_map_single = sunpy.map.Map(aia_map_registered.data.astype(np.float32), aia_map_registered.meta)
del aia_map_single.meta["blank"]

###############################################################################
# Then we save the map as a compressed image by passing ``hdu_type`` to
# `~sunpy.map.GenericMap.save`.
# We write the file to a temporary directory here, and read it back to see
# what compression did to the image.

with tempfile.TemporaryDirectory() as directory:
    path = Path(directory) / "aia_094_level_1.5.fits"
    aia_map_single.save(path, hdu_type=CompImageHDU)
    print(f"{path.stat().st_size / 1e6:.0f} MB")
    aia_map_saved = sunpy.map.Map(path)

###############################################################################
# Compression makes the file about a fifth of the size, but it does not keep
# floating point numbers exactly.
# Each pixel is rounded to a step of one sixteenth of the noise in the image background,
# so the pixels we read back differ slightly from those we saved.
# If you need the exact values, leave out ``hdu_type``.

difference = np.abs(aia_map_saved.data - aia_map_single.data)
print(f"Largest difference: {difference.max():.3f} DN")
print(f"Median difference: {np.median(difference):.3f} DN")

plt.show()
