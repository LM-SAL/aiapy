"""
===========================================
Estimating the uncertainty on the intensity
===========================================

This example demonstrates how to estimate the uncertainty on the intensity in each pixel of an AIA image.
"""

import matplotlib.pyplot as plt
import numpy as np

import astropy.units as u

import sunpy.map

import aiapy.data.sample as sample_data
from aiapy.calibrate import estimate_error
from aiapy.calibrate.utils import get_error_table

###############################################################################
# The counts in a pixel of an AIA image are uncertain for several reasons.
# Photons arrive at random (shot noise), the camera adds noise from its dark
# current and when it is read out, and the counts are rounded to whole numbers
# and compressed onboard the spacecraft.
# The `aiapy.calibrate.estimate_error` function combines these into one
# uncertainty for a given number of counts. This corresponds to the
# ``aia_bp_estimate_error.pro`` procedure in SSW.
#
# First, let's read a level 1 171 Å AIA image from the ``aiapy`` sample data into
# a `~sunpy.map.Map` object.

aia_map = sunpy.map.Map(sample_data.AIA_171_IMAGE)

###############################################################################
# The size of each source of error depends on the channel, and is stored in a
# table that we fetch with `aiapy.calibrate.utils.get_error_table`.
# We do this once here, so we don't have to do it repeatedly below.

error_table = get_error_table()

###############################################################################
# `~aiapy.calibrate.estimate_error` takes the counts in DN per pixel and the
# channel they were observed in.
# The counts must not be divided by the exposure time, as the shot noise
# depends on the number of photons that were detected.
# This is why we use a level 1 image as it is.

counts = aia_map.quantity / u.pix
errors = estimate_error(counts, aia_map.wavelength, error_table=error_table)

###############################################################################
# The uncertainty has the same shape and unit as the counts.
# It is smallest in the pixels with no counts, where only the noise of the
# camera is left, and largest in the brightest pixels.
# If you need the uncertainty of an exposure-normalized image, divide it by
# the exposure time as well.

print(errors.shape)
print(errors.min(), errors.max())

###############################################################################
# We can make a map of the uncertainty with the metadata of the image,
# and plot the two next to each other.

aia_map_error = sunpy.map.Map(errors.value, aia_map.meta)

fig = plt.figure(figsize=(12, 5))
ax = fig.add_subplot(121, projection=aia_map)
aia_map.plot(axes=ax)
ax = fig.add_subplot(122, projection=aia_map_error)
aia_map_error.plot(axes=ax, title="Uncertainty")

###############################################################################
# So far the uncertainty only includes the errors in measuring the counts.
# `~aiapy.calibrate.estimate_error` can also include systematic errors.
# These do not apply to the counts themselves, but to the response functions
# used to predict the counts from a physical model:
#
# * ``include_eve`` adds the error from normalizing the effective area with
#   cross-calibration against SDO/EVE.
# * ``include_preflight`` adds the larger error in the preflight photometric
#   calibration instead. It cannot be used together with ``include_eve``.
# * ``include_chianti`` adds the error in the CHIANTI atomic data used to
#   calculate the temperature response.
#
# To compare them, we calculate the uncertainty for a range of counts with
# each option and plot it relative to the counts.
# The errors in the measurement fall from more than 100% at 1 DN to about 1%
# at 10000 DN.
# A systematic error is a fixed fraction of the counts, so it sets a floor that
# the relative uncertainty cannot go below.

counts_range = np.logspace(0, 4, 100) * u.DN / u.pix
options = {
    "Measurement only": {},
    "With EVE calibration": {"include_eve": True},
    "With CHIANTI": {"include_chianti": True},
}

fig = plt.figure()
ax = fig.gca()
for label, kwargs in options.items():
    errors_range = estimate_error(counts_range, aia_map.wavelength, error_table=error_table, **kwargs)
    ax.loglog(counts_range, errors_range / counts_range, label=label)
ax.set_xlabel("Counts [DN/pix]")
ax.set_ylabel("Relative uncertainty")
ax.legend(frameon=False)

###############################################################################
# Lastly, the errors in the measurement are random, so they shrink when
# several measurements are averaged, such as neighbouring pixels or
# consecutive images.
# ``n_sample`` is the number of measurements that were averaged to give the
# counts. Averaging four pixels halves the uncertainty.

print(estimate_error(100 * u.DN / u.pix, aia_map.wavelength, error_table=error_table))
print(estimate_error(100 * u.DN / u.pix, aia_map.wavelength, error_table=error_table, n_sample=4))

plt.show()
