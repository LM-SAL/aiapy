"""
===================================================
Isolating Fe XVIII emission in the AIA 94 Å channel
===================================================

This example demonstrates how to isolate the Fe XVIII emission in AIA 94 Å
images with the method of :cite:t:`warren2012`.

.. warning::

    This method relies on a fit to observations from 2010 March 22, which does
    not hold for the whole mission. It works for images taken between 2010 and
    2015. For later images, it overestimates the warm emission (by about 50%
    from 2021) and the Fe XVIII image comes out negative over most of the
    solar disk. See `issue 462 <https://github.com/LM-SAL/aiapy/issues/462>`__
    for the measurements.
"""

import matplotlib.pyplot as plt
import numpy as np
import pooch

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.visualization import AsinhStretch, ImageNormalize, PercentileInterval

import sunpy.map

from aiapy.calibrate import correct_degradation, correct_light_leak, register, update_pointing
from aiapy.calibrate.utils import get_correction_table, get_pointing_table

###############################################################################
# The 94 Å channel of AIA was designed to observe the Fe XVIII 93.9 Å line,
# which forms at around 7 MK. However, the channel also picks up emission from
# much cooler plasma, at 1 to 2 MK, and away from the hot cores of active
# regions this warm emission makes up most of the signal.
# :cite:t:`warren2012` showed that the warm emission can be estimated from the
# 171 Å and 193 Å images, where the cooler plasma dominates. Subtracting that
# estimate from the 94 Å image leaves the Fe XVIII emission.
#
# We will use three full-disk level 1 images from 2011 November 8, taken
# within 10 seconds of each other. They are hosted online for this example.
# For other dates, you can download the images with ``sunpy.net.Fido``.

base_url = "https://github.com/LM-SAL/aiapy-data/releases/download/v1/"
file_94 = pooch.retrieve(
    base_url + "aia.lev1_euv_12s.2011-11-08T163404Z.94.image_lev1.fits",
    known_hash="913aaa3b16fe74f524efffa40ab03df8a6d299243d974be32531c3b63f40e01e",
)
file_171 = pooch.retrieve(
    base_url + "aia.lev1_euv_12s.2011-11-08T163413Z.171.image_lev1.fits",
    known_hash="41810a805a30507d16417a8ccd36758a1a268671124912b7260264e91a6960d3",
)
file_193 = pooch.retrieve(
    base_url + "aia.lev1_euv_12s.2011-11-08T163409Z.193.image_lev1.fits",
    known_hash="715b42cb8097de0c0003e5ff79eaef16d0fcbb3817f2920844b6a0abf36088cd",
)

map_94, map_171, map_193 = sunpy.map.Map([file_94, file_171, file_193])

###############################################################################
# First, we subtract the visible light that leaks into the 94 Å channel, which
# would otherwise be left in the Fe XVIII image. The leak is small in 2011, but
# by late 2026 it was about two thirds of the 94 Å signal on the disk
# (see the :ref:`sphx_glr_generated_gallery_correct_light_leak.py` example).

map_94 = correct_light_leak(map_94)

###############################################################################
# Before we can combine the three channels, they need to be on the same pixel
# grid and in the same units. For each image, we update the pointing, register
# it, correct it for the degradation of the instrument, and divide it by its
# exposure time.

pointing_table = get_pointing_table("lmsal")
correction_table = get_correction_table(source="SSW")

level_1_5_maps = []
for level_1_map in (map_94, map_171, map_193):
    map_with_pointing = update_pointing(level_1_map, pointing_table=pointing_table)
    map_registered = register(map_with_pointing)
    map_corrected = correct_degradation(map_registered, correction_table=correction_table)
    level_1_5_maps.append(map_corrected / map_corrected.exposure_time)

###############################################################################
# Next, let's crop all three images to an active region just north of disk
# center.

bottom_left = SkyCoord(-285 * u.arcsec, 19 * u.arcsec, frame=level_1_5_maps[0].coordinate_frame)
top_right = SkyCoord(265 * u.arcsec, 569 * u.arcsec, frame=level_1_5_maps[0].coordinate_frame)
m_94, m_171, m_193 = [smap.submap(bottom_left, top_right=top_right) for smap in level_1_5_maps]

###############################################################################
# Now we can estimate the warm emission in the 94 Å image. Equation (A1) of
# :cite:t:`warren2012` gives it as a cubic polynomial in a weighted sum of the
# 171 Å and 193 Å intensities,
#
# .. math::
#
#     I_{94,\mathrm{warm}} = 0.39 \sum_{i=0}^{3} a_i
#     \left[\frac{f I_{171} + (1 - f) I_{193}}{116.54}\right]^i
#
# where :math:`a = [-7.31\times10^{-2}, 9.75\times10^{-1}, 9.90\times10^{-2},
# -2.84\times10^{-3}]` and :math:`f = 0.31`. The two constants, 0.39 and
# 116.54 DN/s, are the median intensities of the 94 Å image and of the
# weighted sum in the data that the fit was made on. The paper is not
# consistent about the limits of the sum, so we take the four coefficients as
# the powers 0 to 3. We also cap the term in square brackets at 30, because
# the fit had very little data above that.

composite = (0.31 * m_171.data + (1 - 0.31) * m_193.data) / 116.54
warm = 0.39 * np.polynomial.polynomial.polyval(np.minimum(composite, 30), [-7.31e-2, 9.75e-1, 9.90e-2, -2.84e-3])
warm_map = sunpy.map.Map(warm, m_94.meta)

###############################################################################
# The Fe XVIII emission is what is left of the 94 Å image after we subtract
# the warm estimate.

fe18_map = m_94 - warm * m_94.unit

###############################################################################
# Finally, let's plot the 94 Å image, the warm estimate, and the Fe XVIII
# image with the same scaling. The long loops that fan out from the active region
# are all in the warm estimate. Only the hot loops in the core of the region
# are left in the Fe XVIII image.

fig = plt.figure(figsize=(12, 4), layout="compressed")
fig.get_layout_engine().set(w_pad=0, wspace=0)
norm = ImageNormalize(m_94.data, vmin=0, interval=PercentileInterval(99.5), stretch=AsinhStretch(0.05), clip=True)
axes = []
for i, (smap, title) in enumerate(
    zip((m_94, warm_map, fe18_map), ("AIA 94 Å", "Warm 94 Å", "Fe XVIII 93.9 Å"), strict=True),
):
    ax = fig.add_subplot(1, 3, i + 1, projection=smap)
    image = smap.plot(axes=ax, annotate=False, norm=norm, cmap="sdoaia94")
    ax.set_title(title)
    ax.set_axis_off()
    axes.append(ax)

fig.colorbar(image, ax=axes, location="bottom", shrink=0.7, pad=0.03, label="Intensity [DN/s]", extend="both")
plt.show()

###############################################################################
# The Fe XVIII image is negative wherever the warm estimate is larger than the
# 94 Å intensity, as it is in the dark patches on either side of the core.
# This method also does not work during flares, when Fe XXIV 192.04 Å emission
# appears in the 193 Å channel, and it is unreliable over bright moss. The
# 94 Å image is noisy away from the core, so it can help to average several
# aligned images before the subtraction.
