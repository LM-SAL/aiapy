"""
===================================================
Isolating Fe XVIII emission in the AIA 94 Å channel
===================================================

The AIA 94 Å channel mixes Fe XVIII 93.9 Å emission, formed near 7 MK, with
cooler emission. Following :cite:t:`warren2012`, this example estimates and
subtracts the warm contribution using 171 Å and 193 Å images.

.. warning::

    The fit was made on observations of 2010 March 22, and it only holds for
    the first years of the mission. Where there is no Fe XVIII, the 94 Å image
    should equal the warm estimate. In bright regions, on images prepared as
    below, it was within 15% of it from 2010 to 2015, 0.86 of it in 2016, 0.65
    in 2019 and 0.60 to 0.74 from 2021, which leaves most of the disk negative
    (`issue 462 <https://github.com/LM-SAL/aiapy/issues/462>`__).
"""

import matplotlib.pyplot as plt
import numpy as np
import pooch

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.visualization import AsinhStretch, ImageNormalize, PercentileInterval

import sunpy.map

from aiapy.calibrate import correct_degradation, register, update_pointing
from aiapy.calibrate.utils import get_correction_table, get_pointing_table

###############################################################################
# This example uses three hosted level 1 images.
# For other dates, download the images with ``sunpy.net.Fido``.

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
# Update pointing, register, correct degradation, and divide by exposure time.

pointing_table = get_pointing_table("lmsal")
correction_table = get_correction_table(source="SSW")

level_1_5_maps = []
for level_1_map in (map_94, map_171, map_193):
    map_with_pointing = update_pointing(level_1_map, pointing_table=pointing_table)
    map_registered = register(map_with_pointing)
    map_corrected = correct_degradation(map_registered, correction_table=correction_table)
    level_1_5_maps.append(map_corrected / map_corrected.exposure_time)

###############################################################################
# Crop all three channels to the same solar region.
#
# The calculation below needs the three images on the same pixels and close in
# time.

bottom_left = SkyCoord(-285 * u.arcsec, 19 * u.arcsec, frame=level_1_5_maps[0].coordinate_frame)
top_right = SkyCoord(265 * u.arcsec, 569 * u.arcsec, frame=level_1_5_maps[0].coordinate_frame)
m_94, m_171, m_193 = [smap.submap(bottom_left, top_right=top_right) for smap in level_1_5_maps]

###############################################################################
# Estimate the warm contribution to the 94 Å image from the 171 Å and 193 Å
# images with Equation (A1) of :cite:t:`warren2012`,
#
# .. math::
#
#     I_{94,\mathrm{warm}} = 0.39 \sum_{i=0}^{3} a_i
#     \left[\frac{f I_{171} + (1 - f) I_{193}}{116.54}\right]^i
#
# where :math:`a = [-7.31\times10^{-2}, 9.75\times10^{-1}, 9.90\times10^{-2},
# -2.84\times10^{-3}]`, :math:`f = 0.31`, and 0.39 and 116.54 DN/s are the
# median intensities of the 94 Å and composite images of the fit. The equation
# is printed with inconsistent bounds, and its four coefficients are taken as
# powers 0 to 3 here. The scaled composite is capped at 30, as the fit has
# little data above that.

composite = (0.31 * m_171.data + (1 - 0.31) * m_193.data) / 116.54
warm = 0.39 * np.polynomial.polynomial.polyval(np.minimum(composite, 30), [-7.31e-2, 9.75e-1, 9.90e-2, -2.84e-3])
warm_map = sunpy.map.Map(warm, m_94.meta)

###############################################################################
# Subtract the warm estimate to isolate the Fe XVIII emission.

fe18_map = m_94 - warm * m_94.unit

###############################################################################
# Compare the observed 94 Å, estimated warm, and Fe XVIII images.
#
# The subtraction highlights the compact hot core.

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
# During flares, Fe XXIV 192.04 Å can enter the 193 Å channel and bright moss
# makes the estimate unreliable. The residual can be negative where the warm
# estimate exceeds the observed 94 Å intensity.
# One can average aligned images to reduce noise.
