"""
=======================================================
Checking the quality of observations in a time interval
=======================================================

This example demonstrates how to query the ``QUALITY`` keyword for a time interval and use it to find the images that are not suitable for science.
"""

import matplotlib.pyplot as plt
import numpy as np

import astropy.units as u
from astropy.time import Time

from sunpy.net import Fido
from sunpy.net import attrs as a

from aiapy.utils import check_quality_flag

plt.rcParams["date.converter"] = "concise"

###############################################################################
# AIA does not always observe in its nominal mode. Some images are taken
# during calibration maneuvers, and others while the Earth or the Moon passes
# between SDO and the Sun.
# The ``QUALITY`` keyword in the header of every image records this.
# It is zero for a nominal image, and otherwise each of its 32 bits flags a
# different reason, as described in
# `section 7.7.6 of the SDO user guide <https://www.lmsal.com/sdodocs/doc/dcur/SDOD0060.zip/zip/entry/>`__.
#
# The keyword is stored at the `Joint Science Operations Center (JSOC) <http://jsoc.stanford.edu/>`__,
# so we can check a time interval before downloading any data.
# Here we query the JSOC for the metadata of the 171 Å images, one a minute,
# over two hours on 2019 February 8.
# This was during one of the two eclipse seasons that SDO has each year, when
# the Earth blocks its view of the Sun for up to 72 minutes a day.

results = Fido.search(
    a.Time("2019-02-08T06:30:00", "2019-02-08T08:30:00"),
    a.Sample(1 * u.min),
    a.jsoc.Series.aia_lev1_euv_12s,
    a.Wavelength(171 * u.angstrom),
)
table = results["jsoc"].show("T_OBS", "QUALITY", "DATAMEAN")
table.pprint(max_lines=10)

###############################################################################
# The images that are suitable for science are those with a ``QUALITY`` of zero.

nominal = table["QUALITY"] == 0
print(f"{nominal.sum()} of {len(table)} images are nominal")

###############################################################################
# To find out why the others are not, we pass each value of ``QUALITY`` in the
# table to `aiapy.utils.check_quality_flag`, which returns a message for every
# bit that is set.
# You can also pass it the ``QUALITY`` keyword of an image you have already
# downloaded, ``aia_map.meta["quality"]``.

for quality in np.unique(table["QUALITY"]):
    print(quality, *check_quality_flag(quality), sep="\n    ")

###############################################################################
# Finally, we plot the mean intensity of each image, which is also in the
# metadata, and mark the images that are not nominal.
# The intensity falls to zero while the Earth is in front of the Sun.
# The flags are set from several minutes before the intensity starts to fall
# until several minutes after it has recovered.

time = Time(table["T_OBS"]).datetime64

fig = plt.figure()
ax = fig.gca()
ax.plot(time[nominal], table["DATAMEAN"][nominal], ".", label="Nominal")
ax.plot(time[~nominal], table["DATAMEAN"][~nominal], ".", label="Not nominal")
ax.set_xlabel("Time (UTC)")
ax.set_ylabel("Mean intensity [DN]")
ax.legend(frameon=False)

plt.show()
