.. _aiapy-desaturate-validation:

=================================================
How well ``desaturate`` rebuilds saturated pixels
=================================================

`aiapy.calibrate.desaturate` rebuilds the saturated pixels of an image, and the pixels that their charge bled into, from the shorter exposures taken just before and after it.
This page records how that was checked.

Against withheld short exposures
================================

The method was checked on 24 saturated images of 13 flares from 2011 to 2017 (GOES class C9.7 to X9.3), in all seven EUV channels.
Each has a short exposure without saturated pixels 12 s before and after it.
These two, interpolated to the time of the image, were taken as the truth and withheld, so the nearest short exposures left were 34 to 38 s away, about three times further than in use.
The error is the sum of the absolute differences from the truth over the affected pixels and the pixels up to 40 from a saturated one in its column, divided by the light there.

Rebuilt from those, 22 images had an error of 0.02 to 0.24, against 0.21 to 1.45 as recorded.
The other two, at the peak of an impulsive flare, had 0.50 and 0.68.
The error was 1.0 to 2.5 times that of the truth itself (median 1.5), taken as half the difference between the two short exposures.
A rebuild whose only error is the scatter between short exposures would have about 1.4 times.
With all seven images of each series given, as in use, every affected pixel was rebuilt but 11 of one short exposure, which was saturated itself and had no shorter exposure in its series.

The rebuilt pixels are not scaled to the charge that was recorded: in these images it was 75% to 101% of the light that fell on the affected pixels (87% in the median image).

Against the long exposure where it is good
==========================================

In use, the short exposures are 12 s away.
This was checked at pixels that are good in every image, where the long exposure is its own truth.
Over 3000 DN and within 10 pixels of the affected ones, the short exposures gave the long one with an error of 0.02 to 0.31 (0.07 in the median image).
The long exposure read 0.7% to 1.1% more than the short ones far from the flare, in the 11 images with enough bright pixels there, and about 4% more (100 DN or so) up to 20 pixels beyond the affected pixels along their columns.
Neither is corrected: the rebuilt pixels are likely too faint by about 1%, and the pixels beyond the affected ones keep that excess.

A pixel that is rebuilt from a short exposure has the noise of that exposure, scaled up by the ratio of the exposure times.
For exposures of 0.015 to 0.03 s this ratio is 100 to 200, and about 1% of the rebuilt pixels of three of the series came out negative, by up to 480 DN.

Images that cannot be rebuilt
=============================

In the header keywords of 20 flares, 5% of the saturated normal exposures had no short exposure within a minute, because the exposure control was not alternating in that channel, and in 7% every short exposure within a minute had saturated pixels of its own (0.1% as many, in the median).
The pixels that no shorter exposure within a minute has clean are left as recorded and are set in the mask of the map.
That holds for a short exposure with saturated pixels too, which needs a still shorter one.
They can only be rebuilt from the diffraction pattern, as Adaptive SE-DESAT does :cite:p:`guastavino2026`.

Against DESAT
=============

DESAT :cite:p:`schwartz2014` is the SolarSoft package for saturated AIA images.
It rebuilds the saturated pixels of one image from its diffraction pattern, where `~aiapy.calibrate.desaturate` reads them from the short exposures.
Both were run on the three long exposures of the X1.4 flare of 2012-07-12 at 131 Å that the tests of aiapy use, with the short exposures 10 to 14 s either side of each, interpolated to its time, as the truth.
The error is the sum of the absolute differences from the truth over the affected pixels, divided by the truth summed over them.

.. list-table::
    :header-rows: 1

    * - Long exposure (UT)
      - Affected pixels
      - As recorded
      - DESAT
      - ``desaturate``
    * - 16:34:46
      - 9841
      - 0.607
      - 0.426
      -
    * - 16:35:10
      - 10416
      - 0.613
      - 0.434
      - 0.022
    * - 16:35:34
      - 10922
      - 0.627
      - 0.449
      -

This truth favours `~aiapy.calibrate.desaturate`, which reads the same kind of image that the truth is made of.
Its figure is for the middle exposure with the two short exposures that make the truth withheld, so that it is rebuilt from the short exposures 34 s before and 38 s after it; the other two long exposures have no short exposure left on one side when theirs are withheld.
DESAT ran with its default settings on cutouts of 1000 by 1000 pixels, and its error is 0.36 to 0.39 over the pixels at or above 15000 DN, which are the ones it rebuilds, and 0.76 to 0.78 over the other affected pixels.
Summed over the affected pixels it gives 1.14 to 1.16 times the truth, where the recorded image has 0.94 to 0.95.
