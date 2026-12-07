import pytest

import astropy.units as u
from astropy.table import Table
from astropy.tests.helper import assert_quantity_allclose

from aiapy.calibrate import correct_aec


# A search of the JSOC with Fido returns masked columns
@pytest.mark.parametrize("masked", [False, True])
def test_correct_aec(masked) -> None:
    table = Table(
        {
            "T_OBS": ["2014-09-09T01:00:00Z", "2014-09-09T01:00:10Z", "2014-09-09T01:00:20Z", "2014-09-09T01:00:30Z"],
            "AECTYPE": [0, 2, 0, 2],
            "DATAMEAN": [10.0, 1.0, 10.0, 1.0],
            "EXPTIME": [2.0, 0.1, 2.0, 0.1],
            "NSATPIX": [100, 50, 300, 50],
        },
        masked=masked,
    )
    assert_quantity_allclose(correct_aec(table), [5, 10, 5, 10] * u.DN / u.s)
    # The exposure time bias only applies to AEC-on frames.
    rate = correct_aec(table, dn_bias=-0.1 * u.DN, exptime_bias=-0.01 * u.s)
    assert_quantity_allclose(rate, [5.05, 10, 5.05, 10] * u.DN / u.s)
    # Each frame loses the NSATPIX of the other AEC state, interpolated to its time.
    # The last frame is after the last AEC-off frame, so it is extrapolated like IDL's INTERPOL.
    rate = correct_aec(table, saturation_scale=100, saturation_shift=0 * u.s)
    assert_quantity_allclose(rate, [4.5, 8, 4.5, 6] * u.DN / u.s)
    # Every other image, as a 24 s cadence returns, holds one AEC state: nothing to interpolate from
    with pytest.raises(ValueError, match="at least two AEC-on and two AEC-off images, got 0 and 2"):
        correct_aec(table[::2], saturation_scale=100)
    assert_quantity_allclose(correct_aec(table[::2]), [5, 5] * u.DN / u.s)
