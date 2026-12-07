import numpy as np
import pytest

import astropy.time
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import QTable
from astropy.tests.helper import assert_quantity_allclose

from aiapy.calibrate import correct_light_leak, light_leak
from aiapy.calibrate.utils import get_light_leak_table
from aiapy.tests.helpers import make_aia_map

OBSTIME = "2026-12-03T18:00:00"
FLAT_THIN = "aia.flatfield[:#784]"
FLAT_THICK = "aia.flatfield[:#783]"
# The leak at 0, 0.3, ..., 1.5 solar radii from disk center, from version 2 of the table,
# as aia_94_leak_paper.correction.leak computes it
LEAK_THIN = [0.9833157625, 0.9577999969, 0.8767721505, 0.7052496782, 0.1328003639, 0.0968748726] * u.DN / u.s
LEAK_THICK = [0.0149448755, 0.0145570754, 0.0133255777, 0.010718702, 0.0020183597, 0.0014723479] * u.DN / u.s


@pytest.fixture
def light_leak_table():
    # The rows of version 2 of the table that hold OBSTIME
    return QTable(
        {
            "T_START": astropy.time.Time(["2026-10-22T23:59:54.570", "2026-10-27T20:11:24.570"], scale="utc"),
            "T_STOP": astropy.time.Time(["2027-07-15T12:45:10.350"] * 2, scale="utc"),
            "VER_NUM": [2, 2],
            "WAVE_STR": ["94_THIN", "94_THICK"],
            "WAVELNTH": [94, 94],
            "FLAT_REC": [FLAT_THIN, FLAT_THICK],
            "LEAK": [1.42767, 0.0217664] * u.DN / u.s,
            "LEAK_P1": [0.000647593, 0.000645569] / u.day,
            "LEAK_ERR": [0.061096, 0.0329796] * u.DN / u.s,
            "LIMB": [0.509152, 0.509152],
            "PSF_ETA": [0.487423, 0.487423],
            "PSF_SIG": [1.01743, 1.01743] * u.R_sun,
        }
    )


def leak_map(*, obstime=OBSTIME, wave_str="94_THIN", flat_rec=FLAT_THIN, **kwargs):
    # A row of 11 pixels 0.3 solar radii apart, with disk center on the middle one
    coordinate = SkyCoord(0 * u.arcsec, 0 * u.arcsec, frame="helioprojective", observer="earth", obstime=obstime)
    rsun_obs = make_aia_map(np.zeros((1, 1)), 94, coordinate=coordinate).rsun_obs.to_value(u.arcsec)
    smap = make_aia_map(np.ones((1, 11)), 94, coordinate=coordinate, scale=0.3 * rsun_obs, wave_str=wave_str, **kwargs)
    if flat_rec is not None:
        smap.meta["flat_rec"] = flat_rec
    return smap


@pytest.mark.parametrize(
    ("wave_str", "flat_rec", "expected"), [("94_THIN", FLAT_THIN, LEAK_THIN), ("94_THICK", FLAT_THICK, LEAK_THICK)]
)
def test_light_leak(light_leak_table, wave_str, flat_rec, expected) -> None:
    result = light_leak(leak_map(wave_str=wave_str, flat_rec=flat_rec), light_leak_table=light_leak_table)
    assert_quantity_allclose(result.quantity[0, 5:], expected, rtol=1e-6)
    np.testing.assert_allclose(result.data[0, :6], result.data[0, 5:][::-1])


def test_light_leak_in_dn(light_leak_table) -> None:
    # A map in DN gets the leak over its exposure
    result = light_leak(leak_map(unit=u.DN, exptime=2.9), light_leak_table=light_leak_table)
    assert_quantity_allclose(result.quantity[0, 5:], LEAK_THIN * 2.9 * u.s, rtol=1e-6)


def test_light_leak_without_wave_str(light_leak_table) -> None:
    # Without WAVE_STR or FLAT_REC, the map is taken to be through the thin filter and not checked against a flat field
    smap = leak_map(flat_rec=None)
    del smap.meta["wave_str"]
    assert_quantity_allclose(light_leak(smap, light_leak_table=light_leak_table).quantity[0, 5:], LEAK_THIN, rtol=1e-6)


def test_correct_light_leak(light_leak_table) -> None:
    smap = leak_map()
    result = correct_light_leak(smap, light_leak_table=light_leak_table)
    assert_quantity_allclose(result.quantity[0, 5:], smap.quantity[0, 5:] - LEAK_THIN, rtol=1e-6)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"wave_str": "131_THIN"}, r"The leak table has no rows for 131_THIN, only for 94_THICK, 94_THIN\."),
        ({"obstime": "2026-10-01T00:00:00"}, r"Version 2 of the leak table has 0 rows for 94_THIN at"),
        ({"flat_rec": "aia.flatfield[:#800]"}, r"a newer version of the table is needed"),
    ],
)
def test_light_leak_raises(light_leak_table, kwargs, match) -> None:
    with pytest.raises(ValueError, match=match):
        light_leak(leak_map(**kwargs), light_leak_table=light_leak_table)


def test_get_light_leak_table_from_file(light_leak_table, tmp_path) -> None:
    path = tmp_path / "light_leak_table.ecsv"
    light_leak_table.write(path)
    table = get_light_leak_table(path)
    assert table.colnames == light_leak_table.colnames
    assert_quantity_allclose(table["LEAK"], light_leak_table["LEAK"])


@pytest.mark.remote_data
@pytest.mark.parametrize(
    ("obstime", "expected"),
    [
        ("2016-01-01T00:00:00", [0.0963499226, 0.0944371956, 0.0884751389, 0.0764178128, 0.0136955209, 0.0100151096]),
        ("2024-01-01T00:00:00", [0.5073512151, 0.4939061301, 0.4511565476, 0.3603942855, 0.0681940372, 0.049734319]),
        (OBSTIME, LEAK_THIN.value),
    ],
)
def test_get_light_leak_table(obstime, expected) -> None:
    table = get_light_leak_table()
    assert set(table["WAVE_STR"]) == {"94_THIN", "94_THICK"}
    result = light_leak(leak_map(obstime=obstime, flat_rec=None), light_leak_table=table)
    assert_quantity_allclose(result.quantity[0, 5:], expected * u.DN / u.s, rtol=1e-6)
