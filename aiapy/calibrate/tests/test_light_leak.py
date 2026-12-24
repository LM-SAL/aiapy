import numpy as np
import pytest

import astropy.time
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import QTable
from astropy.tests.helper import assert_quantity_allclose

from sunpy.map import Map

from aiapy.calibrate import correct_light_leak, estimate_light_leak
from aiapy.calibrate.utils import get_light_leak_table
from aiapy.tests.helpers import history, make_aia_map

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
    # A square of 11 x 11 level 1 pixels, with disk center on the middle one. The leak depends on the distance from
    # disk center in solar radii alone, so a Sun of 2 arcsec in radius puts the pixels 0.3 solar radii apart.
    coordinate = SkyCoord(0 * u.arcsec, 0 * u.arcsec, frame="helioprojective", observer="earth", obstime=obstime)
    return make_aia_map(
        np.ones((11, 11)),
        94,
        coordinate=coordinate,
        rsun_obs=2.0,
        wave_str=wave_str,
        flat_rec=flat_rec,
        **kwargs,
    )


@pytest.mark.parametrize(
    ("wave_str", "flat_rec", "expected"), [("94_THIN", FLAT_THIN, LEAK_THIN), ("94_THICK", FLAT_THICK, LEAK_THICK)]
)
def test_estimate_light_leak(light_leak_table, wave_str, flat_rec, expected) -> None:
    result = estimate_light_leak(leak_map(wave_str=wave_str, flat_rec=flat_rec), light_leak_table=light_leak_table)
    assert_quantity_allclose(result.quantity[5, 5:], expected, rtol=1e-6)
    # The leak depends only on the distance from disk center
    np.testing.assert_allclose(result.data, result.data.T)
    np.testing.assert_allclose(result.data, result.data[:, ::-1])


def test_estimate_light_leak_in_dn(light_leak_table) -> None:
    # A map in DN gets the leak over its exposure
    result = estimate_light_leak(leak_map(unit=u.DN, exptime=2.9), light_leak_table=light_leak_table)
    assert_quantity_allclose(result.quantity[5, 5:], LEAK_THIN * 2.9 * u.s, rtol=1e-6)


def test_estimate_light_leak_uniform_disk(light_leak_table) -> None:
    # A uniform disk seen only through the Gaussian is 1 - exp(-1 / (2 sigma^2)) of its brightness at disk center
    light_leak_table["LIMB"] = 0
    light_leak_table["PSF_ETA"] = 1
    light_leak_table["LEAK_P1"] = 0 / u.day
    result = estimate_light_leak(leak_map(), light_leak_table=light_leak_table)
    sigma = light_leak_table["PSF_SIG"][0].to_value(u.R_sun)
    expected = light_leak_table["LEAK"][0] * (1 - np.exp(-1 / (2 * sigma**2)))
    assert_quantity_allclose(result.quantity[5, 5], expected, rtol=1e-10)


def test_correct_light_leak(light_leak_table) -> None:
    smap = leak_map(history="Previous step")
    result = correct_light_leak(smap, light_leak_table=light_leak_table)
    assert_quantity_allclose(result.quantity[5, 5:], smap.quantity[5, 5:] - LEAK_THIN, rtol=1e-6)
    assert history(result).startswith("Previous step\n")
    assert history(result).endswith(": correct_light_leak(light_leak_table=<supplied>)")
    assert smap.meta["history"] == "Previous step"


def test_correct_light_leak_default_table(light_leak_table, monkeypatch) -> None:
    monkeypatch.setattr("aiapy.calibrate.light_leak.get_light_leak_table", lambda: light_leak_table)
    assert history(correct_light_leak(leak_map())).endswith(": correct_light_leak()")


@pytest.mark.parametrize("func", [estimate_light_leak, correct_light_leak])
def test_light_leak_mask(func, light_leak_table) -> None:
    smap = leak_map()
    smap.mask = np.eye(11, dtype=bool)
    result = func(smap, light_leak_table=light_leak_table)
    np.testing.assert_array_equal(result.mask, smap.mask)


@pytest.mark.parametrize("func", [estimate_light_leak, correct_light_leak])
def test_light_leak_save(func, light_leak_table, tmp_path) -> None:
    # Level 1 headers retain the integer blank value even when the map is read as floats.
    smap = leak_map(level=1, unit=u.DN, bitpix=16, blank=-32768)
    result = func(smap, light_leak_table=light_leak_table)
    path = tmp_path / "light_leak.fits"
    result.save(path)
    saved = Map(path)
    assert "blank" not in saved.meta
    assert result.meta["bitpix"] == saved.meta["bitpix"] == -64
    assert_quantity_allclose(saved.quantity, result.quantity)
    assert smap.meta["blank"] == -32768
    assert smap.meta["bitpix"] == 16


@pytest.mark.parametrize("key", ["WAVE_STR", "FLAT_REC"])
def test_estimate_light_leak_missing_keyword(light_leak_table, key) -> None:
    smap = leak_map()
    del smap.meta[key]
    with pytest.raises(ValueError, match=key):
        estimate_light_leak(smap, light_leak_table=light_leak_table)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"wave_str": "131_THIN"}, r"The leak table has 0 rows for 131_THIN at"),
        ({"obstime": "2026-10-01T00:00:00"}, r"The leak table has 0 rows for 94_THIN at"),
        ({"obstime": "2027-08-01T00:00:00"}, r"a newer version of the table is needed"),
        ({"flat_rec": "aia.flatfield[:#800]"}, r"a newer version of the table is needed"),
        # Pixels summed or averaged 4 x 4
        ({"scale": 2.4}, r"correct for it before rebinning the map"),
    ],
)
def test_estimate_light_leak_raises(light_leak_table, kwargs, match) -> None:
    with pytest.raises(ValueError, match=match):
        estimate_light_leak(leak_map(**kwargs), light_leak_table=light_leak_table)


def test_get_light_leak_table_from_file(light_leak_table, tmp_path) -> None:
    path = tmp_path / "light_leak_table.ecsv"
    light_leak_table.write(path)
    table = get_light_leak_table(path)
    assert table.colnames == light_leak_table.colnames
    assert_quantity_allclose(table["LEAK"], light_leak_table["LEAK"])


def test_get_light_leak_table_unknown_version() -> None:
    with pytest.raises(ValueError, match="Unknown light leak table version 0"):
        get_light_leak_table(version=0)


@pytest.mark.remote_data
@pytest.mark.parametrize(
    ("obstime", "flat_rec", "expected"),
    [
        (
            "2016-01-01T00:00:00",
            "aia.flatfield[:#362]",
            [0.0963499226, 0.0944371956, 0.0884751389, 0.0764178128, 0.0136955209, 0.0100151096],
        ),
        (
            "2024-01-01T00:00:00",
            "aia.flatfield[:#713]",
            [0.5073512151, 0.4939061301, 0.4511565476, 0.3603942855, 0.0681940372, 0.049734319],
        ),
        (OBSTIME, FLAT_THIN, LEAK_THIN.value),
    ],
)
def test_get_light_leak_table(obstime, flat_rec, expected) -> None:
    # Version 2 by number, as the expected values are its own and a newer version will become the default
    table = get_light_leak_table(version=2)
    assert set(table["VER_NUM"]) == {2}
    assert set(table["WAVE_STR"]) == {"94_THIN", "94_THICK"}
    result = estimate_light_leak(leak_map(obstime=obstime, flat_rec=flat_rec), light_leak_table=table)
    assert_quantity_allclose(result.quantity[5, 5:], expected * u.DN / u.s, rtol=1e-6)


@pytest.mark.remote_data
def test_get_light_leak_table_default() -> None:
    # Without a version, the newest table this version of aiapy knows
    assert min(get_light_leak_table()["VER_NUM"]) >= 2
