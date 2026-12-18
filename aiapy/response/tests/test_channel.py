from unittest.mock import patch

import numpy as np
import pytest

import astropy.time
import astropy.units as u
from astropy.table import vstack
from astropy.tests.helper import assert_quantity_allclose

from aiapy.calibrate.utils import _select_epoch_from_correction_table, get_correction_table
from aiapy.response import Channel, get_wavelength_response
from aiapy.tests.data import get_test_filepath


# Mark all tests which use this fixture as online
@pytest.fixture(params=[pytest.param(None, marks=pytest.mark.remote_data)])
def channel(request):
    return Channel(94 * u.angstrom, instrument_file=request.param)


@pytest.fixture
def channel_properties():
    # Properties that we need, but are not checked by the ABC
    return [
        "wavelength",
        "primary_mirror_reflectance",
        "secondary_mirror_reflectance",
        "focal_plane_filter_transmittance",
        "entrance_filter_transmittance",
    ]


@pytest.fixture
def required_keys():
    return [
        "wave",
        "primary",
        "secondary",
        "fp_filter",
        "ent_filter",
        "geoarea",
        "ccd",
        "platescale",
        "elecperev",
        "elecperdn",
    ]


def test_channel_data_has_keys(channel, required_keys) -> None:
    assert all(k in channel._data for k in required_keys)


def test_channel_wavelength(channel) -> None:
    assert channel.channel == 94 * u.angstrom
    assert channel.name == "94"


def test_telescope_number(channel) -> None:
    assert channel.telescope_number == 4


def test_invalid_channel() -> None:
    with pytest.raises(ValueError, match=r'channel "1.0 Angstrom" not in list of valid channels'):
        Channel(1 * u.angstrom)


def test_channel_properties(channel, channel_properties) -> None:
    # Test that expected properties are present and are quantities.
    # This does not test correctness
    for p in channel_properties:
        assert isinstance(getattr(channel, p), u.Quantity)


def test_gain() -> None:
    data = {"wave": [1600, 4500], "elecperev": 1 / 3.65, "elecperdn": 18}
    channel = Channel(4500 * u.angstrom, instrument_file={"A4500_FULL": data})
    energy = channel.wavelength.to(u.eV, equivalencies=u.spectral()) / u.photon
    assert_quantity_allclose(channel.energy_per_photon, energy)
    assert_quantity_allclose(channel.gain[0], energy[0] / channel.energy_per_electron * channel.camera_gain)
    assert_quantity_allclose(channel.gain[1], 1 * u.electron / u.photon * channel.camera_gain)


def test_nominal_effective_area(channel) -> None:
    # The effective area without crosstalk matches the one stored in the instrument file
    channel.include_crosstalk = False
    assert_quantity_allclose(channel.effective_area(), channel._data["effarea"] * u.cm**2, rtol=1e-6)


def test_thick_focal_plane_filter(channel) -> None:
    kwargs = {
        "instrument_file": channel._instrument_data,
        "include_crosstalk": False,
        "correction_table": get_test_filepath("aia_V8_20171210_050627_response_table.txt"),
        "calibration_version": 8,
    }
    thin = Channel(94 * u.angstrom, **kwargs)
    thick = Channel(94 * u.angstrom, focal_plane_filter="thick", **kwargs)
    # The effective area is the one stored for the thick filter, 0.718 of the thin one at 94 Å
    assert_quantity_allclose(thick.effective_area(), thick._data["effarea"] * u.cm**2, rtol=1e-6)
    area_thin, area_thick = (np.interp(94 * u.angstrom, c.wavelength, c.effective_area()) for c in (thin, thick))
    assert_quantity_allclose(area_thick / area_thin, 0.718, atol=1e-3)
    # The degradation and the EVE correction are those of the thin filter, as in SolarSoft
    obstime = astropy.time.Time("2015-01-01T00:00:00")
    assert thick.eve_correction(obstime) == thin.eve_correction(obstime)
    assert thick.degradation(obstime) == thin.degradation(obstime)
    times = astropy.time.Time(["2012-01-01", "2015-01-01"])
    expected_eve = u.Quantity([thin.eve_correction(t) for t in times])
    for current in (thin, thick):
        current.include_eve_correction = True
        assert_quantity_allclose(current.eve_correction(times), expected_eve)
        expected = u.Quantity([current.wavelength_response(t) for t in times])
        assert_quantity_allclose(current.wavelength_response(times), expected)


@pytest.mark.parametrize(
    ("wavelength", "focal_plane_filter", "match"),
    [
        (94, "medium", 'focal_plane_filter must be "thin" or "thick"'),
        (1600, "thick", "The 1600 Å channel has no thick focal-plane filter"),
    ],
)
def test_invalid_focal_plane_filter(wavelength, focal_plane_filter, match) -> None:
    with pytest.raises(ValueError, match=match):
        Channel(wavelength * u.angstrom, focal_plane_filter=focal_plane_filter)


@pytest.mark.parametrize(
    ("source", "eve_correction_truth"),
    [
        pytest.param(
            "SSW",
            0.9548415 * u.dimensionless_unscaled,
            marks=pytest.mark.remote_data,
        ),
        pytest.param(
            "JSOC",
            0.954845 * u.dimensionless_unscaled,
            marks=pytest.mark.remote_data,
        ),
        (
            get_test_filepath("aia_V8_20171210_050627_response_table.txt"),
            1.01403862 * u.dimensionless_unscaled,
        ),
    ],
)
def test_eve_correction(channel, source, eve_correction_truth) -> None:
    # NOTE: this just tests an expected result from aiapy, not necessarily an
    # absolutely correct result. It was calculated for the above time and
    # the correction parameters in JSOC at the time this code was committed/
    # the specific correction table file.
    # NOTE: If the first two test starts failing, it may be because the
    # correction table parameters have been updated in JSOC.
    # NOTE: This third and fourth values are different from first because the
    # first two are the expected result from JSOC and the third and fourth are
    # results from the correction table file in SSW. The result returned by
    # JSOC are not necessarily the same as those in the correction table files
    # in SSW though they should be close.
    obstime = astropy.time.Time("2015-01-01T00:00:00", scale="utc")
    correction_table = get_correction_table(source=source)
    calibration_version = np.max(correction_table["VER_NUM"])
    channel.correction_table = correction_table
    channel.calibration_version = calibration_version
    assert_quantity_allclose(channel.eve_correction(obstime), eve_correction_truth)


def test_eve_correction_without_obstime(channel) -> None:
    # Without an obstime, the EVE correction is still applied, once
    channel.correction_table = get_test_filepath("aia_V8_20171210_050627_response_table.txt")
    channel.calibration_version = 8
    obstime = astropy.time.Time("2020-01-01T00:00:00")
    eve = channel.eve_correction(obstime)
    assert_quantity_allclose(channel.eve_correction(), eve)
    area, area_obstime = channel.effective_area(), channel.effective_area(obstime)
    channel.include_eve_correction = True
    assert_quantity_allclose(channel.degradation(), eve)
    assert channel.degradation(obstime).shape == channel.degradation().shape == ()
    assert_quantity_allclose(channel.effective_area(), area * eve)
    assert_quantity_allclose(channel.effective_area(obstime), area_obstime * eve)


@pytest.fixture
def two_epoch_channel():
    table = get_correction_table(get_test_filepath("aia_V8_20171210_050627_response_table.txt"))
    table = table[table["WAVE_STR"] == "94_THIN"][:2]
    table["EFF_WVLN"] = [93, 95] * u.angstrom
    data = {
        "wave": [93, 95],
        "geoarea": 2,
        "primary": [0.5, 1],
        "secondary": 1,
        "fp_filter": 1,
        "ent_filter": 1,
        "ccd": 1,
    }
    return Channel(94 * u.angstrom, instrument_file={"A94_FULL": data}, correction_table=table, calibration_version=8)


def test_correction_table_replaced_during_load(two_epoch_channel, monkeypatch) -> None:
    channel = two_epoch_channel
    original = channel.correction_table
    replacement = original.copy()
    replacement["EFF_AREA"] *= 2

    def load_table():
        channel.correction_table = replacement
        return original

    expected = channel.eve_correction()
    channel.correction_table = None
    monkeypatch.setattr("aiapy.response.channel.get_correction_table", load_table)
    assert_quantity_allclose(channel.eve_correction(), expected)
    assert_quantity_allclose(channel.eve_correction(), 2 * expected)


def test_degradation_uses_one_calibration(two_epoch_channel) -> None:
    channel = two_epoch_channel
    channel.include_eve_correction = True
    times = channel.correction_table["T_START"]
    # Doubling both areas changes only the EVE normalization, since degradation uses their ratio.
    newer = channel.correction_table.copy()
    newer["VER_NUM"] = 10
    newer["EFF_AREA"] *= 2
    channel.correction_table = vstack([channel.correction_table, newer])
    expected = channel.degradation(times)

    def change_version(*args, **kwargs):
        result = _select_epoch_from_correction_table(*args, **kwargs)
        channel.calibration_version = 10
        return result

    with patch("aiapy.response.channel._select_epoch_from_correction_table", side_effect=change_version) as select:
        assert_quantity_allclose(channel.degradation(times), expected)
        select.assert_called_once()
    assert_quantity_allclose(channel.degradation(times), 2 * expected)


def test_eve_correction_across_epochs(two_epoch_channel) -> None:
    channel = two_epoch_channel
    table = channel.correction_table
    # The first epoch sets the normalization, but each epoch selects its own wavelength.
    expected = table["EFF_AREA"][0] / ([1, 2] * u.cm**2)
    times = table["T_START"]
    assert_quantity_allclose(channel.eve_correction(), expected[0])
    assert_quantity_allclose(channel.eve_correction(times), expected)
    indices = [[1, 0], [0, 1]]
    times = times[indices]
    assert_quantity_allclose(channel.eve_correction(times), expected[indices])
    degradation = channel.degradation(times)
    channel.include_eve_correction = True
    assert_quantity_allclose(channel.degradation(times), degradation * expected[indices])


@pytest.mark.parametrize(
    ("obstime", "correction_table", "calibration_version", "include_eve_correction", "include_crosstalk"),
    [
        (None, None, None, False, True),
        (None, None, None, False, False),
        ("2020-01-01", get_test_filepath("aia_V8_20171210_050627_response_table.txt"), 8, False, True),
        ("2020-01-01", get_test_filepath("aia_V8_20171210_050627_response_table.txt"), 8, False, False),
        (astropy.time.Time.now(), get_test_filepath("aia_V8_20171210_050627_response_table.txt"), 8, True, True),
    ],
)
def test_effective_area(
    channel, obstime, correction_table, calibration_version, include_eve_correction, include_crosstalk
) -> None:
    # NOTE: this does not test correctness, but just that the method can
    # be run with the various combinations of inputs. The tests below test the
    # correctness of the output as evaluated by their similarity to those
    # results from SSW.
    channel.include_crosstalk = include_crosstalk
    channel.include_eve_correction = include_eve_correction
    channel.calibration_version = calibration_version
    channel.correction_table = correction_table
    assert channel.effective_area(obstime=obstime).shape == channel.wavelength.shape


def test_effective_area_obstime(channel) -> None:
    channel.correction_table = get_test_filepath("aia_V8_20171210_050627_response_table.txt")
    channel.calibration_version = 8
    obstime = astropy.time.Time("2020-01-01T00:00:00")
    # The effective area at obstime is the pristine effective area scaled by
    # the time-dependent degradation
    assert_quantity_allclose(channel.effective_area(obstime), channel.effective_area() * channel.degradation(obstime))
    assert channel.degradation(obstime).shape == ()
    # An array of times adds a leading time axis, with or without the EVE correction
    obstimes = astropy.time.Time([obstime, obstime])
    for include_eve_correction in (False, True):
        channel.include_eve_correction = include_eve_correction
        assert_quantity_allclose(channel.degradation(obstimes), channel.degradation(obstime))
        assert channel.degradation(obstimes).shape == (2,)
        assert_quantity_allclose(channel.effective_area(obstimes)[1], channel.effective_area(obstime))
        assert channel.wavelength_response(obstime=obstimes).shape == (2, *channel.wavelength.shape)
        # Times of any shape
        assert channel.effective_area(obstimes.reshape(2, 1)).shape == (2, 1, *channel.wavelength.shape)


@pytest.mark.parametrize(
    ("include_crosstalk", "expected"),
    # Reference values at 94 and 304 Å from SSW: aia_get_response(/area,/dn,evenorm=0)
    # with /noblend for no crosstalk, see test_idl.py::test_wavelength_response_consistent
    [
        (True, [0.5724313855171204, 1.0914278902873775e-07]),
        (False, [0.5724313855171204, 2.958600957948072e-15]),
    ],
)
def test_wavelength_response_matches_idl(channel, include_crosstalk, expected) -> None:
    channel.include_crosstalk = include_crosstalk
    r = channel.wavelength_response() / channel.pixel_solid_angle
    indices = [np.argmin(np.abs(channel.wavelength - w)) for w in [94, 304] * u.angstrom]
    assert_quantity_allclose(r[indices], expected * u.cm**2 * u.DN / u.ph, rtol=1e-4)


@pytest.mark.remote_data
@pytest.mark.parametrize(
    ("channel_wavelength", "expected"),
    # Reference values at the channel wavelength and 5000 Å from SSW: aia_get_response(/area,/dn,/uv,evenorm=0)
    [
        (1600 * u.angstrom, [0.002308473689481616, 3.016716737525016e-11]),
        (1700 * u.angstrom, [0.004395448137074709, 1.8126247169902854e-09]),
        (4500 * u.angstrom, [1.6016370864235796e-05, 8.497925563233366e-08]),
    ],
)
def test_fuv_wavelength_response_matches_idl(channel_wavelength, expected) -> None:
    channel = Channel(channel_wavelength)
    r = channel.wavelength_response() / channel.pixel_solid_angle
    indices = [np.argmin(np.abs(channel.wavelength - w)) for w in [channel_wavelength, 5000 * u.angstrom]]
    assert_quantity_allclose(r[indices], expected * u.cm**2 * u.DN / u.ph, rtol=1e-4)


@pytest.mark.remote_data
@pytest.mark.parametrize("channel_wavelength", [1600 * u.angstrom, 1700 * u.angstrom, 4500 * u.angstrom])
def test_fuv_channel(channel_wavelength, channel_properties, required_keys) -> None:
    # There are a few corner cases for the 1600, 1700, and 4500 channels
    channel = Channel(channel_wavelength)
    assert all(k in channel._data for k in required_keys)
    for p in channel_properties:
        assert isinstance(getattr(channel, p), u.Quantity)
    # The preflight contamination is missing for the FUV channels and falls back to 1
    assert_quantity_allclose(channel._preflight_contamination, np.ones(channel.wavelength.shape))


@pytest.mark.remote_data
@pytest.mark.parametrize(
    ("focal_plane_filter", "obstime"),
    [("thin", "2020-01-01"), ("thick", [["2012-01-01"], ["2020-01-01"]])],
)
def test_get_wavelength_response(focal_plane_filter, obstime) -> None:
    obstime = astropy.time.Time(obstime)
    options = {
        "focal_plane_filter": focal_plane_filter,
        "include_eve_correction": True,
        "correction_table": get_test_filepath("aia_V8_20171210_050627_response_table.txt"),
        "calibration_version": 8,
    }
    wavelength, response = get_wavelength_response(94 * u.angstrom, obstime, include_crosstalk=False, **options)
    channel = Channel(94 * u.angstrom, include_crosstalk=False, **options)
    assert response.shape == obstime.shape + wavelength.shape
    assert_quantity_allclose(wavelength, channel.wavelength)
    assert_quantity_allclose(response, channel.wavelength_response(obstime=obstime))
    channel.include_crosstalk = True
    _, with_crosstalk = get_wavelength_response(94 * u.angstrom, obstime, **options)
    assert_quantity_allclose(with_crosstalk, channel.wavelength_response(obstime=obstime))
