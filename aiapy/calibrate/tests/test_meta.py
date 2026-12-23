import functools
import urllib.request
from unittest.mock import Mock

import numpy as np
import pytest

import astropy.units as u
from astropy.table import QTable
from astropy.tests.helper import assert_quantity_allclose

from aiapy.calibrate import correct_degradation, estimate_degradation, update_effective_area, update_pointing, utils
from aiapy.calibrate.utils import _select_epoch_from_correction_table, get_correction_table
from aiapy.tests.data import get_test_filepath
from aiapy.tests.helpers import history, make_aia_map
from aiapy.utils.exceptions import AIApyUserWarning


@pytest.fixture
def synthetic_map():
    # The reference pixel (CRPIX - 1) matches the Sun center recorded in X0_MP/Y0_MP.
    return make_aia_map(np.zeros((8, 8)), 193, level=1, x0_mp=3.5, y0_mp=3.5, sat_rot=0.1)


@pytest.fixture
def synthetic_pointing_table(synthetic_map):
    # Two consecutive 3 hour entries; the map's T_OBS falls in the first one.
    t_start = synthetic_map.reference_date + [-1, 2] * u.h
    return QTable(
        [
            t_start,
            t_start + 3 * u.h,
            [4.5, 5.5] * u.pix,
            [2.5, 1.5] * u.pix,
            [0.02, 0.03] * u.deg,
            [0.6, 0.61] * u.arcsec / u.pix,
        ],
        names=("T_START", "T_STOP", "A_193_X0", "A_193_Y0", "A_193_INSTROT", "A_193_IMSCALE"),
    )


def test_update_pointing(synthetic_map, synthetic_pointing_table) -> None:
    updated = update_pointing(synthetic_map, pointing_table=synthetic_pointing_table)
    # CRPIX moves with the Sun center; CROTA2 is INSTROT + SAT_ROT.
    assert updated.meta["crpix1"] == synthetic_map.meta["crpix1"] + 1
    assert updated.meta["crpix2"] == synthetic_map.meta["crpix2"] - 1
    assert updated.meta["x0_mp"] == 4.5
    assert updated.meta["y0_mp"] == 2.5
    assert_quantity_allclose(updated.scale, [0.6, 0.6] * u.arcsec / u.pix)
    assert updated.meta["crota2"] == pytest.approx(0.12)
    np.testing.assert_array_equal(updated.data, synthetic_map.data)
    assert history(updated).endswith(": update_pointing(pointing_table=<supplied>)")


@pytest.mark.parametrize(
    ("t_delta_factor", "expected_entry"),
    [
        # T_OBS = T_START[i] chooses the i-th entry
        (0, 0),
        # T_OBS = T_START[i] + epsilon chooses the i-th entry
        (0.001, 0),
        # T_OBS = (T_START[i] + T_STOP[i])/2 + epsilon chooses the i-th entry
        (0.501, 0),
        # T_OBS = T_STOP[i] chooses the i+1-th entry
        (1, 1),
        # T_OBS = T_STOP[i] + epsilon chooses the i+1-th entry
        (1.001, 1),
    ],
)
def test_update_pointing_accuracy(synthetic_map, synthetic_pointing_table, t_delta_factor, expected_entry) -> None:
    t_start = synthetic_pointing_table[0]["T_START"]
    t_delta = synthetic_pointing_table[0]["T_STOP"] - t_start
    synthetic_map.meta["t_obs"] = (t_start + t_delta * t_delta_factor).isot
    updated = update_pointing(synthetic_map, pointing_table=synthetic_pointing_table)
    assert updated.reference_pixel.x == synthetic_pointing_table[expected_entry]["A_193_X0"]
    assert updated.reference_pixel.y == synthetic_pointing_table[expected_entry]["A_193_Y0"]


def test_update_pointing_missing_value(synthetic_map, synthetic_pointing_table) -> None:
    synthetic_pointing_table["A_193_X0"][0] = np.nan * u.pix
    with pytest.warns(AIApyUserWarning, match="Missing value in pointing table"):
        updated = update_pointing(synthetic_map, pointing_table=synthetic_pointing_table)
    # Only the keys derived from the missing value are left unchanged.
    assert updated.meta["crpix1"] == synthetic_map.meta["crpix1"]
    assert updated.meta["x0_mp"] == synthetic_map.meta["x0_mp"]
    assert updated.meta["crpix2"] == synthetic_map.meta["crpix2"] - 1
    assert history(updated).endswith(", not updated: crpix1, x0_mp")


def test_update_pointing_missing_mp_keys(synthetic_map, synthetic_pointing_table) -> None:
    del synthetic_map.meta["x0_mp"]
    with pytest.warns(AIApyUserWarning, match="x0_mp and/or y0_mp keywords are missing."):
        updated = update_pointing(synthetic_map, pointing_table=synthetic_pointing_table)
    assert updated.reference_pixel.x == synthetic_map.reference_pixel.x
    assert updated.reference_pixel.y == synthetic_map.reference_pixel.y
    assert history(updated).endswith(", not updated: crpix1, crpix2")


def test_update_pointing_no_entry_raises_exception(synthetic_map, synthetic_pointing_table) -> None:
    synthetic_map.meta["t_obs"] = (synthetic_map.reference_date - 30 * u.year).isot
    with pytest.raises(IndexError, match="No valid entries for"):
        update_pointing(synthetic_map, pointing_table=synthetic_pointing_table)


def test_update_pointing_fetches_newer_table(synthetic_map, synthetic_pointing_table, monkeypatch, tmp_path) -> None:
    table_file = tmp_path / "aia_pointing_table.csv"
    downloads = []

    def publish(shift):
        table = synthetic_pointing_table.copy()
        table["T_START"] = (table["T_START"] + shift).isot
        table["T_STOP"] = (table["T_STOP"] + shift).isot
        table.write(table_file, format="ascii.csv", overwrite=True)

    def download():
        downloads.append(table_file)
        return table_file

    monkeypatch.setattr(utils, "_download_pointing_table", download)
    monkeypatch.setattr(utils, "_POINTING_TABLE_CACHE", {})
    # The published table ends a day before the image, and a newer one is not looked for again at once
    publish(-1 * u.day)
    for _ in range(2):
        with pytest.raises(IndexError, match=r'get_pointing_table\("jsoc"'):
            update_pointing(synthetic_map)
    assert len(downloads) == 1
    # Once the interval has passed, the copy kept for the session is replaced by the table published since
    publish(0 * u.day)
    monkeypatch.setattr(utils, "_POINTING_TABLE_CHECK_INTERVAL", 0)
    updated = update_pointing(synthetic_map)
    assert updated.reference_pixel.x == synthetic_pointing_table[0]["A_193_X0"]
    assert len(downloads) == 2


def test_update_pointing_keeps_table_when_check_fails(synthetic_map, synthetic_pointing_table, monkeypatch) -> None:
    def offline():
        msg = "offline"
        raise OSError(msg)

    monkeypatch.setattr(utils, "_download_pointing_table", offline)
    monkeypatch.setattr(utils, "_POINTING_TABLE_CACHE", {"table": synthetic_pointing_table, "checked": -np.inf})
    t_obs = synthetic_map.reference_date.isot
    # An image later than the table held for the session looks for a newer one
    synthetic_map.meta["t_obs"] = (synthetic_map.reference_date + 1 * u.day).isot
    with pytest.raises(OSError, match="offline"):
        update_pointing(synthetic_map)
    synthetic_map.meta["t_obs"] = t_obs
    updated = update_pointing(synthetic_map)
    assert updated.reference_pixel.x == synthetic_pointing_table[0]["A_193_X0"]


def test_update_pointing_offline_warning_names_caller(
    synthetic_map, synthetic_pointing_table, monkeypatch, tmp_path
) -> None:
    table = synthetic_pointing_table.copy()
    table["T_START"], table["T_STOP"] = table["T_START"].isot, table["T_STOP"].isot
    table.write(tmp_path / "aia_pointing_table.csv", format="ascii.csv")

    def offline(request, timeout):  # NOQA: ARG001
        msg = "offline"
        raise TimeoutError(msg)

    monkeypatch.setattr(urllib.request, "urlopen", offline)
    # A partial adds no frame between the caller and the warning
    monkeypatch.setattr(utils, "_download_pointing_table", functools.partial(utils._download_pointing_table, tmp_path))
    monkeypatch.setattr(utils, "_POINTING_TABLE_CACHE", {})
    with pytest.warns(AIApyUserWarning, match="Could not check for a newer pointing table") as record:
        update_pointing(synthetic_map)
    assert record[0].filename == __file__


def test_update_pointing_resampled_warning(synthetic_map, synthetic_pointing_table) -> None:
    resampled = synthetic_map.resample((4, 4) * u.pixel)
    with pytest.warns(AIApyUserWarning, match="Input map has plate scale"):
        update_pointing(resampled, pointing_table=synthetic_pointing_table)


@pytest.mark.remote_data
def test_fix_pointing(aia_193_level1_map, pointing_table) -> None:
    # Smoke test to make sure expected keys are being updated
    keys = ["crpix1", "crpix2", "cdelt1", "cdelt2", "crota2", "x0_mp", "y0_mp"]
    # NOTE: This modification forces CROTA2 and CDELT{1,2} to be updated. Otherwise,
    # these keys are not modified since the existing metadata and the pointing table
    # for this time are the same.
    new_pointing_table = pointing_table.copy()
    new_pointing_table["A_193_INSTROT"] = 0 * u.degree
    new_pointing_table["A_193_IMSCALE"] = 1.2 * u.arcsec / u.pixel
    aia_map_updated = update_pointing(aia_193_level1_map, pointing_table=new_pointing_table)
    for k in keys:
        assert k in aia_map_updated.meta.modified_items


@pytest.mark.remote_data
def test_update_pointing_submap(aia_193_level1_map, pointing_table) -> None:
    # Tests that submapping and update pointing are commutative
    # NOTE: Purposefully cropping in pixel space as cropping in world space
    # can lead to differences of 1 pixel due to the differing world-to-pixel
    # conversions because of the change in reference pixel.
    blc = (500, 1000) * u.pixel
    trc = (1000, 1200) * u.pixel
    m_submap_pointing_update = update_pointing(
        aia_193_level1_map.submap(blc, top_right=trc), pointing_table=pointing_table
    )
    m_pointing_update_submap = update_pointing(aia_193_level1_map, pointing_table=pointing_table).submap(
        blc, top_right=trc
    )
    assert_quantity_allclose(
        u.Quantity(m_submap_pointing_update.reference_pixel),
        u.Quantity(m_pointing_update_submap.reference_pixel),
        rtol=1e-10,
    )


def test_update_effective_area(aia_171_test_map) -> None:
    correction_table = get_correction_table(get_test_filepath("aia_V8_20171210_050627_response_table.txt"))
    updated = update_effective_area(aia_171_test_map, correction_table=correction_table, calibration_version=8)
    d = estimate_degradation(
        aia_171_test_map.wavelength, aia_171_test_map.date, correction_table=correction_table, calibration_version=8
    )
    # 3.46641 cm2 is the 171 Å effective area at the first epoch of the version 8 table
    assert updated.meta["eff_area"] == pytest.approx(3.46641 * d[0].value)
    assert updated.meta["eff_ar_v"] == 8
    assert history(updated).endswith(": update_effective_area(correction_table=<supplied>, calibration_version=8)")
    np.testing.assert_array_equal(updated.data, aia_171_test_map.data)
    # The input is level 1, written with version 3
    assert aia_171_test_map.meta["eff_area"] == 2.419
    assert aia_171_test_map.meta["eff_ar_v"] == 3
    # correct_degradation rescales the image to the first epoch, and its header says so
    corrected = correct_degradation(updated, correction_table=correction_table, calibration_version=8)
    assert corrected.meta["eff_area"] == 3.46641
    assert corrected.meta["eff_ar_v"] == 8
    assert updated.meta["eff_area"] != 3.46641


@pytest.mark.parametrize("operation", [correct_degradation, update_effective_area])
def test_map_calibration_selects_epochs_once(aia_171_test_map, monkeypatch, operation) -> None:
    table = get_correction_table(get_test_filepath("aia_V8_20171210_050627_response_table.txt"))
    select = Mock(wraps=_select_epoch_from_correction_table)
    monkeypatch.setattr("aiapy.calibrate.prep._select_epoch_from_correction_table", select)
    monkeypatch.setattr("aiapy.calibrate.meta._select_epoch_from_correction_table", select)
    operation(aia_171_test_map, correction_table=table, calibration_version=8)
    select.assert_called_once()


def test_effective_area_without_correction_table(aia_171_test_map, monkeypatch) -> None:
    # With no table given, each function downloads one; the version 8 file stands in for the download
    correction_table = get_correction_table(get_test_filepath("aia_V8_20171210_050627_response_table.txt"))
    monkeypatch.setattr("aiapy.calibrate.meta.get_correction_table", lambda: correction_table)
    monkeypatch.setattr("aiapy.calibrate.prep.get_correction_table", lambda: correction_table)
    d = estimate_degradation(
        aia_171_test_map.wavelength, aia_171_test_map.date, correction_table=correction_table, calibration_version=8
    )
    updated = update_effective_area(aia_171_test_map, calibration_version=8)
    corrected = correct_degradation(aia_171_test_map, calibration_version=8)
    assert updated.meta["eff_area"] == pytest.approx(3.46641 * d[0].value)
    assert corrected.meta["eff_area"] == 3.46641
    assert updated.meta["eff_ar_v"] == corrected.meta["eff_ar_v"] == 8
    # A table that was downloaded is not recorded as supplied
    assert history(updated).endswith(": update_effective_area(calibration_version=8)")
    assert history(corrected).endswith(
        f": correct_degradation(calibration_version=8), divided by {d.to_value().item()!r}"
    )


def test_effective_area_without_wave_str(aia_171_test_map) -> None:
    # A header without WAVE_STR, as a synthetic one has, is taken as the thin filter
    correction_table = get_correction_table(get_test_filepath("aia_V8_20171210_050627_response_table.txt"))
    del aia_171_test_map.meta["wave_str"]
    updated = update_effective_area(aia_171_test_map, correction_table=correction_table, calibration_version=8)
    corrected = correct_degradation(aia_171_test_map, correction_table=correction_table, calibration_version=8)
    assert updated.meta["eff_ar_v"] == corrected.meta["eff_ar_v"] == 8
    assert corrected.meta["eff_area"] == 3.46641


def test_effective_area_thick_filter(aia_171_test_map) -> None:
    # Only the rows of the thin filter are read from the correction table
    correction_table = get_correction_table(get_test_filepath("aia_V8_20171210_050627_response_table.txt"))
    aia_171_test_map.meta["wave_str"] = "171_THICK"
    with pytest.raises(ValueError, match=r"thick focal-plane filter \(171_THICK\)"):
        update_effective_area(aia_171_test_map, correction_table=correction_table, calibration_version=8)
    corrected = correct_degradation(aia_171_test_map, correction_table=correction_table, calibration_version=8)
    assert corrected.meta["eff_area"] == aia_171_test_map.meta["eff_area"]
    assert corrected.meta["eff_ar_v"] == aia_171_test_map.meta["eff_ar_v"]
    # The degradation is that of the thin filter
    d = estimate_degradation(
        aia_171_test_map.wavelength, aia_171_test_map.date, correction_table=correction_table, calibration_version=8
    )
    np.testing.assert_allclose(corrected.data, aia_171_test_map.data / d[0].value)


@pytest.mark.remote_data
def test_update_effective_area_reproduces_header(aia_193_level1_map, jsoc_correction_table) -> None:
    # With the version the file was written with, the result is the header's own value (kept to 3 decimals)
    version = int(aia_193_level1_map.meta["eff_ar_v"])
    updated = update_effective_area(
        aia_193_level1_map, correction_table=jsoc_correction_table, calibration_version=version
    )
    assert updated.meta["eff_area"] == pytest.approx(aia_193_level1_map.meta["eff_area"], abs=5e-4)
    assert updated.meta["eff_ar_v"] == aia_193_level1_map.meta["eff_ar_v"]
