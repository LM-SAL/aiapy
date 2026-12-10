import numpy as np
import pytest
from sunkit_instruments.response import SourceSpectra

import astropy.time
import astropy.units as u
from astropy.tests.helper import assert_quantity_allclose

from aiapy.calibrate.utils import get_correction_table
from aiapy.response import Channel, get_source_spectra, get_temperature_response
from aiapy.tests.data import get_test_filepath
from aiapy.utils import AIApyUserWarning

pytestmark = pytest.mark.remote_data

OBSTIME = astropy.time.Time("2015-01-01T00:00:00", scale="utc")


@pytest.fixture(scope="module")
def spectra():
    return get_source_spectra()


@pytest.fixture(scope="module")
def spectra_chianti11():
    return get_source_spectra("chianti11")


def test_source_spectra(spectra) -> None:
    assert spectra.meta["source"] == "aia_V9_fullemiss.genx"
    assert spectra.meta["chianti_version"] == "9.0.1"
    assert_quantity_allclose(spectra.density * spectra.temperature, spectra.meta["pressure"])


@pytest.mark.parametrize(
    ("channel", "corrected", "expected"),
    # SSW aia_get_response(/temperature,/dn) at log T = 5.6, 6.0, 6.4 and 7.0 with evenorm=0,
    # or corrected with /evenorm,/chiantifix,timedepend_date='2015-01-01T00:00:00'
    [
        (94, False, [2.38798598e-28, 1.62852642e-27, 3.79002406e-28, 2.03470708e-27]),
        (335, False, [2.36254330e-27, 3.63886561e-27, 4.91369007e-27, 4.63133491e-28]),
        (94, True, [1.86155718e-28, 1.69469000e-27, 2.98143060e-28, 1.34597032e-27]),
        (335, True, [9.82866390e-28, 1.51384261e-27, 2.04419570e-27, 1.92673017e-28]),
    ],
)
def test_temperature_response(spectra, channel, corrected, expected) -> None:
    channel = Channel(channel * u.angstrom, include_eve_correction=corrected)
    obstime = OBSTIME if corrected else None
    temperature, response = get_temperature_response(channel, spectra, obstime, chiantifix=corrected)
    index = [32, 40, 48, 60]
    assert_quantity_allclose(temperature[index], 10 ** np.array([5.6, 6.0, 6.4, 7.0]) * u.K)
    # SolarSoft rounds hc to 12398 eV Å and integrates on a different wavelength grid.
    assert_quantity_allclose(response[index], expected * u.Unit("cm5 DN / (pix s)"), rtol=2e-4)


def test_chiantifix_requires_eve(spectra) -> None:
    with pytest.raises(ValueError, match="include_eve_correction=True"):
        get_temperature_response(Channel(94 * u.angstrom), spectra, chiantifix=True)


def test_chiantifix_requires_thin_filter(spectra) -> None:
    channel = Channel(94 * u.angstrom, include_eve_correction=True, focal_plane_filter="thick")
    with pytest.raises(ValueError, match="thin"):
        get_temperature_response(channel, spectra, chiantifix=True)


@pytest.mark.parametrize(
    ("channel", "index", "expected", "rtol"),
    # sdo.aia.temperature_response's aia_chianti11_temperature_response.ecsv (sun-data/solar-dynamics-observatory#28,
    # the same plasma, fiasco 0.8.2 and CHIANTI 11.0.2), raw, at log T 6.0, 6.4 and 7.0. Two known differences:
    # sdo boosts only one member of the He II doublet (see get_source_spectra); He II reaches 335 Å through the
    # short-wavelength wing of its filter and 94 Å through the 304 Å crosstalk, worth 1.8e-3 of 335 Å at log T 6.0,
    # 3.9e-4 at 6.4 and 7.9e-4 at 7.0 (and 1.1e-4 of 94 Å at 5.6), so 335 Å is compared at 6.4 and 7.0 only. And sdo
    # computed the continua on a grid starting at 25 Å, where CHIANTI's free-bound routine (and fiasco's port of it)
    # leaves out recombination onto the excited levels of the H-like and He-like ions (mostly O VIII, O VII and
    # N VII here), worth 2.4e-3 of 94 Å at log T 6.4 and under 1e-4 elsewhere. The rest is the fold, about 4e-5.
    [
        (94, [40, 60], [1.60677102e-27, 1.91762518e-27], 2e-4),
        (94, [48], [1.34141879e-28], 3e-3),
        (335, [48, 60], [4.95033912e-27, 4.59150350e-28], 1.5e-3),
    ],
)
def test_temperature_response_chianti11(spectra_chianti11, channel, index, expected, rtol) -> None:
    assert spectra_chianti11.meta["chianti_version"] == "11.0.2"
    assert "chiantifix" not in spectra_chianti11.meta
    temperature, response = get_temperature_response(Channel(channel * u.angstrom), spectra_chianti11)
    assert_quantity_allclose(np.log10(temperature[[40, 48, 60]].to_value(u.K)), [6.0, 6.4, 7.0])
    assert_quantity_allclose(response[index], expected * u.Unit("cm5 DN / (pix s)"), rtol=rtol)


def test_chiantifix_requires_ssw_spectra(spectra_chianti11) -> None:
    channel = Channel(94 * u.angstrom, include_eve_correction=True)
    with pytest.raises(ValueError, match="get_source_spectra"):
        get_temperature_response(channel, spectra_chianti11, chiantifix=True)


def test_get_source_spectra_unknown_source() -> None:
    with pytest.raises(ValueError, match="must be one of 'solarsoft', 'chianti11', not 'chianti10'"):
        get_source_spectra("chianti10")


def test_temperature_response_rejects(spectra) -> None:
    # A channel beyond the spectra would give a response of zero
    with pytest.raises(ValueError, match="leaves out the 1600 Å channel"):
        get_temperature_response(Channel(1600 * u.angstrom), spectra)
    with pytest.raises(TypeError, match="not Quantity"):
        get_temperature_response(94 * u.angstrom, spectra)


@pytest.mark.parametrize(("lower", "upper"), [(192, 901), (1, 194)])
def test_partial_wavelength_coverage(spectra, lower, upper) -> None:
    channel = Channel(193 * u.angstrom)
    wave = spectra.wavelength
    keep = (wave >= lower * u.angstrom) & (wave <= upper * u.angstrom)
    partial = SourceSpectra(spectra.temperature, wave[keep], spectra.data[:, keep])
    with pytest.warns(AIApyUserWarning, match="part of the 193 Å"):
        _, response = get_temperature_response(channel, partial)
    assert_quantity_allclose(response, partial.temperature_response(channel))


def test_zero_response_outside_spectra(spectra) -> None:
    channel = Channel(193 * u.angstrom)
    # The 193 Å channel has zero response below 40 Å.
    keep = spectra.wavelength >= 40 * u.angstrom
    trimmed = SourceSpectra(spectra.temperature, spectra.wavelength[keep], spectra.data[:, keep])
    _, response = get_temperature_response(channel, trimmed)
    assert_quantity_allclose(response, spectra.temperature_response(channel))


def test_temperature_response_keeps_eve_setting(spectra, monkeypatch) -> None:
    channel = Channel(94 * u.angstrom, include_eve_correction=True)
    _, expected = get_temperature_response(channel, spectra, chiantifix=True)
    integrate = spectra.temperature_response

    def change_eve(base):
        channel.include_eve_correction = False
        return integrate(base)

    monkeypatch.setattr(spectra, "temperature_response", change_eve)
    _, response = get_temperature_response(channel, spectra, chiantifix=True)
    assert_quantity_allclose(response, expected)
    assert not channel.include_eve_correction


def test_temperature_response_obstime_array(spectra) -> None:
    channel = Channel(94 * u.angstrom)
    obstime = astropy.time.Time(["2015-01-01T00:00:00", "2020-01-01T00:00:00"], scale="utc")
    _, response = get_temperature_response(channel, spectra, obstime)
    assert response.shape == (2, *spectra.temperature.shape)
    for row, t in zip(response, obstime, strict=True):
        assert_quantity_allclose(row, get_temperature_response(channel, spectra, t)[1], rtol=1e-12)
    # Times of any shape
    assert_quantity_allclose(get_temperature_response(channel, spectra, obstime.reshape(2, 1))[1][:, 0], response)


@pytest.mark.parametrize("chiantifix", [False, True])
def test_temperature_response_across_epochs(spectra, chiantifix) -> None:
    table = get_correction_table(get_test_filepath("aia_V8_20171210_050627_response_table.txt"))
    table = table[table["WAVE_STR"] == "94_THIN"][:2]
    table["EFF_WVLN"] = [93, 95] * u.angstrom
    channel = Channel(94 * u.angstrom, include_eve_correction=True, correction_table=table, calibration_version=8)
    times = table["T_START"]
    expected = u.Quantity([spectra.temperature_response(channel, obstime=t) for t in times])
    if chiantifix:
        # At the start of each epoch the degradation is just the effective area ratio.
        degradation = table["EFF_AREA"] / table["EFF_AREA"][0]
        expected += degradation[:, np.newaxis] * spectra.meta["chiantifix"]["94"]
    _, response = get_temperature_response(channel, spectra, times, chiantifix=chiantifix)
    assert_quantity_allclose(response, expected)
    assert_quantity_allclose(
        get_temperature_response(channel, spectra, times[1], chiantifix=chiantifix)[1], expected[1]
    )
    assert channel.include_eve_correction
