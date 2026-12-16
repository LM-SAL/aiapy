import copy

import numpy as np
import pytest

import astropy.units as u
from astropy.coordinates import SkyCoord

import sunpy.map
from sunpy.map.mapbase import PixelPair

from aiapy.calibrate import fetch_spikes, respike
from aiapy.tests.helpers import history, make_aia_map
from aiapy.utils import AIApyUserWarning


@pytest.fixture
def synthetic_map():
    return make_aia_map(np.zeros((8, 8)), 193, level=1, nspikes=2)


# Module scoped so each JSOC query is made once
@pytest.fixture(scope="module")
def respiked_map(aia_193_level1_map):
    return respike(aia_193_level1_map)


@pytest.fixture(scope="module")
def spikes(aia_193_level1_map):
    return fetch_spikes(aia_193_level1_map)


@pytest.mark.remote_data
def test_respike(respiked_map, spikes) -> None:
    coords, values = spikes
    for x, y, v in zip(coords.x.value, coords.y.value, values, strict=True):
        assert v == respiked_map.data[int(y), int(x)]


def test_respike_supplied_spikes(synthetic_map) -> None:
    # WCS pixel positions can be slightly off integers; they must round to the nearest pixel.
    coords = PixelPair(x=[1, 3.0000001] * u.pix, y=[2, 4.9999999] * u.pix)
    respiked = respike(synthetic_map, spikes=(coords, np.array([10.0, 20.0])))
    expected = np.zeros((8, 8))
    expected[2, 1] = 10.0
    expected[5, 3] = 20.0
    np.testing.assert_array_equal(respiked.data, expected)
    np.testing.assert_array_equal(synthetic_map.data, 0)
    assert respiked.meta["lvl_num"] == 0.5
    assert respiked.meta["nspikes"] == 0
    # HISTORY says it, so the COMMENTS keyword of earlier versions is gone
    assert "comments" not in respiked.meta
    assert history(respiked).endswith(": respike(spikes=<supplied>), 2 pixels reinserted")


@pytest.mark.remote_data
def test_fetch_with_prefetched_spikes(aia_193_level1_map, respiked_map, spikes) -> None:
    respiked_map_prefetched = respike(aia_193_level1_map, spikes=spikes)
    np.testing.assert_allclose(respiked_map.data, respiked_map_prefetched.data)


@pytest.mark.remote_data
def test_cutout(respiked_map, aia_193_level1_map) -> None:
    blc = (-500, -500) * u.arcsec
    trc = (500, 500) * u.arcsec
    respiked_map_cutout = respiked_map.submap(
        SkyCoord(*blc, frame=respiked_map.coordinate_frame),
        top_right=SkyCoord(*trc, frame=respiked_map.coordinate_frame),
    )
    cutout_map_respiked = respike(
        aia_193_level1_map.submap(
            SkyCoord(*blc, frame=aia_193_level1_map.coordinate_frame),
            top_right=SkyCoord(*trc, frame=aia_193_level1_map.coordinate_frame),
        ),
    )
    np.testing.assert_allclose(respiked_map_cutout.data, cutout_map_respiked.data)


def test_cutout_edges(monkeypatch) -> None:
    # Spikes in the first row and column of a cutout are reinserted; those one pixel beyond its last row and column are not
    n, x0, y0 = 64, 1000, 2000
    cutout = make_aia_map(
        np.zeros((n, n)),
        193,
        level=1,
        nspikes=1,
        # The reference pixel of a full frame centered on the Sun, moved to a cutout that starts at (x0, y0)
        crpix1=2048.5 - x0,
        crpix2=2048.5 - y0,
        x0_mp=2047.5,
        y0_mp=2047.5,
    )
    edge = np.arange(n)
    x = np.concatenate([np.full(n, x0), x0 + edge, np.full(n, x0 + n), x0 + edge])
    y = np.concatenate([y0 + edge, np.full(n, y0), y0 + edge, np.full(n, y0 + n)])
    spike_file = np.array([y * 4096 + x, np.full(x.size, 7)])
    monkeypatch.setattr("aiapy.calibrate.spikes._get_data_from_jsoc", lambda *_, **__: {"spikes": ["/spikes.fits"]})
    monkeypatch.setattr("aiapy.calibrate.spikes.fits.getdata", lambda _: spike_file)
    expected = np.zeros((n, n))
    expected[:, 0] = 7
    expected[0, :] = 7
    np.testing.assert_array_equal(respike(cutout).data, expected)


def test_fetch_spikes_as_coords(monkeypatch) -> None:
    # A spike at pixel (3, 5) of a cutout that starts at the first pixel of the full frame
    cutout = make_aia_map(
        np.zeros((8, 8)), 193, level=1, nspikes=1, crpix1=2048.5, crpix2=2048.5, x0_mp=2047.5, y0_mp=2047.5
    )
    monkeypatch.setattr("aiapy.calibrate.spikes._get_data_from_jsoc", lambda *_, **__: {"spikes": ["/spikes.fits"]})
    monkeypatch.setattr("aiapy.calibrate.spikes.fits.getdata", lambda _: np.array([[5 * 4096 + 3], [7]]))
    coords, values = fetch_spikes(cutout, as_coords=True)
    assert isinstance(coords, SkyCoord)
    np.testing.assert_allclose(cutout.wcs.world_to_pixel(coords), [[3], [5]], atol=1e-6)
    np.testing.assert_array_equal(values, [7])


@pytest.mark.parametrize(
    ("key", "value", "error", "match"),
    [
        ("lvl_num", 1.5, ValueError, "Can only apply respike procedure to level 1 data"),
        ("nspikes", 0, ValueError, "No spikes were present in the level 0 data."),
        ("instrume", "not AIA", TypeError, "Input must be an AIAMap."),
    ],
)
def test_exceptions(synthetic_map, key, value, error, match) -> None:
    new_meta = copy.deepcopy(synthetic_map.meta)
    new_meta[key] = value
    with pytest.raises(error, match=match):
        respike(sunpy.map.Map(synthetic_map.data, new_meta))


def test_resample_warning(synthetic_map) -> None:
    resampled = synthetic_map.resample((4, 4) * u.pixel)
    spikes = (PixelPair(x=[1] * u.pix, y=[1] * u.pix), np.array([10.0]))
    with pytest.warns(AIApyUserWarning, match="is significantly different from the expected level 1 plate scale"):
        respike(resampled, spikes=spikes)


@pytest.mark.remote_data
def test_fetch_spikes(aia_193_level1_map, spikes) -> None:
    n_spikes = aia_193_level1_map.meta["nspikes"]
    pixels, values = spikes
    assert isinstance(pixels, PixelPair)
    assert all(c.size == n_spikes for c in pixels)
    assert values.size == n_spikes
    coords, values = fetch_spikes(aia_193_level1_map, as_coords=True)
    assert isinstance(coords, SkyCoord)
    assert len(coords) == n_spikes
    assert values.size == n_spikes
