import urllib.request
from threading import Barrier
from unittest.mock import Mock
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

import astropy.units as u
from astropy.io import fits

from sunpy.data.data_manager.cache import Cache
from sunpy.data.data_manager.manager import DataManager
from sunpy.data.data_manager.storage import InMemStorage
from sunpy.util.util import hash_file

from aiapy.psf import calculate_psf
from aiapy.psf.psf import _HOFMEISTER_PSF_SHA256, _HOFMEISTER_PSF_URL
from aiapy.utils.utils import detector_dimensions


def test_psf(psf) -> None:
    # We always return a numpy array, even if JAX is used as a backend
    assert isinstance(psf, np.ndarray)
    np.testing.assert_equal(psf.shape, detector_dimensions().value)
    # Normalized, non-negative and centered on the detector
    np.testing.assert_allclose(psf.sum(), 1, rtol=1e-10)
    assert psf.min() >= 0
    assert np.unravel_index(psf.argmax(), psf.shape) == (2048, 2048)


def test_psf_hofmeister2025_concurrent_first_load(monkeypatch, tmp_path) -> None:
    # Exercise the data manager with a small FITS file in place of the 537 MB download.
    data = np.arange(16.0).reshape(4, 4)
    path = tmp_path / "psf.fits"
    fits.writeto(path, data)
    monkeypatch.setitem(_HOFMEISTER_PSF_SHA256, 94, hash_file(path))
    cache = Cache(None, InMemStorage(), tmp_path)
    download = Mock(side_effect=lambda urls, _: (path, hash_file(path), urls[0]))
    monkeypatch.setattr(cache, "_download_and_hash", download)
    monkeypatch.setattr("aiapy.psf.psf.manager", DataManager(cache))
    ready = Barrier(2, timeout=10)

    def load(channel):
        ready.wait()
        return calculate_psf(channel, model="hofmeister2025")

    with ThreadPoolExecutor(max_workers=2) as pool:
        for psf in pool.map(load, [94 * u.angstrom, 9.4 * u.nm]):
            np.testing.assert_array_equal(psf, data)
            # FITS is big-endian, which JAX does not take
            assert psf.dtype.isnative
    download.assert_called_once()


@pytest.mark.remote_data
@pytest.mark.parametrize("channel", _HOFMEISTER_PSF_SHA256)
def test_psf_hofmeister2025_address(channel) -> None:
    # A file is 537 MB, so only its address and its size are checked: 8192 by 8192 doubles and a header
    url = _HOFMEISTER_PSF_URL.format(channel=channel)
    request = urllib.request.Request(url, method="HEAD")  # NOQA: S310 (fixed https URL)
    with urllib.request.urlopen(request, timeout=30) as response:  # NOQA: S310 (fixed https URL)
        assert int(response.headers["Content-Length"]) == 536_875_200


@pytest.mark.parametrize("orders", [[], [0]])
def test_psf_requires_nonzero_order(orders) -> None:
    with pytest.raises(ValueError, match="at least one nonzero diffraction order"):
        calculate_psf(171 * u.angstrom, diffraction_orders=orders)


def test_psf_invalid_model() -> None:
    with pytest.raises(ValueError, match='model must be "grigis2012" or "hofmeister2025"'):
        calculate_psf(94 * u.angstrom, model="poduval2013")
