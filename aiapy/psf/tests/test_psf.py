import urllib.request

import numpy as np
import pytest

import astropy.units as u
from astropy.io import fits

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


def test_psf_hofmeister2025(monkeypatch, tmp_path) -> None:
    # The published PSF is a file of 537 MB, so a small one stands in for the download
    data = np.arange(16.0).reshape(4, 4)
    fits.writeto(tmp_path / "psf.fits", data)
    monkeypatch.setattr("aiapy.psf.psf._hofmeister_psf_file", lambda _: tmp_path / "psf.fits")
    psf = calculate_psf(94 * u.angstrom, model="hofmeister2025")
    np.testing.assert_array_equal(psf, data)
    # FITS is big-endian, which JAX does not take
    assert psf.dtype.isnative


@pytest.mark.remote_data
@pytest.mark.parametrize("channel", _HOFMEISTER_PSF_SHA256)
def test_psf_hofmeister2025_address(channel) -> None:
    # A file is 537 MB, so only its address and its size are checked: 8192 by 8192 doubles and a header
    url = _HOFMEISTER_PSF_URL.format(channel=channel)
    request = urllib.request.Request(url, method="HEAD")  # NOQA: S310 (fixed https URL)
    with urllib.request.urlopen(request, timeout=30) as response:  # NOQA: S310 (fixed https URL)
        assert int(response.headers["Content-Length"]) == 536_875_200


def test_psf_invalid_model() -> None:
    with pytest.raises(ValueError, match='model must be "grigis2012" or "hofmeister2025"'):
        calculate_psf(94 * u.angstrom, model="poduval2013")
