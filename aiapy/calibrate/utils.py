"""
Utilities for computing intensity corrections.
"""

import os
import time
import pathlib
import warnings
import http.client
import urllib.error
import urllib.request
from threading import Lock
from urllib.parse import urljoin

import numpy as np
from erfa.core import ErfaWarning

import astropy.io.ascii
import astropy.units as u
from astropy.io import ascii as astropy_ascii
from astropy.table import QTable
from astropy.time import Time

from sunpy import log
from sunpy.time import TimeRange, parse_time

from aiapy import _SSW_MIRRORS
from aiapy.data._manager import _download_dir, manager
from aiapy.utils.decorators import FUV_CHANNELS, validate_channel
from aiapy.utils.exceptions import AIApyUserWarning
from aiapy.utils.net import _get_data_from_jsoc

__all__ = [
    "LATEST_CORRECTION_VERSION",
    "get_correction_table",
    "get_error_table",
    "get_light_leak_table",
    "get_pointing_table",
]

# URLs and SHA-256 hashes for each version of the error tables
_URL_HASH_ERROR_TABLE = {
    3: (
        [urljoin(mirror, "sdo/aia/response/aia_V3_error_table.txt") for mirror in _SSW_MIRRORS],
        "66ff034923bb0fd1ad20e8f30c7d909e1a80745063957dd6010f81331acaf894",
    )
}
_POINTING_TABLE_URL = (
    "https://raw.githubusercontent.com/LM-SAL/backup-files/refs/heads/aia/generated/aia_pointing_table.csv"
)
_POINTING_TABLE_CACHE = {}
_POINTING_TABLE_LOCK = Lock()
# Seconds between two looks for a newer table; the table is republished once a day
_POINTING_TABLE_CHECK_INTERVAL = 600
LATEST_CORRECTION_VERSION = 10
_URL_HASH_CORRECTION_TABLE = {
    LATEST_CORRECTION_VERSION: (
        [urljoin(mirror, "sdo/aia/response/aia_V10_20201119_190000_response_table.txt") for mirror in _SSW_MIRRORS],
        "0a3f2db39d05c44185f6fdeec928089fb55d1ce1e0a805145050c6356cbc6e98",
    )
}
_URL_HASH_CORRECTION_TABLE["latest"] = _URL_HASH_CORRECTION_TABLE[LATEST_CORRECTION_VERSION]
_URL_HASH_ERROR_TABLE["latest"] = _URL_HASH_ERROR_TABLE[3]
# Each version of the leak table: LMSAL's copy, then the release of the paper that measures the leak
_URL_HASH_LIGHT_LEAK_TABLE = {
    2: (
        [
            "https://raw.githubusercontent.com/LM-SAL/backup-files/refs/heads/aia/static/aiapy/aia_V2_leak_table.ecsv",
            "https://github.com/roytsmart/aia-94-leak-paper/releases/download/leak-table-v2/aia_V2_leak_table.ecsv",
        ],
        "36a70188f5b4a5dda6fa067e770571c64ee44b52f11ba503a96a5ad42cf486d0",
    ),
}


@manager.require("correction_table_latest", *_URL_HASH_CORRECTION_TABLE["latest"])
def _fetch_correction_table_latest():
    return manager.get("correction_table_latest")


@manager.require("error_table_latest", *_URL_HASH_ERROR_TABLE["latest"])
def _fetch_error_table_latest():
    return manager.get("error_table_latest")


def _fetch_light_leak_table(version):
    @manager.require("light_leak_table", *_URL_HASH_LIGHT_LEAK_TABLE[version])
    def fetch():
        return manager.get("light_leak_table")

    return fetch()


def get_correction_table(source="SSW") -> QTable:
    """
    Return table of degradation correction factors.

    This function returns a table of parameters for estimating the
    time-dependent degradation of the instrument. By default, this table
    is fetched from SSW. It can also be queried from the ``aia.response`` series in
    `JSOC <http://jsoc.stanford.edu/>`__ or read from a file. These files are
    typically included in the SDO tree of an SSW installation in
    ``$SSW/sdo/aia/response/`` with filenames like ``aia_V*_response_table.txt``.

    Parameters
    ----------
    source : pathlib.Path, str
        ``"SSW"`` or ``"JSOC"``, case-insensitive, to fetch the most recent version from there, or the path of a file.

    Returns
    -------
    `~astropy.table.QTable`
        Table of degradation correction factors.

    See Also
    --------
    aiapy.calibrate.estimate_degradation
    """
    if isinstance(source, str) and source.lower() == "ssw":
        table = QTable(astropy.io.ascii.read(_fetch_correction_table_latest()))
    elif isinstance(source, str) and source.lower() == "jsoc":
        # NOTE: the [!1=1!] disables the drms PrimeKey logic and enables
        # the query to find records that are ordinarily considered
        # identical because the PrimeKeys for this series are WAVE_STR
        # and T_START. Without the !1=1! the query only returns the
        # latest record for each unique combination of those keywords.
        table = QTable.from_pandas(_get_data_from_jsoc(query="aia.response[][!1=1!]", key="**ALL**"))
    elif isinstance(source, pathlib.Path | str):
        table = QTable(astropy.io.ascii.read(source))
    else:
        msg = f"source must be a file path, 'JSOC' or 'SSW', not {source}"
        raise ValueError(msg)
    selected_cols = [
        "DATE",
        "VER_NUM",
        "WAVE_STR",
        "WAVELNTH",
        "T_START",
        "T_STOP",
        "EFFA_P1",
        "EFFA_P2",
        "EFFA_P3",
        "EFF_AREA",
        "EFF_WVLN",
    ]
    table = table[selected_cols]
    table["T_START"] = parse_time(table["T_START"])
    # NOTE: The warning from erfa here is due to the fact that dates in
    # this table include at least one date from 2030 and converting this
    # date to UTC is ambiguous as the UTC conversion is not well defined
    # at this date.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=ErfaWarning)
        table["T_STOP"] = parse_time(table["T_STOP"])
    table["WAVELNTH"].unit = "Angstrom"
    table["EFF_WVLN"].unit = "Angstrom"
    table["EFF_AREA"].unit = "cm2"
    return table


@u.quantity_input
@validate_channel("channel")
def _select_epoch_from_correction_table(
    channel: u.angstrom, obstime, correction_table, calibration_version=LATEST_CORRECTION_VERSION
):
    """
    Return the first calibration epoch followed by one row per observation time.

    Parameters
    ----------
    channel : `~astropy.units.Quantity`
    obstime : `~astropy.time.Time` or `None`
        Observation times in flattened order. If `None`, use the first epoch.
    correction_table : `~astropy.table.QTable`
    calibration_version : `int`
        The version of the correction table to use.
        Defaults to the latest version defined in this module.
    """
    # Select only this channel
    # NOTE: The WAVE_STR prime keys for the aia.response JSOC series for the
    # non-EUV channels do not have a thick/thin designation
    thin = "_THIN" if channel not in FUV_CHANNELS else ""
    wave = channel.to(u.angstrom).value
    table = correction_table[correction_table["WAVE_STR"] == f"{wave:.0f}{thin}"]
    # 4500 only went to level 3 for calibration.
    if wave == 4500:
        calibration_version = min(calibration_version, 3)
    table = table[table["VER_NUM"] == calibration_version]
    table.sort("DATE", kind="stable")  # Newest records last; ties keep table order
    if len(table) == 0:
        msg = f"Correction table does not contain calibration for {channel:0.0f} and version {calibration_version}."
        raise ValueError(
            msg,
        )
    # The last matching row is the newest record, including for the first epoch.
    first = table["T_START"].min()
    indices = [np.flatnonzero(table["T_START"] == first)[-1]]
    times = (first,) if obstime is None else obstime.ravel()
    for t in times:
        matches = np.flatnonzero((t >= table["T_START"]) & (t < table["T_STOP"]))
        if not matches.size:
            msg = f"No valid calibration epoch for {t}"
            raise ValueError(msg)
        if matches.size > 1:
            log.debug(f"Multiple valid epochs for {t}. Using the most recent one")
        indices.append(matches[-1])
    return QTable(table[indices])


def _download_pointing_table(directory=_download_dir):
    """
    Return the path to an up-to-date copy of the LMSAL pointing table.

    The table is republished on a schedule, so the cached copy is revalidated
    with its ETag instead of a fixed hash: an unchanged table costs one small
    request and only a new table is downloaded. If the check or download fails,
    an existing copy is used with a warning.
    """
    path = pathlib.Path(directory) / "aia_pointing_table.csv"
    etag_path = path.with_suffix(".etag")
    # Gzip cuts the download from ~22 MB to ~5 MB. The body is saved as sent:
    # astropy recognises gzipped content and decompresses it when reading.
    request = urllib.request.Request(_POINTING_TABLE_URL, headers={"Accept-Encoding": "gzip"})
    if path.exists() and etag_path.exists():
        request.add_header("If-None-Match", etag_path.read_text())
    try:
        with urllib.request.urlopen(request, timeout=60) as response:  # NOQA: S310 (fixed https URL)
            # Write then rename so other processes never read a partial file
            path.parent.mkdir(parents=True, exist_ok=True)
            partial = path.with_suffix(f".{os.getpid()}.partial")
            partial.write_bytes(response.read())
            partial.replace(path)
            etag_path.write_text(response.headers.get("ETag", ""))
    # URLError only covers connecting; a dropped connection mid-download raises OSError or HTTPException
    except (OSError, http.client.HTTPException) as e:
        if isinstance(e, urllib.error.HTTPError):
            e.close()  # The error holds the open response
            if e.code == 304:  # Not Modified: the cached copy is current
                return path
        if not path.exists():
            raise
        warnings.warn(
            f"Could not check for a newer pointing table ({e}); using the copy at {path}.",
            AIApyUserWarning,
            stacklevel=4,
        )
    return path


def _get_lmsal_pointing_table(obstime=None):
    """
    Return a copy of the LMSAL pointing table kept for the session.

    A newer table is looked for when ``obstime`` is later than the one held,
    at most once in ``_POINTING_TABLE_CHECK_INTERVAL`` seconds.
    """
    # One caller at a time, as concurrent downloads write to the same partial file
    with _POINTING_TABLE_LOCK:
        table = _POINTING_TABLE_CACHE.get("table")
        if table is None or (
            obstime is not None
            and obstime >= table["T_STOP"].max()
            and time.monotonic() - _POINTING_TABLE_CACHE["checked"] >= _POINTING_TABLE_CHECK_INTERVAL
        ):
            new = _format_pointing_table(QTable(astropy_ascii.read(_download_pointing_table())))
            # The copy on disk can be older than the table held, when another process put it there
            if table is None or new["T_STOP"].max() >= table["T_STOP"].max():
                table = new
            _POINTING_TABLE_CACHE.update(table=table, checked=time.monotonic())
    # Copy so callers cannot modify the table cached for the session
    return table.copy()


def _format_pointing_table(table):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=ErfaWarning)
        table["T_START"] = parse_time(table["T_START"])
        table["T_STOP"] = parse_time(table["T_STOP"])
    for c in table.colnames:
        if "X0" in c or "Y0" in c:
            table[c].unit = "pixel"
        if "IMSCALE" in c:
            table[c].unit = "arcsecond / pixel"
        if "INSTROT" in c:
            table[c].unit = "degree"
    for c in table.colnames:
        # Remove masking on columns with pointing parameters
        if any(n in c for n in ["X0", "Y0", "IMSCALE", "INSTROT"]) and hasattr(table[c], "mask"):
            table[c] = table[c].filled(np.nan)
    return table


def _get_time(time_range: Time | TimeRange | list | tuple):
    if isinstance(time_range, (Time, list, tuple)):
        start, end = time_range[0], time_range[-1]
    elif isinstance(time_range, TimeRange):
        start, end = time_range.start, time_range.end
    else:
        msg = (
            "time_range must be a Time (with two elements) or TimeRange object, or a tuple of two astropy Time objects"
        )
        raise TypeError(msg)
    return start, end


def get_pointing_table(source="lmsal", time_range=None):
    """
    Retrieve the 3-hourly master pointing table (MPT).

    By default, this is the whole LMSAL copy of the `JSOC <http://jsoc.stanford.edu/>`__ table.
    It is republished daily, so it can lag the JSOC table by about a day.
    It is downloaded once and reused: each session downloads it again only if a newer one has been published.
    With ``source="jsoc"``, the entries in ``time_range`` are queried from JSOC instead.

    Each entry is computed from limb fits of images with ``T_OBS`` in ``[T_START, T_STOP)``,
    an interval that includes ``T_START`` and excludes ``T_STOP``.
    ``T_STOP`` is usually 3 hours after ``T_START``.
    It can be later, e.g. after a calibration or an eclipse, but the fits still use only the first 3 hours.
    The pointing is not stable in the rest of such an interval, so it does not matter which entry is used there.

    Parameters
    ----------
    source : str
        ``"lmsal"`` or ``"jsoc"``, case-insensitive.
    time_range : `~astropy.time.Time`, `~sunpy.time.TimeRange`, tuple, list, optional
        Start and end time of the entries to query; required for, and only used by, ``"jsoc"``.

    Returns
    -------
    `~astropy.table.QTable`

    See Also
    --------
    aiapy.calibrate.update_pointing
    """
    if source.lower() == "jsoc":
        if time_range is None:
            # If you do a query without a time range, JSOC returns a truncated error.
            msg = "time_range must be provided when source is 'jsoc'"
            raise ValueError(msg)
        start, end = _get_time(time_range)
        query = f"aia.master_pointing3h[{start.isot}Z-{end.isot}Z]"
        return _format_pointing_table(QTable.from_pandas(_get_data_from_jsoc(query=query, key="**ALL**")))
    if source.lower() == "lmsal":
        return _get_lmsal_pointing_table()
    msg = f"Invalid source: {source}, must be one of 'jsoc' or 'lmsal'"
    raise ValueError(msg)


def get_error_table(source="SSW") -> QTable:
    """
    Fetches the error table from a SSW mirror or uses a local file if one is
    provided.

    Parameters
    ----------
    source : pathlib.Path, str, optional
        The input is allowed to be "SSW" (the default) which will
        fetch the most recent version from SSW.
        Otherwise, it must be a file path.

    Returns
    -------
    `~astropy.table.QTable`
        Error table.

    Raises
    ------
    TypeError
        If ``error_table`` is not a file path.
    """
    if isinstance(source, str) and source.lower() == "ssw":
        error_table = QTable(astropy.io.ascii.read(_fetch_error_table_latest()))
    elif isinstance(source, pathlib.Path | str):
        error_table = QTable(astropy.io.ascii.read(source))
    else:
        msg = f"source must be a filepath, or 'SSW', not {source}"
        raise TypeError(msg)
    error_table["DATE"] = Time(error_table["DATE"], scale="utc")
    error_table["T_START"] = Time(error_table["T_START"], scale="utc")
    # NOTE: The warning from erfa here is due to the fact that dates in
    # this table include at least one date from 2030 and converting this
    # date to UTC is ambiguous as the UTC conversion is not well defined
    # at this date.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=ErfaWarning)
        error_table["T_STOP"] = Time(error_table["T_STOP"], scale="utc")
    error_table["WAVELNTH"] = u.Quantity(error_table["WAVELNTH"], "Angstrom")
    error_table["DNPERPHT"] = u.Quantity(error_table["DNPERPHT"], "DN photon-1")
    return error_table


def get_light_leak_table(source=None, *, version=None) -> QTable:
    """
    Return the table of the visible light that leaks into the 94 Å channel.

    Each row holds the leak through one focal-plane filter (``WAVE_STR``)
    from ``T_START`` to ``T_STOP``, in the terms `aiapy.calibrate.estimate_light_leak`
    describes.

    Parameters
    ----------
    source : `pathlib.Path`, `str`, optional
        A file holding a leak table, in the ECSV format.
        Defaults to None, which downloads the published table.
    version : `int`, optional
        The version of the published table to download.
        Defaults to None, which is the newest this version of aiapy knows.

    Returns
    -------
    `~astropy.table.QTable`
        Table of the leak.

    Raises
    ------
    ValueError
        If the requested version is unavailable for download.

    See Also
    --------
    aiapy.calibrate.estimate_light_leak
    """
    if source is None:
        if version is None:
            version = max(_URL_HASH_LIGHT_LEAK_TABLE)
        if version not in _URL_HASH_LIGHT_LEAK_TABLE:
            msg = f"Unknown light leak table version {version}. Choose from {sorted(_URL_HASH_LIGHT_LEAK_TABLE)}."
            raise ValueError(msg)
        source = _fetch_light_leak_table(version)
    return QTable.read(source, format="ascii.ecsv")
