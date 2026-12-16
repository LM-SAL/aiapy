import sys
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from astropy.io import fits

TOOLS = Path(__file__).parents[1]


@pytest.mark.parametrize("script", ["make_emissivity.py", "make_chianti_emissivity.py"])
def test_refuse_existing_output(script, tmp_path) -> None:
    output = tmp_path / "existing.fits"
    output.write_bytes(b"keep")
    result = subprocess.run(
        [sys.executable, TOOLS / script, tmp_path, "--output", output],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 2
    assert "already exists" in result.stderr
    assert output.read_bytes() == b"keep"


def test_partial_run_requires_separate_output(tmp_path) -> None:
    # Isolate the default output even when the checkout already has a full spectrum.
    (tmp_path / "tools").mkdir()
    script = shutil.copy(TOOLS / "make_chianti_emissivity.py", tmp_path / "tools")
    result = subprocess.run(
        [sys.executable, script, tmp_path / "ions", "--ions", "He 2"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 2
    assert "partial file" in result.stderr
    assert not (tmp_path / "build" / "aia_chianti11_emissivity.fits").exists()


def test_na_ix_with_local_database(tmp_path) -> None:
    fiasco = pytest.importorskip("fiasco")
    database = Path(fiasco.defaults["hdf5_dbase_root"])
    if not database.is_file():
        pytest.skip("Requires a local CHIANTI database")
    # Fiasco 0.9 overflows in Na IX at log T = 4.0 to 4.25 on CHIANTI 11.0.2.
    output = tmp_path / "na9.fits"
    subprocess.run(
        [
            sys.executable, "-W", "error", TOOLS / "make_chianti_emissivity.py", tmp_path / "ions",
            "--workers", "1", "--database", database, "--ions", "Na 9", "--output", output,
        ],
        check=True,
    )
    with fits.open(output) as hdul:
        assert hdul[0].header["NIONS"] == 1
        assert hdul[0].header["NLINES"] > 0
        assert np.isfinite(hdul["EMISSIVITY"].data).all()
        assert (hdul["EMISSIVITY"].data > 0).any()
