import sys
import shutil
import subprocess
from pathlib import Path

import pytest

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
