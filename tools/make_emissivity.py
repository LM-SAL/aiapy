"""
Convert SolarSoft V9 emissivities and the empirical correction to FITS.
"""

# Based on tools/aia_temperature_response.py in sun-data/solar-dynamics-observatory.
__author__ = "Roy T. Smart (@roytsmart)"

import hashlib
import argparse
from pathlib import Path

import numpy as np

from astropy.io import fits

from sunpy.io.special import read_genx

OUTPUT = Path(__file__).resolve().parents[1] / "build" / "aia_V9_emissivity.fits"


def _provenance(header: fits.Header, key: str, path: Path, genx: dict[str, dict[str, str]]) -> None:
    with path.open("rb") as f:
        sha256 = hashlib.file_digest(f, "sha256").hexdigest()
    header[f"{key}FILE"] = path.name
    header[f"{key}DATE"] = (genx["HEADER"]["CREATION"], "genx creation date")
    header[f"{key}SHA"] = sha256


def make_emissivity_file(response_dir: Path, save_path: Path) -> None:
    """
    Save the V9 summed emissivity, CHIANTI settings and chiantifix as FITS.

    Parameters
    ----------
    response_dir : Path
        The SolarSoft ``sdo/aia/response`` directory.
    save_path : Path
        Full file path for the output FITS file.
    """
    fullemiss_path = response_dir / "aia_V9_fullemiss.genx"
    fix_path = response_dir / "aia_V9_chiantifix.genx"
    fullemiss = read_genx(fullemiss_path)
    fix = read_genx(fix_path)
    total, general = fullemiss["TOTAL"], fullemiss["GENERAL"]
    # Recover the nominal grid and pressure from SolarSoft's float32 values.
    wavelength = np.round(total["WAVE"].astype(np.float64), 1)
    logte = np.round(total["LOGTE"].astype(np.float64), 2)
    np.testing.assert_allclose(wavelength, total["WAVE"], rtol=0, atol=1e-4)
    np.testing.assert_allclose(logte, total["LOGTE"], rtol=0, atol=1e-5)
    np.testing.assert_array_equal(fix["LOGTE"], total["LOGTE"])

    primary = fits.PrimaryHDU()
    header = primary.header
    header["CHIANTI"] = (general["VERSION"], "CHIANTI version")
    header["ABUNDANC"] = Path(general["ABUNDFILE"]).name
    header["IONEQ"] = Path(general["IONEQ_NAME"]).name
    header["MODEL"] = general["MODEL_NAME"]
    header["PRESSURE"] = (float(f"{general['MODEL_PE']:.7g}"), "[K cm-3]")
    header["PROTONS"] = (general["ADD_PROTONS"], "proton rates added")
    _provenance(header, "EMIS", fullemiss_path, fullemiss)
    _provenance(header, "FIX", fix_path, fix)
    for line in fullemiss["FIXES"]:
        header.add_history(line.strip())
    for line in fullemiss["NOTES"]:
        header.add_comment(line.strip())

    emissivity = fits.CompImageHDU(
        total["EMISSIVITY"].astype(np.float32), name="EMISSIVITY", compression_type="GZIP_2", quantize_level=0.0
    )
    emissivity.header["BUNIT"] = "ph cm3 s-1 sr-1 Angstrom-1"
    wavelength_hdu = fits.BinTableHDU.from_columns(
        [fits.Column(name="wavelength", format="D", unit="Angstrom", array=wavelength)], name="WAVELENGTH"
    )
    temperature_hdu = fits.BinTableHDU.from_columns(
        [fits.Column(name="logte", format="D", array=logte)], name="TEMPERATURE"
    )
    # Keyed like aiapy's Channel.name ("94"), not the genx "A94"
    chiantifix_hdu = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="channel", format="4A", array=[c.removeprefix("A") for c in fix["CHANNELS"]]),
            fits.Column(
                name="chiantifix",
                format=f"{logte.size}D",
                unit="DN cm5 s-1 pix-1",
                array=fix["EMPIRICAL_MINUS_RAW"],
            ),
        ],
        name="CHIANTIFIX",
    )
    save_path.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([primary, emissivity, wavelength_hdu, temperature_hdu, chiantifix_hdu]).writeto(save_path)
    with fits.open(save_path) as hdul:
        np.testing.assert_array_equal(hdul["EMISSIVITY"].data, total["EMISSIVITY"].astype(np.float32))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.strip())
    parser.add_argument("response_dir", type=Path, help="SolarSoft sdo/aia/response directory")
    parser.add_argument("--output", type=Path, default=OUTPUT, help="new FITS file (default: %(default)s)")
    args = parser.parse_args()
    if args.output.exists() or args.output.is_symlink():
        parser.error(f"{args.output} already exists. Choose a new file with --output")
    make_emissivity_file(args.response_dir, args.output)
