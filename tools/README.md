# Regenerate AIA emissivity spectra

[Roy T. Smart](https://github.com/roytsmart) wrote the original
[SolarSoft](https://github.com/sun-data/solar-dynamics-observatory/blob/5ca2e093a2820124faf450d39060d613a631cfeb/tools/aia_temperature_response.py)
and [CHIANTI](https://github.com/sun-data/solar-dynamics-observatory/blob/c8a0291f188ea77434a377d740d5f8bd55942c29/tools/aia_temperature_response_chianti.py)
temperature response scripts. The aiapy developers maintain these adaptations
for generating emissivity FITS files.

Run these scripts from the repository root. Both write a new FITS file under
`build/`. Use `--output PATH` to choose another location. An existing file
stops the run.

## SolarSoft V9

With aiapy installed, point the converter at the SolarSoft AIA response directory.

```sh
python tools/make_emissivity.py "$SSW/sdo/aia/response"
```

This reads `aia_V9_fullemiss.genx` and `aia_V9_chiantifix.genx` and writes
`build/aia_V9_emissivity.fits`. It does not need an IDL runtime.

## CHIANTI 11

Install Fiasco, h5py and psutil in the environment used for generation.
The reference calculation uses Fiasco 0.9.0 and the CHIANTI 11.0.2 database
in [Fiasco's HDF5 format](https://fiasco.readthedocs.io/en/stable/how_to_guides.html).
The script uses Fiasco's configured database unless you pass `--database PATH`.

```sh
python tools/make_chianti_emissivity.py build/ions
```

This writes `build/aia_chianti11_emissivity.fits`. Each ion is saved separately
in `build/ions`, so rerunning after an interruption reuses completed ions.
Changes to the script, Fiasco version or database start a new calculation.
Use `--workers` and `--memory` (GB) to limit parallel work.

For a small test, give the partial result a separate name.

```sh
python tools/make_chianti_emissivity.py build/ions --ions "He 2,Fe 9" --output build/sample.fits
```

Run `python -m pytest tools/tests` to check the command-line safeguards.
With a local Fiasco database the tests also generate a spectrum for Na IX.

The CHIANTI model uses Feldman (1992) extended coronal abundances, standard
ionization equilibrium and constant pressure of 10¹⁵ K cm⁻³. It distributes
each line between adjacent wavelength bins and boosts both He II 304 Å lines
by 20. The SolarSoft empirical 94 Å correction applies only to the V9 file.

## Publishing

The scripts only generate local files. Compare the full temperature,
wavelength and emissivity arrays with the [published spectra](https://github.com/LM-SAL/backup-files/tree/main/aia/static/aiapy)
before proposing a data update. FITS provenance can change even when the
arrays agree. If the published file changes, update its SHA-256 in
[`temperature.py`](../aiapy/response/temperature.py) and rerun the response tests.
