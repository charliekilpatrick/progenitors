# Progenitors

[![CI](https://github.com/charliekilpatrick/progenitors/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/charliekilpatrick/progenitors/actions/workflows/ci.yml) [![Documentation](https://github.com/charliekilpatrick/progenitors/actions/workflows/docs.yml/badge.svg?branch=main)](https://charliekilpatrick.github.io/progenitors/)

Methods for downloading, organizing, and analyzing data for progenitor systems of explosive transients (e.g., supernovae). Includes a Google Sheets–driven pipeline, SED fitting from photometry, and the Davies et al. (2018) progenitor analysis (luminosity function and mass MC) in Python.

**Version:** `progenitors.__version__` (single source: `progenitors._version`).  
**Python:** 3.12 to 3.14 (tested); 3.14 recommended

---

## In this repository


| Document                                                                                             | Description                                                                                            |
| ---------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------ |
| **[examples/README.md](examples/README.md)**                                                         | Example scripts for each major module; run from repo root.                                             |
| **[docs/README.md](docs/README.md)**                                                                 | How to build Sphinx documentation locally.                                                             |
| **[progenitors/davies18/README.md](progenitors/davies18/README.md)**                                 | Davies et al. (2018) citation, data layout, and Python usage (lfunc, prog_mc, distribution, plotting). |
| **[progenitors/davies18/README_PYTHON_REFACTOR.md](progenitors/davies18/README_PYTHON_REFACTOR.md)** | Refactor notes and validation for the IDL → Python port.                                               |
| **[CONTRIBUTING.md](CONTRIBUTING.md)**                                                                 | Submitting issues, contact information, and how to contribute.                                          |


---

## Installation

Python 3.12 to 3.14. All Python dependencies are listed in [`pyproject.toml`](pyproject.toml), and every method below installs from that list. No compiler is needed on common Linux and macOS systems.

### Recommended: clone and install in editable mode

Use this to run the SED fitter on your own photometry or to change the code. Input photometry, fit results and figures are read from and written to `progenitors/sed/` in the clone.

```bash
git clone https://github.com/charliekilpatrick/progenitors.git
cd progenitors
```

Then use **one** of these:

**Conda** supplies Python 3.14, and pip installs the rest, including the test and docs tools:

```bash
conda env create -f environment.yml      # add "-n NAME" for a name other than "progenitors"
conda activate progenitors
```

**pip**, with a Python you already have:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

**uv**, which also downloads Python if needed:

```bash
uv venv --python 3.14
source .venv/bin/activate
uv pip install -e ".[dev]"
```

To update later: `git pull && pip install -e ".[dev]"` (with uv, `uv pip install`).

### Without a clone

This is enough for the pipeline, or to import the package from other code. It includes the filter curves, model grids and MIST tracks, about 130 MB installed.

```bash
pip install "git+https://github.com/charliekilpatrick/progenitors.git"
```

Reinstalling erases files saved inside the package, so use a clone for SED fitting.

### Check the installation

```bash
progenitors --help
python scripts/check_install.py                 # from a clone: imports, data files, a small calculation
pytest -m "not slow and not remote"             # from a clone, with [dev] or [test]
```

### Optional extras

| Extra | Adds |
| ----- | ---- |
| `[test]` | pytest and pytest-cov |
| `[docs]` | Sphinx and its theme |
| `[dev]` | `[test]`, `[docs]` and `build` |
| `[stsynphot]` | stsynphot, for HST filters without a curve in `progenitors/sed/data/bandpass`. It also needs the STScI reference files, with `PYSYN_CDBS` pointing to them. |

### Data that is not in the repository

- **Dust maps:** the SFD maps (130 MB) download the first time the SED fitter needs a Milky Way reddening. To get them in advance: `python -c "from progenitors.sfd_dust import import_dustmap; import_dustmap()"`.
- **Filter curves:** all are included. `python scripts/build_sed_bandpasses.py` restores missing HST, JWST, Roman and Euclid curves from the SVO Filter Profile Service.
- **Model grids:** nothing to download. The Pickles and PHOENIX templates are included, and the dusty red supergiant grids are computed when a fit starts, in seconds. The older grids on Google Drive are no longer read; see [`progenitors/sed/data/interpolate/README`](progenitors/sed/data/interpolate/README).
- **Metadata cache:** in a clone, set `PROGENITORS_METADATA_DIR` before running the pipeline. `progenitors/metadata` in the repository links to a disk that exists only on the maintainer's machine. An install without a clone uses `~/.local/share/progenitors/metadata` by default.

The pipeline also needs credentials; see the next section.

---

## Configuration

Credentials and API keys use **environment variables** only. See `progenitors.env_config` and `progenitors.settings.env_config`.


| Purpose      | Variables                                                         |
| ------------ | ----------------------------------------------------------------- |
| Google Sheet | `PROGENITORS_SHEET` (link-shared; downloads use the public CSV export and need no token) |
| Sheet uploads | `PROGENITORS_SERVICE_ACCOUNT_JSON` — service-account JSON key. Share the sheet with that account as Editor. |
| YSE-PZ       | `YSE_USER`, `YSE_PASSWORD`                                        |
| TNS          | `TNS_API_KEY`, `TNS_BOT_NAME`, `TNS_BOT_ID`                       |
| ADS          | `ADS_AUTHCODE`                                                    |
| Email alerts | `GMAIL_LOGIN`, `GMAIL_PASSWORD`, `MY_EMAIL`                       |
| Pipeline log level | `PROGENITORS_LOG_LEVEL` (`DEBUG`, `INFO`, `WARNING`, `ERROR`; default `INFO`) or CLI `--log-level`. Set `NO_COLOR=1` to disable ANSI colors. |
| Metadata compression | `PROGENITORS_METADATA_ZSTD_LEVEL` — zstd level for `.pkl.zst` cache (default `1` = fast; use `3`–`6` for smaller files). |
| Metadata fsync | `PROGENITORS_METADATA_FSYNC=0` — skip `fsync` after metadata writes (faster on cloud folders; slightly less crash-safe). |
| Metadata cache directory | `PROGENITORS_METADATA_DIR` — cache path; **set this in a clone** (see [Installation](#data-that-is-not-in-the-repository)). A local SSD is faster than a cloud-synced folder. |
| Corrupt main cache | `PROGENITORS_METADATA_QUARANTINE_CORRUPT=0` — do not rename a bad `*.pkl.zst` to `*.corrupt` after loading from backup (default is to quarantine). |
| Google Sheets writes | `PROGENITORS_SHEETS_WRITE_INTERVAL` — minimum seconds between write calls (default `1.05`, ~60/min quota). Retries with backoff on HTTP 429/503. |


Example: `cp progenitors/scripts/set_env_example.sh my_env.sh`, edit, then `source my_env.sh`.

Pipeline logs go to **stderr** in a compact form (`HH:MM:SS LEVEL module:message`). On a TTY, only the level word (**INFO**, **WARNING**, **ERROR**, **CRITICAL**) is colored (unless `NO_COLOR` is set). Per-object metadata progress is **DEBUG** only; **INFO** summarizes each metadata pass and sheet step.

---

## Package layout


| Path                                   | Description                                                                                                                                                                                                                                                                                                                                  |
| -------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **progenitors/**                       | Main package.                                                                                                                                                                                                                                                                                                                                |
| **pipeline**, **options**              | CLI `progenitors`: sync Sheets, fetch metadata (TNS, YSE, NED, ADS, OSC, MAST), optional alerts.                                                                                                                                                                                                                                             |
| **sheets**                             | Google Sheets I/O, column definitions.                                                                                                                                                                                                                                                                                                       |
| **util**, **env_config**, **settings** | Helpers, env validation, pipeline/sheet/SED settings.                                                                                                                                                                                                                                                                                        |
| **sed**                                | SED fitting (analysis, dust, constants, synphot_compat).                                                                                                                                                                                                                                                                                     |
| **davies18**                           | Davies et al. (2018): lfunc (luminosity function), prog_mc (mass MC), **distribution** (mass-distribution and χ²: `generate_distribution`, `generate_sample`, `calculate_chi2`, `run_mass_simulation`), plotting. Data in `davies18/data/`, IDL in `davies18/legacy/`. See [progenitors/davies18/README.md](progenitors/davies18/README.md). |
| **extinction**                         | Extinction data and placeholders.                                                                                                                                                                                                                                                                                                            |
| **scripts**                            | Env examples, SED helpers.                                                                                                                                                                                                                                                                                                                   |


---

## Usage

**Google Sheets pipeline — entry point:** After install, the console script runs `progenitors.__main__:main`, which parses CLI flags in `progenitors.options` and calls `progenitors.pipeline.main` (download sheet → merge YSE → fetch metadata → optional reclassification → upload). Equivalent invocations:

```bash
python -m progenitors
progenitors
```

**Pipeline:** Set env vars (sheet id, and a service-account key for uploads), then:

```bash
progenitors
progenitors --redo --metadata ned,distance,tns,yse,ads,hst
progenitors --update-classification --alert
```

Refresh TNS object/classification metadata, re-sort sheets by classification, trim stale metadata keys, and email on new candidates (similar to legacy `progenitors.py --update-tns-class --update-classification --trim-metadata --alert`):

```bash
progenitors --update-tns-class --update-classification --trim-metadata --alert
```

(`--update-tns-class` ensures `tns` is included in the metadata types for this run; the default metadata set already includes `tns`, so this flag matters most when you pass a custom `--metadata` list that omitted it.)

**Local metadata cache:** zstd-compressed pickle (`.pkl.zst`) in `PROGENITORS_METADATA_DIR` if set, otherwise `progenitors/metadata/` in a clone or `~/.local/share/progenitors/metadata` in a regular install; legacy `.pkl` is still read until a save migrates it. Gitignored.

**Python (sheets and metadata):**

```python
from progenitors import params, parse_arguments
from progenitors.sheets import download_progenitor_data, load_metadata_from_file
from progenitors.env_config import validate_env
validate_env(["sheets", "yse"])
sndata = download_progenitor_data(params["SHEET"])
sndata = load_metadata_from_file(sndata, params["metadata"])
```

**Mass-distribution and Davies et al. (2018):**

```python
from progenitors.davies18 import distribution, lfunc, prog_mc

masses, probs = distribution.generate_distribution(10.0, 15.0)
samples = distribution.generate_sample(masses, probs, 100)
chi2 = distribution.calculate_chi2(obs_masses, sim_masses, lims)

BESTFITPARS, LPOBS, LPMOD = lfunc.mainproc(NTRIALS_OBS=1000, NTRIALS_MOD=1000, seed=42)
result = prog_mc.run_prog_mc(obsfile="IIPprog_obsdata_2019.csv", MLfile="M-L_STARS.txt", ntrials=1000, seed=42)
```

Details, citation, and data layout: [progenitors/davies18/README.md](progenitors/davies18/README.md).

---

## Examples and tests

**Examples:** From repo root, run scripts under `examples/` (package must be installed). Full list and descriptions: [examples/README.md](examples/README.md).

```bash
python examples/example_extinction.py
# or run all:
for f in examples/example_*.py; do python "$f" || exit 1; done
```

**Tests:** `pytest`, or e.g. `pytest tests/davies18/ -v`, `pytest --cov=progenitors --cov-report=term-missing`. Markers: `slow`, `remote` (deselect with `-m "not slow and not remote"` for fast local runs).

---

## Documentation

Build Sphinx docs from repo root: `pip install -e ".[dev]"` then `sphinx-build -b html docs docs/_build`. Full instructions and theme options: [docs/README.md](docs/README.md).

---

## Issues, contributing, and contact

- **Submitting issues:** Use [GitHub Issues](https://github.com/charliekilpatrick/progenitors/issues) for bugs, feature requests, or documentation improvements. Include steps to reproduce (for bugs), your environment (OS, Python version), and avoid posting credentials. See [CONTRIBUTING.md](CONTRIBUTING.md) for detailed guidelines.
- **Contributing:** Fork the repo, create a branch, install with `pip install -e ".[dev]"`, run tests (`pytest -m "not slow and not remote" -v`), and open a pull request. Keep changes focused and update docs as needed. Full instructions: [CONTRIBUTING.md](CONTRIBUTING.md).
- **Contact:** **Charlie Kilpatrick** — [ckilpatrick@northwestern.edu](mailto:ckilpatrick@northwestern.edu). For sensitive or security-related matters, contact by email rather than opening a public issue.
