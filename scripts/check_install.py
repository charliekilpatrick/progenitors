#!/usr/bin/env python
"""
Check that progenitors and its data files are installed.

Imports each part of the package and does a small calculation with the bundled
filter curves, model grids and stellar tracks. Needs no network or credentials::

    python scripts/check_install.py
"""
import glob
import os

import numpy as np

import progenitors
import progenitors.pipeline  # noqa: F401
from progenitors.davies18 import io_utils
from progenitors.sed import analysis
from progenitors.sed.plotting import hr, sed_plots  # noqa: F401


def main():
    print(f"progenitors {progenitors.__version__} in "
          f"{os.path.dirname(progenitors.__file__)}")
    print(f"metadata cache: {progenitors.params['metadata']}")

    fit = analysis.sed_fitter(verbose=False)
    for name in ("mist", "bandpass", "input"):
        files = [f for f in glob.glob(fit.dirs[name] + "**", recursive=True)
                 if os.path.isfile(f)]
        assert files, f"no files in {fit.dirs[name]}"
        print(f"{name}: {len(files)} files")
    for path in (fit.dirs["data"] + "interpolate/rsg.pkl",
                 *(fit.dirs["data"] + f"templates/phoenix_m00_g{g}.fits"
                   for g in ("00", "15", "30", "45")),
                 fit.dirs["data"] + "dust/draine_lee_mrn.dat",
                 fit.dirs["data"] + "templates/pickles_uvk.fits",
                 os.path.join(io_utils.DATA_DIR, "M-L_STARS.txt")):
        assert os.path.exists(path), f"missing {path}"

    names = ["ACS_WFC_F814W", "JWST_NIRCAM_F150W"]
    mags = fit.compute_blackbody_mag(names, 5.0, 3500.0)
    assert np.all(np.isfinite(mags))
    print("3500 K blackbody, log L = 5:", ", ".join(
        f"{name} {mag:.2f}" for name, mag in zip(names, np.ravel(mags))))
    print("OK")


if __name__ == "__main__":
    main()
