#!/usr/bin/env python
"""
Build the compact PHOENIX template grids used by the ``phoenix`` SED model.

Downloads PHOENIX BT-Settl spectra at solar metallicity from the SVO theoretical
spectra service, the same source as the templates in oirlab/HISPEC_DRP. There
is one file per surface gravity. The CIFIST models are used where they exist,
and the AGSS2009 models below log g = 2.5. Each spectrum has 1.2 million points (about
40 MB), so it is averaged into logarithmic bins, conserving flux, and divided
by its bolometric integral. Multiplying by L / (4 pi d^2) then gives the flux
of a star of luminosity L.

The coarser PHOENIX files in the STScI reference data are not used: they
undersample the lines, which makes broadband magnitudes jump by up to 0.17 mag
between neighboring temperatures.

Usage::

    python scripts/build_phoenix_grid.py --logg 0.0 1.5 3.0 4.5
"""
import argparse
import io
import os
import time

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.io.votable import parse_single_table

SSAP_URL = "https://svo2.cab.inta-csic.es/theory/newov2/ssap.php"
OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                      "progenitors", "sed", "data", "templates")
TEMP_RANGE = (2500, 7000)    # CIFIST ends at 7000 K
WAVE_RANGE = (1.0e3, 4.0e5)  # Angstrom; covers the UV to MIRI F2550W
RESOLUTION = 1000


def model_name(logg):
    return "bt-settl-cifist" if logg >= 2.5 else "bt-settl-agss"


def get(model, params):
    """GET from the SVO service, with retries."""
    for attempt in range(4):
        try:
            r = requests.get(SSAP_URL, params={"model": model, **params},
                             timeout=300)
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if attempt == 3:
                raise
            time.sleep(5.0 * (attempt + 1))


def list_spectra(logg):
    """Return ``[(temperature, SVO file id)]`` for solar metallicity."""
    content = get(model_name(logg), {"teff_min": TEMP_RANGE[0], "teff_max": TEMP_RANGE[1],
                   "logg_min": logg, "logg_max": logg,
                   "meta_min": 0, "meta_max": 0})
    table = parse_single_table(io.BytesIO(content), verify="ignore").to_table()
    return sorted((float(r["teff"]), str(r["Access.Reference"]).split("fid=")[1])
                  for r in table
                  if float(r["logg"]) == logg and float(r["meta"]) == 0
                  and float(r["alpha"]) == 0)


def air_to_vacuum(wave):
    """Convert air wavelengths (A) to vacuum above 2000 A (Morton 2000)."""
    s2 = (1.0e4 / wave)**2
    n = (1 + 8.336624212083e-5 + 2.408926869968e-2 / (130.1065924522 - s2)
         + 1.599740894897e-4 / (38.92568793293 - s2))
    return np.where(wave > 2000.0, wave * n, wave)


def rebin(wave, flux, edges):
    """Mean flux density in each bin, by integrating the full spectrum."""
    steps = 0.5 * (flux[1:] + flux[:-1]) * np.diff(wave)
    cumulative = np.concatenate([[0.0], np.cumsum(steps)])
    return np.diff(np.interp(edges, wave, cumulative)) / np.diff(edges)


def build(logg):
    n_bins = int(np.log(WAVE_RANGE[1] / WAVE_RANGE[0]) * RESOLUTION)
    edges = np.geomspace(*WAVE_RANGE, n_bins + 1)
    centers = np.sqrt(edges[1:] * edges[:-1])

    temps, spectra = [], []
    for temp, fid in list_spectra(logg):
        text = io.BytesIO(get(model_name(logg),
                              {"fid": fid, "format": "ascii"}))
        data = pd.read_csv(text, sep=r"\s+", comment="#", header=None)
        wave, flux = data.to_numpy(dtype=float)[1:].T
        total = np.trapezoid(flux, wave)
        ratio = total / (5.670374e-5 * temp**4)
        print(f"{temp:.0f} K: bolometric flux / sigma T^4 = {ratio:.4f}",
              flush=True)
        # Extended atmospheres emit less than sigma T^4 per unit area of their
        # outer surface: 0.98 at log g = 3, 0.90 at 1.5 and 0.55-0.75 at 0
        if not (0.85 if logg >= 1.5 else 0.5) < ratio < 1.15:
            raise SystemExit("Spectrum is not normalized as expected")
        temps.append(temp)
        spectra.append(rebin(air_to_vacuum(wave), flux / total, edges))

    primary = fits.PrimaryHDU(np.asarray(spectra, dtype=np.float32))
    primary.header["LOGG"] = (logg, "log10 surface gravity (cgs)")
    primary.header["MH"] = (0.0, "metallicity [M/H]")
    primary.header["BUNIT"] = ("1/Angstrom", "flux / bolometric flux")
    primary.header["ORIGIN"] = f"PHOENIX {model_name(logg)} (Allard et al.), SVO"
    hdus = fits.HDUList([
        primary,
        fits.ImageHDU(np.asarray(temps, dtype=np.float32), name="TEMPERATURE"),
        fits.ImageHDU(centers, name="WAVELENGTH"),
    ])
    os.makedirs(OUTDIR, exist_ok=True)
    outfile = os.path.join(OUTDIR, f"phoenix_m00_g{round(10 * logg):02d}.fits")
    hdus.writeto(outfile, overwrite=True)
    print(f"{len(temps)} spectra, {temps[0]:.0f}-{temps[-1]:.0f} K, "
          f"{n_bins} wavelengths -> {os.path.normpath(outfile)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--logg", type=float, nargs="+",
                        default=[0.0, 1.5, 3.0, 4.5])
    for logg in parser.parse_args().logg:
        build(logg)


if __name__ == "__main__":
    main()
