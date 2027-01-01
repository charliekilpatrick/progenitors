#!/usr/bin/env python
"""
Build ``progenitors/sed/data/input/GamDra.dat``: AB magnitudes of gamma Draconis.

Gamma Draconis (HD 164058, K5 III) is the cool counterpart of ``Sun.dat``: a
star without dust whose temperature (3964 +/- 34 K) and luminosity (597.7 +/-
21.2 Lsun) follow from its measured angular diameter, bolometric flux and
parallax (Baines et al. 2021, AJ 162, 198), not from model atmospheres.

The magnitudes are synthetic, from observed spectra through the curves in
``data/bandpass``:

* below 0.9 micron, the HST/STIS spectrum of the star itself from the Next
  Generation Spectral Library, which has an absolute flux scale;
* above, the IRTF spectrum (Rayner et al. 2009) of HD 181596, also K5 III,
  scaled to the STIS spectrum over 0.83-0.99 micron and then to the J and K
  photometry of gamma Draconis itself (Johnson et al. 1966).

Without the last step the joined spectrum is brighter than the photometry, by
0.02 mag in J and 0.11 mag in K, and exceeds the published bolometric flux by 2%, because the short
overlap does not fix the infrared scale well. The correction is a constant above
1.15 micron and is phased in from 0.9 micron. The bolometric flux is not used,
and is printed as a check. Downloads about 80 MB::

    python scripts/build_gamdra_photometry.py [--cache DIR]
"""
import argparse
import os
import tempfile
import urllib.request
import zipfile

import numpy as np
from astropy.io import fits
from astropy.table import Table

from build_sun_photometry import ALL_FILTERS
from progenitors.sed.bandpasses import (BANDPASS_DIR, ab_magnitudes,
                                        find_bandpass_file, read_bandpass)

OUTFILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                       "progenitors", "sed", "data", "input", "GamDra.dat")
NGSL_URL = "https://archive.stsci.edu/pub/hlsp/stisngsl/v2/stis_ngsl_v2.zip"
NGSL_FILE = "h_stis_ngsl_hd164058_v2.fits"
IRTF_URL = ("http://irtfweb.ifa.hawaii.edu/~spex/IRTF_Spectral_Library/Data/"
            "K5III_HD181596.fits")

JOIN = 9000.0                 # Angstrom
OVERLAP = (8300.0, 9900.0)    # where the two spectra are matched
USED = (3000.0, 5.0e4)        # filters must lie in this range
RAMP = (9000.0, 11500.0)      # where the J and K correction is phased in
# Johnson et al. (1966) magnitude, and the F_lambda of magnitude zero and
# wavelength range of the band from Bessell & Brett (1988)
PHOTOMETRY = {"J": (-0.44, 3.147e-10, 11200.0, 13800.0),
              "K": (-1.35, 3.961e-11, 20200.0, 23800.0)}
PARALLAX = 21.14              # mas, van Leeuwen (2007)
BOLOMETRIC_FLUX = 8.54e-6     # erg/s/cm2, Baines et al. (2021)

HEADER_META = [
    ("name", "GamDra"), ("ra", 269.15154), ("dec", 51.48890),
    ("distance", round(1e-3 / PARALLAX, 9)), ("dist_error", 2.2e-7),
    ("host_ebv", 0.0), ("host_rv", 3.1), ("mw_ebv", 0.0),
    ("magsystem", "ab"), ("host_galaxy", "MW"),
    ("discovery_date", "0000-00-00T00:00:00.000"),
    ("comments", [
        "Apparent AB magnitudes of gamma Draconis (HD 164058, K5 III); built "
        "by scripts/build_gamdra_photometry.py",
        "Below 0.9 micron: HST/STIS spectrum of the star (NGSL v2)",
        "Above 0.9 micron: IRTF spectrum of HD 181596 (K5 III), scaled to "
        "the STIS spectrum and to J and K photometry of gamma Draconis",
        "The infrared flux scale is uncertain by about 0.05 mag"]),
]


def fetch(url, folder):
    path = os.path.join(folder, os.path.basename(url))
    if not os.path.exists(path):
        print(f"Downloading {url}")
        urllib.request.urlretrieve(url, path)
    return path


def joined_spectrum(folder):
    """Wavelength (A) and flux (erg/s/cm2/A) from 0.17 to 5 micron."""
    with zipfile.ZipFile(fetch(NGSL_URL, folder)) as archive:
        name = next(n for n in archive.namelist() if n.endswith(NGSL_FILE))
        with archive.open(name) as f, fits.open(f) as hdu:
            data = hdu[1].data
            wo = np.array(data["WAVELENGTH"], dtype=float)
            fo = np.array(data["FLUX"], dtype=float)
    wi, fi = fits.getdata(fetch(IRTF_URL, folder))[:2].astype(float)
    good = np.isfinite(fi) & (fi > 0)
    wi, fi = wi[good] * 1.0e4, fi[good]

    grid = np.linspace(*OVERLAP, 2000)
    fi = fi * (np.trapezoid(np.interp(grid, wo, fo), grid)
               / np.trapezoid(np.interp(grid, wi, fi), grid))
    wave = np.concatenate([wo[wo < JOIN], wi[wi >= JOIN]])
    flux = np.concatenate([fo[wo < JOIN], fi[wi >= JOIN]])

    offsets = []
    for band, (mag, zero, lo, hi) in PHOTOMETRY.items():
        grid = np.linspace(lo, hi, 2000)
        mean = np.trapezoid(np.interp(grid, wave, flux), grid) / (hi - lo)
        offsets.append(mag + 2.5 * np.log10(mean / zero))
        print(f"{band}: photometry is {offsets[-1]:+.3f} mag fainter")
    ramp = np.clip((wave - RAMP[0]) / (RAMP[1] - RAMP[0]), 0, 1)
    return wave, flux * 10**(-0.4 * np.mean(offsets) * ramp)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--cache", help="folder that keeps the downloads")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        if args.cache:
            os.makedirs(args.cache, exist_ok=True)
        wave, flux = joined_spectrum(args.cache or tmp)

    # Rayleigh-Jeans tail beyond the last wavelength
    total = np.trapezoid(flux, wave) + flux[-50:].mean() * wave[-1] / 3
    print(f"Integrated flux / published bolometric flux: "
          f"{total / BOLOMETRIC_FLUX:.3f}")

    used = (wave >= USED[0]) & (wave <= USED[1])
    wave, flux = wave[used], flux[used]
    rows = []
    for inst, prefix in ALL_FILTERS.items():
        files = [f for f in os.listdir(BANDPASS_DIR)
                 if f.startswith(prefix + ".") and f.endswith(".dat")]
        for filt in sorted(f[len(prefix) + 1:-4].upper() for f in files):
            mag = ab_magnitudes(wave, flux, *read_bandpass(
                find_bandpass_file(f"{inst}_{filt}")))
            if np.isfinite(mag):
                rows.append(("-" * 14, inst, filt, round(mag, 3), 0.02, 1, 1.0,
                             "SYN"))

    table = Table(rows=rows, names=("MJD", "Instrument", "Filter", "Magnitude",
                                    "Uncertainty", "Use", "Exposure", "Source"))
    table["Use"] = table["Use"].astype(np.uint8)
    table["Magnitude"].format = table["Uncertainty"].format = "%.4f"
    table.meta.update(HEADER_META)
    table.write(OUTFILE, format="ascii.ecsv", overwrite=True)
    print(f"{len(table)} rows -> {os.path.normpath(OUTFILE)}")


if __name__ == "__main__":
    main()
