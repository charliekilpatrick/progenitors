#!/usr/bin/env python
"""
Build the dust opacities and the DUSTY reference magnitudes of the RSG models.

Reads a folder of DUSTY V2 runs (Ivezic, Nenkova & Elitzur 1999) with the
assumptions of Kochanek, Khan & Dai (2012, ApJ 759, 20): Draine & Lee grains,
an MRN size distribution from 0.005 to 0.25 micron, a 1/r^2 shell and a 3400 K
MARCS star. Runs are named ``v_{sil,grf}_{Rout/Rin}_{Tdust}`` and hold optical
depths of 0.1-20 at 0.55 micron, in 8 logarithmic steps. Writes

* ``progenitors/sed/data/dust/draine_lee_mrn.dat``: absorption and total
  opacity relative to the total opacity at 0.55 micron;
* ``tests/sed/data/dusty_reference.dat``: change in AB magnitude from the bare
  star to the star with its shell.

DUSTY itself is not part of this repository. In its source, ``Elems(25,200)``
has to be enlarged for wavelength grids of more than 200 points::

    python scripts/build_dusty_reference.py DUSTY_FOLDER
"""
import argparse
import glob
import os

import numpy as np

from progenitors.sed.bandpasses import (ab_magnitudes, find_bandpass_file,
                                        read_bandpass)

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
OPACITY = os.path.join(ROOT, "progenitors", "sed", "data", "dust",
                       "draine_lee_mrn.dat")
REFERENCE = os.path.join(ROOT, "tests", "sed", "data", "dusty_reference.dat")
FILTERS = ["WFC3_UVIS_F555W", "WFC3_UVIS_F814W", "WFC3_IR_F160W",
           "JWST_NIRCAM_F200W", "JWST_NIRCAM_F356W", "JWST_NIRCAM_F444W",
           "JWST_MIRI_F770W", "JWST_MIRI_F1000W", "JWST_MIRI_F1280W",
           "JWST_MIRI_F1500W", "JWST_MIRI_F1800W", "JWST_MIRI_F2100W",
           "JWST_MIRI_F2550W"]


def optical_depths(path):
    """Optical depth of each model in a DUSTY .out file."""
    rows = [line.split() for line in open(path)]
    return [float(r[1]) for r in rows
            if len(r) >= 7 and r[0].isdigit() and "E" in r[1]]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("folder")
    args = parser.parse_args()
    curves = [read_bandpass(find_bandpass_file(f)) for f in FILTERS]

    opacity, rows = {}, []
    for out in sorted(glob.glob(os.path.join(args.folder, "v_*_*_*.out"))):
        comp, width, temp = os.path.basename(out)[2:-4].split("_")
        for i, tau in enumerate(optical_depths(out)):
            # lambda (micron), lambda F_lambda / F, 3 fractions, input
            # spectrum, total optical depth, albedo
            data = np.loadtxt(f"{out[:-4]}.s{i + 1:03d}").T
            wave, total, star, depth, albedo = data[[0, 1, 5, 6, 7]]
            depth = depth / np.interp(0.55, wave, depth)
            opacity[comp] = wave, depth * (1 - albedo), depth
            mags = [[ab_magnitudes(wave * 1e4, f / wave
                                   / np.trapezoid(f / wave, wave), *curve)
                     for curve in curves] for f in (total, star)]
            rows.append([comp, width, temp, f"{tau:.3f}",
                         *(f"{x:.3f}" for x in np.subtract(*mags))])

    wave = opacity["sil"][0]
    keep = (wave > 0.25) & (wave < 250)
    np.savetxt(OPACITY, np.array([wave, *opacity["sil"][1:],
                                  *opacity["grf"][1:]]).T[keep], fmt="%.4e",
               header="Draine & Lee grains, MRN sizes 0.005-0.25 micron, from "
               "DUSTY V2\nOpacity relative to the total opacity at 0.55 micron"
               "\nBuilt by scripts/build_dusty_reference.py\nwavelength(micron)"
               " silicate_abs silicate_total graphite_abs graphite_total")
    os.makedirs(os.path.dirname(REFERENCE), exist_ok=True)
    with open(REFERENCE, "w") as f:
        f.write("# AB magnitude with shell minus magnitude of the star, from "
                "DUSTY V2\n# Built by scripts/build_dusty_reference.py\n")
        f.write(" ".join(["comp", "width", "dust_temp", "tau_V", *FILTERS])
                + "\n")
        f.writelines(" ".join(row) + "\n" for row in rows)
    print(f"{keep.sum()} wavelengths, {len(rows)} models")


if __name__ == "__main__":
    main()
