#!/usr/bin/env python
"""
Build the space-telescope filter curves in ``progenitors/sed/data/bandpass``.

Downloads total-throughput curves from the SVO Filter Profile Service
(https://svo2.cab.inta-csic.es/theory/fps/) for every HST (ACS, WFC3, WFPC2),
JWST (NIRCam, MIRI), Roman (WFI) and Euclid (VIS, NISP) imaging filter, removes
redundant points and writes ``<TELESCOPE>.<INSTRUMENT>.<FILTER>.dat`` files
(wavelength in Angstrom, throughput; SVO gives Roman as effective area in m^2,
which is equivalent for AB magnitudes). With these files the SED fitter needs
neither the stsynphot reference data nor a Pandeia installation.

Ramp filters, polarizers, grisms and prisms are skipped.

Usage::

    python scripts/build_sed_bandpasses.py [--overwrite]
"""
import argparse
import io
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import requests
from astropy.io.votable import parse_single_table

SVO_URL = "https://svo2.cab.inta-csic.es/theory/fps/"
OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                      "progenitors", "sed", "data", "bandpass")

# SVO instrument -> (facility, name used in our files)
INSTRUMENTS = {
    "HST/ACS_WFC": ("HST", "HST.ACS_WFC"),
    "HST/ACS_HRC": ("HST", "HST.ACS_HRC"),
    "HST/ACS_SBC": ("HST", "HST.ACS_SBC"),
    "HST/WFC3_UVIS1": ("HST", "HST.WFC3_UVIS1"),
    "HST/WFC3_UVIS2": ("HST", "HST.WFC3_UVIS2"),
    "HST/WFC3_IR": ("HST", "HST.WFC3_IR"),
    "HST/WFPC2-WF": ("HST", "HST.WFPC2"),
    "JWST/NIRCam2025": ("JWST", "JWST.NIRCAM"),
    "JWST/MIRI": ("JWST", "JWST.MIRI"),
    "Roman/WFI": ("Roman", "ROMAN.WFI"),
    "Euclid/VIS": ("Euclid", "EUCLID.VIS"),
    "Euclid/NISP": ("Euclid", "EUCLID.NISP"),
}

# Ground-based curves needed by Sun.dat that were not in the package.
EXTRA = {
    "Generic/Cousins.R": "LCOGT.RC",
    "Generic/Cousins.I": "LCOGT.IC",
}

# Range (Angstrom) to keep where the SVO curve has spurious out-of-band light.
# The STScI component file for WFPC2 F953N ends at these wavelengths with a
# small nonzero throughput, which SVO extends over the whole CCD response.
CLIP = {"HST/WFPC2-WF.F953N": (9457.0, 9650.0)}

# Ramps, polarizers, dispersers, and WFPC2 quad filters split by chip.
SKIP = re.compile(r"^(FR\d|POL|G\d|PR\d|GRISM|PRISM|FQUVN|FQCH4N)", re.I)


def list_filters():
    """Return ``{SVO filter ID: output file stem}``."""
    out = dict(EXTRA)
    for facility in sorted({v[0] for v in INSTRUMENTS.values()}):
        r = requests.get(SVO_URL + "fps.php", params={"Facility": facility},
                         timeout=120)
        r.raise_for_status()
        table = parse_single_table(io.BytesIO(r.content)).to_table()
        for fid in sorted({str(x) for x in table["filterID"]}):
            inst, filt = fid.rsplit(".", 1)
            if inst in INSTRUMENTS and not SKIP.match(filt):
                out[fid] = f"{INSTRUMENTS[inst][1]}.{filt.upper()}"
    return out


def thin(wave, trans, rtol=2.0e-3, atol=1.0e-7):
    """
    Drop points that linear interpolation reproduces.

    The tolerance is relative to the local throughput, with a floor of
    ``atol`` times the peak, so faint out-of-band leaks are kept.
    """
    order = np.argsort(wave, kind="stable")
    wave, trans = wave[order], np.clip(trans[order], 0.0, None)
    wave, first = np.unique(wave, return_index=True)
    trans = trans[first]
    tol = rtol * trans + atol * trans.max()

    keep = np.zeros(len(wave), dtype=bool)
    keep[[0, -1]] = True
    stack = [(0, len(wave) - 1)]
    while stack:
        lo, hi = stack.pop()
        if hi - lo < 2:
            continue
        mid = slice(lo + 1, hi)
        line = np.interp(wave[mid], wave[[lo, hi]], trans[[lo, hi]])
        excess = np.abs(line - trans[mid]) / tol[mid]
        worst = int(np.argmax(excess))
        if excess[worst] > 1.0:
            split = lo + 1 + worst
            keep[split] = True
            stack += [(lo, split), (split, hi)]

    # Trim the zero-throughput ends, leaving one zero on each side.
    wave, trans = wave[keep], trans[keep]
    good = np.where(trans > 0)[0]
    lo, hi = max(good[0] - 1, 0), min(good[-1] + 2, len(wave))
    return wave[lo:hi], trans[lo:hi]


def fetch(fid):
    """Download one curve, with retries; returns (wave_A, throughput)."""
    for attempt in range(4):
        try:
            r = requests.get(SVO_URL + "getdata.php",
                             params={"format": "ascii", "id": fid}, timeout=60)
            r.raise_for_status()
            data = np.loadtxt(io.StringIO(r.text), ndmin=2)
            if data.shape[0] < 3 or data.shape[1] != 2:
                raise ValueError(f"no usable curve returned for {fid}")
            return data[:, 0], data[:, 1]
        except (requests.RequestException, ValueError):
            if attempt == 3:
                raise
            time.sleep(2.0 * (attempt + 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--overwrite", action="store_true",
                        help="replace files that already exist")
    args = parser.parse_args()

    filters = list_filters()

    def build(item):
        fid, stem = item
        path = os.path.join(OUTDIR, stem + ".dat")
        if os.path.exists(path) and not args.overwrite:
            return 0
        wave, trans = fetch(fid)
        if fid in CLIP:
            lo, hi = CLIP[fid]
            trans = np.where((wave >= lo) & (wave <= hi), trans, 0.0)
        wave, trans = thin(wave, trans)
        header = f"SVO Filter Profile Service: {fid}\nwavelength_A throughput"
        np.savetxt(path, np.column_stack([wave, trans]), fmt=["%.7g", "%.5g"],
                   header=header)
        return 1

    with ThreadPoolExecutor(4) as pool:
        written = sum(pool.map(build, filters.items()))
    print(f"{len(filters)} filters, {written} written to "
          f"{os.path.normpath(OUTDIR)}")


if __name__ == "__main__":
    main()
