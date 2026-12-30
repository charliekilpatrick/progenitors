#!/usr/bin/env python
"""
Build ``progenitors/sed/data/input/Sun.dat``: absolute AB magnitudes of the Sun.

Rows with Source ``W18`` are copied from Table 3 of Willmer (2018, ApJS 236,
47), whose values are for a composite of observed and model solar spectra.

Rows with Source ``SYN`` are for filters Willmer does not list. They are
synthetic magnitudes of the CALSPEC solar spectra (STIS observations below
0.9 micron, Kurucz model above) through the curves in ``data/bandpass``, plus a
correction, smooth in wavelength, that puts CALSPEC on Willmer's scale. The
correction is the local mean difference between the W18 rows and the same
synthetic photometry; leave-one-out predictions of the W18 rows scatter by
0.007 mag above 3000 A. No stellar template grid is involved, so the table can
be used to test the ``phoenix`` and ``pickles`` models.

Usage::

    python scripts/build_sun_photometry.py [--cdbs /data/cdbs]
"""
import argparse
import os
import sys

import numpy as np
from astropy.io import fits
from astropy.table import Table

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
from progenitors.sed.bandpasses import (BANDPASS_DIR, ab_magnitudes,  # noqa: E402
                                        find_bandpass_file, pivot_wavelength,
                                        read_bandpass)

OUTFILE = os.path.join(ROOT, "progenitors", "sed", "data", "input", "Sun.dat")

AU_PER_10PC = 1.0 / 2062648.0625  # 1 AU / 10 pc

# Willmer (2018) Table 3, absolute AB magnitudes
WILLMER = {
    "ACS/WFC": "F435W 5.35 F475W 5.09 F555W 4.84 F606W 4.72 F625W 4.63 "
               "F775W 4.52 F814W 4.52 F850LP 4.50",
    "WFC3/UVIS": "F218W 10.74 F225W 10.13 F336W 6.64 F390W 5.85 F438W 5.32 "
                 "F475W 5.07 F555W 4.86 F606W 4.73 F625W 4.64 F775W 4.52 "
                 "F814W 4.52",
    "WFC3/IR": "F098M 4.50 F105W 4.51 F125W 4.54 F140W 4.56 F160W 4.60",
    "WFPC2": "F218W 10.83 F300W 7.40 F450W 5.20 F555W 4.82 F606W 4.70 "
             "F702W 4.57 F814W 4.52",
    "JWST/NIRCAM": "F070W 4.56 F090W 4.50 F115W 4.53 F140M 4.56 F150W 4.59 "
                   "F150W2 4.70 F162M 4.65 F164N 4.66 F182M 4.81 F187N 4.85 "
                   "F200W 4.93 F210M 5.03 F250M 5.37 F277W 5.53 F300M 5.69 "
                   "F322W2 5.77 F323N 5.84 F335M 5.92 F356W 6.02 F405N 6.30 "
                   "F410M 6.31 F430M 6.41 F444W 6.46 F460M 6.60 F466N 6.62 "
                   "F470N 6.63 F480M 6.67",
    "JWST/MIRI": "F560W 6.97 F770W 7.58 F1000W 8.15 F1130W 8.43 F1500W 9.03 "
                 "F1800W 9.42 F2100W 9.72 F2550W 10.16",
    "DECAM": "U 6.14 G 5.05 R 4.61 I 4.52 Z 4.50 Y 4.50",
    "PS1/GPC1": "G 5.03 R 4.64 I 4.52 Z 4.51 Y 4.50",
    "SPITZER/IRAC": "CH1 6.02 CH2 6.51 CH3 7.00 CH4 7.62",
}

# Instruments for which every bundled filter gets a row, and the file prefix
ALL_FILTERS = {
    "ACS/WFC": "HST.ACS_WFC", "ACS/HRC": "HST.ACS_HRC",
    "ACS/SBC": "HST.ACS_SBC", "WFC3/UVIS": "HST.WFC3_UVIS1",
    "WFC3/IR": "HST.WFC3_IR", "WFPC2": "HST.WFPC2",
    "JWST/NIRCAM": "JWST.NIRCAM", "JWST/MIRI": "JWST.MIRI",
    "ROMAN/WFI": "ROMAN.WFI", "EUCLID/VIS": "EUCLID.VIS",
    "EUCLID/NISP": "EUCLID.NISP", "DECAM": "DECAM", "PS1/GPC1": "PS1.GPC1",
    "SPITZER/IRAC": "SPITZER.IRAC", "GEMINI/NIRI": "GEMINI.NIRI",
    "MAYALL/NEWFIRM": "MAYALL.NEWFIRM", "LCOGT": "LCOGT",
}

HEADER_META = [
    ("name", "Sun"), ("ra", 210), ("dec", 54), ("distance", 0.00001),
    ("dist_error", 0.000000001), ("host_ebv", 0.0), ("host_rv", 3.1),
    ("mw_ebv", 0.0), ("magsystem", "ab"), ("host_galaxy", "MW"),
    ("discovery_date", "0000-00-00T00:00:00.000"),
    ("comments", [
        "Absolute AB magnitudes of the Sun; built by "
        "scripts/build_sun_photometry.py",
        "Source W18: Willmer (2018, ApJS 236, 47), Table 3",
        "Source SYN: CALSPEC solar spectrum through data/bandpass curves, "
        "tied to the W18 scale",
        "Use=0: pivot below 2000 A, where the solar flux is uncertain"]),
]


def solar_spectrum(cdbs):
    """CALSPEC solar spectrum scaled to 10 pc: STIS, then model above 0.9 um."""
    def read(name):
        data = fits.getdata(os.path.join(cdbs, "calspec", name), 1)
        return (np.asarray(data["WAVELENGTH"], dtype=float),
                np.asarray(data["FLUX"], dtype=float) * AU_PER_10PC**2)
    ws, fs = read("sun_reference_stis_002.fits")
    wm, fm = read("sun_mod_001.fits")
    return (np.concatenate([ws[ws < 9000], wm[wm >= 9000]]),
            np.concatenate([fs[ws < 9000], fm[wm >= 9000]]))


def smooth(x, y, xq, width=0.03):
    """Local linear fit to y(x) at xq with a Gaussian kernel (width in dex)."""
    weight = np.sqrt(np.exp(-0.5 * ((x - xq) / width)**2)
                     + 1e-6 * np.exp(-np.abs(x - xq) / 0.1))
    design = np.vander(x - xq, 2) * weight[:, None]
    return np.linalg.lstsq(design, y * weight, rcond=None)[0][1]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--cdbs", default=os.environ.get("PYSYN_CDBS", ""),
                        help="reference data root (default: $PYSYN_CDBS)")
    args = parser.parse_args()
    wave, flux = solar_spectrum(args.cdbs)

    published = {}
    for inst, text in WILLMER.items():
        words = text.split()
        published.update({(inst, f): float(m)
                          for f, m in zip(words[::2], words[1::2])})

    rows = []
    for inst, prefix in ALL_FILTERS.items():
        files = [f for f in os.listdir(BANDPASS_DIR)
                 if f.startswith(prefix + ".") and f.endswith(".dat")]
        for filt in sorted(f[len(prefix) + 1:-4].upper() for f in files):
            curve = read_bandpass(find_bandpass_file(f"{inst}_{filt}"))
            rows.append((inst, filt, pivot_wavelength(*curve),
                         ab_magnitudes(wave, flux, *curve)))
    missing = set(published) - {r[:2] for r in rows}
    if missing:
        raise SystemExit(f"No filter curve for {sorted(missing)}")

    anchors = [(np.log10(pivot), published[inst, filt] - mag)
               for inst, filt, pivot, mag in rows
               if (inst, filt) in published and pivot > 3000]
    x, y = np.array(sorted(anchors)).T
    resid = [y[i] - smooth(np.delete(x, i), np.delete(y, i), x[i])
             for i in range(len(x))]
    print(f"Leave-one-out scatter of {len(x)} W18 rows: {np.std(resid):.4f} mag")

    out = []
    for inst, filt, pivot, mag in rows:
        if (inst, filt) in published:
            out.append((inst, filt, published[inst, filt], 0.01, 1, "W18"))
            continue
        if pivot > 3000:
            mag, err = mag + smooth(x, y, np.log10(pivot)), 0.02
        else:
            err = 0.15 if pivot > 2000 else 0.30
        if not np.isfinite(mag):
            print(f"Skipping {inst} {filt}: bluer than the solar spectrum")
            continue
        out.append((inst, filt, round(mag, 3), err, int(pivot > 2000), "SYN"))

    table = Table(rows=out, names=("Instrument", "Filter", "Magnitude",
                                   "Uncertainty", "Use", "Source"))
    table.add_column(["-" * 14] * len(table), name="MJD", index=0)
    table.add_column([1.0] * len(table), name="Exposure", index=6)
    table["Use"] = table["Use"].astype(np.uint8)
    table["Magnitude"].format = table["Uncertainty"].format = "%.4f"
    table.meta.update(HEADER_META)
    table.write(OUTFILE, format="ascii.ecsv", overwrite=True)
    counts = {s: int(np.sum(table["Source"] == s)) for s in ("W18", "SYN")}
    print(f"{len(table)} rows {counts} -> {os.path.normpath(OUTFILE)}")


if __name__ == "__main__":
    main()
