#!/usr/bin/env python
"""
Build the template grid used by the ``pickles`` SED model.

Collects the Pickles (1998, PASP 110, 863) UVK spectra listed in
``progenitors/sed/data/pickles.dat`` from the STScI reference data and divides
each by its bolometric flux, so that multiplying by L / (4 pi d^2) gives the
flux of a star of luminosity L.

The spectra cover only 1150-25000 A. The fraction of a star's light in that
range is taken from model atmospheres of the same temperature: BT-Settl (the
bundled PHOENIX grid) up to 7000 K and Kurucz (1993) above. It is 96% for the
Sun, but only 83% at 2500 K and 46% at 40000 K.

Usage::

    python scripts/build_pickles_grid.py [--cdbs /data/cdbs]
"""
import argparse
import os

import numpy as np
from astropy.io import ascii, fits

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                    "progenitors", "sed", "data")
OUTFILE = os.path.join(DATA, "templates", "pickles_uvk.fits")
KURUCZ_TEMPS = [*range(3500, 10000, 250), *range(10000, 13000, 500),
                *range(13000, 35000, 1000), *range(35000, 50001, 2500)]


def fraction_inside(wave, flux, lo, hi):
    """Fraction of the integral of flux between wavelengths lo and hi."""
    steps = 0.5 * (flux[1:] + flux[:-1]) * np.diff(wave)
    total = np.concatenate([[0.0], np.cumsum(steps)])
    return np.diff(np.interp([lo, hi], wave, total))[0] / total[-1]


def phoenix_fractions(lo, hi):
    """{temperature: fraction}; the grid is already divided by bolometric flux."""
    path = os.path.join(DATA, "templates", "phoenix_m00_g45.fits")
    with fits.open(path) as hdu:
        wave = hdu["WAVELENGTH"].data.astype(float)
        inside = (wave >= lo) & (wave <= hi)
        frac = np.trapezoid(hdu[0].data[:, inside].astype(float), wave[inside])
        return dict(zip(hdu["TEMPERATURE"].data.astype(float), frac))


def kurucz_fractions(cdbs, lo, hi):
    """{temperature: fraction} for solar metallicity, log g = 4 if available."""
    out = {}
    for temp in KURUCZ_TEMPS:
        data = fits.getdata(os.path.join(cdbs, "grid", "k93models", "kp00",
                                         f"kp00_{temp}.fits"), 1)
        wave = data["WAVELENGTH"].astype(float)
        for logg in ("g40", "g45", "g50"):
            flux = data[logg].astype(float)
            if flux.max() > 0:
                out[float(temp)] = fraction_inside(wave, flux, lo, hi)
                break
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--cdbs", default=os.environ.get("PYSYN_CDBS", ""),
                        help="reference data root (default: $PYSYN_CDBS)")
    args = parser.parse_args()

    table = ascii.read(os.path.join(DATA, "pickles.dat"))
    table.sort("TEMP")
    wave, spectra = None, []
    for name in table["FILENAME"]:
        data = fits.getdata(os.path.join(args.cdbs, "grid", "pickles",
                                         "dat_uvk", f"{name}.fits"), 1)
        if wave is None:
            wave = data["WAVELENGTH"].astype(float)
        if not np.array_equal(wave, data["WAVELENGTH"]):
            raise SystemExit(f"{name} has different wavelengths")
        flux = data["FLUX"].astype(float)
        spectra.append(flux / np.trapezoid(flux, wave))

    phoenix = phoenix_fractions(wave[0], wave[-1])
    kurucz = kurucz_fractions(args.cdbs, wave[0], wave[-1])
    shared = sorted(set(phoenix) & set(kurucz))
    print("Fraction of light in range, PHOENIX / Kurucz:", ", ".join(
        f"{t:.0f} K {phoenix[t]:.3f}/{kurucz[t]:.3f}" for t in shared[::4]))
    merged = {**{t: f for t, f in kurucz.items() if t > 7000}, **phoenix}
    temps = np.array(sorted(merged))
    fraction = np.interp(np.log10(table["TEMP"]), np.log10(temps),
                         [merged[t] for t in temps])

    primary = fits.PrimaryHDU(
        np.asarray(np.array(spectra) * fraction[:, None], dtype=np.float32))
    primary.header["BUNIT"] = ("1/Angstrom", "flux / bolometric flux")
    primary.header["ORIGIN"] = "Pickles (1998, PASP 110, 863), UVK library"
    hdus = fits.HDUList([
        primary,
        fits.ImageHDU(np.asarray(table["TEMP"], dtype=np.float32),
                      name="TEMPERATURE"),
        fits.ImageHDU(wave, name="WAVELENGTH"),
        fits.BinTableHDU.from_columns([
            fits.Column("FILENAME", "20A", array=np.array(table["FILENAME"])),
            fits.Column("SPTYPE", "12A", array=np.array(table["SPTYPE"])),
            fits.Column("FRACTION", "E", array=fraction)], name="SPECTRA"),
    ])
    hdus.writeto(OUTFILE, overwrite=True)
    print(f"{len(table)} spectra, fraction {fraction.min():.3f}-"
          f"{fraction.max():.3f} -> {os.path.normpath(OUTFILE)}")
    for row, frac in zip(table[::6], fraction[::6]):
        print(f"  {row['SPTYPE']:>8} {row['TEMP']:8.0f} K {frac:.3f}")


if __name__ == "__main__":
    main()
