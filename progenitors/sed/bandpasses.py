"""
Filter curves bundled with the package, and AB synthetic photometry.

Curves live in ``progenitors/sed/data/bandpass`` as two-column text files named
``<TELESCOPE>.<INSTRUMENT>.<FILTER>.dat``. The space-telescope curves (HST,
JWST, Roman, Euclid) come from the SVO Filter Profile Service and are rebuilt
with ``scripts/build_sed_bandpasses.py``. Only the shape of a curve affects AB
magnitudes; the Roman files hold effective area in m^2, not throughput.
"""
import functools
import os

import numpy as np

BANDPASS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "data", "bandpass")

SPEED_OF_LIGHT = 2.99792458e18  # Angstrom / s

# (substrings that must all appear in the instrument name, file prefix).
# First match wins, so specific entries precede general ones.
_PREFIXES = [
    (("WFC3", "UVIS2"), "HST.WFC3_UVIS2"),
    (("WFC3", "UVIS"), "HST.WFC3_UVIS1"),
    (("WFC3", "IR"), "HST.WFC3_IR"),
    (("ACS", "WFC"), "HST.ACS_WFC"),
    (("ACS", "HRC"), "HST.ACS_HRC"),
    (("ACS", "SBC"), "HST.ACS_SBC"),
    (("WFPC2",), "HST.WFPC2"),
    (("JWST", "NIRCAM"), "JWST.NIRCAM"),
    (("JWST", "MIRI"), "JWST.MIRI"),
    (("ROMAN",), "ROMAN.WFI"),
    (("EUCLID", "VIS"), "EUCLID.VIS"),
    (("EUCLID", "NISP"), "EUCLID.NISP"),
    (("SPITZER", "IRAC"), "SPITZER.IRAC"),
    (("PS1", "GPC1"), "PS1.GPC1"),
    (("LSST",), "LSST"),
    (("LCOGT",), "LCOGT"),
    (("SWIFT",), "SWIFT"),
    (("SWOPE",), "SWOPE"),
    (("ATLAS",), "ATLAS"),
    (("ASASSN",), "ASASSN"),
    (("DECAM",), "DECAM"),
    (("GEMINI", "NIRI"), "GEMINI.NIRI"),
    (("MAYALL", "NEWFIRM"), "MAYALL.NEWFIRM"),
    (("VISTA", "VIRCAM"), "VISTA.VIRCAM"),
]


@functools.lru_cache(maxsize=None)
def _files_by_upper_name(bpdir):
    return {f.upper(): f for f in os.listdir(bpdir)}


def find_bandpass_file(inst_filt, bpdir=None):
    """
    Path of the bundled curve for an ``INSTRUMENT_FILTER`` name.

    Parameters
    ----------
    inst_filt : str
        For example ``'WFC3_UVIS_F814W'`` or ``'JWST_NIRCAM_F150W'``. Case is
        ignored. WFC3/UVIS without a chip number means UVIS1.
    bpdir : str, optional
        Directory to search. Default is the package directory.

    Returns
    -------
    str or None
        None if the instrument or filter has no bundled curve.
    """
    bpdir = os.path.abspath(bpdir or BANDPASS_DIR)
    inst, _, filt = inst_filt.upper().replace("/", "_").rpartition("_")
    for words, prefix in _PREFIXES:
        if all(word in inst for word in words):
            files = _files_by_upper_name(bpdir)
            name = files.get(f"{prefix}.{filt}.dat".upper())
            if name is None and filt.startswith("F0"):  # F0770W means F770W
                name = files.get(f"{prefix}.F{filt[2:]}.dat".upper())
            return os.path.join(bpdir, name) if name else None
    return None


def read_bandpass(path):
    """
    Read a curve as (wavelength in Angstrom, throughput), sorted by wavelength.

    Files tabulated in microns are recognized by their wavelength values.
    """
    wave, trans = np.loadtxt(path, unpack=True)
    if wave.max() < 100.0:
        wave = wave * 1.0e4
    order = np.argsort(wave, kind="stable")
    return wave[order], trans[order]


def pivot_wavelength(wave, trans):
    """Pivot wavelength of a photon-counting throughput curve."""
    return np.sqrt(np.trapezoid(trans * wave, wave)
                   / np.trapezoid(trans / wave, wave))


def band_weights(wave, band_wave, band_trans):
    """
    Weights w for which ``w @ flux`` is the band-averaged F_nu of a spectrum.

    Parameters
    ----------
    wave : ndarray
        Wavelengths of the spectrum in Angstrom, increasing.
    band_wave, band_trans : ndarray
        Throughput curve of a photon-counting detector; only its shape matters.

    Returns
    -------
    ndarray or None
        For F_lambda in erg/s/cm^2/A, sampled at ``wave`` and linear between
        samples. None if the wavelengths do not span the bandpass.
    """
    good = np.where(band_trans > 0)[0]
    lo, hi = max(good[0] - 1, 0), min(good[-1] + 2, len(band_wave))
    band_wave, band_trans = band_wave[lo:hi], band_trans[lo:hi]

    # Throughput outside the spectrum may be ignored only if it is negligible.
    total = np.trapezoid(band_trans, band_wave)
    inside = np.clip(band_wave, wave[0], wave[-1])
    if np.trapezoid(band_trans, inside) < 0.999 * total:
        return None

    grid = np.union1d(band_wave, wave)
    grid = grid[(grid >= max(band_wave[0], wave[0]))
                & (grid <= min(band_wave[-1], wave[-1]))]
    trans = np.interp(grid, band_wave, band_trans)
    step = np.zeros(len(grid))          # trapezoid rule
    step[1:] += 0.5 * np.diff(grid)
    step[:-1] += 0.5 * np.diff(grid)
    norm = SPEED_OF_LIGHT * np.sum(step * trans / grid)

    # Share each grid point between the two samples that bracket it
    left = np.clip(np.searchsorted(wave, grid, side="right") - 1,
                   0, len(wave) - 2)
    frac = (grid - wave[left]) / (wave[left + 1] - wave[left])
    value = step * trans * grid / norm
    return (np.bincount(left, value * (1 - frac), len(wave))
            + np.bincount(left + 1, value * frac, len(wave)))


def ab_magnitudes(wave, flux, band_wave, band_trans):
    """
    AB magnitude of one or more spectra through a photon-counting bandpass.

    Parameters
    ----------
    wave : ndarray
        Wavelength in Angstrom, increasing.
    flux : ndarray
        F_lambda in erg/s/cm^2/A, shape (n_wave,) or (n_spectra, n_wave).
    band_wave, band_trans : ndarray
        Throughput curve; only its shape matters.

    Returns
    -------
    float or ndarray
        NaN if the spectra do not span the bandpass.
    """
    flux = np.asarray(flux, dtype=float)
    weights = band_weights(np.asarray(wave, dtype=float), band_wave, band_trans)
    if weights is None:
        fnu = np.full(flux.shape[:-1], np.nan)
    else:
        fnu = flux @ weights
    with np.errstate(divide="ignore"):
        mags = -2.5 * np.log10(fnu) - 48.6
    return mags if flux.ndim == 2 else float(mags)
