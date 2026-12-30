"""
Blackbody spectra and magnitudes from the Planck function.

A blackbody of luminosity L at distance d has
F_lambda = L / (4 pi d^2) * pi B_lambda(T) / (sigma T^4), so its scale follows
from L alone and no numerical normalization is needed.
"""
import numpy as np
from astropy import constants as const

from .bandpasses import SPEED_OF_LIGHT
from .constants import SOLAR_FLUX_10PC

# Second radiation constant hc/k in Angstrom K
HC_K = (const.h * const.c / const.k_B).to('Angstrom K').value


def _scaled_flux(wave, temp):
    """Flux divided by exp(-x0), and x0, the smallest hc/(lambda k T)."""
    x = HC_K / (wave * np.asarray(temp, dtype=float)[..., None])
    x0 = x.min(axis=-1)
    flux = (15.0 / np.pi**4 * SOLAR_FLUX_10PC / wave * x**4
            * np.exp(x0[..., None] - x) / -np.expm1(-x))
    return flux, x0


def blackbody_flux(wave, temp, lum=0.0):
    """
    Flux of a blackbody at 10 pc in erg/s/cm^2/Angstrom.

    Parameters
    ----------
    wave : ndarray
        Wavelength in Angstrom.
    temp : float or ndarray
        Temperature in K; an array adds a leading axis to the result.
    lum : float
        log10 of the bolometric luminosity in Lsun.
    """
    flux, x0 = _scaled_flux(np.asarray(wave, dtype=float), temp)
    return 10.0**lum * flux * np.exp(-x0)[..., None]


def blackbody_magnitudes(temp, band_wave, band_trans):
    """
    Absolute AB magnitude of a 1 Lsun blackbody through a bandpass.

    The Wien exponential is taken out before integrating, so the result is
    finite even where the flux itself would underflow to zero.

    Parameters
    ----------
    temp : float or ndarray
        Temperature in K.
    band_wave, band_trans : ndarray
        Photon-counting throughput curve, wavelength in Angstrom.
    """
    if np.any(np.asarray(temp) <= 0):
        raise ValueError('blackbody temperature must be positive')
    good = np.where(band_trans > 0)[0]
    lo, hi = max(good[0] - 1, 0), min(good[-1] + 2, len(band_wave))
    band_wave, band_trans = band_wave[lo:hi], band_trans[lo:hi]
    # Broad filters with few samples need extra points to follow the spectrum
    wave = np.union1d(band_wave, np.geomspace(band_wave[0], band_wave[-1], 1000))
    wave = np.clip(wave, band_wave[0], band_wave[-1])
    trans = np.interp(wave, band_wave, band_trans)
    flux, x0 = _scaled_flux(wave, temp)
    fnu = (np.trapezoid(flux * trans * wave, wave)
           / (SPEED_OF_LIGHT * np.trapezoid(trans / wave, wave)))
    return -2.5 * np.log10(fnu) - 48.6 + 2.5 / np.log(10) * x0
