"""Tests for the Planck-function blackbody model."""
import os

import numpy as np
import pytest

pytest.importorskip("synphot", reason="synphot required for SED tests")
pytest.importorskip("emcee", reason="emcee required for SED tests")

from astropy import constants as const
from astropy.table import Table

from progenitors.sed import analysis
from progenitors.sed import synphot_compat as S
from progenitors.sed.blackbody import blackbody_flux, blackbody_magnitudes

FILTERS = ["WFC3_UVIS_F275W", "WFC3_UVIS_F555W", "JWST_NIRCAM_F150W",
           "JWST_NIRCAM_F300M", "JWST_MIRI_F770W", "JWST_MIRI_F2100W"]


def _fitter(*args):
    fit = analysis.sed_fitter(verbose=False)
    fit.options = fit.add_options().parse_args(["test", "blackbody", *args])
    fit.set_model_type("blackbody")
    return fit


def _table(mags, err=0.02):
    inst, filt = zip(*(name.rsplit("_", 1) for name in FILTERS))
    return Table({"mjd": np.full(len(mags), 6.0e4), "instrument": inst,
                  "filter": filt, "magnitude": mags,
                  "mag_err": np.full(len(mags), err)})


@pytest.mark.parametrize("temp", [300.0, 3500.0, 5772.0, 1.0e5])
@pytest.mark.parametrize("lum", [0.0, 5.0])
def test_total_flux_is_the_luminosity(temp, lum):
    """The integral over all wavelengths is L / (4 pi d^2) at 10 pc."""
    wave = np.geomspace(1.0e6 / temp, 1.0e12 / temp, 20000)
    total = np.trapezoid(blackbody_flux(wave, temp, lum), wave)
    expected = 10**lum * const.L_sun.cgs.value / (4 * np.pi * 3.0856776e19**2)
    assert total == pytest.approx(expected, rel=1e-4)


def test_flux_from_radius_and_planck_function():
    """A 1 Rsun, 5772 K sphere is 1 Lsun; checks the flux at one wavelength."""
    wave = np.array([1.0e4])
    h, c, k = (x.cgs.value for x in (const.h, const.c, const.k_B))
    cm = wave * 1e-8
    planck = 2 * h * c**2 / cm**5 / np.expm1(h * c / (cm * k * 5772.0))
    expected = np.pi * planck * (const.R_sun.cgs.value / 3.0856776e19)**2 * 1e-8
    assert blackbody_flux(wave, 5772.0) == pytest.approx(expected, rel=1e-3)


@pytest.mark.parametrize("temp", [300.0, 5772.0, 1.0e5])
def test_magnitudes_match_synphot(temp):
    fit = _fitter()
    names = FILTERS if temp > 1000 else FILTERS[2:]
    direct = fit.compute_blackbody_mag(names, 0.0, temp)
    synphot = fit.compute_synphot_mag(fit.create_blackbody(0.0, temp),
                                      fit.get_bandpasses(names))
    np.testing.assert_allclose(direct, synphot, atol=0.02)


def test_finite_and_monotonic_when_flux_underflows():
    """At 50 K the UV flux is below the smallest float; magnitudes are not."""
    curve = (np.linspace(1400.0, 1600.0, 50), np.ones(50))
    assert blackbody_flux(np.array([1500.0]), 50.0)[0] == 0.0
    mags = blackbody_magnitudes(np.array([20.0, 50.0, 300.0, 1000.0]), *curve)
    assert np.all(np.isfinite(mags)) and np.all(np.diff(mags) < 0)
    with pytest.raises(ValueError):
        blackbody_magnitudes(0.0, *curve)


def test_fit_model_matches_direct_calculation():
    """The splines used in fits are exact to 1 mmag over the allowed range."""
    fit = _fitter()
    fit.load_models(_table(np.zeros(len(FILTERS))))
    for lum, temp in ((-1.0, 300.0), (0.0, 471.0), (4.7, 3456.0),
                      (5.5, 30000.0), (7.0, 1.0e5)):
        np.testing.assert_allclose(
            fit.get_interpolated_mag(FILTERS, lum, temp),
            fit.compute_blackbody_mag(FILTERS, lum, temp), atol=1e-3)


def test_colors_and_filter_order():
    fit = _fitter()
    mags = fit.compute_blackbody_mag(FILTERS[:2], 1.0, 6000.0)
    swapped = fit.compute_blackbody_mag(FILTERS[1::-1], 1.0, 6000.0)
    np.testing.assert_allclose(swapped, mags[::-1])
    color = fit.compute_blackbody_mag(["-".join(FILTERS[:2])], 1.0, 6000.0)
    assert color[0] == pytest.approx(mags[0] - mags[1])


def test_fit_recovers_known_blackbody(tmp_path):
    """A fixed-seed fit to a 1 Rsun, 5772 K sphere made with synphot."""
    fit = _fitter()
    fit.dirs["backends"] = str(tmp_path) + os.sep
    sphere = S.BlackBody(5772.0) * 1.0e4  # synphot: 1 Rsun at 1 kpc
    mags = fit.compute_synphot_mag(sphere, fit.get_bandpasses(FILTERS))
    fit.phottable = _table(mags)
    fit.dm = 0.0  # at 10 pc
    fit.load_extinction(val=(0.0, 3.1))
    fit.load_models(fit.phottable)
    sample, _ = fit.run_emcee(fit.phottable, nsteps=600, nwalkers=24, seed=1)
    lum, temp = sample.reshape(600, 24, -1)[300:].reshape(-1, sample.shape[1]).T
    assert np.median(lum) == pytest.approx(0.0, abs=2 * np.std(lum))
    assert np.median(temp) == pytest.approx(5772.0, abs=2 * np.std(temp))
    assert np.std(lum) < 0.01 and np.std(temp) < 60.0
