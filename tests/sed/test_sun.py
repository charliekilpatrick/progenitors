"""
End-to-end check of the SED fitter on the Sun.

Fits the solar magnitudes in ``progenitors/sed/data/input/Sun.dat`` (Willmer
2018, plus matching synthetic values for other filters) with PHOENIX templates
and a fixed seed. The result must be log L = 0 and T_eff = 5772 K to within the
accuracy of the templates. Uses only files in the repository.
"""
import os

import numpy as np
import pytest

pytest.importorskip("synphot", reason="synphot required for SED tests")
pytest.importorskip("emcee", reason="emcee required for SED tests")

from scipy.optimize import least_squares

from progenitors.sed import analysis, constants
from progenitors.sed import synphot_compat as S
from progenitors.sed.bandpasses import (ab_magnitudes, find_bandpass_file,
                                        pivot_wavelength, read_bandpass)

SUN_TEFF = 5772.0  # K, IAU 2015 nominal value
SEED = 42
NWALKERS = 32
NSTEPS = 400
NBURN = 200

# Median and standard deviation of log L, T_eff (K) and scatter (mag) from the
# chain above. A fixed seed fixes the starting walkers and every later step, so
# these only change if the data, templates or fitter change.
EXPECTED_MEDIAN = (0.007966891902, 5763.398220566, 0.025804304577)
EXPECTED_STD = (0.000789733919, 3.458949273, 0.001818494329)

# Uncertainties that the walkers cannot see, because they move all filters
# together. Neither uses the known solar values.
CALIBRATION_MAG = 0.02  # solar spectrum flux scale, Willmer (2018)
LIBRARY_TEFF = 50.0     # K, std of T_eff fitted to Sun.dat below 2.4 micron with
                        # PHOENIX (5753), Kurucz (5751) and Pickles (5662)

# Every imaging filter, without ramps, polarizers, dispersers or quad filters
SPACE_FILTERS = {
    "WFPC2": """F122M F130LP F157W F160BW F165LP F170W F185W F218W F255W F300W
        F336W F343N F375N F380W F390N F410M F437N F439W F450W F467M F469N F487N
        F502N F547M F555W F569W F588N F606W F622W F631N F656N F658N F673N F675W
        F702W F785LP F791W F814W F850LP F953N F1042M""",
    "ACS_WFC": """F435W F475W F502N F550M F555W F606W F625W F658N F660N F775W
        F814W F850LP F892N""",
    "ACS_HRC": """F220W F250W F330W F344N F435W F475W F502N F550M F555W F606W
        F625W F658N F660N F775W F814W F850LP F892N""",
    "ACS_SBC": "F115LP F122M F125LP F140LP F150LP F165LP",
    "WFC3_UVIS": """F200LP F218W F225W F275W F280N F300X F336W F343N F350LP
        F373N F390M F390W F395N F410M F438W F467M F469N F475W F475X F487N F502N
        F547M F555W F600LP F606W F621M F625W F631N F645N F656N F657N F658N F665N
        F673N F680N F689M F763M F775W F814W F845M F850LP F953N""",
    "WFC3_IR": """F098M F105W F110W F125W F126N F127M F128N F130N F132N F139M
        F140W F153M F160W F164N F167N""",
    "JWST_NIRCAM": """F070W F090W F115W F140M F150W F150W2 F162M F164N F182M
        F187N F200W F210M F212N F250M F277W F300M F322W2 F323N F335M F356W F360M
        F405N F410M F430M F444W F460M F466N F470N F480M""",
    "JWST_MIRI": """F560W F770W F1000W F1065C F1130W F1140C F1280W F1500W F1550C
        F1800W F2100W F2300C F2550W""",
    "ROMAN_WFI": "F062 F087 F106 F129 F146 F158 F184 F213",
    "EUCLID_VIS": "VIS",
    "EUCLID_NISP": "Y J H",
}


def _fitter(backend_dir):
    """A sed_fitter loaded with the Sun and the PHOENIX templates."""
    fit = analysis.sed_fitter(verbose=False)
    fit.options = fit.add_options().parse_args(
        ["Sun", "phoenix", "--use-variance"])
    fit.dirs["backends"] = str(backend_dir) + os.sep
    fit.set_model_type("phoenix")
    fit.import_phottable(fit.parse_photfile("Sun"))
    fit.load_extinction()
    fit.load_models(fit.phottable)
    return fit


@pytest.fixture(scope="module")
def solar_fit(tmp_path_factory):
    """Post-burn-in chain of the fixed-seed solar fit, (step, walker, param)."""
    fit = _fitter(tmp_path_factory.mktemp("sun"))
    sample, prob = fit.run_emcee(fit.phottable, nsteps=NSTEPS,
                                 nwalkers=NWALKERS, seed=SEED)
    assert sample.shape == (NSTEPS * NWALKERS, 3)
    assert np.all(np.isfinite(prob[NBURN * NWALKERS:]))
    return fit, sample.reshape(NSTEPS, NWALKERS, 3)[NBURN:]


@pytest.mark.parametrize("instrument", sorted(SPACE_FILTERS))
def test_space_filters_have_curves(instrument):
    """All HST, JWST, Roman and Euclid imaging filters are bundled."""
    for filt in SPACE_FILTERS[instrument].split():
        path = find_bandpass_file(f"{instrument}_{filt}")
        assert path is not None, f"no curve for {instrument} {filt}"
        wave, trans = read_bandpass(path)
        assert 1.0e3 < pivot_wavelength(wave, trans) < 3.0e5
        assert np.all(trans >= 0) and trans.max() > 0


def test_filter_names_ignore_case():
    """Curves are found on case-sensitive file systems whatever the case."""
    for name in ("LCOGT_B", "LCOGT_g", "SWOPE_V", "VISTA_VIRCAM_KS",
                 "PS1_GPC1_R", "ASASSN_V", "wfc3_uvis_f814w"):
        assert find_bandpass_file(name) is not None, name
    assert find_bandpass_file("WFC3_UVIS_F999W") is None
    # Zero-padded names, without breaking filters that really start with F0
    assert find_bandpass_file("JWST_MIRI_F0770W").endswith("F770W.dat")
    assert find_bandpass_file("JWST_NIRCAM_F070W").endswith("F070W.dat")


def test_niri_wavelength_units():
    """NIRI files are a mix of micron and Angstrom tables."""
    for filt, micron in (("Y", 1.02), ("J", 1.25), ("H", 1.64),
                         ("KCONT", 2.09)):
        curve = read_bandpass(find_bandpass_file(f"GEMINI_NIRI_{filt}"))
        assert pivot_wavelength(*curve) / 1e4 == pytest.approx(micron, rel=0.03)


@pytest.mark.parametrize("name", ["WFC3_UVIS_F555W", "ROMAN_WFI_F129",
                                  "JWST_MIRI_F770W"])
def test_ab_magnitudes_match_synphot(name):
    """The fast photometry used for the grid agrees with synphot."""
    wave = np.geomspace(1.0e3, 4.0e5, 6000)
    flux = 1.0e13 / wave**5 / np.expm1(1.4387769e8 / (wave * SUN_TEFF))
    curve = read_bandpass(find_bandpass_file(name))
    expected = S.Observation(S.ArraySpectrum(wave, flux),
                             S.ArrayBandpass(*curve),
                             binset=10.0 + 10.0 * np.arange(29650))
    assert ab_magnitudes(wave, flux, *curve) == pytest.approx(
        expected.effstim("abmag"), abs=0.005)


def test_solar_luminosity_constant():
    """1 Lsun at 10 pc is an absolute bolometric magnitude of 4.74."""
    flux_mbol_zero = 2.518021002e-5  # erg/s/cm2, IAU 2015 Resolution B2
    mbol = -2.5 * np.log10(constants.SOLAR_FLUX_10PC / flux_mbol_zero)
    assert mbol == pytest.approx(4.74, abs=0.001)


def test_solar_magnitudes_match_templates(tmp_path):
    """Sun.dat agrees, filter by filter, with a 5772 K, 1 Lsun template."""
    fit = _fitter(tmp_path)
    _, names, mag, _ = fit.get_fit_parameters(fit.phottable)
    assert len(names) > 200
    pivot = np.array([pivot_wavelength(*read_bandpass(find_bandpass_file(n)))
                      for n in names])
    resid = mag - fit.compute_template_mag(names, 0.0, SUN_TEFF)
    assert np.all(np.isfinite(resid))
    # Below 3800 A the templates are less accurate and lines matter more
    optical_ir = pivot > 3800
    assert np.std(resid[optical_ir]) < 0.04
    assert np.max(np.abs(resid[optical_ir])) < 0.25


def test_recovers_solar_luminosity_and_temperature(solar_fit):
    """The fit gives the Sun, and the walkers agree with each other."""
    _, chain = solar_fit
    lum, temp, scatter = np.median(chain, axis=(0, 1))

    assert lum == pytest.approx(0.0, abs=0.02)            # 5% in luminosity
    assert temp == pytest.approx(SUN_TEFF, abs=100.0)     # 1.7%
    radius = np.sqrt(10**lum) * (SUN_TEFF / temp)**2
    assert radius == pytest.approx(1.0, abs=0.04)
    assert scatter < 0.05                                 # template mismatch, mag

    # Converged: the two halves of the chain agree and the posterior is narrow
    half = len(chain) // 2
    first, second = (np.median(c, axis=(0, 1)) for c in (chain[:half],
                                                         chain[half:]))
    assert abs(first[0] - second[0]) < 0.002
    assert abs(first[1] - second[1]) < 5.0
    assert np.std(chain[:, :, 0]) < 0.005
    assert np.std(chain[:, :, 1]) < 25.0


def test_fixed_seed_gives_expected_values(solar_fit):
    """Values and uncertainties are the same on every run and machine."""
    _, chain = solar_fit
    assert np.median(chain, axis=(0, 1)) == pytest.approx(
        np.array(EXPECTED_MEDIAN), rel=1e-6)
    assert np.std(chain, axis=(0, 1)) == pytest.approx(
        np.array(EXPECTED_STD), rel=1e-6)


def _jackknife_errors(fit, scatter, nblocks=8):
    """
    Errors on log L and T_eff from refits that each omit a wavelength range.

    Template errors are shared by filters at similar wavelengths, so the
    walkers, which treat filters as independent, understate the uncertainty.
    """
    _, names, mag, err = fit.get_fit_parameters(fit.phottable)
    pivot = [pivot_wavelength(*read_bandpass(find_bandpass_file(n)))
             for n in names]
    sigma = np.hypot(err, scatter)
    blocks = np.array_split(np.argsort(pivot), nblocks)

    def refit(omit):
        keep = np.setdiff1d(np.arange(len(mag)), omit)
        def resid(par):
            model = fit.compute_template_mag(names, par[0], 1e3 * par[1])
            return ((mag - model) / sigma)[keep]
        return least_squares(resid, [0.1, 5.5], x_scale=[0.01, 0.1]).x

    par = np.array([refit(b) for b in blocks]) * [1.0, 1e3]
    return np.sqrt((nblocks - 1) * np.var(par, axis=0))


def test_uncertainties_cover_the_sun(solar_fit):
    """The Sun is within the full uncertainty, which is not overly large."""
    fit, chain = solar_fit
    lum, temp, scatter = np.median(chain, axis=(0, 1))
    jack = _jackknife_errors(fit, scatter)
    assert np.all(jack > np.std(chain, axis=(0, 1))[:2])

    lum_err = np.hypot(jack[0], 0.4 * CALIBRATION_MAG)
    temp_err = np.hypot(jack[1], LIBRARY_TEFF)
    assert lum_err < 0.015
    assert temp_err < 80.0
    assert abs(lum) < lum_err
    assert abs(temp - SUN_TEFF) < temp_err


def test_fixed_seed_is_reproducible(tmp_path):
    """Equal seeds give identical chains and different seeds do not."""
    chains = []
    for i, seed in enumerate((SEED, SEED, SEED + 1)):
        backend = tmp_path / str(i)
        backend.mkdir()
        fit = _fitter(backend)
        chains.append(fit.run_emcee(fit.phottable, nsteps=5, nwalkers=8,
                                    seed=seed)[0])
    np.testing.assert_array_equal(chains[0], chains[1])
    assert not np.array_equal(chains[0], chains[2])
