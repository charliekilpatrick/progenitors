"""
The same fit with every SED model, for two stars with measured properties.

Each model is fitted to the Sun (``Sun.dat``) or gamma Draconis
(``GamDra.dat``, K5 III) with the same filters, walkers, steps and seed, so the
results can be compared with each other and with the measured luminosity and
effective temperature. The RSG models are limited to 2600-4500 K and
log L > 2.5, so they are only fitted to gamma Draconis. To see the results::

    pytest tests/sed/test_model_comparison.py -k fit -rP

Filters have pivots of 0.5-2.5 micron, the range that all models cover and where
the RSG models suit a K giant (see test_blue_magnitudes_depend_on_gravity).
PHOENIX and Pickles use the gravity of gamma Draconis. The RSG models are tested
to 25 micron against DUSTY and PHOENIX instead. MIST and BPASS cannot
be fitted, so only their tables or lookups are tested. GRAMS is not implemented.
"""
import glob
import os

import numpy as np
import pytest

pytest.importorskip("synphot", reason="synphot required for SED tests")
pytest.importorskip("emcee", reason="emcee required for SED tests")

from astropy.io import ascii
from astropy.table import Table

from progenitors.sed import analysis, dust
from progenitors.sed.bandpasses import (band_weights, find_bandpass_file,
                                        pivot_wavelength, read_bandpass)

SEED = 42
NWALKERS = 32
NSTEPS = 400
NBURN = 200

# log L and T_eff (K). Sun: IAU 2015. Gamma Draconis: Baines et al. (2021), from
# its angular diameter, bolometric flux and parallax; errors 0.015 and 34 K.
STARS = {"Sun": (0.0, 5772.0), "GamDra": (2.776, 3964.0)}

LOGG = "1.55"   # gamma Draconis

RSG = {f"rsg_{comp}_{width}": ["--dust-comp", comp, "--dust-width", width]
       for comp in ("sil", "grp") for width in ("2", "10")}
ARGS = {"blackbody": [], "pickles": [], "phoenix": [],
        "rsg_no_dust": ["--notau"], **RSG}

# (log L, T_eff) from the fixed-seed fits
EXPECTED = {
    ("Sun", "blackbody"): (0.013, 5571), ("Sun", "pickles"): (0.003, 5642),
    ("Sun", "phoenix"): (0.003, 5704),
    ("GamDra", "blackbody"): (2.786, 3498),
    ("GamDra", "pickles"): (2.768, 4031),
    ("GamDra", "phoenix"): (2.769, 4004),
    ("GamDra", "rsg_no_dust"): (2.760, 3962),
}

BROADBAND = ["WFC3_UVIS_F438W", "WFC3_UVIS_F555W", "WFC3_UVIS_F814W",
             "WFC3_IR_F110W", "WFC3_IR_F160W", "JWST_NIRCAM_F200W",
             "JWST_NIRCAM_F277W", "JWST_NIRCAM_F444W", "JWST_MIRI_F770W",
             "JWST_MIRI_F1500W", "JWST_MIRI_F2550W"]


def _fitter(model, star="test", *args):
    fit = analysis.sed_fitter(verbose=False)
    name = "rsg" if model.startswith("rsg") else model
    fit.options = fit.add_options().parse_args(
        [star, name, *ARGS[model], *args])
    fit.set_model_type(name, notau=fit.options.notau)
    return fit


def _table(names, mags=0.0, err=0.02):
    inst, filt = zip(*(name.rsplit("_", 1) for name in names))
    return Table({"mjd": np.full(len(names), 6.0e4), "instrument": inst,
                  "filter": filt, "magnitude": np.zeros(len(names)) + mags,
                  "mag_err": np.full(len(names), err)})


def _pivot(name):
    return pivot_wavelength(*read_bandpass(find_bandpass_file(name)))


def _load_star(fit, star, min_pivot):
    """Load the photometry that every model covers, and the model grid."""
    table = fit.import_phottable(fit.parse_photfile(star))
    covered = np.linspace(3500.0, 25000.0, 3000)
    keep = []
    for row in table:
        curve = read_bandpass(find_bandpass_file(fit.get_inst_filt(row)))
        keep.append(band_weights(covered, *curve) is not None
                    and pivot_wavelength(*curve) > min_pivot)
    fit.phottable = table[keep]
    fit.load_extinction()
    fit.load_models(fit.phottable)
    return fit.get_fit_parameters(fit.phottable)[1:]


def _fit_star(model, star, folder):
    """Post-burn-in samples {parameter: (step, walker)} and the fitter."""
    args = ["--logg", LOGG] if (
        star == "GamDra" and model in ("phoenix", "pickles")) else []
    fit = _fitter(model, star, "--use-variance", *args)
    fit.dirs["backends"] = str(folder) + os.sep
    names, _, _ = _load_star(fit, star, 5000.0)
    assert len(names) > 120
    sample, _ = fit.run_emcee(fit.phottable, nsteps=NSTEPS, nwalkers=NWALKERS,
                              seed=SEED)
    chain = sample.reshape(NSTEPS, NWALKERS, -1)[NBURN:]
    samples = dict(zip(fit.model_fit_params, np.moveaxis(chain, 2, 0)))
    lum, temp = STARS[star]
    print(f"RESULT {star} {model}: "
          f"log L {np.median(samples['luminosity']):.3f} ({lum:.3f}), "
          f"T {np.median(samples['temperature']):.0f} ({temp:.0f}) K, "
          f"scatter {np.median(samples['variance']):.3f} mag, "
          f"{len(names)} filters")
    return samples


# Fits to stars with measured properties

@pytest.mark.parametrize("star,model", EXPECTED)
def test_fit_recovers_measured_star(star, model, tmp_path):
    """Every model without dust gives the measured luminosity and T_eff."""
    samples = _fit_star(model, star, tmp_path)
    lum = np.median(samples["luminosity"])
    temp = np.median(samples["temperature"])
    true_lum, true_temp = STARS[star]

    assert lum == pytest.approx(true_lum, abs=0.04)         # 10%
    if model == "blackbody":
        # Lines and molecules remove blue light, so a color temperature is
        # below T_eff, by more in a cooler star
        assert 0.85 < temp / true_temp < 1.0
        assert np.median(samples["variance"]) < 0.15
    else:
        assert temp == pytest.approx(true_temp, rel=0.03)
        assert np.median(samples["variance"]) < 0.10

    half = NSTEPS // 4
    first, second = (np.median(samples["temperature"][s])
                     for s in (slice(None, half), slice(half, None)))
    assert abs(first - second) < 25.0                       # converged

    expected_lum, expected_temp = EXPECTED[star, model]     # unchanged
    assert lum == pytest.approx(expected_lum, abs=0.003)
    assert temp == pytest.approx(expected_temp, abs=10.0)


@pytest.mark.parametrize("model", RSG)
def test_fit_dusty_rsg_to_star_without_dust(model, tmp_path):
    """
    With dust free, the RSG models still give the measured star.

    T_eff is less certain than without dust, because a hotter star with a little
    hot dust looks almost the same as a cooler one without.
    """
    samples = _fit_star(model, "GamDra", tmp_path)
    assert np.median(samples["luminosity"]) == pytest.approx(2.776, abs=0.04)
    assert np.median(samples["temperature"]) == pytest.approx(3964, rel=0.05)
    assert np.median(samples["variance"]) < 0.08
    assert np.median(samples["tau_V"]) < 1.0


@pytest.mark.parametrize("model", RSG)
def test_fit_recovers_dusty_rsg(model, tmp_path):
    """Fits recover a dusty RSG whose magnitudes were made with synphot."""
    truth = dict(tau_V=2.0, luminosity=5.0, temperature=3500.0,
                 dust_temp=900.0)
    fit = _fitter(model)
    fit.dirs["backends"] = str(tmp_path) + os.sep
    fit.phottable = _table(BROADBAND, fit.compute_rsg_mag(
        BROADBAND, *truth.values()), err=0.02)
    fit.dm = 0.0
    fit.load_extinction(val=(0.0, 3.1))
    fit.load_models(fit.phottable)
    sample, _ = fit.run_emcee(fit.phottable, nsteps=1500, nwalkers=NWALKERS,
                              seed=SEED)
    chain = sample.reshape(1500, NWALKERS, -1)[750:].reshape(-1, 4)
    for name, values in zip(fit.model_fit_params, chain.T):
        low, high = np.percentile(values, [2.5, 97.5])
        print(f"RESULT {model} {name}: {np.median(values):.3f} "
              f"({low:.3f}-{high:.3f}), true {truth[name]}")
        assert low < truth[name] < high, name
    assert np.std(chain[:, 1]) < 0.03
    assert np.std(chain[:, 2]) < 150.0


# Magnitudes that the fits use

@pytest.mark.parametrize("model", RSG)
def test_rsg_grid_matches_synphot(model):
    """The interpolated grid agrees with models computed one at a time."""
    fit = _fitter(model)
    fit.load_models(_table(BROADBAND))
    rng = np.random.default_rng(1)
    for _ in range(12):
        theta = (10**rng.uniform(-3, np.log10(fit.bounds["tau_V"][1])),
                 rng.uniform(2.5, 5.8), rng.uniform(2600, 4500),
                 rng.uniform(500, 1500))
        np.testing.assert_allclose(
            fit.get_interpolated_mag(BROADBAND, *theta),
            fit.compute_rsg_mag(BROADBAND, *theta), atol=0.08,
            err_msg=str(theta))


@pytest.mark.parametrize("model", RSG)
def test_dust_attenuation_increases_with_tau(model):
    """The dust formulas are only valid for the tau_V that fits allow."""
    fit = _fitter(model)
    shell = dust.get_shell(fit._rsg_dust_model())
    atten = [shell.attenuation(tau)
             for tau in np.geomspace(*fit.bounds["tau_V"], 80)]
    assert np.all(np.diff(atten, axis=0) > 0)


@pytest.mark.parametrize("model", RSG)
def test_rsg_dust_matches_dusty(model):
    """Shell magnitudes agree with DUSTY radiative transfer to 25 micron."""
    ref = ascii.read(os.path.join(os.path.dirname(__file__), "data",
                                  "dusty_reference.dat"))
    names = ref.colnames[4:]
    curves = [read_bandpass(find_bandpass_file(name)) for name in names]
    key = _fitter(model)._rsg_dust_model()
    ref = ref[(ref["comp"] == {"s": "sil", "g": "grf"}[key[0]])
              & (ref["width"] == int(key[1:]))]
    diff = []
    for row in ref:
        mags = dust.rsg_magnitudes([0.0, row["tau_V"]], [3400.0],
                                   [row["dust_temp"]], curves, key)[:, 0, 0]
        diff.append(mags[1] - mags[0] - np.array([row[n] for n in names]))
    diff = np.array(diff)
    thin = ref["tau_V"] < 2.5
    assert np.abs(diff[thin]).max() < 0.12
    assert np.sqrt(np.mean(diff[~thin]**2)) < 0.12
    assert np.abs(diff[~thin]).max() < 0.4


def test_dust_emits_the_light_it_absorbs():
    """The luminosity does not depend on the dust."""
    for key in ("s2", "s10", "g2", "g10"):
        for tau in (0.0, 0.1, 3.0, 15.0):
            spec = dust.get_ext_bb([tau, 1.0e5, 3500.0, 800.0], dust_model=key)
            total = np.trapezoid(np.asarray(spec.flux), dust.model_wave)
            assert total == pytest.approx(1.0e5 * dust.FLUX_SCALE, rel=0.005)
            emitted = dust.get_ext_bb([tau, 1.0e5, 3500.0, 800.0],
                                      dust_model=key, sptype="b")
            assert np.trapezoid(np.asarray(emitted.flux), dust.model_wave) == (
                pytest.approx(dust.get_bb_lum([tau, 1.0e5, 3500.0, 800.0],
                                              dust_model=key)
                              * dust.FLUX_SCALE, rel=1e-6))


def test_rsg_filters_outside_models_are_not_used(capsys):
    names = ["WFC3_UVIS_F814W", "JWST_MIRI_F2550W", "WFC3_UVIS_F225W"]
    fit = _fitter("rsg_sil_2")
    fit.load_models(_table(names))
    mags = fit.get_interpolated_mag(names, 1.0, 5.0, 3500.0, 900.0)
    assert np.all(np.isfinite(mags[:2])) and np.isnan(mags[2])
    out = capsys.readouterr().out
    assert "WFC3_UVIS_F225W" in out and "F2550W" not in out


def test_rsg_covers_all_filters_of_2026sqf():
    """Photometry from F150W to F2550W, with limits at F2100W and F2550W."""
    fit = _fitter("rsg_sil_2", "2026sqf")
    fit.phottable = fit.import_phottable(fit.parse_photfile("2026sqf"))
    fit.load_models(fit.phottable)
    names = [fit.get_inst_filt(row) for row in fit.phottable]
    assert "JWST_MIRI_F2550W" in names
    assert np.all(np.isfinite(
        fit.get_interpolated_mag(names, 1.0, 5.0, 3500.0, 900.0)))


def test_rsg_without_dust_matches_low_gravity_phoenix():
    """
    Two independent supergiant models agree from 0.8 to 25 micron.

    With --notau there must be no dust at all: tau_V = 0.01 of silicate already
    adds 0.3 mag beyond 10 micron to a hot star.
    """
    names = BROADBAND[2:] + ["JWST_MIRI_F1000W"]
    rsg, phoenix = _fitter("rsg_no_dust"), _fitter("phoenix", "test",
                                                   "--logg", "0")
    for fit in (rsg, phoenix):
        fit.load_models(_table(names))
    for temp in (3500.0, 3800.0, 4200.0, 4500.0):
        np.testing.assert_allclose(
            rsg.get_interpolated_mag(names, 5.0, temp),
            phoenix.compute_template_mag(names, 5.0, temp), atol=0.15)


def test_phoenix_gravity():
    """Magnitudes are linear in log g between the bundled grids."""
    def mags(*args):
        fit = _fitter("phoenix", "test", *args)
        fit.load_models(_table(BROADBAND))
        return fit.compute_template_mag(BROADBAND, 4.0, 3750.0)
    np.testing.assert_allclose(mags(), mags("--logg", "4.5"))
    np.testing.assert_allclose(
        mags("--logg", "2.25"),
        0.5 * (mags("--logg", "1.5") + mags("--logg", "3.0")))
    with pytest.raises(ValueError, match="logg"):
        mags("--logg", "6")


def test_pickles_luminosity_classes():
    for logg, classes in (("0", "I"), ("1.5", "III"), ("4.5", "V")):
        fit = _fitter("pickles", "test", "--logg", logg)
        data = fit.load_pickles_data()
        assert all(str(t).endswith(classes) for t in data["sptype"])
        low, high = fit.bounds["temperature"]
        assert low == data["temp"].min() and high == data["temp"].max()
    assert len(_fitter("pickles").load_pickles_data()) > 60


def test_saved_samples_depend_on_gravity_and_model_version(tmp_path,
                                                           monkeypatch):
    """Samples of a different model must not be continued."""
    def name(model, *args):
        fit = _fitter(model, "test", *args)
        fit.dirs["backends"] = str(tmp_path) + os.sep
        return fit.load_backend(fit.model_type, _table(BROADBAND, 20.0)).name
    assert name("phoenix") != name("phoenix", "--logg", "1.5")
    assert name("phoenix", "--logg", "0") != name("phoenix", "--logg", "1.5")
    old = name("rsg_sil_2")
    assert old == name("rsg_sil_2")
    monkeypatch.setitem(analysis.MODEL_VERSIONS, "rsg", 99)
    assert old != name("rsg_sil_2")


def test_pickles_magnitudes_match_spectra():
    """At the temperature of a spectrum, the fit uses that spectrum."""
    names = BROADBAND[:6]
    fit = _fitter("pickles")
    fit.load_models(_table(BROADBAND))
    data = fit.load_pickles_data()
    temps, counts = np.unique(data["temp"], return_counts=True)
    for temp in temps[counts == 1][::8]:
        direct = fit.compute_synphot_mag(fit.create_pickles(5.0, temp),
                                         fit.get_bandpasses(names))
        np.testing.assert_allclose(
            fit.get_interpolated_mag(names, 5.0, temp), direct, atol=0.01)
    # The spectra end at 2.5 micron
    assert np.isnan(fit.get_interpolated_mag(["JWST_MIRI_F770W"], 5.0, 5000.0))


def test_models_agree_at_the_same_luminosity_and_temperature():
    """
    Blackbody, Pickles, PHOENIX and RSG magnitudes at 4009 K.

    This is the temperature of the Pickles K5 III spectrum. The library mixes
    luminosity classes, and its K7 V spectrum, 10 K cooler, is 0.3 mag fainter
    at 2 micron.
    """
    names = BROADBAND[2:6]
    data = _fitter("pickles").load_pickles_data()
    temp = data["temp"][data["sptype"] == "K5III"][0]
    assert temp == pytest.approx(4009, abs=1)
    mags = {}
    for model in ("blackbody", "pickles", "phoenix", "rsg_no_dust"):
        fit = _fitter(model)
        fit.load_models(_table(names))
        mags[model] = fit.compute_model_mag(names, [4.0, temp],
                                            extinction=(0.0, 3.1))[0] - fit.dm
    for model in ("pickles", "phoenix"):
        np.testing.assert_allclose(mags[model], mags["rsg_no_dust"], atol=0.1)
    np.testing.assert_allclose(mags["blackbody"], mags["rsg_no_dust"], atol=0.5)


def test_blue_magnitudes_depend_on_gravity():
    """
    At 0.40-0.45 micron, PHOENIX needs the gravity of the star.

    The default dwarf gravity is 0.4 mag too bright for a K giant and the RSG
    models, which are for supergiants, are too faint. With log g = 1.55 PHOENIX
    agrees. The comparison of all models therefore leaves out blue filters.
    """
    resid = {}
    for model, args in (("phoenix", []), ("phoenix", ["--logg", LOGG]),
                        ("rsg_no_dust", [])):
        fit = _fitter(model, "GamDra", *args)
        names, mag, _ = _load_star(fit, "GamDra", 4000.0)
        model_mag = fit.compute_model_mag(names, STARS["GamDra"],
                                          extinction=(0.0, 3.1))[0]
        resid[model, bool(args)] = np.asarray(mag) - model_mag
    pivot = np.array([_pivot(name) for name in names])
    blue, red = pivot < 4500, pivot > 5300
    assert np.median(resid["phoenix", False][blue]) > 0.3
    assert np.median(resid["rsg_no_dust", False][blue]) < -0.15
    assert abs(np.median(resid["phoenix", True][blue])) < 0.08
    assert np.std(resid["phoenix", True][red]) < 0.05
    for values in resid.values():
        assert np.std(values[red]) < 0.12


# Models that cannot be fitted

def test_mist_magnitudes_match_templates():
    """MIST WFC3 magnitudes agree with PHOENIX at the same log L and T_eff."""
    names = BROADBAND[1:5]
    fit = _fitter("phoenix")
    fit.load_models(_table(names))
    to_vega = [fit.get_ab_to_vega(fit.inst_filt_to_bandpass(n)) for n in names]
    files = sorted(glob.glob(fit.dirs["mist"] + "FEH_0000/WFC3/*.cmd"))
    diff = []
    for path in files[:12:4]:
        track = ascii.read(path, header_start=14)
        temp = 10**np.asarray(track["log_Teff"])
        for i in np.where((temp > 4500) & (temp < 6900))[0][::7]:
            template = fit.compute_template_mag(names, track["log_L"][i],
                                                temp[i])
            diff.append([track[n][i] for n in names] - (template + to_vega))
    assert len(diff) > 20
    assert np.all(np.abs(np.median(diff, axis=0)) < 0.12)
    assert np.all(np.std(diff, axis=0) < 0.05)


def test_bpass_lookup():
    """compute_bpass_mag returns the closest model; 99 means no flux."""
    fit = _fitter("blackbody")
    fit.models = Table({"mass": [10.0, 10.0, 20.0], "ratio": [0.1, 0.5, 0.5],
                        "period": [1.0, 1.0, 2.0], "A": [-5.0, -6.0, -7.0],
                        "B": [-4.0, 99.0, -6.5]})
    assert fit.compute_bpass_mag(["A", "B"], 11.0, 0.2, 1.4) == [-5.0, -4.0]
    mags = fit.compute_bpass_mag(["B", "A"], 12.0, 0.6, 3.0)
    assert np.isnan(mags[0]) and mags[1] == -6.0
