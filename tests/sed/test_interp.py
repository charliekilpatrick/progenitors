"""Tests for progenitors.sed.interp and the bundled model grids."""
import os

import numpy as np
import pytest

from progenitors.sed.interp import Interp2d, load_models, save_models

X = np.linspace(0.0, 2.0, 9)
Y = np.linspace(1.0, 3.0, 11)
Z = X**2 + 3.0 * Y[:, None]  # shape (len(Y), len(X))


def test_values_and_shapes():
    f = Interp2d(X, Y, Z, kind='cubic')
    assert f(0.7, 2.1).item() == pytest.approx(0.49 + 6.3)
    assert f(X[:4], 2.0).shape == (4,)
    assert f(X[:4], Y[:3]).shape == (3, 4)
    backwards = Interp2d(X[::-1], Y, Z[:, ::-1], kind='cubic')
    assert backwards(0.7, 2.1) == pytest.approx(f(0.7, 2.1))


def test_save_and_load(tmp_path):
    path = str(tmp_path / 'grid.pkl')
    save_models({'F': Interp2d(X, Y, Z)}, path)
    assert load_models(path)['F'](1.0, 2.0) == pytest.approx(7.0)


def test_failed_save_keeps_existing_file(tmp_path):
    path = str(tmp_path / 'grid.pkl')
    save_models({'F': 1}, path)
    with pytest.raises(Exception):
        save_models({'F': lambda: None}, path)  # cannot be pickled
    assert load_models(path) == {'F': 1}
    assert os.listdir(tmp_path) == ['grid.pkl']


def test_bundled_rsg_grid():
    """Stored red supergiant grids can be evaluated; L scales the flux."""
    pytest.importorskip('synphot')
    pytest.importorskip('emcee')
    from progenitors.sed import analysis
    fit = analysis.sed_fitter(verbose=False)
    grid = load_models(fit.dirs['data'] + fit.files['rsg']['interp'])
    model = grid['JWST_NIRCAM_F150W']
    faint, bright = (model((0.5, lum, 3500.0, 1000.0)).item()
                     for lum in (1e4, 1e5))
    assert faint - bright == pytest.approx(2.5, abs=0.05)
