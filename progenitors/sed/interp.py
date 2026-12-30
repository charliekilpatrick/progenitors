"""Two-dimensional interpolation and storage of model grids."""
import importlib
import os
import pickle
import sys

import numpy as np
from scipy.interpolate import RectBivariateSpline, RegularGridInterpolator

# Older grids refer to a module that some SciPy versions no longer include
for _name in ('array_api_compat', 'array_api_compat.numpy'):
    try:
        importlib.import_module('scipy._lib.' + _name)
    except ImportError:
        try:
            sys.modules['scipy._lib.' + _name] = importlib.import_module(_name)
        except ImportError:
            pass


class Interp2d:
    """
    Replacement for ``scipy.interpolate.interp2d``, removed in SciPy 1.14.

    Parameters
    ----------
    x, y : array-like
        Grid coordinates, monotonic.
    z : array-like
        Values with shape (len(y), len(x)).
    kind : str
        'linear', 'cubic' or 'quintic'.

    Notes
    -----
    Outside the grid the value at the nearest edge is returned.
    """

    def __init__(self, x, y, z, kind='linear'):
        order = {'linear': 1, 'cubic': 3, 'quintic': 5}[kind]
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        z = np.asarray(z, dtype=float)
        if x[0] > x[-1]:
            x, z = x[::-1], z[:, ::-1]
        if y[0] > y[-1]:
            y, z = y[::-1], z[::-1, :]
        self._spline = RectBivariateSpline(y, x, z, kx=order, ky=order)

    def __call__(self, xi, yi):
        out = self._spline(np.atleast_1d(np.asarray(yi, dtype=float)),
                           np.atleast_1d(np.asarray(xi, dtype=float)))
        if np.ndim(xi) == 0 and np.ndim(yi) == 0:
            return out[0, 0]
        if np.ndim(xi) == 0 or np.ndim(yi) == 0:
            return out.ravel()
        return out


def update_interpolator(model):
    """Rebuild a RegularGridInterpolator pickled before SciPy 1.14."""
    old = vars(model) if hasattr(model, '__dict__') else {}
    if isinstance(model, RegularGridInterpolator) and 'grid' in old:
        return RegularGridInterpolator(
            old['grid'], old['values'], method=old['method'],
            bounds_error=old['bounds_error'], fill_value=old['fill_value'])
    return model


def load_models(path):
    """Read a pickled {filter: interpolator} grid written by any SciPy."""
    with open(path, 'rb') as f:
        models = pickle.load(f)
    return {key: update_interpolator(model) for key, model in models.items()}


def save_models(models, path):
    """Pickle a model grid; an existing file is kept if this fails."""
    tmp = f'{path}.{os.getpid()}.tmp'
    try:
        with open(tmp, 'wb') as f:
            pickle.dump(models, f)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
