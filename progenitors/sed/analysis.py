"""
SED fitter: infer stellar parameters from photometry.

Compares input photometry to MIST tracks, blackbodies, Pickles SEDs, BPASS,
and red supergiant models (Kilpatrick & Foley 2018). Supports MCMC (emcee)
and nested sampling (dynesty). Model fit parameter names are in
progenitors.settings.sed_analysis.MODEL_FIT_PARAMS.
"""
import sys
from pathlib import Path

# ``python progenitors/sed/analysis.py ...`` loads this file as __main__, so relative
# imports need the repo root on sys.path and an explicit package name.
if __name__ == "__main__" and __package__ is None:
    _repo_root = Path(__file__).resolve().parents[2]
    _repo_root_s = str(_repo_root)
    if _repo_root_s not in sys.path:
        sys.path.insert(0, _repo_root_s)
    __package__ = "progenitors.sed"

import warnings
warnings.filterwarnings('ignore')

from astropy import units as u
from astropy.io import ascii, fits
from astropy.coordinates import SkyCoord
from astropy.table import vstack, Column, Table

from scipy import integrate, interpolate
from scipy.interpolate import RegularGridInterpolator, SmoothBivariateSpline

# Older SciPy interpolator pickles reference scipy._lib.array_api_compat,
# which current SciPy no longer vendors. Map that module name so existing
# blackbody/RSG grids can still be unpickled.
try:
    import scipy._lib.array_api_compat  # noqa: F401
except ModuleNotFoundError:
    try:
        import array_api_compat as _array_api_compat
        sys.modules.setdefault('scipy._lib.array_api_compat', _array_api_compat)
        try:
            import array_api_compat.numpy as _array_api_compat_numpy
            sys.modules.setdefault(
                'scipy._lib.array_api_compat.numpy', _array_api_compat_numpy)
        except ImportError:
            pass
    except ImportError:
        pass

# SciPy >= 1.14 renamed integrate.simps -> integrate.simpson.
try:
    _simps = integrate.simps
except AttributeError:
    def _simps(y, x=None, dx=1.0, axis=-1):
        if x is not None:
            return integrate.simpson(y, x=x, axis=axis)
        return integrate.simpson(y, dx=dx, axis=axis)

import emcee
try:
    import dynesty
    _HAS_DYNESTY = True
except ImportError:
    dynesty = None
    _HAS_DYNESTY = False
import os
import math
import glob
import pickle
import astropy
import progressbar
import numpy as np
import argparse
import time
import random
import extinction

# Dependencies from this package
from . import constants
from . import utilities
from . import dust
from progenitors.settings.sed_analysis import MODEL_FIT_PARAMS


def _interp2d_mag_grid_to_rgi(model):
    """
    Upgrade legacy scipy.interp2d (unpickled blackbody grids) to
    RegularGridInterpolator (SciPy >= 1.14 removed callable interp2d).
    """
    if isinstance(model, RegularGridInterpolator):
        return model
    if type(model).__name__ != "interp2d":
        return model
    if not all(hasattr(model, a) for a in ("x", "y", "z")):
        return model
    x = np.asarray(model.x, dtype=np.float64).ravel()
    y = np.asarray(model.y, dtype=np.float64).ravel()
    ny, nx = len(y), len(x)
    z = np.asarray(model.z, dtype=np.float64)
    if z.size == nx * ny:
        z = z.reshape(ny, nx)
    be = getattr(model, "bounds_error", True)
    return RegularGridInterpolator((x, y), z.T, method="cubic", bounds_error=be)


def _upgrade_rgi(model):
    """
    Rebuild a pickled RegularGridInterpolator from older SciPy versions.

    SciPy >= 1.14 stores the grid on ``_grid``; unpickled interpolators from
    earlier versions keep ``grid``/``values`` on ``__dict__`` and fail on call.
    """
    if type(model).__name__ != "RegularGridInterpolator":
        return model
    try:
        _ = model.grid
        return model
    except Exception:
        payload = getattr(model, "__dict__", {})
        grid = payload.get("grid")
        values = payload.get("values")
        if grid is None or values is None:
            raise
        grid = tuple(np.asarray(axis, dtype=np.float64) for axis in grid)
        values = np.asarray(values, dtype=np.float64)
        method = payload.get("method", "linear")
        bounds_error = payload.get("bounds_error", True)
        fill_value = payload.get("fill_value", np.nan)
        return RegularGridInterpolator(
            grid, values, method=method, bounds_error=bounds_error,
            fill_value=fill_value)


def _eval_lum_logt_mag_interp(model, lum, logt):
    """Scalar mag from (log L, log T_eff) grid: RGI, SmoothBivariateSpline, or interp2d."""
    if isinstance(model, RegularGridInterpolator):
        return float(model(np.array([[lum, logt]], dtype=np.float64))[0])
    if isinstance(model, SmoothBivariateSpline):
        return float(model(lum, logt).item())
    try:
        v = model(lum, logt)
        return float(np.asarray(v).squeeze().item())
    except TypeError:
        upgraded = _interp2d_mag_grid_to_rgi(model)
        if upgraded is not model:
            return float(upgraded(np.array([[lum, logt]], dtype=np.float64))[0])
        raise


from . import synphot_compat as S
S.setref(area=25.0 * 10000)

import multiprocessing

# Local alias for parameter lists by model type (copy so we can override 'rsg' for notau)
model_fit_params = dict(MODEL_FIT_PARAMS)

class sed_fitter(object):
    def __init__(self, verbose=True, interpolate=True):

        # Make sure dustmap is initialized
        utilities.import_dustmap()

        self.filename = ''
        self._sed_root = os.path.dirname(os.path.abspath(__file__))

        self.usagestring = 'analysis.py objname model'

        # Handle file and directory structure for interpolated data and model
        # data from pickles, mist (paths relative to this package)
        self.files = {
                'pickles': {'input': 'pickles.dat',
                            'interp': 'interpolate/pickles.pkl'},
                'rsg_sil_2': {'interp': 'interpolate/rsg_sil_s2.pkl'},
                'rsg_grp_2': {'interp': 'interpolate/rsg_grp_s2.pkl'},
                'rsg_sil_10': {'interp': 'interpolate/rsg_sil_s10.pkl'},
                'rsg_grp_10': {'interp': 'interpolate/rsg_grp_s10.pkl'},
                'rsg': {'interp': 'interpolate/rsg.pkl'},
                'grams': {'interp': 'interpolate/grams.pkl'},
                'mist': {'suffix': {'cmd': 'M.track.eep.cmd',
                                    'theoretical':'M.track.eep'}},
                'blackbody':{'interp':'interpolate/blackbody.pkl'},
                'extinction':{'file':'extinction'}
        }

        self.dirs = {
            'bandpass': os.path.join(self._sed_root, 'data', 'bandpass') + os.sep,
            'extinction': os.path.join(self._sed_root, 'data', 'extinction') + os.sep,
            'input': os.path.join(self._sed_root, 'data', 'input') + os.sep,
            'mist': os.path.join(self._sed_root, 'data', 'mist') + os.sep,
            'bpass': os.path.join(self._sed_root, 'data', 'bpass') + os.sep,
            'figures': os.path.join(self._sed_root, 'figures') + os.sep,
            'backends': os.path.join(self._sed_root, 'data', 'backends') + os.sep,
            'data': os.path.join(self._sed_root, 'data') + os.sep,
            'bcs': os.path.join(self._sed_root, 'data', 'bcs') + os.sep,
        }

        try:
            self.pandeia = os.environ['PANDEIA']
        except:
            print('WARNING: if using JWST filters, set PANDEIA env variable')
            self.pandeia = None

        for key in self.dirs.keys():
            if not os.path.exists(self.dirs[key]):
                os.makedirs(self.dirs[key])

        # Report output values to this many significant figures
        self.significant_figures = 3

        # For parameters that are prohibitive to calculate with every sample,
        # take this many random samples first and then calculate
        self.nsamples = 20000

        # Magnitude system of input data (AB is usually best)
        self.magsystem = 'abmag'

        # Storing model data and magnitudes for models
        self.models = None
        self.model_mags = {}

        self.model_size = 1000
        self.ages_shape = [0, 0, self.model_size]
        self.mass_shape = [0, 0, self.model_size]

        self.phottable = None
        self.backend = None
        self.pickles_data = None

        self.terminal = True    # Fit to terminal states of MIST and BPASS
        self.interpolate = interpolate # Fit to interpolated BB and Pickles SEDs
        self.limits = False     # Check during import if any values are limits
        self.extinction_model = False
        self.verbose = verbose

        self.options = None

        self.all_ages = []
        self.all_masses = []

        self.model_type = ''
        self.model_fit_params = []
        self.model_fit_blobs = []

        self.mist_masses = list(np.arange(7.5, 40.0, 0.5))
        add_masses = list(np.arange(8.0,15.0,0.1))
        add_masses = [int(m*10.0)*1.0/10.0 for m in add_masses]
        self.mist_masses = np.array(np.unique(self.mist_masses+add_masses))
        self.metallicity = 0.014 # Metallicity in terms of Z

        # Distance and uncertainty in Mpc
        self.distance = [12.3, 1.8]
        self.dm = 5.0 * np.log10(self.distance[0]) + 25.0

        # For extinction likelihood values to use as a prior for modeling
        self.extinction = {
            'Av': None, 'Rv': None, 'pdf': None, 'cdf': None,
            'interpolation': None, 'likelihood': False,
            # For the extinction in a particular bandpass given Av,Rv
            'function': {}
        }

        # Coordinate for looking up MW extinction
        self.coord = None
        self.mw_ebv = 0.0

        # Can input host extinction values directly rather than use a model
        self.host_ext = None
        self.host_ext_inst_filt = {}

        # A list of rv values for input filters
        self.rv = {}

        # Default wavelength binset in angstroms for synphot
        self.waves = 10.0 + 10.0*np.arange(29650)
        self.bandpasses = None

        self.file_suffix = {'theoretical':'M.track.eep',
                            'cmd': 'M.track.eep.cmd'}

        self.bounds = {
            'luminosity': [-1.0, 7.0],
            'temperature': [300., 100000.],
            'tau_V': [0.01, 100.0],
            'dust_temp': [500., 1500.],
            'mass': [0.1, 120.0],
            'age': [1.0e4, 13.0e9],
            'period': [0.0, 4.0], # in log10(days)
            'ratio': [0.1, 0.9],
            'Av': [0.0, 6.0],
            'Rv': [2.0, 6.0],
            'mlr': [],
            'variance': [0, np.inf],
        }

        self.model_functions = {
            'blackbody': self.compute_blackbody_mag,
            'bpass': self.compute_bpass_mag,
            'pickles': self.compute_pickles_mag,
            'rsg': self.compute_rsg_mag,
            'rsg_sil_2': self.compute_rsg_mag,
            'rsg_grp_2': self.compute_rsg_mag,
            'rsg_sil_10': self.compute_rsg_mag,
            'rsg_grp_10': self.compute_rsg_mag,
            'grams': self.compute_grams_mag,
        }

        self.load_model_functions = {
            'blackbody': self.load_blackbodies,
            'bpass': self.load_bpass,
            'mist': self.load_mist,
            'mist_terminal': self.load_mist,
            'pickles': self.load_pickles,
            'rsg': self.load_rsg,
            'rsg_sil_2': self.load_rsg,
            'rsg_grp_2': self.load_rsg,
            'rsg_sil_10': self.load_rsg,
            'rsg_grp_10': self.load_rsg,
            'grams': self.load_grams,
        }

        if self.interpolate:
            self.model_functions['blackbody']=self.get_interpolated_mag
            self.model_functions['pickles']=self.get_interpolated_mag
            self.model_functions['rsg']=self.get_interpolated_mag
            self.model_functions['rsg_sil_2']=self.get_interpolated_mag
            self.model_functions['rsg_grp_2']=self.get_interpolated_mag
            self.model_functions['rsg_sil_10']=self.get_interpolated_mag
            self.model_functions['rsg_grp_10']=self.get_interpolated_mag
            self.model_functions['grams']=self.get_interpolated_mag

        # For BPASS or other models that use Vega mag units
        self.ab_to_vega = {}

    def add_options(self, parser=None, usage=None):
        import argparse
        if parser == None:
            parser = argparse.ArgumentParser(usage=usage,
                conflict_handler='resolve')
        parser.add_argument('objname', type=str,
            help='Object name to analyze.  Must have a phot file in input dir')
        parser.add_argument('model', type=str,
            help='Type of model to fit to object '+\
            '[blackbody|pickles|mist|bpass|rsg|grams]')
        parser.add_argument('--niter','-n', type=int, default=1,
            help='Number of iterations over which to perform emcee')
        parser.add_argument('--nsteps', type=int, default=500,
            help='Number of steps to perform with emcee. Use 0 to report '+\
            'results from an existing backend without adding samples.')
        parser.add_argument('--nwalkers', type=int, default=1000,
            help='Number of walkers to pass to emcee')
        parser.add_argument('--extinction', default=False, action='store_true',
            help='Use an input extinction file as opposed to assuming '+\
            'the host extinction value in the photometry file')
        parser.add_argument('--sigma', type=float, default=1.0,
            help='Vary the initial parameter guesses for each walker by'+\
            'best guess * np.random.lognormal(1.0, sigma)')
        parser.add_argument('--nsamples', type=int, default=20000,
            help='For rsg model, number of samples to use for calculating '+\
            'dust parameters.')
        parser.add_argument('--notau', default=False, action='store_true',
            help='For the RSG model, set this flag to ignore tau_V and Tdust '+\
            ' parameters as part of fit.')
        parser.add_argument('--skip-dust', default=False, action='store_true',
            help='For the RSG model, set this flag to skip sampling the '+\
            'dust parameters as part of showing the output.')
        parser.add_argument('--report-mist-mass', default=False, action='store_true',
            help='For a model with a predicted luminosity, report the MIST mass'+\
            'that is consistent with the range of luminosity.')
        parser.add_argument('--metallicity','-z', default=0.0, type=float,
            help='Metallicity for models that depend on a metallicity estimate.')
        parser.add_argument('--logg', default=-0.5, type=float,
            help='Surface gravity for models that depend on a surface gravity estimate.')
        parser.add_argument('--dust-comp', default='sil', type=str,
            help='Composition of the dust to use in the dusty RSG model [grp|sil]')
        parser.add_argument('--dust-width', default=2, type=int,
            help='Width of the dust shell to use in the dusty RSG model [2|10]')
        parser.add_argument('--magerr-floor', default=0.0, type=float,
            help='Error floor in magnitudes to apply to all photometry.')
        parser.add_argument('--use-variance', default=False, action='store_true',
            help='Include a variance parameter in the model fit.')
        parser.add_argument('--extinction-law', default='fitzpatrick99', type=str,
            help='Extinction law to use that is passed to the extinction python package.'+\
            'Options are [ccm89|odonnell94|calzetti00|fitzpatrick99]')
        parser.add_argument('--bolometric-correction', default=None, type=str,
            help='Output the bolometric correction for the best-fitting model '+\
            'in the given inst_filt pair.')
        parser.add_argument('--sampler', default='emcee', type=str,
            choices=['emcee', 'dynesty'],
            help='Sampler to use: emcee (MCMC) or dynesty (nested sampling).')
        parser.add_argument('--nlive', type=int, default=500,
            help='Number of live points for dynesty nested sampling.')
        parser.add_argument('--dynesty-bound', default='multi', type=str,
            choices=['single', 'multi', 'balls', 'cubes'],
            help='Dynesty bound method (single/multi/balls/cubes).')

        return(parser)

    def set_model_type(self, model_type, extinction=False, notau=False):
        self.model_type = model_type

        if 'rsg' in self.model_type:
            self.model_type = f'rsg_{self.options.dust_comp}_{self.options.dust_width}'

        _params = dict(model_fit_params)
        if "rsg" in model_type and notau:
            _params["rsg"] = ["luminosity", "temperature"]
        self.model_fit_params = _params[model_type]
        # Fit for host extinction with emcee blobs
        if extinction: self.model_fit_blobs = ['Av','Rv']

        # Restrict the temperture range if model type is RSG
        if 'rsg' in self.model_type:
            self.bounds['luminosity']=[2.5,5.8]
            self.bounds['temperature']=[2600.0, 4500.0]

        # Adjust tau value for graphitic dust or dust_width==10
        if 'rsg' in self.model_type and 'grp' in self.model_type:
            self.bounds['tau_V'] = [0.01, 15.0]

        if self.model_type=='pickles':
            self.bounds['luminosity']=[3.0,7.0]
            self.bounds['temperature']=[2500.35,40000.]

        # All models should have variance parameter
        if self.options.use_variance:
            self.model_fit_params += ['variance']
            self.bounds['variance']=[0.0, np.inf]

    # For a cumulative distribution function cdf with dimensions N, M
    # corresponding to arr1 and arr2, respectively, create a uniform random
    # variable and find the closest point in the cdf then return the
    # corresponding values from arr1 and arr2
    def inject_uniform_into_cdf(self, arr1, arr2, cdf, seed=None):
        if seed: val = seed
        else:
            val = np.random.uniform()
            val1 = np.random.uniform()
            val2 = np.random.uniform()
        sep1 = np.abs(arr1[1]-arr1[0]) ; sep2 = np.abs(arr2[1]-arr2[0])
        idx = np.unravel_index(np.argmin(np.abs(cdf-val)), cdf.shape)
        return(arr1[idx[1]]+2*(val1-0.5)*sep1, arr2[idx[0]]+2*(val2-0.5)*sep2)

    def load_extinction(self, fromfile='', val=None):

        extdir = self.dirs['extinction']
        # Check for host_ebv file name stored in phottable metadata
        if self.phottable and 'host_ebv' in self.phottable.meta.keys():
            if not utilities.is_number(self.phottable.meta['host_ebv']):
                fromfile = self.phottable.meta['host_ebv']
        # Files should be formatted following extinction ipynb
        if fromfile:
            self.extinction_model=True
            chifile = extdir+fromfile+'_chi.npy'
            avfile = extdir+fromfile+'_Av.npy'
            rvfile = extdir+fromfile+'_Rv.npy'
            pdf = np.load(chifile)
            pdf = pdf/np.min(pdf)
            cdf = 1./pdf

            av = np.load(avfile)
            rv = np.load(rvfile)

            self.extinction['cdf'] = cdf
            self.extinction['Av'] = av
            self.extinction['Rv'] = rv
            self.extinction['pdf'] = pdf

            self.extinction['interpolation'] = interpolate.interp2d(av, rv,
                pdf, kind='cubic', bounds_error=False)

            self.extinction['likelihood'] = True

        elif val:
            self.extinction_model=False
            self.host_ext=val # Input val must be formatted as (Av,Rv)
            mjd,inst_filt,mag,magerr = self.get_fit_parameters(self.phottable)
            bandpasses = [self.inst_filt_to_bandpass(i) for i in inst_filt]

            for i,bp in zip(inst_filt,bandpasses):
                if val[0]==0.0 or val[1]==0.0:
                    self.host_ext_inst_filt[i]=0.
                else:
                    self.host_ext_inst_filt[i]=self.calculate_extinction(val[0],
                    val[1], bp)

        elif (self.phottable and 'host_ebv' in self.phottable.meta.keys() and
            'host_rv' in self.phottable.meta.keys()):

            ebv = self.phottable.meta['host_ebv']
            rv = self.phottable.meta['host_rv']

            val = (ebv*rv, rv)

            self.extinction_model = False
            self.host_ext=val

            mjd,inst_filt,mag,magerr = self.get_fit_parameters(self.phottable)
            bandpasses = [self.inst_filt_to_bandpass(i) for i in inst_filt]

            for i,bp in zip(inst_filt,bandpasses):
                if val[0]==0.0 or val[1]==0.0:
                    self.host_ext_inst_filt[i]=0.
                else:
                    self.host_ext_inst_filt[i]=self.calculate_extinction(val[0],
                        val[1], bp)

        # Default just set host extinction to zero
        else:
            val = (0.0, 0.0)
            mjd,inst_filt,mag,magerr = self.get_fit_parameters(self.phottable)
            for i in inst_filt:
                self.host_ext_inst_filt[i]=0.0

    # Cardelli et al. extinction law.  Given input wavelength, Av, Rv, then
    # outputs a synphot spectrum with relative extinction versus wavelength
    def extinction_law(self, wave, Av, Rv, deredden=False):

        a_wave = None
        if self.options.extinction_law=='ccm89':
            a_wave = extinction.ccm89(wave, Av, Rv)
        elif self.options.extinction_law=='odonnell94':
            a_wave = extinction.odonnell94(wave, Av, Rv)
        elif self.options.extinction_law=='calzetti00':
            a_wave = extinction.calzetti00(wave, Av, Rv)
        elif self.options.extinction_law=='fitzpatrick99':
            a_wave = extinction.fitzpatrick99(wave, Av, Rv)
        else:
            raise Exception(f'ERROR: {self.options.extinction_law} not supported.')

        elam = 10**(-0.4 * a_wave)

        # Multiplicative transmission; use PHOTLAM so synphot accepts the
        # empirical spectrum (same convention as calculate_extinction).
        sp = S.ArraySpectrum(wave, elam, fluxunits='photlam')

        return(sp)

    def get_ab_to_vega(self, bandpass):

        flat = np.zeros(len(self.waves))+1.0
        test = S.ArraySpectrum(self.waves, flat)
        kwargs = {'force': 'taper', 'binset': self.waves}
        obs = S.Observation(test, bandpass, **kwargs)

        # AB to Vega conversion is Mag_Vega - Mag_AB
        ab_to_vega = obs.effstim('vegamag')-obs.effstim('abmag')

        return(ab_to_vega)

    def import_phottable(self, filename):
        # Import phototmetry table - we require ascii.ecsv format
        try:
            print(f'Reading input table {filename}')
            table = Table.read(filename, format='ascii.ecsv')
        except astropy.io.ascii.core.InconsistentTableError:
            error = 'ERROR: input file needs to be ascii.ecsv format'
            print(error)
            sys.exit()

        # Mask the table to only include columns that we want to use
        if 'Use' in table.keys():
            mask = table['Use']==1
            table = table[mask]

        # Parse coord from table metadata
        if 'ra' in table.meta.keys() and 'dec' in table.meta.keys():
            self.coord = utilities.parse_coord(table.meta['ra'],
                table.meta['dec'])
            sfd = utilities.get_sfd()
            self.mw_ebv = sfd(self.coord)

        if 'distance' in table.meta.keys():
            self.distance[0] = float(table.meta['distance'])
            self.dm = 5 * np.log10(self.distance[0]) + 25.0
        if 'dist_error' in table.meta.keys():
            self.distance[1] = float(table.meta['dist_error'])

        self.phottable = table
        self.filename = filename

        # Rename phottable keys to lowercase
        for key in self.phottable.keys():
            self.phottable.rename_column(key, key.lower())

        # Rename common alternatives into standard column names
        for key in constants.alternate_names.keys():
            for val in constants.alternate_names[key]:
                if val in self.phottable.keys():
                    self.phottable.rename_column(val, key)

        # Set mag system if it is in photometry table.  AB mag is preferred
        if 'magsystem' in table.keys():
            mask = np.array(['vega' in s.lower() for s in table['magsystem']])
            for i,row in enumerate(table):
                if not mask[i]: continue
                inst_filt = self.get_inst_filt(row)
                bp = self.inst_filt_to_bandpass(inst_filt)
                if bp.name not in self.ab_to_vega.keys():
                    self.ab_to_vega[bp.name] = self.get_ab_to_vega(bp)
                conv = self.ab_to_vega[bp.name]
                mag = self.phottable['magnitude'][i]
                self.phottable['magnitude'][i]=mag-conv

        # Check if we need to convert magnitudes to Vega mag
        if self.model_type=='bpass' and self.magsystem=='abmag':
            # Convert to Vega
            for i,row in enumerate(self.phottable):
                inst_filt = self.get_inst_filt(row)
                bp = self.inst_filt_to_bandpass(inst_filt)
                if bp.name not in self.ab_to_vega.keys():
                    self.ab_to_vega[bp.name] = self.get_ab_to_vega(bp)
                conv = self.ab_to_vega[bp.name]
                mag = self.phottable['magnitude'][i]
                self.phottable['magnitude'][i]=mag+conv

        # Check if we have any input values that are limits (error=0.0)
        error = list(self.phottable['mag_err'].data)
        if any([float(e)==0.0 for e in error]):
            self.limits = True

        # Apply error floor to non 0.0 magerr values
        if self.options and self.options.magerr_floor>0.0:
            err_floor = self.options.magerr_floor
            for i,row in self.phottable:
                magerr=row['mag_err']
                if magerr>0.0:
                    self.phottable['mag_err'][i] = np.sqrt(magerr**2+err_floor**2)

        # Set waveset depending on whether we're fitting Spitzer data
        wavemax = 2.5e5
        inst = list(self.phottable['instrument'].data)
        if any(['spitzer' in i.lower() for i in inst]): wavemax = 1.5e5
        S.setref(waveset=(100, wavemax, 50000, 'log'))

        # Sort table and get list of Rv values to apply for MW extinction
        self.phottable.sort('filter')

        inst_filts = [self.get_inst_filt(row) for row in self.phottable]
        if self.options.bolometric_correction:
            if self.options.bolometric_correction not in inst_filts:
                inst_filts.append(self.options.bolometric_correction)

        for inst_filt in inst_filts:
            if inst_filt in self.rv.keys(): continue

            bp = self.inst_filt_to_bandpass(inst_filt)

            R_filts = []
            Rv = np.linspace(2.0, 6.0, 20)
            for R in Rv:
                R_filts.append(self.calculate_extinction(R, R, bp))

            R_func = interpolate.interp1d(Rv, R_filts)
            self.rv[inst_filt] = R_func

            print(f'Got R_filter for {inst_filt}')

        return(self.phottable)

    # If we are using interpolated magnitudes, calculate an array of blackbody
    # magnitudes within the bounds on temperature and luminosity
    def load_blackbodies(self, phottable):

        inst_filt = [self.get_inst_filt(row) for row in phottable]
        # Make sure every value is unique
        inst_filt = list(np.unique(inst_filt))
        bandpasses = [self.inst_filt_to_bandpass(i) for i in inst_filt]

        # Luminosity is given in log-space, and calculate temperature with a
        # log distribution (although it is input as temp, not np.log10(temp))
        lum_bounds = self.bounds['luminosity']
        temp_bounds = np.log10(np.array(self.bounds['temperature']))
        Lval = np.linspace(lum_bounds[0], lum_bounds[1], 30)
        logTval = np.linspace(temp_bounds[0], temp_bounds[1], 50)

        if self.verbose:
            print('\n\nCreating grid of blackbodies with')
            print('logL_min={0}, logL_max={1}, T_min={2}, T_max={3}'.format(
                np.min(Lval), np.max(Lval), 10**np.min(logTval),
                10**np.max(logTval)))

        # Unpickle model mag function if it already exists
        bbfile = self.dirs['data']+self.files['blackbody']['interp']
        if os.path.exists(bbfile):
            models = pickle.load(open(bbfile, 'rb'))
            for _k in list(models.keys()):
                models[_k] = _upgrade_rgi(_interp2d_mag_grid_to_rgi(models[_k]))
            # Remove inst_filt pairs that we don't need to calculate
            for key in models.keys():
                if key in inst_filt:
                    if self.verbose:
                        print(key,'already in model file')
                    inst_filt.remove(key)
            # Exit if we have all models
            if not inst_filt:
                return(models)
        else:
            models = {}

        # Create models for the ones that don't already exist
        mags = {}
        for val in inst_filt:
            mags[val] = np.zeros((len(logTval), len(Lval)))

        bar = progressbar.ProgressBar(max_value=len(Lval)*len(logTval))
        bar.start()
        for i,L in enumerate(Lval):
            for j,logT in enumerate(logTval):
                mag = self.compute_blackbody_mag(inst_filt, L, 10**logT)
                bar.update(i*len(logTval)+j+1)
                for k,val in enumerate(inst_filt):
                    mags[val][j,i]=mag[k]

        bar.finish()

        # Guard against a corrupt grid: non-finite synthetic magnitudes (e.g.
        # from a synphot Observation failure) would be smeared by the cubic
        # interpolator into nonsense values, silently breaking the fit and, in
        # particular, the upper-limit checks in log_likelihood. Fail loudly here
        # rather than pickling and using a broken grid.
        for val in inst_filt:
            if not np.all(np.isfinite(mags[val])):
                nbad = int(np.sum(~np.isfinite(mags[val])))
                raise ValueError(
                    'Blackbody grid for {0} has {1} non-finite magnitude(s); '
                    'refusing to build interpolator. Check the synphot '
                    'bandpass/Observation for this filter.'.format(val, nbad))

        for val in inst_filt:
            models[val] = RegularGridInterpolator(
                (Lval, logTval),
                mags[val].T,
                method="cubic",
                bounds_error=True,
            )

        # Save models back to pickle file
        pickle.dump(models, open(bbfile, 'wb'))

        return(models)

    # Load model magnitudes given the filters in the input phottable (i.e., for
    # passbands for photometry tables).  Magnitudes will be stored in an
    def load_models(self, phottable, **kwargs):

        if self.model_type not in self.load_model_functions.keys():
            error = 'ERROR: model type={type} is not allowed'
            print(error.format(type=self.model_type))

        func = self.load_model_functions[self.model_type]
        self.models = func(phottable, **kwargs)

    # Loads a file from the pickles stellar SED atlas (uses synphot_compat).
    def import_pickles_file(self, filename):
        if '.fits' in filename: filename=filename.replace('.fits','')
        root = S.get_spectral_data_root()
        if not root:
            return None
        fullfile = os.path.join(root, 'grid', 'pickles', 'dat_uvk', filename+'.fits')
        if os.path.exists(fullfile):
            sp = S.FileSpectrum(fullfile)
            return(sp)
        else:
            return(None)

    def load_pickles_data(self):

        # Import file with information about Pickles spectra
        filename = self.dirs['data']+self.files['pickles']['input']
        pickles_data = None
        if os.path.exists(filename):
            pickles_data = ascii.read(filename)
            for key in pickles_data.keys():
                pickles_data.rename_column(key, key.lower())
        if not pickles_data:
            error = 'ERROR: could not locate input pickles data'
            print(error)
            sys.exit()

        spectra = []
        for model in pickles_data:
            sp0 = self.import_pickles_file(model['filename'])
            sp0.convert('flam')

            # Normalize the spectrum so it integrates to 1 over range
            scale = 1./_simps(sp0.flux, sp0.wave)
            sp0 = sp0 * scale * constants.PICKLES_CONST

            spectra.append(sp0)

        col = Column(spectra, name='spectrum')

        pickles_data.add_column(col)
        pickles_data.sort('temp')

        self.pickles_data = pickles_data

        return(pickles_data)

    def load_pickles(self, phottable, **kwargs):

        pickles_data = self.load_pickles_data()

        if not self.interpolate:
            return(pickles_data)
        else:
            # Calculate magnitudes for a range of luminosity values given
            # pickles spectra
            Lval = np.linspace(2.0, 7.0, 50)
            logTval = np.log10(pickles_data['temp'].data)
            LL, TT = np.meshgrid(Lval, logTval)
            LL = LL.ravel() ; TT = TT.ravel()

            inst_filt = [self.get_inst_filt(row) for row in phottable]

            pfile = self.dirs['data']+self.files['pickles']['interp']
            if os.path.exists(pfile):
                models = pickle.load(open(pfile, 'rb'))
                # Remove inst_filt pairs that we don't need to calculate
                for key in models.keys():
                    if key in inst_filt:
                        if self.verbose:
                            print(key,'already in model file')
                        inst_filt.remove(key)
                # Exit if we have all models
                if not inst_filt:
                    return(models)
            else:
                models = {}


            # Create models for the ones that don't already exist
            mags = {}
            for val in inst_filt:
                mags[val] = np.zeros((len(logTval), len(Lval)))

            bandpasses = self.get_bandpasses(inst_filt)

            bar = progressbar.ProgressBar(max_value=len(Lval)*len(logTval))
            bar.start()
            for j,logT in enumerate(logTval):
                sp = pickles_data[j]['spectrum']
                for i,L in enumerate(Lval):
                    scaled_spec = sp * 10**L
                    mag = self.compute_synphot_mag(scaled_spec, bandpasses)
                    bar.update(j*len(Lval)+i+1)
                    for k,val in enumerate(inst_filt):
                        mags[val][j,i]=mag[k]

            bar.finish()

            for val in inst_filt:
                models[val] = interpolate.SmoothBivariateSpline(LL,
                    TT, list(mags[val].ravel()), kx=2,ky=2)

            # Save models back to pickle file
            pickle.dump(models, open(pfile, 'wb'))

            return(models)

    def load_rsg(self, phottable, **kwargs):

            # Calculate magnitudes for a range of luminosity, tau_V, and dust
            # temperatures
            #nLval = 4 ; nTdval = 4 ; ntau_Vval = 4 ; nTval = 4
            nLval = 26 ; nTdval = 12 ; ntau_Vval = 16 ; nTval = 20
            Lval = np.linspace(self.bounds['luminosity'][0],
                self.bounds['luminosity'][1], nLval)
            Tdval = 10**np.linspace(np.log10(self.bounds['dust_temp'][0]), 
                np.log10(self.bounds['dust_temp'][1]), nTdval)
            tau_Vval = 10**np.linspace(np.log10(self.bounds['tau_V'][0]), 
                np.log10(self.bounds['tau_V'][1]), ntau_Vval)
            Tval = np.linspace(self.bounds['temperature'][0],
                self.bounds['temperature'][1], nTval)
            variance_val = np.linspace(self.bounds['variance'][0],
                3.0)

            if self.verbose:
                print('Bounds:')
                Lbounds = ['%.4f'%np.min(Lval),'%.4f'%np.max(Lval)]
                Tbounds = ['%.4f'%np.min(Tval),'%.4f'%np.max(Tval)]
                dbounds = ['%.4f'%np.min(Tdval),'%.4f'%np.max(Tdval)]
                tbounds = ['%.4f'%np.min(tau_Vval),'%.4f'%np.max(tau_Vval)]
                print(f'log_L={Lbounds[0]}->{Lbounds[1]}')
                print(f'T_eff={Tbounds[0]}->{Tbounds[1]}')
                print(f'Tdust={dbounds[0]}->{dbounds[1]}')
                print(f'tau_V={tbounds[0]}->{tbounds[1]}')

            inst_filt = [self.get_inst_filt(row) for row in phottable]
            # Get unique inst_filt values
            inst_filt = list(np.unique(inst_filt))
            if self.options.bolometric_correction:
                if self.options.bolometric_correction not in inst_filt:
                    inst_filt.append(self.options.bolometric_correction)
            remove_keys = []
            models = None

            # Handle specific models
            pfile = os.path.join(self.dirs['data'], self.files[self.model_type]['interp'])
            models = {}
            if os.path.exists(pfile):
                models = pickle.load(open(pfile, 'rb'))
                for key in list(models.keys()):
                    models[key] = _upgrade_rgi(models[key])
                # Remove inst_filt pairs that we don't need to calculate
                for key in models.keys():
                    if key in inst_filt:
                        inst_filt.remove(key)
                # Exit if we have all models
                if not inst_filt:
                    return(models)

            inst_filt_str = ' '.join(inst_filt)
            print(f'Need to generate models for {inst_filt_str}')

            # Create models for the ones that don't already exist
            mags = {}
            for val in inst_filt:
                mags[val] = np.zeros((len(tau_Vval), len(Lval),
                    len(Tval), len(Tdval)))

            bandpasses = self.get_bandpasses(inst_filt)

            bar = progressbar.ProgressBar(max_value=len(Lval)*len(Tval)*\
                len(Tdval)*len(tau_Vval))
            bar.start()
            Nsteps=0
            for j, Teff in enumerate(Tval):
                for i,L in enumerate(Lval):
                    for k,Td in enumerate(Tdval):
                        for l,tau_V in enumerate(tau_Vval):
                            Nsteps=Nsteps+1
                            mag = self.compute_rsg_mag(inst_filt, tau_V, L,
                                Teff, Td)
                            bar.update(Nsteps)
                            for n,val in enumerate(inst_filt):
                                mags[val][l,i,j,k]=mag[n]

            bar.finish()

            params = (tau_Vval, 10**Lval, Tval, Tdval)
            for val in inst_filt:
                models[val] = interpolate.RegularGridInterpolator(params,
                    mags[val], method='linear', bounds_error=True)

            # Save models back to pickle file
            pickle.dump(models, open(pfile, 'wb'))

            return(models)

    def load_grams(self, phottable, **kwargs):
        pass

    def get_jwst_filters(self, filtnam):

        tel, inst, filt = filtnam.split(',')
        filt = filt.lower()
        inst = inst.lower()

        globstr=os.path.join(self.pandeia, 'jwst', inst,
            'filters', f'*{filt}_trans*')
        filts = glob.glob(globstr)

        if len(filts)!=1:
            return(None)

        f = filts[0]
            
        base = os.path.split(f)[1]
        name = inst.lower()+'_'+base.split('_')[1]
        hdu = fits.open(f)
        wave = np.array([float(el[0])*1.0e4 for el in hdu[1].data])
            
        tran = np.array([float(el[1]) for el in hdu[1].data])
            
        # Only consider wavelengths < 30 microns
        mask = wave < 30.0*1.0e4
        wave = wave[mask]
        tran = tran[mask]
            
        bp = S.ArrayBandpass(wave, tran, name=name, waveunits='angstrom')
            
        return(bp)

    def inst_filt_to_bandpass(self, inst_filt, bpdir='data/bandpass/'):
        inst = inst_filt.lower()
        filt = inst_filt.split('_')[-1].lower()

        bp = None
        if 'wfc3' in inst and 'uvis' in inst:
            if 'uvis2' in inst:
                bp=S.ObsBandpass('wfc3,uvis2,'+filt)
            # Default to UVIS1
            else:
                bp=S.ObsBandpass('wfc3,uvis1,'+filt)
        elif 'wfc3' in inst and 'ir' in inst:
            bp=S.ObsBandpass('wfc3,ir,'+filt)
        elif 'acs' in inst and 'wfc' in inst:
            if 'wfc2' in inst:
                bp=S.ObsBandpass('acs,wfc2,'+filt)
            # Default to WFC1
            else:
                bp=S.ObsBandpass('acs,wfc1,'+filt)
        elif 'acs' in inst and 'hrc' in inst:
            bp=S.ObsBandpass('acs,hrc,'+filt)
        elif 'acs' in inst and 'sbc' in inst:
            bp=S.ObsBandpass('acs,sbc,'+filt)
        elif 'wfpc2' in inst:
            bp=S.ObsBandpass('wfpc2,'+filt)
        elif 'jwst' in inst:
            if 'nircam' in inst:
                bp=self.get_jwst_filters('jwst,nircam,'+filt)
            elif 'miri' in inst:
                bp=self.get_jwst_filters('jwst,miri,'+filt)
            else:
                raise Exception(f'ERROR: unrecognized JWST instrument: {inst}')
        else:
            # Load from bandpass directory
            if ('spitzer' in inst and 'irac' in inst):
                filename = 'SPITZER.IRAC.'+filt.upper()+'.dat'
            elif ('ps1' in inst and 'gpc1' in inst):
                filename = 'PS1.GPC1.'+filt.lower()+'.dat'
            elif ('lsst' in inst):
                filename = 'LSST.'+filt.lower()+'.dat'
            elif ('lcogt' in inst):
                filename = 'LCOGT.'+filt.lower()+'.dat'
            elif ('swift' in inst):
                filename = 'SWIFT.'+filt.lower()+'.dat'
            elif ('swope' in inst):
                filename = 'SWOPE.'+filt.lower()+'.dat'
            elif ('atlas' in inst):
                filename = 'ATLAS.'+filt.lower()+'.dat'
            elif ('asassn' in inst):
                filename = 'ASASSN.'+filt.lower()+'.dat'
            elif ('decam' in inst):
                filename = 'DECAM.'+filt.lower()+'.dat'
            elif ('gemini' in inst and 'niri' in inst):
                filename = 'GEMINI.NIRI.'+filt.upper()+'.dat'
            elif ('mayall' in inst and 'newfirm' in inst):
                filename = 'MAYALL.NEWFIRM.'+filt.upper()+'.dat'
            elif ('vista' in inst and 'vircam' in inst):
                filename = 'VISTA.VIRCAM.'+filt.upper()+'.dat'
            else:
                raise Exception(f'ERROR {inst} not recognized!')

            file = bpdir + filename
            if not os.path.exists(file):
                raise Exception(f'WARNING: filter for {inst_filt} does not exist!')

            wave, trans = np.loadtxt(file, unpack=True)

            # Wavelength is given in microns instead of angstroms
            if 'niri' in inst:
                wave = wave * 1.0e4

            bp = S.ArrayBandpass(wave, trans, name=filt.lower(),
                waveunits='Angstrom')

        return(bp)

    # Given input list of inst_filt values, output a list of corresponding
    # bandpasses.  Output will be a list of lists, where elements in list
    # can correspond to a single bandpass or two for a color
    def get_bandpasses(self, inst_filt, redo=False, save=True):

        if (self.bandpasses and not redo and isinstance(inst_filt, list) and
            getattr(self, '_bandpass_inst_filt', None) == list(inst_filt)):
            return(self.bandpasses)

        bpdir = self.dirs['bandpass']

        # Get bandpasses for each filter in phottable
        bandpasses = []
        for inst in inst_filt:
            if '-' in inst:
                vals = inst.split('-')
                bandpasses.append([self.inst_filt_to_bandpass(vals[0]),
                    self.inst_filt_to_bandpass(vals[1])])
            else:
                bandpasses.append([self.inst_filt_to_bandpass(inst)])

        if save:
            self.bandpasses = bandpasses
            self._bandpass_inst_filt = list(inst_filt)

        return(bandpasses)

    def compute_synphot_mag(self, spectrum, bandpasses):
        # Get bandpasses for each filter in phottable
        mags = []
        kwargs = {'force': 'taper', 'binset': self.waves}
        for bp in bandpasses:

            if len(bp)==1:
                obs = S.Observation(spectrum, bp[0], **kwargs)

                try:
                    mag = obs.effstim(self.magsystem)
                    mags.append(mag)
                except ValueError:
                    mags.append(np.nan)

            elif len(bp)==2:
                obs1 = S.Observation(spectrum, bp[0], **kwargs)
                obs2 = S.Observation(spectrum, bp[1], **kwargs)

                try:
                    mag1 = obs1.effstim(self.magsystem)
                    mag2 = obs2.effstim(self.magsystem)
                    mags.append(mag1-mag2)
                except ValueError:
                    mags.append(np.nan)

        return(mags)

    def blackbody(self, temp, wave=None):
        if not wave:
            wave = 0.1 + 0.1*np.arange(9e5)

        flux = 1./wave**5 * 1./(np.exp(143843215./(wave*temp))-1.0)

        bb = S.ArraySpectrum(wave, flux, waveunits='angstrom', fluxunits='flam')

        return(bb)

    def create_blackbody(self, lum, temp):
        bb = S.BlackBody(temp)
        bb.convert('fnu')

        scale = constants.BB_SCALE/temp**4 * 10**lum
        bb = scale * bb

        return(bb)

    def compute_blackbody_mag(self, inst_filt, *args):

        # Get blackbody with right temperature and lum
        bb = self.create_blackbody(*args)

        # Get bandpasses and compute mags
        bandpasses = self.get_bandpasses(inst_filt)
        mags = self.compute_synphot_mag(bb, bandpasses)

        return(mags)

    def get_interpolated_mag(self, inst_filt, *args):
        if self.model_type=='pickles' or self.model_type=='blackbody':
            if self.options.use_variance:
                lum, temp, _ = args
            else:
                lum, temp = args
            mags = np.array([
                _eval_lum_logt_mag_interp(self.models[i], lum, np.log10(temp))
                for i in inst_filt])
        elif 'rsg' in self.model_type:
            if self.options.use_variance:
                if self.options.notau:
                    L, Teff, _ = args
                    tau_V = 0.01
                    Td = 200.
                else:
                    tau_V, L, Teff, Td, _ = args
            else:
                if self.options.notau:
                    L, Teff = args
                    tau_V = 0.01
                    Td = 200.
                else:
                    tau_V, L, Teff, Td = args
            scaled_L = 10**L
            mags = np.array([self.models[i]((tau_V, scaled_L,
                Teff, Td)).item() for i in inst_filt])
        return(mags)

    def create_pickles(self, lum, temp):
        if not self.pickles_data: self.pickles_data = self.load_pickles_data()
        idx = np.argmin(abs(self.pickles_data['temp']-temp))
        row = self.pickles_data[idx]

        # Scale spectrum up to input luminosity
        sp = row['spectrum'] * 10**(lum)
        sp.name = row['sptype']

        return(sp)

    def _rsg_dust_model(self):
        """Map CLI dust composition/width onto the dust opacity model key."""
        comp = 'grp'
        width = 2
        if getattr(self, 'options', None) is not None:
            comp = getattr(self.options, 'dust_comp', comp)
            width = getattr(self.options, 'dust_width', width)
        prefix = 'g' if 'grp' in str(comp) else 's'
        return f'{prefix}{int(width)}'

    def create_rsg(self, tau_V, lum, temp, dust_temp, sptype='all'):
        # RSG model takes luminosity in Lsol as input
        scaled_lum = 10**lum
        spec = dust.get_ext_bb((tau_V, scaled_lum, temp, dust_temp),
            sptype=sptype, dust_model=self._rsg_dust_model())

        return(spec)

    def create_rsg_new(self, tau_V, lum, temp, dust_temp, sptype='all',
        dust_model='sil', dust_width='2'):
        # RSG model takes luminosity in Lsol as input
        scaled_lum = 10**lum
        spec = dust.get_new_rsg((tau_V, scaled_lum, temp, dust_temp), 
            dust_model=dust_model,
            rsg_model=dust_width)

        return(spec)

    def compute_pickles_mag(self, inst_filt, lum, temp):

        # For temperature, pick the closest temperature in pickles data
        if ('temp' not in self.models.keys() or
            'spectrum' not in self.models.keys()):
            return(None)

        # Scale spectrum up to input luminosity
        sp = self.create_pickles(lum, temp)

        # Get bandpasses and compute mags
        bandpasses = self.get_bandpasses(inst_filt)
        mags = self.compute_synphot_mag(sp, bandpasses)

        return(mags)

    def compute_rsg_mag(self, inst_filt, tau_V, lum, temp, dust_temp):

        # Scale spectrum up to input luminosity
        sp = self.create_rsg(tau_V, lum, temp, dust_temp)

        # Get bandpasses and compute mags
        bandpasses = self.get_bandpasses(inst_filt)
        mags = self.compute_synphot_mag(sp, bandpasses)

        return(mags)

    def compute_grams_mag(self, inst_filt, tau_V, lum, temp, dust_temp):
        pass

    def load_mist(self, phottable, mist_type='full', feh=0.0, rotation=False,
        use_inst=None, return_models=False):

        # First parse photometry data into the format required by MIST table key
        photkeys = []
        if phottable is not None:
            for row in phottable:
                if inst=='WFC3/UVIS':
                    inst_str = 'WFC3' ; inst_key = 'WFC3_UVIS'
                elif 'WFC3' in inst and 'IR' in inst:
                    inst_str = 'WFC3' ; inst_key = 'WFC3_IR'
                elif 'ACS' in inst and 'WFC' in inst:
                    inst_str = 'ACS_WFC' ; inst_key = 'ACS_WFC'
                elif 'ACS' in inst and 'HRC' in inst:
                    inst_str = 'ACS_HRC' ; inst_key = 'ACS_HRC'
                elif 'WFPC2' in inst:
                    inst_str = 'WFPC2' ; inst_key = 'WFPC2'
                else:
                    warning = 'WARNING: could not interpret instrument string {0}'
                    print(warning.format(inst))
                    continue

                photkey = inst_key + '_' + filt.upper()
                photkeys.append((inst_str, photkey))
        else:
            photkeys.append(None)

        # Get feh key
        feh_str = str(int(feh*100)).zfill(4)
        opt = self.files['mist']

        all_models = None

        for m in self.mist_masses:

            mass_str = str(int(m*10000)).zfill(7)
            model_table = None

            # So we only have to load each table once, iterate through the
            # unique instrument values
            for key in np.unique([photkeys]):

                if use_inst: 
                    inst=use_inst
                else:
                    inst=key[0]

                directory = os.path.join(self.dirs['mist'],'FEH_{feh}/{inst}/')
                directory = directory.format(feh=feh_str, inst=inst)
                if inst.lower()=='theoretical':
                    fullfile = directory + mass_str + self.files['mist']['suffix']['theoretical']
                else:
                    fullfile = directory + mass_str + self.files['mist']['suffix']['cmd']

                if not os.path.exists(fullfile):
                    warning = 'WARNING: data do not exist for:{0}'
                    print(warning.format(fullfile))
                    continue

                if inst.lower()=='theoretical':
                    cmd_table = ascii.read(fullfile, header_start=11)
                else:
                    cmd_table = ascii.read(fullfile, header_start=14)

                if mist_type=='terminal':
                    cmd_table.sort('star_age')
                    cmd_table = Table(cmd_table[-1])

                if not model_table:
                    model_table = cmd_table['star_age','log_Teff','log_L']
                    masscol = Column([m]*len(model_table),name='mass')
                    fehcol = Column([feh]*len(model_table),name='feh')
                    model_table.add_column(masscol)
                    model_table.add_column(fehcol)

                # Load model data for each relevant photkey
                for photkey in photkeys:
                    if not photkey: continue
                    if photkey[0]!=inst: continue

                    if (photkey in cmd_table.keys() and
                        key not in model_table.keys()):

                        model_table.add_column(cmd_table[key])

                # Add full set of model data to self.models
                if not all_models:
                    all_models = model_table
                else:
                    all_models = vstack([all_models, model_table])

        if return_models:
            return(all_models)


        # Now that we've assembled the models, interpolate with grid to obtain a
        # more precise estimate at a range of model parameters
        if mist_type=='terminal':
            ages = np.log10(self.models['star_age'].data)
            mass = self.model ['mass'].data

            self.ages_shape = (np.min(ages), np.max(ages), self.model_size)
            self.mass_shape = (np.min(mass), np.max(mass), self.model_size)

            ages_vector = np.linspace(*self.ages_shape)
            mass_vector = np.linspace(*self.mass_shape)

            for row in phottable:
                inst = row['instrument'].upper().replace('/','_')
                filt = row['filter'].upper()
                inst_filt = inst+'_'+filt

                mass_input = []
                for m in mass:
                    # Interpolate in mass, but only take the terminal age
                    mass_val= self.models[self.models['mass']==m][-1][inst_filt]
                    mass_input.append(mass_val)

                mag_func = interpolate.interp1d(mass, mass_input)
                self.model_mags[inst_filt] = mag_func(mass_vector)

        else:
            ages = np.log10(self.models['star_age'].data)
            mass = self.models['mass'].data

            self.ages_shape = (np.min(ages), np.max(ages), self.model_size)
            self.mass_shape = (np.min(mass), np.max(mass), self.model_size)

            ages_vector = np.linspace(*self.ages_shape)
            mass_vector = np.linspace(*self.mass_shape)

            ages_grid, mass_grid = np.meshgrid(ages_vector, mass_vector)

            for row in phottable:
                inst = row['instrument'].upper().replace('/','_')
                filt = row['filter'].upper()
                inst_filt = inst+'_'+filt

                mag = interpolate.griddata((ages, mass),
                    self.models[inst_filt].data, (ages_grid, mass_grid),
                    method='cubic')

                self.model_mags[inst_filt] = mag

            # For all masses, if ages_vector > max(age for that mass), then set
            # the mag value to np.Infinity
            for i,m in enumerate(mass_vector):
                # Get closest mass in original table to this value
                close_mass = self.masses[np.argmin(abs(self.masses-m))]
                mass_table = self.models[self.models['mass']==close_mass]

                # Now get ages in ages_vector that are larger than maximum age
                # for mass_table
                max_age = np.log10(np.max(mass_table['star_age']))
                ages_idx = np.where(ages_vector > max_age)

                # If no idx to reset, skip
                if len(ages_idx[0])==0:
                    continue

                for row in phottable:
                    inst = row['instrument'].upper().replace('/','_')
                    filt = row['filter'].upper()
                    inst_filt = inst+'_'+filt

                    # For all model_mags, set to large value for ages_idx and
                    # mass value
                    self.model_mags[inst_filt][ages_idx,i] = None

        return(all_models)

    def load_bpass(self, phottable, bpass_type='terminal', feh=0.014):

        # First parse photometry data into the format required by MIST table key
        filts = list(phottable['filter'].data)

        # From p. 22 of BPASSv2.2.1_Manual.pdf
        # drive.google.com/drive/folders/1FvwVO3bBiswoMYsBueDrAhfMKs2By0rr
        filtmap = {'U':53,'B':54,'V':55,'R':56,'I':57,'J':58,'H':59,'K':60,
            'u':61,'g':62,'r':63,'i':64,'z':65,
            'f300w':66,'f336w':67,'f435w':68,'f450w':69,
            'f555w':70,'f606w':71,'f814w':72,
            'f625w':63,'f438w':68}

        feh_str = 'z'+str(int(feh*1000)).zfill(3)
        file = self.filename.split('.')[0]
        bpassfile = self.dirs['bpass']+'bpass_{0}_{1}.dat'.format(feh_str,
            bpass_type)

        table = Table([[0.],[0.],[0.]],names=('mass','ratio','period')
            ).copy()[:0]
        if os.path.exists(bpassfile):
            table = Table.read(bpassfile, format='ascii')

        photkeys = []
        inst_filt = [self.get_inst_filt(row) for row in phottable]
        for photkey in inst_filt:
            if table and photkey in table.keys():
                continue
            elif photkey not in photkeys:
                photkeys.append(photkey)

        if not photkeys:
            return(table)
        
        for key in photkeys:
            if key not in table.keys():
                newcol = Column([None]*len(table), name=key)
                table.add_column(newcol)

        # Get feh key
        pattern = self.dirs['bpass']+feh_str+'/sneplot-*'
        model_files = glob.glob(pattern)

        bar = progressbar.ProgressBar(max_value=len(model_files))
        bar.start()
        for i,model in enumerate(model_files):
            bar.update(i+1)

            cmd_table = Table.read(model, format='ascii')
            path, base = os.path.split(model)
            data = base.split('-')

            mass = float(data[2])
            ratio = float(data[3])
            period = float(data[4])

            if True:
                if bpass_type=='terminal':
                    row = cmd_table[-1]
                    table_data = [mass, ratio, period]

                    for photkey in photkeys:
                        filt = photkey.split('_')[-1]
                        if filt in filtmap.keys():
                            colnum = filtmap[filt]
                            mag = row['col'+str(colnum)]
                            table_data.append(mag)
                        elif filt.lower() in filtmap.keys():
                            colnum = filtmap[filt.lower()]
                            mag = row['col'+str(colnum)]
                            table_data.append(mag)
                        else:
                            table_data.append(float('NaN'))

                    if not table:
                        table_header = ['mass','ratio','period']+photkeys
                        table_data = [[dat] for dat in table_data]
                        table = Table(table_data, names=table_header)
                    else:
                        table.add_row(table_data)

        bar.finish()

        table.write(bpassfile, format='ascii', overwrite=True)

        return(table)

    def compute_bpass_mag(self, inst_filt, *args):
        # Split args into parameters for BPASS
        mass, ratio, period = args

        # Bisect mass then ratio then period to get closest row
        table = self.models

        for val in [('mass',mass),('ratio',ratio),('period',period)]:
            minimum = np.min(np.abs(table[val[0]]-val[1]))
            mask = np.abs(table[val[0]]-val[1])==minimum
            table = table[mask]

        # Should now be left with one row
        row = table[0]

        mags = []
        for data in inst_filt:
            if '-' in data:
                filt1,filt2 = data.split('-')
                mag1 = float(row[filt1]) ; mag2 = float(row[filt2])
                if mag1==99.0 or mag2==99.0:
                    mags.append(float('NaN'))
                else:
                    mags.append(mag1-mag2)
            elif data not in row.colnames:
                mags.append(float('NaN'))
            elif row[data] is None:
                mags.append(float('NaN'))
            elif float(row[data])==99.0:
                mags.append(float('NaN'))
            else:
                mags.append(float(row[data]))

        return(mags)

    # Given input phottable row, output inst_filt variable
    def get_inst_filt(self, row):
        inst = row['instrument'].upper().replace('/','_')
        filt = row['filter'].upper()
        inst_filt = inst+'_'+filt
        return(inst_filt)

    # For a given phottable, outputs inst_filt, mag, magerr values that the
    # mcmc uses for fitting (as x, y, yerr, respectively)
    def get_fit_parameters(self, phottable):

        mjd = phottable['mjd'].data
        mag = phottable['magnitude'].data
        magerr = phottable['mag_err'].data
        inst_filt = np.array([r['instrument'].replace('/','_').upper()+'_'+\
            r['filter'].upper() for r in phottable])

        return(mjd, inst_filt, mag, magerr)

    def get_guess(self, model_type, guess_type='params'):

        if self.backend:
            try:
                if self.backend.iteration>0:
                    flat_samples = np.array(self.backend.get_chain(flat=True))
                    flat_prob = np.array(self.backend.get_log_prob(flat=True))
                    flat_blobs = np.array(self.backend.get_blobs(flat=True))

                    mask = np.isinf(np.abs(flat_prob))
                    flat_samples = flat_samples[~mask]
                    flat_prob = -1.0 * flat_prob[~mask]
                    flat_blobs = flat_blobs[~mask]

                    if len(flat_prob)>0:
                        best = np.argmin(flat_prob)
                        if guess_type=='params': return(flat_samples[best])
                        if guess_type=='blobs': return(flat_blobs[best])
            except (OSError, KeyError):
                pass

        if guess_type=='blobs': return(np.array([2.3, 4.4167]))

        guess = None
        if self.model_type=='mist_terminal': guess = np.array([30.0])
        elif self.model_type=='mist': guess = np.array([1.0e7, 30.0])
        elif self.model_type=='blackbody': guess = np.array([5.0, 700.])
        elif self.model_type=='pickles': guess = np.array([5.077, 6353.])
        elif self.model_type=='bpass': guess = np.array([19.0, 0.1, 0.6])
        elif 'rsg' in self.model_type:
            if self.options.notau:
                guess = np.array([3.8, 3200])
            else:
                guess = np.array([0.02, 3.8, 3200, 1000])
        else:
            error = 'ERROR: unrecognized model type.  Exiting...'
            print(error)
            sys.exit()

        if guess_type!='blobs' and self.options.use_variance:
            guess = list(guess)
            guess.append(0.1)
            guess = np.array(guess)

        return(guess)

    def get_init_pos(self, guess, ndim, nwalkers, sigma=1, method='random'):

        init_pos = [guess * np.random.lognormal(1.0, sigma, ndim)
            for i in range(nwalkers)]

        return(init_pos)

    def load_backend(self, model_type, phottable, notau=False):
        # Formart objname from input filename
        objname = ''
        if 'name' in phottable.meta.keys():
            objname = phottable.meta['name']
        else:
            objname = self.filename
            if '/' in objname: objname = os.path.split(objname)[1]
            objname = objname.replace('.txt','')
            objname = objname.replace('.dat','')
            objname = objname.replace('.cat','')
            #objname = objname.split('_')[0]
            #objname = objname.split('-')[0]

        # Create a name from inst_filt, mag, magerr for comparison to backend
        mjd, inst_filt, mag, magerr = self.get_fit_parameters(phottable)
        name = ''
        for i,m,e in zip(inst_filt,mag,magerr):
            name += i+'='+str('%7.4f'%m)+'+/-'+str('%7.4f'%e)
            # Remove spaces
            name = name.replace(' ','')

        # I realized backend truncates names at 24 chars, so we need to generate
        # a (relatively) unique name limited to 24 chars.  I'm doing this by
        # taking every integer char in the name and modulo a 24 digit number.
        # This should result in the same name every time assuming the input
        # data (i.e., input bands, magnitudes, and errors) are the same.
        newname = ''
        for c in name:
            if c in '1234567890': newname+=c
        newname = str(int(newname)%100207100213100237100267)

        if 'rsg' in self.model_type and notau:
            backfile = self.dirs['backends']+objname+'_rsg_notau.h5'
        else:
            backfile = self.dirs['backends']+objname+'_'+self.model_type+'.h5'
        if self.verbose:
            print('Backend file:',backfile)
            print('Backend name:',newname)
        backend = emcee.backends.HDFBackend(backfile, name=newname)

        return(backend)

    def sample_params(self, params, prob, ndim, nsamples=None, downsample=1.0):

        mask = np.isinf(np.abs(prob)) | np.isnan(prob)
        if all(mask):
            print('WARNING: all probabilities are bad.  Try wider param range')
            return(params[0])
        if len(params.shape)==1:
            params = params[~mask]
        else:
            params = params[~mask,:]

        prob = -1.0 * prob[~mask]
        prob = prob - np.min(prob) + 1.0
        #prob = prob / np.min(prob)

        # 1-sigma (0.6827 CL) is min chi^2 + 1.00 (1 param), 2.30 (2 param),
        # 3.50 (3 param), 4.72 (4 param), 5.89 (5 param), 7.04 (6 param)
        # https://ned.ipac.caltech.edu/level5/Wall2/Wal3_4.html provides the
        # values for 1-3 param.  The rest are calculated using Wolfram Alpha
        chi_limit = [1.00, 2.30, 3.50, 4.72, 5.89, 7.04]
        mask = prob < 1.0 + downsample * chi_limit[ndim-1]
        if len(params.shape)==1:
            params_sample = params[mask]
        else:
            params_sample = params[mask,:]
        prob_sample = prob[mask]

        if nsamples and nsamples < len(prob_sample):
            rand = np.array(random.sample(range(0, len(prob_sample)), nsamples))
            if len(params_sample.shape)==1:
                params_sample = params_sample[rand]
            else:
                params_sample = params_sample[rand,:]
            prob_sample = prob_sample[rand]

        return(params_sample, prob_sample)

    def calculate_param_best_fit(self, params, prob, ndim, name, show=True,
        sampled=False, return_uncertainty=False):

        # Parameters might have already been sampled
        if not sampled:
            params_sample, prob_sample = self.sample_params(params, prob, ndim)
        else:
            params_sample = params
            prob_sample = prob

        n = int(self.significant_figures)
        out_fmt = '{0:<18}: {1:>12} + {2:>12} - {3:>12}'

        mask = ~np.isnan(params_sample)
        params_sample = params_sample[mask]

        # Get 16-50-84 values for param_sample now that we've restricted sample
        # to chi2 bounds
        best = np.percentile(params_sample, 50)
        minval = np.percentile(params_sample, 16)
        maxval = np.percentile(params_sample, 84)

        mcmc = utilities.round_to_n(best, n)
        log_mcmc = np.log10(mcmc)
        if np.isnan(log_mcmc):
            log_mcmc = 0.0
        digits = int(np.ceil(log_mcmc))
        decimal_place = -1 * (digits - n)
        if float(mcmc)==int(mcmc) and decimal_place < 1:
            mcmc=int(mcmc)

        minval = round(minval, decimal_place)
        maxval = round(maxval, decimal_place)
        maxval = maxval-mcmc
        minval = mcmc-minval

        if float(minval)==int(minval) and decimal_place < 1:
            minval=int(minval)
        if float(maxval)==int(maxval) and decimal_place < 1:
            maxval=int(maxval)

        if name=='luminosity':
            logL_unc = 2.17 * self.distance[1]/self.distance[0]
            minval = minval + logL_unc
            maxval = maxval + logL_unc


        if mcmc<1 and np.log10(mcmc)<-3:
            str_fmt = '%.3e'
            mcmc = str_fmt % mcmc
            maxval = str_fmt % maxval
            minval = str_fmt % minval
        elif decimal_place>0:
            str_fmt = '%7.{0}f'.format(int(decimal_place))
            mcmc = str_fmt % mcmc
            maxval = str_fmt % maxval
            minval = str_fmt % minval

        if show: print(out_fmt.format(name, mcmc, maxval, minval))

        if return_uncertainty:
            return(float(maxval), float(minval))
        else:
            return(best)

    def get_bolometric_correction(self, model_type, params, prob, ndim, inst_filt,
        decimal_place=3):

        params_sample, prob_sample = self.sample_params(params, prob, ndim,
            nsamples=self.nsamples)

        lidx = np.array(['lum' in par for par in self.model_fit_params])
        tidx = np.array(['temperature' in par for par in self.model_fit_params])

        lum = 10**params_sample[:,lidx]

        # Get the bolometric magnitude from the luminosity in Lsol
        bolmag = -2.5*np.log10(lum) + 4.74

        # Apply distance modulus since model mags will be distance corrected
        bolmag = bolmag + self.dm

        # Now get magnitude in input bandpass from the chosen model
        extinction=self.host_ext

        mags = []
        bar = progressbar.ProgressBar(max_value=len(params_sample))
        bar.start()
        for i,s in enumerate(params_sample):
            bar.update(i)
            model_mag, Av, Rv = self.compute_model_mag(np.array([inst_filt]), s,
                extinction=extinction)
            mags.append(model_mag)
        bar.finish()

        mags = np.array(mags)
        bcs = bolmag - mags

        best = np.percentile(bcs, 50)
        minval = np.percentile(bcs, 16)
        maxval = np.percentile(bcs, 84)

        best = round(best, decimal_place)

        maxval = maxval-best
        minval = best-minval

        minval = round(minval, decimal_place)
        maxval = round(maxval, decimal_place)

        print(f'Bolometric correction to {inst_filt} is {best} + {maxval} - {minval}')

        # Formart objname from input filename
        objname = ''
        phottable = self.phottable
        if 'name' in phottable.meta.keys():
            objname = phottable.meta['name']
        else:
            objname = self.filename
            if '/' in objname: objname = os.path.split(objname)[1]
            objname = objname.replace('.txt','')
            objname = objname.replace('.dat','')
            objname = objname.replace('.cat','')

        bc_file = os.path.join(self.dirs['bcs'], f'{objname}_{inst_filt}_BC.dat')
        with open(bc_file, 'w') as f:
            for val in bcs:
                if isinstance(val, list): val=val[0]
                elif isinstance(val, np.ndarray): val=val[0]
                f.write(f'{val} \n')

    def run_emcee(self, phottable, sigma=1.0, nsteps=5000, nwalkers=100,
        guess_type='params'):

        model_type = self.model_type

        # Indicate start of mcmc iteration
        self.make_banner(f'Starting MCMC for {model_type}')

        # This returns an absolute magnitude and colors for comparison for
        # the model data.  In this way, we can avoid over-estimating the
        # uncertainties due to distance and extinction by doing a filter-by-
        # filter comparison the absolute magnitudes
        mjd, inst_filt, mag, magerr = self.get_fit_parameters(phottable)

        # Get emcee parameters
        guess = self.get_guess(self.model_type, guess_type=guess_type)
        ndim = len(self.model_fit_params)

        # Load emcee backend
        if self.options: notau = self.options.notau
        backend = self.load_backend(self.model_type, self.phottable,
            notau=notau)

        # Decide if we're going to use an initial position from backend
        use_backend_pos = False
        if os.path.exists(backend.filename):
            try:
                if backend.iteration>0:
                    use_backend_pos = True
            except KeyError:
                pass

        # Check that nwalkers is consistent with the number of walkers on the
        # backend
        if use_backend_pos:
            walkers_backend = backend.shape[0]
            if nwalkers!=walkers_backend:
                m = 'WARNING: number of walkers on backend {0} does not '+\
                    'match input number of walkers {1}'
                m = m.format(walkers_backend, nwalkers)
                print(m)
                m = 'Do you want to change nwalkers to {0} [y/n]? '.format(
                    walkers_backend)
                resp = input(m)
                if resp=='y' or resp=='yes':
                    nwalkers = walkers_backend
                    self.options.nwalkers = walkers_backend
                else:
                    m = 'ERROR: inconsistent nwalkers on backend.\n'
                    m+= 'To solve this issue, use --nwalkers {0} '.format(
                        walkers_backend)
                    m+= 'or delete current backend.\n'
                    m+= 'Exiting...'
                    print(m)
                    sys.exit(1)

        if use_backend_pos:
            if self.verbose:
                print('Current number of iterations on backend:',
                    backend.iteration)
            init_pos = backend.get_last_sample()
        else:
            init_pos = self.get_init_pos(guess, ndim, nwalkers, sigma=sigma)

        # Construct emcee sampler with parameters derived above
        sampler = emcee.EnsembleSampler(nwalkers, ndim, self.log_likelihood,
            args=(inst_filt, mag, magerr), backend=backend,
            blobs_dtype=(float, float))

        # Run MCMC step - slow. nsteps=0 reloads an existing backend and
        # reports results without appending more samples.
        if nsteps > 0:
            sampler.run_mcmc(init_pos, nsteps, progress=True)
        elif not use_backend_pos:
            print('ERROR: --nsteps 0 requires an existing backend. Exiting...')
            sys.exit(1)

        # Read current model probabilities, samples, and blobs from backend
        reader = self.load_backend(self.model_type, self.phottable)
        sample = np.array(reader.get_chain(flat=True))
        prob = np.array(reader.get_log_prob(flat=True))
        blob = np.array(reader.get_blobs(flat=True))

        if self.verbose:
            print('Current number of samples in backend:', len(sample))
            mask = ~np.isinf(prob)
            print('Minimum chi^2 is:','%.7f'%(-1.0*np.max(prob)))
            print('\n\n')

        self._report_sampler_results(sample, prob, blob, ndim, inst_filt,
            mag, magerr, mjd)

    def _report_sampler_results(self, sample, prob, blob, ndim, inst_filt,
        mag, magerr, mjd):
        """
        Report best-fit parameters, radius, dust, and model mags from sampler output.

        Parameters
        ----------
        sample : ndarray
            Shape (n_steps, ndim); parameter samples.
        prob : ndarray
            Log-probability for each sample.
        blob : ndarray
            Shape (n_steps, n_blobs); e.g. Av, Rv per sample.
        ndim : int
            Number of model parameters.
        inst_filt : list of str
            Instrument/filter names.
        mag, magerr : ndarray
            Magnitudes and errors.
        mjd : ndarray
            MJD for each measurement.
        """
        model_type = self.model_type
        params = []
        blobs = []
        for i, param in enumerate(self.model_fit_params):
            p = self.calculate_param_best_fit(sample[:, i], prob, ndim, param)
            params.append(p)
            if param == 'luminosity' and self.options.report_mist_mass:
                mist_table = self.load_mist(None, mist_type='terminal',
                    feh=0.0, use_inst='Theoretical', return_models=True)
                unc = self.calculate_param_best_fit(sample[:, i], prob, ndim, param,
                    return_uncertainty=True)
                idx = np.argmin(np.abs(mist_table['log_L'].data - p))
                print('Best MIST mass:', mist_table[idx]['mass'])
                p_high = p + unc[0]
                p_low = p - unc[1]
                idx_low = np.argmin(np.abs(mist_table['log_L'] - p_low))
                idx_high = np.argmin(np.abs(mist_table['log_L'] - p_high))
                print('Best MIST range:', mist_table[idx_low]['mass'],
                    mist_table[idx_high]['mass'])
        for i, param in enumerate(self.model_fit_blobs):
            b = self.calculate_param_best_fit(blob[:, i], prob, ndim, param)
            blobs.append(b)

        if self.distance[1] != 0.0 and self.verbose:
            logL_unc = 2.17 * self.distance[1] / self.distance[0]
            print('Distance: ', self.distance[0], '+/-', self.distance[1])
            print('Distance modulus:','%.4f' % self.dm, '+/-', '%.4f' % logL_unc)
            print('Additional uncertainty on log_L:','%.4f' % logL_unc)
            print('Fractional uncertainty on log_R:','%.4f' % (logL_unc / 2))

        if ('luminosity' in self.model_fit_params and
            'temperature' in self.model_fit_params):
            lidx = np.array(['lum' in par for par in self.model_fit_params])
            tidx = np.array(['temperature' in par for par in self.model_fit_params])
            lum = 10**sample[:, lidx]
            temp = sample[:, tidx] / 5777
            radius = np.sqrt(lum / temp**4)
            r = self.calculate_param_best_fit(radius, prob, ndim, 'radius')

        if ('rsg' in model_type and not self.options.skip_dust and self.verbose
            and not self.options.notau):
            print('\n\n')
            print('RSG dust parameters:')
            best_prob = np.array([np.max(prob)])
            extparams = np.array([params])
            param_sample, prob_sample = self.sample_params(sample, prob, ndim,
                nsamples=self.nsamples)
            param_sample = np.concatenate((param_sample, extparams), axis=0)
            prob_sample = np.concatenate((prob_sample, best_prob), axis=0)

            bar = progressbar.ProgressBar(max_value=len(param_sample))
            bar.start()
            bb_lum = []
            for i, p in enumerate(param_sample):
                p[1] = 10**p[1]
                bar.update(i)
                bb_lum.append(dust.get_bb_lum(p, dust_model=self._rsg_dust_model()))
            bar.finish()
            bb_lum = np.array(bb_lum)

            tidx = np.array(['dust_temp' in par for par in self.model_fit_params])
            kidx = np.array(['tau' in par for par in self.model_fit_params])
            dust_temp = param_sample[:, tidx] / 5777
            dust_temp = dust_temp[:, 0]
            radius = np.sqrt(bb_lum / dust_temp**4)
            tau = param_sample[:, kidx]
            tau = tau[:, 0]

            dust_mass = 4 * np.pi * tau * dust.kappa_V**-1 * radius * 2 *\
                radius * constants.DUST_BB_MASS
            total_mass = dust_mass / dust.DUST_TO_GAS
            v_wind = constants.RSG_V_WIND.to(u.km/u.s).value
            mlr = 4 * np.pi * tau * dust.kappa_V**-1 * radius *\
                constants.DUST_BB_WIND * v_wind / dust.DUST_TO_GAS

            r = self.calculate_param_best_fit(np.log10(bb_lum), prob_sample, ndim,
                'dust luminosity', sampled=True)
            r = self.calculate_param_best_fit(radius, prob_sample, ndim,
                'dust radius', sampled=True)
            r = self.calculate_param_best_fit(dust_mass, prob_sample, ndim,
                'dust mass', sampled=True)
            r = self.calculate_param_best_fit(total_mass, prob_sample, ndim,
                'total mass', sampled=True)
            r = self.calculate_param_best_fit(mlr, prob_sample, ndim,
                'mass-loss rate', sampled=True)

        if self.options.bolometric_correction:
            self.get_bolometric_correction(model_type, sample, prob, ndim,
                self.options.bolometric_correction)

        if self.verbose:
            print('\n\n')

        if not blobs and self.host_ext:
            blobs = self.host_ext

        model_mag, Av, Rv = self.compute_model_mag(inst_filt, params,
            extinction=blobs)

        if self.verbose:
            self.print_model_results(inst_filt, model_mag, mag, magerr, params,
                blobs, mjd)

    def run_dynesty(self, phottable, nlive=500, bound='multi', guess_type='params'):
        """
        Run nested sampling with dynesty.

        Uses the same likelihood as run_emcee. When extinction is modeled,
        Av and Rv are included as sampled parameters.

        Parameters
        ----------
        phottable : Table
            Photometry table (used for get_fit_parameters).
        nlive : int, optional
            Number of live points. Default 500.
        bound : {'single', 'multi', 'balls', 'cubes'}, optional
            Dynesty bound method. Default 'multi'.
        guess_type : str, optional
            Passed to get_guess (unused for dynesty). Default 'params'.

        Raises
        ------
        ImportError
            If dynesty is not installed.
        """
        if not _HAS_DYNESTY:
            raise ImportError('dynesty is required for run_dynesty. Install with: pip install dynesty')
        model_type = self.model_type
        self.make_banner(f'Starting nested sampling (dynesty) for {model_type}')

        mjd, inst_filt, mag, magerr = self.get_fit_parameters(phottable)
        nparams = len(self.model_fit_params)
        include_ext = (self.extinction_model and self.model_fit_blobs)
        if include_ext:
            param_names = list(self.model_fit_params) + ['Av', 'Rv']
            bounds_list = [self.bounds.get(p, [0.0, 1.0]) for p in self.model_fit_params]
            bounds_list.append(self.bounds['Av'])
            bounds_list.append(self.bounds['Rv'])
        else:
            param_names = list(self.model_fit_params)
            bounds_list = [self.bounds.get(p, [0.0, 1.0]) for p in self.model_fit_params]

        def _cap(b):
            lo, hi = (b[0], b[1]) if len(b) >= 2 else (0.0, 1.0)
            hi = hi if np.isfinite(hi) else 10.0
            return (float(lo), float(hi))

        ndim = len(param_names)
        bounds_arr = np.array([_cap(b) for b in bounds_list])

        def prior_transform(u):
            return bounds_arr[:, 0] + u * (bounds_arr[:, 1] - bounds_arr[:, 0])

        def logl(theta):
            if include_ext:
                theta_mod = theta[:nparams]
                ext = (float(theta[-2]), float(theta[-1]))
            else:
                theta_mod = theta
                ext = None
            ll, _, _ = self.log_likelihood(theta_mod, inst_filt, mag, magerr, extinction=ext)
            return ll

        sampler = dynesty.NestedSampler(
            logl, prior_transform, ndim,
            bound=bound, nlive=nlive,
        )
        sampler.run_nested(print_progress=self.verbose)
        res = sampler.results

        samples = res.samples
        logl_vals = res.logl
        weights = np.exp(res.logwt - res.logz[-1])
        inds = np.random.choice(len(weights), size=min(2000, len(weights)), p=weights, replace=True)
        sample = samples[inds]
        prob = logl_vals[inds]

        if include_ext:
            sample = sample[:, :nparams]
            blob = samples[inds][:, nparams:]
        else:
            nblob = len(self.model_fit_blobs)
            if nblob and self.host_ext:
                blob = np.tile(self.host_ext, (len(sample), 1))
            else:
                blob = np.zeros((len(sample), max(1, nblob)))

        self._report_sampler_results(sample, prob, blob, nparams, inst_filt,
            mag, magerr, mjd)

    # Check bounds for input model parameters
    def check_bounds(self, theta):
        for i,par in enumerate(self.model_fit_params):
            if theta[i] < self.bounds[par][0] or theta[i] > self.bounds[par][1]:
                return(True)
        return(False)

    # Given an input set of inst_filts and model params theta, forward model to
    # the observed apparent mag (for given self.model_type, self.dm, extinction)
    def compute_model_mag(self, inst_filt, theta, extinction=None):

        model_mag = self.model_functions[self.model_type](inst_filt, *theta)

        # Catch bad model_mag value
        if model_mag is None:
            return(None, None, None)
        elif all([math.isnan(val) for val in model_mag]):
            return(None, None, None)

        # Apply dm and extinction according to probability distribution
        model_mag = np.array(model_mag) + self.dm
        if extinction is not None:
            Av, Rv = extinction
        else:
            Av, Rv = self.inject_uniform_into_cdf(self.extinction['Av'],
                self.extinction['Rv'], self.extinction['cdf'])

        for i,val in enumerate(inst_filt):
            if self.extinction_model:
                model_mag[i] += self.extinction['function'][val](Rv, Av)
            elif self.host_ext:
                model_mag[i] += self.rv[val](Rv) * Av/Rv

            model_mag[i] += self.rv[val](3.1) * self.mw_ebv

        # Output model magnitudes and extinction values as blobs
        return(model_mag, Av, Rv)

    # Estimate log likelihood for a given age, mass, and data set
    def log_likelihood(self, theta, inst_filt, mag, magerr, extinction=None):

        if self.check_bounds(theta):
            return(-np.inf, None, None)

        if not extinction and self.host_ext:
            extinction=self.host_ext

        model_mag, Av, Rv = self.compute_model_mag(inst_filt, theta,
            extinction=extinction)

        # Catch bad model_mag value
        if model_mag is None:
            return(-np.inf, Av, Rv)

        # Flag missing data values
        mask = np.array(~np.isnan(model_mag))
        mag = mag[mask]
        magerr = magerr[mask]
        model_mag = model_mag[mask]

        # Handle limits
        if self.limits:
            limmask = magerr==0.0
            for m, mm in zip(mag[limmask], model_mag[limmask]):
                if m > mm:
                    return(-np.inf, Av, Rv)

            mag = mag[~limmask]
            magerr = magerr[~limmask]
            model_mag = model_mag[~limmask]
            inst_filt = inst_filt[~limmask]

            # If all of the limits have passed check and there are no data
            # left, then we are in limit mode, so just return 1.0

            if len(mag)==0:
                return(-1.0, Av, Rv)

        chi2 = 1.0
        if self.extinction['likelihood']:
            chi_scale = self.extinction['interpolation'](Av, Rv)
        else:
            chi_scale = 1.0

        if self.options.use_variance:
            chi2 = 0.0
            for i in np.arange(len(mag)):
                chi2 += 0.5 * ((mag[i]-model_mag[i])**2 / (magerr[i]**2 + theta[-1]**2))
                chi2 += 0.5 * np.log(2*np.pi * (magerr[i]**2 + theta[-1]**2))
        else:
            chi2 = 0.5 * np.sum((mag-model_mag)**2 / magerr**2)

        chi2 = chi2 * chi_scale

        return(-1.0*chi2, Av, Rv)

    # Calculates extinction in input bandpass given Av and Rv
    def calculate_extinction(self, Av, Rv, bandpass):

        test = self.extinction_law(self.waves, Av, Rv)
        flat = np.zeros(len(self.waves))+1.0

        # Same flux unit as extinction_law (photlam): band extinction is
        # Delta m between uniform and transmitted spectra in that unit.
        test1 = S.ArraySpectrum(self.waves, flat, fluxunits='photlam')
        test2 = S.ArraySpectrum(self.waves, flat * test.flux, fluxunits='photlam')

        kwargs = {'force': 'taper', 'binset': self.waves}

        obs1 = S.Observation(test1, bandpass, **kwargs)
        obs2 = S.Observation(test2, bandpass, **kwargs)

        # This is extinction in bandpass
        a_lambda = obs2.effstim('abmag')-obs1.effstim('abmag')

        return(a_lambda)

    # For a given set of bandpasses, calculate a grid of extinction values
    # A_filter given a range of extinction values Av and a range of reddening
    # values Rv
    def calculate_extinction_grid(self, inst_filt, Rv=np.linspace(1.0,6.0,30),
        Av=np.linspace(0.5,5.5,60)):

        bandpasses = [self.inst_filt_to_bandpass(i) for i in inst_filt]

        if self.verbose:
            print('\n\nCalculating extinction grid for',','.join(inst_filt))
            print('Using Av_min={0}, Av_max={1}, Rv_min={2}, Rv_max={3}'.format(
                np.min(Av), np.max(Av), np.min(Rv), np.max(Rv)))

        extinctionfile = self.dirs['extinction']+self.files['extinction']['file']
        if os.path.exists(extinctionfile+'.npy'):
            extinction_grid = np.load(extinctionfile+'.npy',
                allow_pickle=True)[()]
        else:
            extinction_grid = {}

        # Check that shape of grid is same as Av, Rv and that keys exist
        for val in inst_filt:
            if (val not in extinction_grid.keys() or
                extinction_grid[val].shape!=(len(Av), len(Rv))):
                extinction_grid[val] = None

        for i in np.arange(len(bandpasses)):
            bp = bandpasses[i] ; val = inst_filt[i]
            if val in extinction_grid.keys():
                if extinction_grid[val] is not None:
                    continue

            extinction_grid[val]=np.zeros((len(Av), len(Rv)))

            if self.verbose: print('Calculating extinction values for',val)

            for j,val1 in enumerate(Av):
                for k,val2 in enumerate(Rv):
                    outval = self.calculate_extinction(val1, val2, bp)
                    extinction_grid[val][j,k] = outval

        np.save(extinctionfile, extinction_grid, allow_pickle=True)

        # Interpolate the extinction grid so we can inject Av,Rv pairs and get
        # back an extinction value
        for key in extinction_grid.keys():
            if self.verbose: print('Running interpolation for',key)
            self.extinction['function'][key] = interpolate.interp2d(Rv, Av,
                extinction_grid[key], kind='cubic', bounds_error=False)

    def print_model_results(self, inst_filt, model, mag, magerr, theta, blobs,
         mjd, outtype=''):

        chi2, Av, Rv = self.log_likelihood(theta, inst_filt, mag, magerr,
            extinction=blobs)

        model_type = self.model_type
        if outtype=='initial':
            self.make_banner(f'Current best fit for: {model_type}')

        print('Input model parameters:')
        for name,par in zip(self.model_fit_params, theta):
            par = '%.4f'%float(par)
            print(f'{name} = {par}')

        if self.model_fit_blobs:
            print('Input host extinction:')
            for name,par in zip(self.model_fit_blobs, blobs):
                par = '%.4f'%par
                print(f'{name} = {par}')

        print('Av =', Av)
        print('Rv =', Rv)
        print('\n\n')

        # format output for each observation

        print('Model fit by observation:')
        fmt = '{mjd:<14} {inst:<20} {mag:<8} {err:<7} {model:<9} {lik:>10} {cum_lik:>10} {chi:>10} {cum_chi:>10}'
        print(fmt.format(mjd='MJD', inst='INST_FILT',mag='MAG',err='MAGERR',
            model='MODEL',lik='LIKELY',cum_lik='CUM LIKELY', 
            chi='CHI2', cum_chi='CUM CHI2'))
        running_likelihood=0.0
        running_chi=0.0
        for val in zip(inst_filt, mag, magerr, model, mjd):
            if float(val[2])!=0.0:
                if self.options.use_variance:
                    lik=0.5*((val[1]-val[3])**2/(val[2]**2 + theta[-1]**2))
                    lik+=0.5 * np.log(2*np.pi * (val[2]**2 + theta[-1]**2))
                else:
                    lik=((val[1]-val[3])**2/(val[2]**2))

                chi = ((val[1]-val[3])**2/(val[2]**2))
                
                running_likelihood += lik 
                running_chi += chi

                if lik>1.0e5:
                    lik='{:4e}'.format(lik)
                else:
                    lik='%.4f'%lik

                if chi>1.0e5:
                    chi='{:4e}'.format(chi)
                else:
                    chi='%.4f'%chi

            elif val[3] < val[1]:
                chi='inf'
                lik='nan'
            else:
                chi='nan'
                lik='nan'
            print(fmt.format(mjd=val[4], inst=val[0], mag='%2.4f'%float(val[1]),
                err='%.4f'%float(val[2]), model='%2.4f'%float(val[3]),
                lik=lik, cum_lik='%.4f'%running_likelihood,
                chi=chi, cum_chi='%.4f'%running_chi))

        if self.extinction['likelihood']:
            value = self.extinction['interpolation'](Av, Rv).item()
            print('Total Extinction chi^2:', value)

        if np.isinf(chi2):
            print('Sum chi^2 for best: inf')
        elif isinstance(chi2, float):
            print('Sum chi^2 for best: {0}'.format('%.4f'%(-1.0*chi2)))
        else:
            print('Sum chi^2 for best: {0}'.format('%.4f'%(-1.0*chi2.item())))

    def get_wavelength_widths(self, spectrum, bandpasses):

        def _to_aa(val):
            # synphot pivot()/rectwidth() return astropy Quantity; older returns float.
            if hasattr(val, 'to_value'):
                return float(val.to_value(u.AA))
            if hasattr(val, 'value'):
                return float(val.value)
            return float(val)

        wave = [] ; width = []
        for bp in bandpasses:
            # Pivot wavelength and rectangular width come from the bandpass
            # itself. Observing the model spectrum is unnecessary here and
            # fails when a dusty RSG SED (0.2-10 um) does not overlap a
            # long-wavelength filter such as MIRI F2100W.
            wave.append(_to_aa(bp.pivot()))
            width.append(_to_aa(bp.rectwidth())/2.)

        return(np.array(wave), np.array(width))

    # Make sure all standard output is formatted in the same way with banner
    # messages for each module
    def make_banner(self, message):
        print('\n\n'+message+'\n'+'#'*80+'\n'+'#'*80+'\n\n')

    def parse_photfile(self, objname):
        filename = objname+'.dat'
        if os.path.exists(filename):
            return(filename)
        elif os.path.exists(self.dirs['input']+filename):
            return(self.dirs['input']+filename)
        else:
            return(None)

def main():
    # Start timer, create sed_fitter instance
    start = time.time()
    sed = sed_fitter()

    # Handle the --help option
    if '-h' in sys.argv or '--help' in sys.argv:
        parser = sed.add_options(usage=sed.usagestring)
        options = parser.parse_args()
        sys.exit()

    # Starting banner
    sed.command = ' '.join(sys.argv)
    sed.make_banner('Starting: {cmd}'.format(cmd=sed.command))

    parser = sed.add_options(usage=sed.usagestring)
    opt = parser.parse_args()
    sed.options = opt

    sed.nsamples = opt.nsamples

    photfile = sed.parse_photfile(opt.objname)
    if not photfile or not os.path.exists(photfile):
        inpfile = sys.argv[1]
        print(f'ERROR: input photfile {inpfile} does not exist!  Exiting...')
        sys.exit(1)

    if opt.model not in list(model_fit_params.keys()):
        model = opt.model
        print(f'ERROR: model type {model} not allowed!  Exiting...')
        sys.exit(1)

    run_models = [opt.model]*opt.niter
    for model in run_models:
        # Grab options again in case they were changed as part of an iteration
        opt = sed.options

        # Set model type and import photometry table, bandpasses
        # Input host extinction in (Av,Rv)
        sed.set_model_type(model, extinction=opt.extinction, notau=opt.notau)
        sed.phottable = sed.import_phottable(photfile)
        mjd, inst_filt, mag, magerr = sed.get_fit_parameters(sed.phottable)
        bandpasses = [sed.inst_filt_to_bandpass(i) for i in inst_filt]

        # Load extinction priors
        # This can be done with input E(B-V) and Rv values for the host or by
        # calculating a grid of extinction values for the input model parameters
        sed.load_extinction()
        sed.load_models(sed.phottable)

        # Check if there is a backend for the current photometry table and model
        # and import or make one if there's not a current one
        sed.backend = sed.load_backend(model, sed.phottable, notau=opt.notau)

        # Get an initial guess for the model parameter values and compute the
        # model magnitudes and chi^2 for those model parameters
        theta = sed.get_guess(model, guess_type='params')
        ext = sed.host_ext
        model, Av, Rv = sed.compute_model_mag(inst_filt, theta, extinction=ext)
        chi2, Av, Rv = sed.log_likelihood(theta, inst_filt, mag, magerr,
            extinction=ext)

        if sed.verbose:
            sed.print_model_results(inst_filt, model, mag, magerr, theta, ext,
                mjd, outtype='initial')

        if opt.sampler == 'dynesty':
            sed.run_dynesty(sed.phottable, nlive=opt.nlive, bound=opt.dynesty_bound)
        else:
            sed.run_emcee(sed.phottable, sigma=opt.sigma, nsteps=opt.nsteps,
                nwalkers=opt.nwalkers)

if __name__ == "__main__":
    main()
