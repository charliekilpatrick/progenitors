"""
Dust and RSG (red supergiant) SED utilities.

Provides dust attenuation curves (graphite/silicate, Rout/Rin=2 or 10), RSG
model spectra, and combined star+dust spectra for fitting. Data files are read
from data/dust/ (wavelength, opacity, RSG grids).

The attenuation curves are the fits by Kochanek, Khan & Dai (2012, ApJ 759, 20)
to DUSTY models of a 1/r^2 shell. The light that the shell absorbs is emitted
again by dust that cools outward (see DustShell). The dust temperature of a
model is that of the inner edge of the shell. From 0.5 to 25 micron,
magnitudes agree with DUSTY to 0.06 mag rms for tau_V < 2.5 and 0.2 mag rms
for tau_V up to 20.
"""
from astropy.io import ascii
import numpy as np
from scipy import interpolate

try:
    from scipy.integrate import simps
except ImportError:
    from scipy.integrate import simpson

    def simps(y, x=None, dx=1.0, axis=-1):
        if x is not None:
            return simpson(y, x=x, axis=axis)
        return simpson(y, dx=dx, axis=axis)
from . import synphot_compat as S
from .bandpasses import BANDPASS_DIR, band_weights, read_bandpass
from .interp import Interp2d, update_interpolator
import functools
import os
import pickle

_sed_root = os.path.dirname(os.path.abspath(__file__))
dustdir = os.path.join(_sed_root, 'data', 'dust') + os.sep

# RSG models for range of temperatures
temp=[2600,2800,3000,3200,3300,3400,3500,3600,3700,3800,3900,4000,
            4250,4500,5000,6000,7000,8000]
temp = np.array(temp)

# This is the total integrated flux of a source with Lum = 1 Lsun in units of
# erg/s/cm2.  Used to renormalize the RSG spectrum.  This is equivalent to
# 3.839e33/(4 * pi * (10 * 3.08568025e18)^2) for 1 Lsol at 10 pc.
FLUX_SCALE = 3.22398177e-7

# Dust-to-gas mass ratio assumption
DUST_TO_GAS = 0.01

# Wavelength range (Angstrom) of the models. The attenuation curves are not valid
# below 0.3 micron.
WAVE_MIN_AA = 3.0e3
WAVE_MAX_AA = 2.0e6

data10 = np.loadtxt(dustdir+'data10.dat', unpack=True, dtype=float)
#data05 = np.loadtxt(dustdir+'data05.dat', unpack=True, dtype=float)
#data0_5 = np.loadtxt(dustdir+'data0-5.dat', unpack=True, dtype=float)
#data00 = np.loadtxt(dustdir+'data00.dat', unpack=True, dtype=float)

kappa = np.loadtxt(dustdir+'dust01_trans.dat')
wavelength = np.loadtxt(dustdir+'wavelength.dat')

def rebin(a, newshape):
    """Rebin 1D array `a` to length `newshape` by averaging consecutive bins."""
    newarray = np.zeros(newshape)
    curr = 0
    for i in np.arange(newshape):
        s = slice(curr, curr+int(a.shape[0]/newshape), 1)
        newarray[i] = np.mean(a[s])
        curr += int(a.shape[0]/newshape)
    return newarray

wavelength = rebin(wavelength, 7748)
rsg_10 = Interp2d(wavelength, temp, data10)
#rsg_05 = Interp2d(wavelength, temp[:data05.shape[0]], data05)
#rsg_0_5 = Interp2d(wavelength, temp[:data0_5.shape[0]], data0_5)
#rsg_00 = Interp2d(wavelength, temp[:data00.shape[0]], data00)

# kappa_V, the opacity in V-band calculated from dust01_trans.dat
_bp_wave, _bp_thru = read_bandpass(os.path.join(BANDPASS_DIR, 'JOHNSON.V.dat'))
_kappa_on_bp = np.interp(_bp_wave, wavelength, kappa, left=0.0, right=0.0)
kappa_V = float(np.trapezoid(_kappa_on_bp * _bp_thru, _bp_wave) /
                np.trapezoid(_bp_thru, _bp_wave))

# Wavelengths of the star+dust models: those of the RSG spectra, which end at 20
# micron, and a logarithmic grid beyond
model_wave = np.concatenate([wavelength[wavelength >= WAVE_MIN_AA],
    np.geomspace(wavelength[-1], WAVE_MAX_AA, 151)[1:]])

# Absorption and total opacity relative to the total at 0.55 micron
_opacity = np.loadtxt(dustdir+'draine_lee_mrn.dat', unpack=True)

def _as_tau(p):
    """Return tau_V as a float from a scalar or length-1 array."""
    arr = np.asarray(p, dtype=float).reshape(-1)
    return float(arr[0])

# Graphite, Rout/Rin=2
def get_avg2(x, p):
    l=x*1.0e-4
    t=_as_tau(p)/10.0
    tgra1 = (0.500446 + 1.795729*t - 1.877658*t*t + 0.852820*t**3 - 0.141635*t**4)
    tgra2 = (4.318269 - 14.236698*t + 13.804110*t*t - 5.991369*t**3+0.959539*t**4)/l
    tgra3 = (-5.114167 + 32.462564*t - 26.895305*t*t + 10.197398*t**3 - 1.414338*t**4)/l**2
    tgra4 = (3.384105 - 21.107633*t + 12.229167*t*t - 2.172318*t**3 - 0.149866*t**4)/l**3
    tgra5 = (-1.059677 + 5.553703*t - 1.527415*t*t - 0.881450*t**3+0.391763*t**4)/l**4
    tgra6 = (0.121772 - 0.518968*t - 0.048566*t*t + 0.248002*t**3 - 0.077054*t**4)/l**5
    agraphite2 = (tgra1 + tgra2 + tgra3 + tgra4 + tgra5 + tgra6)*t*l**(-1.375229)

    return(agraphite2)

def get_gvg2(x, p):
    l=x*1.0e-4
    s=(_as_tau(p)/10.0)**(1/2)
    ggra1 = (0.091091-2.031641*s + 5.049221*s*s-6.399577*s**3+2.086527*s**4)
    ggra2 = (-0.705931 + 3.566326*s-40.821335*s*s + 48.029644*s**3-14.815801*s**4)/l
    ggra3 = (1.604726-22.761479*s + 90.223336*s*s-88.179577*s**3 + 25.041643*s**4)/l**2
    ggra4 = (-1.240894 + 20.383229*s-63.820599*s*s + 57.434801*s**3-15.475733*s**4)/l**3
    ggra5 = (0.392600-6.856117*s + 19.106438*s*s-16.340312*s**3+4.240107*s**4)/l**4
    ggra6 = (-0.044443 + 0.800158*s-2.078890*s*s + 1.716855*s**3-0.433098*s**4)/l**5
    ggraphite2 = -(ggra1 + ggra2 + ggra3 + ggra4 + ggra5 + ggra6)*s/(1 + l**(3.608885))

    return(ggraphite2)

# Graphite, Rout/Rin=10
def get_avg10(x, p):
    l=x*1.0e-4
    t=_as_tau(p)/10.0
    tgra1 = (0.760499 + 0.879164*t - 0.350748*t*t - 0.039612*t**3+0.034161*t**4)
    tgra2 = (4.061343 - 7.166933*t + 2.791544*t*t + 0.214647*t**3 - 0.233685*t**4)/l
    tgra3 = (-5.133851 + 16.344656*t - 4.283100*t*t - 1.764900*t**3+0.780217*t**4)/l**2
    tgra4 = (3.387184 - 10.066016*t - 1.260999*t*t + 4.103272*t**3 - 1.160204*t**4)/l**3
    tgra5 = (-1.052057 + 2.479576*t + 1.618868*t*t - 2.030708*t**3+0.516503*t**4)/l**4
    tgra6 = (0.120327 - 0.214118*t - 0.293914*t*t + 0.295687*t**3 - 0.071840*t**4)/l**5
    agraphite10 = (tgra1 + tgra2 + tgra3 + tgra4 + tgra5 + tgra6)*t*l**(-1.475236)

    return(agraphite10)

# Silicate, Rout/Rin=2
def get_avs2(x, p):
    l=x*1.0e-4
    t=_as_tau(p)/10.0
    tsil1 = (0.437549 - 0.446323*t + 0.648423*t*t - 0.321970*t**3+0.055555*t**4)
    tsil2 = (-0.486741 + 4.034854*t - 5.530127*t*t + 2.711095*t**3 - 0.469112*t**4)/l
    tsil3 = (1.166512 - 12.015845*t + 14.917191*t*t - 7.058630*t**3+1.204954*t**4)/l**2
    tsil4 = (-0.655682 + 13.849514*t - 14.342367*t*t + 6.165157*t**3 - 0.984406*t**4)/l**3
    tsil5 = (0.169689 - 4.956815*t + 4.137525*t*t - 1.419899*t**3+0.176166*t**4)/l**4
    tsil6 = (-0.016829 + 0.582619*t - 0.381166*t*t + 0.083593*t**3 - 0.002153*t**4)/l**5
    asilicate2 = (tsil1 + tsil2 + tsil3 + tsil4 + tsil5 + tsil6)*t*l**(-0.642318)

    return(asilicate2)

# Silicate, Rout/Rin=10
def get_avs10(x, p):
    l=x*1.0e-4
    t=_as_tau(p)/10.0
    tsil1 = (0.197398 - 0.293417*t + 0.192686*t*t - 0.041375*t**3+0.000902*t**4)
    tsil2 = (0.093593 + 2.491030*t - 1.453387*t*t + 0.239280*t**3+0.013273*t**4)/l
    tsil3 = (0.357331 - 6.883382*t + 3.239407*t*t - 0.198182*t**3 - 0.121949*t**4)/l**2
    tsil4 = (0.022567 + 7.169214*t - 1.884278*t*t - 0.728088*t**3+0.309664*t**4)/l**3
    tsil5 = (-0.065599 - 2.173130*t - 0.305525*t*t + 0.839291*t**3 - 0.223389*t**4)/l**4
    tsil6 = (0.012188 + 0.216324*t + 0.133118*t*t - 0.153598*t**3+0.036469*t**4)/l**5
    asilicate10 = (tsil1 + tsil2 + tsil3 + tsil4 + tsil5 + tsil6)*t*l**(-0.323043)

    return(asilicate10)

def get_dust(x, p, model='g2'):
    """Dust opacity curve A(lambda). `x` wavelength (Angstrom), `p` tau_V (scalar or length-1 array). `model`: g2, s2, g10, s10."""
    if model=='g2': dust = get_avg2(x, p)
    elif model=='s2': dust = get_avs2(x, p)
    elif model=='g10': dust = get_avg10(x, p)
    elif model=='s10': dust = get_avs10(x, p)

    dust[np.where(dust < 0)] = 0

    return(dust)

def get_rsg(scale, temp, model='10'):
    """RSG spectrum in flam (erg/s/cm2/AA), scaled to luminosity `scale` (Lsun) at temperature `temp` (K). Only model='10' is loaded."""
    if model=='10': flux=rsg_10(wavelength, temp)
    elif model=='05': flux=rsg_05(wavelength, temp)
    elif model=='0_5': flux=rsg_0_5(wavelength, temp)
    elif model=='00': flux=rsg_00(wavelength, temp)

    # Includes the Rayleigh-Jeans tail beyond the last wavelength
    normalize = simps(flux, x=wavelength) + flux[-1]*wavelength[-1]/3.0
    # Renormalize the RSG spectrum so it's in units of erg/s/cm2/angstrom for
    # synphot to interpret
    flux = scale * FLUX_SCALE * flux/normalize

    return(flux)

def get_star(scale, temp, model='10'):
    """RSG spectrum as in get_rsg, on `model_wave`, with a Rayleigh-Jeans tail beyond 20 micron."""
    flux = get_rsg(scale, temp, model=model)
    tail = model_wave > wavelength[-1]
    return np.concatenate([flux[wavelength >= WAVE_MIN_AA],
        flux[-1] * (model_wave[tail]/wavelength[-1])**-4])

def _trapezoid_weights(x):
    """Weights w for which w @ y is the trapezoid integral of y(x)."""
    step = np.diff(x)
    return 0.5 * (np.append(step, 0.0) + np.append(0.0, step))

class DustShell(object):
    """
    Attenuation and emission of a 1/r^2 dust shell around an RSG.

    Dust at radius r is heated by the star, dimmed by the dust inside r, and
    radiates its absorption opacity times a Planck function. It is as hot as
    `dust_temp` at the inner edge, and the balance of heating and cooling gives
    the temperature elsewhere. Emission is dimmed on its way out. The total is
    scaled to the luminosity that the shell absorbs. HEATING and ESCAPE replace
    a full radiative transfer calculation. They were chosen to match DUSTY for
    both compositions, Rout/Rin = 2 and 10 and tau_V up to 20.

    Parameters
    ----------
    dust_model : str
        g2, s2, g10 or s10: composition and Rout/Rin.
    """
    HEATING = 0.5   # share of the attenuation that applies to dust heating
    ESCAPE = 2.0    # path length of the emission relative to a radial path

    def __init__(self, dust_model='g2'):
        self.dust_model = dust_model
        absorb, total = _opacity[1:3] if dust_model[0]=='s' else _opacity[3:5]
        def opacity(wave, values):
            return np.exp(np.interp(np.log(wave), np.log(_opacity[0]*1.0e4),
                np.log(values)))

        # Radius over the inner radius, and share of tau_V inside it
        self.radius = np.linspace(1.0, float(dust_model[1:]), 30)
        self.inside = (1-1/self.radius) / (1-1/self.radius[-1])

        self.absorb = opacity(model_wave, absorb)
        self.effective = np.sqrt(self.absorb*opacity(model_wave, total))
        self.step = _trapezoid_weights(model_wave)

        # Emission is smooth, so it is computed at fewer wavelengths
        self.wave = np.geomspace(model_wave[0], model_wave[-1], 400)
        k = opacity(self.wave, absorb)
        self.escape = np.exp(-self.ESCAPE * (1-self.inside)[:, None] *
            np.sqrt(k*opacity(self.wave, total)))
        self.logT = np.linspace(np.log(20.0), np.log(2500.0), 300)
        self.planck = k * (self.wave*1.0e-4)**-5 / np.expm1(np.minimum(
            1.438777e8 / (self.wave*np.exp(self.logT)[:, None]), 600.0))
        self.cooling = np.log(self.planck @ _trapezoid_weights(self.wave))

    def attenuation(self, tau_V):
        """
        Attenuation in magnitudes on `model_wave`.

        Uses get_dust below 3 micron and the opacity above 5 micron, where the
        fits by Kochanek et al. do not include the silicate features.
        """
        x = np.clip(np.log(model_wave/3.0e4)/np.log(5.0/3.0), 0.0, 1.0)
        return ((1-x)*get_dust(model_wave, tau_V, model=self.dust_model) +
            x*2.5/np.log(10.0)*_as_tau(tau_V)*self.effective)

    def temperature(self, star, atten, dust_temp):
        """Log of dust temperature, shape (star, dust_temp, radius)."""
        heat = (star*self.absorb*self.step) @ 10**(
            -0.4*self.HEATING*atten[:, None]*self.inside)
        heat = np.log(heat/heat[:, :1]/self.radius**2)
        inner = np.interp(np.log(dust_temp), self.logT, self.cooling)
        return np.interp(heat[:, None, :] + inner[:, None], self.cooling,
            self.logT)

    def _position(self, logT):
        x = (logT-self.logT[0]) / (self.logT[1]-self.logT[0])
        i = np.clip(x.astype(int), 0, len(self.logT)-2)
        return i, x-i

    def spectrum(self, tau_V, star, dust_temp):
        """Attenuated star and dust emission for one spectrum on `model_wave`."""
        atten = self.attenuation(tau_V)
        seen = star * 10**(-0.4*atten)
        i, x = self._position(self.temperature(star[None], atten,
            np.array([float(dust_temp)]))[0, 0])
        planck = self.planck[i]*(1-x)[:, None] + self.planck[i+1]*x[:, None]
        emit = _trapezoid_weights(self.radius) @ (
            planck * self.escape**_as_tau(tau_V))
        emit = np.interp(model_wave, self.wave, emit)
        return seen, emit * (self.step @ (star-seen)) / (self.step @ emit)

    def band_fluxes(self, tau_V, stars, dust_temp, weights):
        """
        Band fluxes of many models, shape (tau_V, stars, dust_temp, band).

        `weights` has shape (len(model_wave), band). Equals the result of
        weighting the sum of the two parts of `spectrum`.
        """
        # Bands and total of an emission spectrum given on self.wave
        left = np.clip(np.searchsorted(self.wave, model_wave, side='right')-1,
            0, len(self.wave)-2)
        x = ((model_wave-self.wave[left]) / np.diff(self.wave)[left])[:, None]
        functions = np.column_stack([weights, self.step])
        coarse = np.zeros((len(self.wave), functions.shape[1]))
        np.add.at(coarse, left, functions*(1-x))
        np.add.at(coarse, left+1, functions*x)

        dr = _trapezoid_weights(self.radius)
        shell = np.arange(len(dr))
        out = []
        for tau in tau_V:
            atten = self.attenuation(tau)
            seen = stars * 10**(-0.4*atten)
            absorbed = (stars-seen) @ self.step
            table = self.planck @ (dr[:, None, None] *
                (self.escape**tau)[:, :, None] * coarse)
            i, x = self._position(self.temperature(stars, atten, dust_temp))
            emit = np.sum(table[shell, i]*(1-x)[..., None] +
                table[shell, i+1]*x[..., None], axis=2)
            out.append((seen @ weights)[:, None] +
                absorbed[:, None, None] * emit[..., :-1]/emit[..., -1:])
        return np.array(out)

@functools.lru_cache(maxsize=None)
def get_shell(dust_model='g2'):
    """DustShell for g2, s2, g10 or s10."""
    return DustShell(dust_model)

def get_bb_lum(p, rsg_model='10', dust_model='g2'):
    """Luminosity (Lsun) absorbed and emitted by dust. p = [tau_V, scale, Teff, Tdust]."""
    shell = get_shell(dust_model)
    star = get_star(p[1], p[2], model=rsg_model)
    seen = star * 10**(-0.4*shell.attenuation(p[0]))
    return(shell.step @ (star-seen) / FLUX_SCALE)

def get_ext_bb(p, rsg_model='10', dust_model='g2', sptype='all'):
    """
    Star+dust SED from 0.3 to 200 micron: p = [tau_V, Lsol, Teff, Tdust].

    Tdust is the temperature at the inner edge of the shell. Returns
    ArraySpectrum; sptype: 'all'|'i' (star without dust)|'s' (attenuated
    star)|'b' (dust emission).
    """
    star = get_star(p[1], p[2], model=rsg_model)
    if sptype in ('i', 'intrinsic'):
        flux = star
    else:
        seen, emit = get_shell(dust_model).spectrum(p[0], star, p[3])
        if sptype in ('s', 'star', 'ss', 'scaled_star'):
            flux = seen
        elif sptype in ('b', 'bb', 'dust', 'blackbody'):
            flux = emit
        else:
            flux = seen + emit
    return(S.ArraySpectrum(model_wave, flux, fluxunits='flam'))

def rsg_magnitudes(tau_V, temp, dust_temp, curves, dust_model='g2'):
    """
    AB magnitudes of get_ext_bb models with 1 Lsun, on a parameter grid.

    Parameters
    ----------
    tau_V, temp, dust_temp : 1D array
        Optical depth, and stellar and inner dust temperature in K.
    curves : list of (wavelength, throughput)
        Filter curves with wavelength in Angstrom.
    dust_model : str
        g2, s2, g10 or s10.

    Returns
    -------
    ndarray
        Shape (tau_V, temp, dust_temp, curves). NaN for a filter that extends
        below 0.3 micron, where the models start.
    """
    weights = [band_weights(model_wave, *curve) for curve in curves]
    weights = np.array([np.full(len(model_wave), np.nan) if x is None else x
                        for x in weights]).T
    star = np.array([get_star(1.0, t) for t in temp])
    fnu = get_shell(dust_model).band_fluxes(tau_V, star,
        np.asarray(dust_temp, dtype=float), weights)
    return -2.5*np.log10(fnu) - 48.6

def get_new_rsg(p, rsg_model='2', dust_model='sil'):
    """Interpolated RSG+dust spectrum from precomputed grid. p = [tau, lum, teff, tdust]. Returns ArraySpectrum in flam."""
    tau = p[0]
    lum = p[1]
    teff = p[2]
    tdust = p[3]

    file = os.path.join(_sed_root, 'data', 'interpolate', f'rsg_{dust_model}_s{rsg_model}_fullgrid.pkl')
    with open(file, 'rb') as f:
        models = update_interpolator(pickle.load(f))

    wavelengths = np.linspace(2000, 100000, 5000)
    flux = models((wavelengths, tau, lum, teff, tdust))

    sp = S.ArraySpectrum(wavelengths, flux, waveunits='angstrom', fluxunits='flam')

    return(sp)

