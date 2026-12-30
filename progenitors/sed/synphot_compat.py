"""
Synphot compatibility layer for progenitors.sed.

Provides a uniform API on top of synphot for spectra, bandpasses, and
observations. Public API: setref, get_spectral_data_root, ArraySpectrum,
BlackBody, Observation, ObsBandpass, ArrayBandpass, FileSpectrum.
Uses synphot; HST/JWST filters require stsynphot.
"""
import os
import numpy as np
from astropy import units as u

from synphot import SourceSpectrum, SpectralElement, Observation as SynphotObservation
from synphot.models import Empirical1D, BlackBodyNorm1D
from synphot import units as synphot_units
from synphot import exceptions as synphot_exceptions

# Optional: HST/JWST bandpasses
try:
    import stsynphot as stsyn
    _HAS_STSYN = True
except ImportError:
    stsyn = None
    _HAS_STSYN = False


def setref(area=None, **kwargs):
    """
    No-op for compatibility with legacy pysynphot ``refs.setref``.

    Legacy callers pass ``area``, ``waveset=(min, max, n, 'log'|linear)``, etc.
    Modern synphot uses explicit wavelength grids per spectrum/observation;
    these arguments are ignored.

    Parameters
    ----------
    area : float, optional
        Telescope area (ignored).
    **kwargs
        e.g. ``waveset`` from ``sed_fitter.import_phottable`` (ignored).
    """
    pass


def get_spectral_data_root():
    """
    Root directory for spectral data (e.g. Pickles, CDBS grid).

    Prefers SYNPATH (synphot convention); falls back to PYSYN_CDBS
    (stsynphot/legacy). Returns empty string if neither is set.

    Returns
    -------
    str
    """
    return os.environ.get("SYNPATH", os.environ.get("PYSYN_CDBS", ""))


def _resolve_flux_unit(unit):
    """Map legacy flux-unit strings to astropy/synphot units."""
    if unit == 'flam':
        return u.erg / u.s / u.cm**2 / u.AA
    if unit == 'fnu':
        return u.erg / u.s / u.cm**2 / u.Hz
    if unit in ('count', 'counts', 'photlam'):
        return synphot_units.PHOTLAM
    return u.Unit(unit) if isinstance(unit, str) else unit


class _SpectrumWrapper:
    """
    Wrap synphot SourceSpectrum with .wave, .flux, .name.

    The underlying synphot SourceSpectrum is always kept in its native PHOTLAM
    representation (so ``Observation``/``effstim`` magnitudes are unaffected).
    ``.flux`` returns physical values in the wrapper's current display unit
    (default PHOTLAM); ``convert()`` only changes that display unit and uses
    ``synphot.units.convert_flux`` for a correct PHOTLAM->FLAM/FNU conversion.
    """
    def __init__(self, sp, name='', flux_unit=None):
        self._sp = sp
        self._name = name
        self._flux_unit = flux_unit if flux_unit is not None else synphot_units.PHOTLAM
        self._wave = None
        self._flux = None

    @property
    def waveset(self):
        return self._sp.waveset

    @property
    def wave(self):
        if self._wave is None:
            ws = self._sp.waveset
            self._wave = np.asarray(ws.to(u.AA).value if hasattr(ws, 'to') else ws)
        return self._wave

    @property
    def flux(self):
        # Legacy pysynphot .flux was typically in the last convert() unit;
        # default to FLAM for luminosity integrals and SED math.
        if self._flux is None:
            wave = self._sp.waveset
            photlam = self._sp(wave)
            if self._flux_unit == synphot_units.PHOTLAM:
                conv = photlam
            else:
                conv = synphot_units.convert_flux(wave, photlam, self._flux_unit)
            self._flux = np.asarray(conv.value if hasattr(conv, 'value') else conv)
        return self._flux

    @property
    def name(self):
        return self._name

    @name.setter
    def name(self, value):
        self._name = value

    def __mul__(self, other):
        if np.isscalar(other):
            return _SpectrumWrapper(self._sp * other, self._name,
                flux_unit=self._flux_unit)
        return NotImplemented

    def __rmul__(self, other):
        if np.isscalar(other):
            return _SpectrumWrapper(other * self._sp, self._name,
                flux_unit=self._flux_unit)
        return NotImplemented

    def convert(self, unit):
        """
        Set the display flux unit (e.g. 'flam', 'fnu', 'photlam').

        Does not modify the underlying synphot spectrum; ``.flux`` performs the
        physical conversion on access via ``synphot.units.convert_flux``.
        """
        self._flux_unit = _resolve_flux_unit(unit)
        self._flux = None


def ArraySpectrum(wave, flux, waveunits='angstrom', fluxunits='flam', name=''):
    """
    Build a spectrum from wavelength and flux arrays (synphot backend).

    Returns a wrapper with .wave, .flux, .name.

    Parameters
    ----------
    wave : array-like
        Wavelength values.
    flux : array-like
        Flux values (same length as wave).
    waveunits : str, optional
        Wavelength unit (e.g. 'angstrom', 'nm'). Default is 'angstrom'.
    fluxunits : str, optional
        Flux unit: ``flam``, ``fnu``, ``photlam``, or ``count``/``counts``.
        ``count``/``counts`` are treated as ``PHOTLAM`` (dimensionless
        multipliers such as transmission ``10^{-0.4 A_\lambda}`` use the same
        numeric values with a photometric flux unit synphot accepts).
        Default is ``flam``.
    name : str, optional
        Label for the spectrum.

    Returns
    -------
    _SpectrumWrapper
        Object with .wave, .flux, .name and .convert(unit) method.
    """
    wave = np.asarray(wave)
    flux = np.asarray(flux)
    if waveunits == 'angstrom' or waveunits == 'Angstrom':
        wave_u = wave * u.AA
    else:
        wave_u = wave * u.Unit(waveunits)
    if fluxunits == 'flam':
        flux_u = flux * (u.erg / u.s / u.cm**2 / u.AA)
    elif fluxunits == 'fnu':
        flux_u = flux * (u.erg / u.s / u.cm**2 / u.Hz)
    elif str(fluxunits).lower() in ('count', 'counts', 'photlam'):
        flux_u = flux * synphot_units.PHOTLAM
    else:
        flux_u = flux * u.Unit(fluxunits)
    sp = SourceSpectrum(Empirical1D, points=wave_u, lookup_table=flux_u)
    return _SpectrumWrapper(sp, name=name, flux_unit=flux_u.unit)


def BlackBody(temp, wave=None):
    """
    Blackbody spectrum at given temperature (synphot backend).

    Returns wrapper; use .convert('fnu') then scale.

    synphot's default BlackBodyNorm1D waveset shrinks with temperature and
    can miss JWST/HST bandpasses (e.g. T=1e5 K stops near 0.32 um). Sample
    a fixed grid covering UV through MIRI so Observation always overlaps.

    Parameters
    ----------
    temp : float
        Temperature in Kelvin.
    wave : array-like, optional
        Wavelength grid in Angstrom. Default: 1 A to 30 um.

    Returns
    -------
    _SpectrumWrapper
        Normalized blackbody with .wave, .flux.
    """
    if wave is None:
        wave = np.geomspace(1.0, 3.0e5, 10000)
    wave = np.asarray(wave, dtype=float)
    sp = SourceSpectrum(BlackBodyNorm1D, temperature=temp)
    flux = sp(wave * u.AA)
    flux_val = np.asarray(flux.value if hasattr(flux, 'value') else flux)
    return ArraySpectrum(wave, flux_val, waveunits='angstrom',
        fluxunits='photlam')


def bandpass_curve(bp):
    """Wavelength (Angstrom) and throughput arrays of a bandpass."""
    wave = bp.waveset
    trans = bp(wave)
    return (np.asarray(wave.to(u.AA).value, dtype=float),
            np.asarray(getattr(trans, 'value', trans), dtype=float))


def _unwrap_spectrum(sp):
    return sp._sp if isinstance(sp, _SpectrumWrapper) else sp


def _taper_bp(bp):
    """Taper bandpass edges when supported (synphot); stsynphot may disable ``taper()``."""
    if not hasattr(bp, 'taper'):
        return bp
    try:
        return bp.taper()
    except NotImplementedError:
        return bp


class _ObservationWrapper:
    """Wrap synphot Observation to provide .effstim('abmag') returning float."""
    def __init__(self, obs):
        self._obs = obs

    def effstim(self, flux_unit):
        val = self._obs.effstim(flux_unit=flux_unit)
        return float(val.value) if hasattr(val, 'value') else float(val)


def Observation(spectrum, bandpass, binset=None, force='taper', **kwargs):
    """
    Observe a spectrum through a bandpass (synphot backend).

    Use .effstim('abmag') or .effstim('vegamag').

    Parameters
    ----------
    spectrum : _SpectrumWrapper or SourceSpectrum
        Source spectrum.
    bandpass : SpectralElement or array bandpass
        Filter bandpass.
    binset : array-like, optional
        Wavelength set for integration.
    force : str, optional
        Partial-overlap handling passed to synphot: 'taper' (default),
        'extrap', or 'none'/None. synphot raises PartialOverlap unless a
        spectrum and bandpass fully overlap, so 'taper'/'extrap' allow the
        observation when a model spectrum doesn't span the full bandpass.

    Returns
    -------
    _ObservationWrapper
        Object with .effstim(flux_unit) returning a float (e.g. magnitude).
    """
    sp = _unwrap_spectrum(spectrum)
    # Without tapering, synphot extends a curve that does not end at zero
    # beyond its last point, which is wrong by magnitudes for red filters
    bp = _taper_bp(bandpass) if force == 'taper' else bandpass
    try:
        obs = SynphotObservation(sp, bp, binset=binset, force=force or 'none')
    except synphot_exceptions.PartialOverlap:
        obs = SynphotObservation(sp, bp, binset=binset, force='extrap')
    return _ObservationWrapper(obs)


def ObsBandpass(name):
    """
    Load a named filter bandpass.

    Uses synphot for standard names; stsynphot for HST/JWST (e.g. wfc3,uvis1,f438w).

    Parameters
    ----------
    name : str
        Filter name (e.g. 'johnson,V', 'wfc3,uvis1,f438w').

    Returns
    -------
    SpectralElement
        Bandpass transmission curve.

    Raises
    ------
    ImportError
        If HST/JWST filter requested and stsynphot is not installed.
    """
    name_lower = name.lower()
    if any(x in name_lower for x in ('wfc3', 'acs', 'wfpc2', 'jwst', 'nircam', 'miri')):
        if not _HAS_STSYN:
            raise ImportError(
                "HST/JWST filter '%s' requires stsynphot. "
                "Install with: pip install stsynphot" % name
            )
        return stsyn.band(name)
    try:
        return SpectralElement.from_filter(name)
    except Exception:
        if not _HAS_STSYN:
            raise ImportError(
                "Filter '%s' may require stsynphot. "
                "Install with: pip install stsynphot" % name
            )
        return stsyn.band(name)


def ArrayBandpass(wave, trans, name='', waveunits='Angstrom'):
    """
    Build a bandpass from wavelength and transmission arrays.

    Parameters
    ----------
    wave : array-like
        Wavelength values.
    trans : array-like
        Transmission (0-1) at each wavelength.
    name : str, optional
        Unused; for API compatibility.
    waveunits : str, optional
        Wavelength unit. Default is 'Angstrom'.

    Returns
    -------
    SpectralElement
        Bandpass for use with Observation.
    """
    wave = np.asarray(wave)
    trans = np.asarray(trans)
    if waveunits == 'Angstrom' or waveunits == 'angstrom':
        wave_u = wave * u.AA
    else:
        wave_u = wave * u.Unit(waveunits)
    return SpectralElement(Empirical1D, points=wave_u, lookup_table=trans)


def FileSpectrum(filename):
    """
    Load a spectrum from a file (synphot backend; e.g. FITS).

    Parameters
    ----------
    filename : str
        Path to spectrum file.

    Returns
    -------
    _SpectrumWrapper
        Object with .wave, .flux, .name.

    Raises
    ------
    OSError, FileNotFoundError
        If file cannot be opened.
    """
    sp = SourceSpectrum.from_file(filename)
    return _SpectrumWrapper(sp, name='')
