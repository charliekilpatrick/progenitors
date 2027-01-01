.. _sed:

SED module (progenitors.sed)
============================

SED fitting and plotting: fit stellar parameters from photometry using
blackbodies, Pickles, PHOENIX, MIST, BPASS, or red supergiant models. Supports
MCMC (emcee) and nested sampling (dynesty).

The ``phoenix`` model uses BT-Settl templates at solar metallicity from 2500 to
7000 K. Set the surface gravity with ``--logg`` (0 to 4.5). The default, 4.5, is
for dwarfs and is wrong for giants and supergiants: at 0.40-0.45 micron it is
0.4 mag too bright for a K giant, and by more in cooler stars.

The ``pickles`` model uses observed spectra from 1150 A to 2.5 micron. It mixes
all luminosity classes unless ``--logg`` selects supergiants (below 1.25), giants
(below 3.25) or dwarfs.

The ``rsg`` models cover 0.3-200 micron, so every filter up to JWST/MIRI F2550W,
2600-4500 K, and optical depths up to 20 (silicate) or 15 (graphite). The dust is
a 1/r\ :sup:`2` shell of Draine & Lee grains, and the fitted dust temperature is
that of its inner edge. Dust farther out is cooler. Compared with DUSTY, a
radiative transfer code, magnitudes from 0.5 to 25 micron differ by 0.06 mag rms
or less for an optical depth below 2.5 and by 0.2 mag rms or less up to 20. The
largest errors, up to 0.4 mag, are at F1000W for thick silicate shells.

Dust results from version 1 of the models (``MODEL_VERSIONS`` in
``progenitors.sed.analysis``) should be fitted again. Those models ended
at 10 micron, had no silicate features and one dust temperature, and were wrong
by up to 1.2 mag at 4-8 micron.

Filters outside the range of a model are reported and left out of the fit. Saved
samples from an older version of a model, or a different ``--logg``, are not
reused.

``tests/sed/test_model_comparison.py`` fits every model to the Sun and to gamma
Draconis (K5 III) with the same filters and settings. If dust is free in the fit,
the RSG temperature of a star without dust can be about 150 K too high, because a
little hot dust can make up for small errors in the templates.

Curves for every HST (ACS, WFC3, WFPC2), JWST (NIRCam, MIRI), Roman and Euclid
imaging filter are bundled, so ``stsynphot`` and ``PANDEIA`` are not needed for
them. In a photometry file, set ``mw_ebv`` in the header to override the Milky
Way reddening from the SFD map.

Analysis (sed_fitter, emcee, dynesty)
-------------------------------------

.. automodule:: progenitors.sed.analysis
   :members:
   :undoc-members:
   :show-inheritance:

Filter curves
-------------

.. automodule:: progenitors.sed.bandpasses
   :members:

Synphot compatibility layer
---------------------------

.. automodule:: progenitors.sed.synphot_compat
   :members:
   :undoc-members:
   :show-inheritance:

Dust and RSG utilities
----------------------

.. automodule:: progenitors.sed.dust
   :members:
   :undoc-members:
   :show-inheritance:

Constants
---------

.. automodule:: progenitors.sed.constants
   :members:
   :undoc-members:
   :show-inheritance:

Utilities
---------

.. automodule:: progenitors.sed.utilities
   :members:
   :undoc-members:
   :show-inheritance:

Blackbody
---------

.. automodule:: progenitors.sed.blackbody
   :members:
   :undoc-members:
   :show-inheritance:

Plotting
--------

.. automodule:: progenitors.sed.plotting
   :members:
   :undoc-members:
   :show-inheritance:

.. automodule:: progenitors.sed.plotting.sed_plots
   :members:
   :undoc-members:
   :show-inheritance:
