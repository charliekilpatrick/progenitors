.. _sed:

SED module (progenitors.sed)
============================

SED fitting and plotting: fit stellar parameters from photometry using
blackbodies, Pickles, PHOENIX, MIST, BPASS, or red supergiant models. Supports
MCMC (emcee) and nested sampling (dynesty).

The ``phoenix`` model uses BT-Settl templates at solar metallicity and
log g = 4.5 from 2500 to 7000 K, so it is meant for dwarfs, not supergiants.
Below about 3800 A its colors are less accurate.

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
