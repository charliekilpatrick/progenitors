# Plotting scripts for SED results
from .hr import (
    plot_hr_from_progenitors,
    load_progenitors_table,
    load_merged_progenitors,
)

__all__ = ['plot_hr_from_progenitors', 'load_progenitors_table',
           'load_merged_progenitors', 'sed_plot', 'truncate']


def __getattr__(name):
    # Loaded on first use because sed_plots needs the full SED fitter
    if name in ('sed_plot', 'truncate'):
        from . import sed_plots
        return getattr(sed_plots, name)
    raise AttributeError(f'module {__name__!r} has no attribute {name!r}')
