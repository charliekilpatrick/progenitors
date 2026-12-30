"""Local copy of the GLADE v2.4 galaxy catalog for host association.

VizieR serves GLADE one cone at a time and sometimes answers 404, which used to
leave a supernova without a host. The full catalog is static, so it is
downloaded once and searched on disk.

Refresh or build by hand with ``python -m progenitors.glade``.
"""
import logging
import os
import tempfile
import threading

import numpy as np
import requests
from astropy.table import MaskedColumn, Table

from .settings.util import GLADE_CATALOG_URL

logger = logging.getLogger(__name__)

RAW_NAME = "GLADE_2.4.txt"
INDEX_NAME = "glade_2.4_hosts.npz"
# Columns of the raw file that host association uses, by position.
_RAW_COLUMNS = {
    1: "GWGC", 2: "HyperLEDA", 6: "RAJ2000", 7: "DEJ2000",
    8: "Dist", 10: "z", 11: "Bmag", 13: "BMAG",
}
_NUMERIC = ("RAJ2000", "DEJ2000", "Dist", "z", "Bmag", "BMAG")
_NAMES = ("GWGC", "HyperLEDA")

_lock = threading.Lock()
_loaded = {}


def download_catalog(directory, url=GLADE_CATALOG_URL):
    """Fetch the raw catalog, replacing any old copy only once it is complete."""
    os.makedirs(directory, exist_ok=True)
    path = os.path.join(directory, RAW_NAME)
    fd, tmp = tempfile.mkstemp(prefix=".glade.", suffix=".tmp", dir=directory)
    try:
        with os.fdopen(fd, "wb") as out, requests.get(url, stream=True, timeout=60) as r:
            r.raise_for_status()
            for chunk in r.iter_content(1 << 20):
                out.write(chunk)
            size = out.tell()
        expected = int(r.headers.get("content-length", size))
        if size != expected:
            raise OSError(f"GLADE download truncated: {size} of {expected} bytes")
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return path


def build_index(directory):
    """Write the compact, declination-sorted file that searches read.

    Only galaxies with a redshift and an apparent B magnitude can be chosen as
    a host, so the others are left out.
    """
    import pandas

    columns = sorted(_RAW_COLUMNS)
    frame = pandas.read_csv(
        os.path.join(directory, RAW_NAME), sep=" ", header=None, usecols=columns,
        na_values=["null"], keep_default_na=False,
        dtype={i: (str if _RAW_COLUMNS[i] in _NAMES else float) for i in columns},
    )[columns]
    frame.columns = [_RAW_COLUMNS[i] for i in columns]
    frame = frame[frame["z"].notna() & (frame["Bmag"] > 0)].sort_values("DEJ2000")
    arrays = {name: frame[name].to_numpy(dtype=float) for name in _NUMERIC}
    for name in _NAMES:
        arrays[name] = frame[name].fillna("").to_numpy(dtype="U").astype("S")

    path = os.path.join(directory, INDEX_NAME)
    fd, tmp = tempfile.mkstemp(prefix=".glade.", suffix=".npz", dir=directory)
    os.close(fd)
    try:
        np.savez(tmp, **arrays)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    logger.info("glade: indexed %d galaxies in %s", len(frame), path)
    return path


def load_catalog(directory):
    """Catalog arrays, downloading and indexing on first use.

    Returns None when there is no local copy and it cannot be fetched. That
    result is remembered so one run does not retry the download per object.
    """
    with _lock:
        if directory not in _loaded:
            try:
                path = os.path.join(directory, INDEX_NAME)
                if not os.path.isfile(path):
                    if not os.path.isfile(os.path.join(directory, RAW_NAME)):
                        logger.info("glade: downloading catalog to %s", directory)
                        download_catalog(directory)
                    build_index(directory)
                with np.load(path) as data:
                    _loaded[directory] = {name: data[name] for name in data.files}
            except Exception as exc:
                logger.warning("glade: no local catalog (%s)", exc)
                _loaded[directory] = None
        return _loaded[directory]


def query_region(catalog, coord, radius_deg):
    """Galaxies within ``radius_deg`` of ``coord``, with VizieR's column names."""
    ra0, dec0 = coord.icrs.ra.deg, coord.icrs.dec.deg
    lo, hi = np.searchsorted(
        catalog["DEJ2000"], [dec0 - radius_deg, dec0 + radius_deg + 1e-9]
    )
    ra, dec = np.radians(catalog["RAJ2000"][lo:hi]), np.radians(catalog["DEJ2000"][lo:hi])
    ra0, dec0 = np.radians(ra0), np.radians(dec0)
    hav = (np.sin((dec - dec0) / 2) ** 2
           + np.cos(dec) * np.cos(dec0) * np.sin((ra - ra0) / 2) ** 2)
    rows = lo + np.flatnonzero(hav <= np.sin(np.radians(radius_deg) / 2) ** 2)
    table = Table(masked=True)
    for name in ("GWGC", "HyperLEDA", "z", "RAJ2000", "DEJ2000", "Dist", "BMAG", "Bmag"):
        values = catalog[name][rows]
        if name in _NAMES:
            # Wide enough to copy a HyperLEDA name into GWGC without truncation.
            values = values.astype("U64")
            mask = values == ""
        else:
            mask = ~np.isfinite(values)
        table[name] = MaskedColumn(values, mask=mask)
    return table


if __name__ == "__main__":
    from .util import glade_directory

    logging.basicConfig(level=logging.INFO)
    download_catalog(glade_directory())
    build_index(glade_directory())
