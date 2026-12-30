"""SFD dust map availability (shared by pipeline util and SED code)."""
import hashlib
import logging
import os

import requests

logger = logging.getLogger(__name__)

# Copy of the SFD maps, used when the Harvard Dataverse refuses the download.
SFD_MIRROR = "https://github.com/kbarbary/sfddata/raw/master/"
SFD_SHA256 = {
    "SFD_dust_4096_ngp.fits":
        "50b6aaad0b880762d0fd081177802dcc17c39d7044a410dd5649e2dfd0503e97",
    "SFD_dust_4096_sgp.fits":
        "84891a59054adab44a7be54051e4dcf0e66e3f13eee0d845ce3739242f553b83",
}


def _fetch_from_mirror(directory):
    """Download missing SFD maps from ``SFD_MIRROR``, checking their contents."""
    os.makedirs(directory, exist_ok=True)
    for name, expected in SFD_SHA256.items():
        path = os.path.join(directory, name)
        if os.path.exists(path):
            continue
        r = requests.get(SFD_MIRROR + name, timeout=300)
        r.raise_for_status()
        if hashlib.sha256(r.content).hexdigest() != expected:
            raise RuntimeError(f"{name} from {SFD_MIRROR} has the wrong checksum")
        with open(path + ".part", "wb") as f:
            f.write(r.content)
        os.replace(path + ".part", path)


def import_dustmap():
    """
    Ensure SFD dust map data is available; fetch if missing.

    Checks for SFD FITS files in the dustmaps data directory. Missing files
    (about 130 MB in total) come from ``dustmaps.sfd.fetch()``, or from a
    mirror if that fails.
    """
    import dustmaps.sfd

    directory = os.path.join(dustmaps.sfd.data_dir(), 'sfd')
    if all(os.path.exists(os.path.join(directory, name)) for name in SFD_SHA256):
        return
    try:
        dustmaps.sfd.fetch()
    except Exception as exc:
        logger.warning("SFD dust maps: %s; using %s", exc, SFD_MIRROR)
        _fetch_from_mirror(directory)


def get_sfd():
    """Return an ``SFDQuery`` instance for E(B-V) lookups."""
    import dustmaps.sfd

    return dustmaps.sfd.SFDQuery()
