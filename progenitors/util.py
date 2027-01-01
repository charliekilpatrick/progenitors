"""
Progenitor pipeline utilities: metadata fetching, TNS/YSE/NED/ADS, coordinates, email.

Settings: distance-method hierarchy and email template in progenitors/settings/util.py
"""
import logging
import requests
import numpy as np
import pandas
import json
import io
import os
import re
import copy
import sys
import tempfile
import time
import zipfile
from urllib.parse import quote
from collections import OrderedDict
from astropy.coordinates import SkyCoord
from astropy.table import Table, Column, unique, vstack
from astropy.time import Time
from astropy import units as u
from astropy.cosmology import Planck15 as cosmo
from astropy.io import ascii

import astroquery
from astroquery.mast import Observations
from astroquery.ned import Ned
from astroquery.vizier import Vizier

from email.mime.text import MIMEText
from email.mime.multipart import MIMEMultipart
import smtplib

import warnings
warnings.filterwarnings('ignore')

logger = logging.getLogger(__name__)

Ned.TIMEOUT=30
Vizier.ROW_LIMIT = -1

# Repo root (parent of progenitors package) for metadata and data files.
basedir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
from .settings.util import (
    DM_HIERARCHY,
    EMAIL_FROM_ADDR,
    EMAIL_SMTP_SERVER,
    EMAIL_SMTP_PORT,
    EMAIL_SUBJECT,
    EMAIL_MSG_TEMPLATE,
    LOCAL_GROUP_HOSTS,
    GLADE_MAX_SEP_KPC,
    GLADE_ASSOC_RADIUS_KPC,
    GLADE_MAX_SEP_DEG,
    HOST_REDSHIFT_VETO_MIN_DZ,
    HOST_REDSHIFT_VETO_FRAC,
    TNS_INGEST_MAX_REDSHIFT,
    TNS_INGEST_REQUIRE_SUPERNOVA_TYPE,
)
from . import glade
from .formatting_utils import is_number, parse_coord, round_to_decimal_places
from .sfd_dust import import_dustmap, get_sfd

round_to_n = round_to_decimal_places


def default_metadata_dir(root=basedir):
    """
    Metadata cache used when ``PROGENITORS_METADATA_DIR`` is not set.

    A source checkout uses ``progenitors/metadata``. A regular install has no
    such directory and uses a per-user one, because site-packages may be
    read-only and is erased by a reinstall.
    """
    local = os.path.join(root, "progenitors", "metadata")
    if os.path.lexists(local) or os.path.exists(os.path.join(root, "pyproject.toml")):
        return local
    data_home = os.environ.get("XDG_DATA_HOME") or os.path.join(
        os.path.expanduser("~"), ".local", "share")
    return os.path.join(data_home, "progenitors", "metadata")


params = {
    "SHEET": os.environ.get("PROGENITORS_SHEET", ""),
    "SHEET_TEST": os.environ.get("PROGENITORS_SHEET_TEST", ""),
    "target": basedir,
    "tns": {
        "api_key": os.environ.get("TNS_API_KEY", ""),
        "bot_name": os.environ.get("TNS_BOT_NAME", ""),
        "bot_id": os.environ.get("TNS_BOT_ID", ""),
    },
    "yse": {
        "user": os.environ.get("YSE_USER", ""),
        "password": os.environ.get("YSE_PASSWORD", ""),
    },
    "metadata": os.environ.get("PROGENITORS_METADATA_DIR") or default_metadata_dir(),
    "extinction": os.path.join(basedir, "progenitors", "extinction"),
}

dm_hierarchy = DM_HIERARCHY

ads_headers = {"Authorization": "Bearer " + os.environ.get("ADS_AUTHCODE", "")}


def _email_args():
    """Build email config from settings + env (lazy so env can be set after import)."""
    return {
        "from_addr": EMAIL_FROM_ADDR,
        "smtpserver": f"{EMAIL_SMTP_SERVER}:{EMAIL_SMTP_PORT}",
        "gmail_login": os.environ.get("GMAIL_LOGIN", ""),
        "gmail_password": os.environ.get("GMAIL_PASSWORD", ""),
        "to_addr": os.environ.get("MY_EMAIL", ""),
        "subject": EMAIL_SUBJECT,
    }


# For backward compatibility and post_alert use
email_args = _email_args()
email_msg = EMAIL_MSG_TEMPLATE

def sendEmail(from_addr, to_addr, subj, message, login, password, smtpserver):

    logger.info("email: preparing send to %s", to_addr)

    msg = MIMEMultipart('alternative')
    msg['Subject'] = subj
    msg['From'] = from_addr
    msg['To'] = to_addr
    payload = MIMEText(message, 'html')
    msg.attach(payload)

    try:
        with smtplib.SMTP(smtpserver) as server:
            server.starttls()
            server.login(login, password)
            server.sendmail(from_addr, [to_addr], msg.as_string())
        logger.info("email: sent ok to %s", to_addr)
        return True
    except Exception as e:
        logger.error("email: failed to %s: %s", to_addr, e)
        return False

def check_dict(dic, keys):

    for key in keys:
        if isinstance(dic, dict) and key in dic.keys():
            dic = dic[key]
        else:
            return(None)

    return(dic)

def get_tns_header():

    bot_id = params['tns']['bot_id']
    bot_name = params['tns']['bot_name']

    tns_marker = 'tns_marker{"tns_id": "'+bot_id
    tns_marker += '", "type": "bot", "name": "'+bot_name+'"}'

    headers = {'User-Agent': tns_marker}

    return(headers)


def search_tns(coord, radius=5):

    headers = get_tns_header()

    ra, dec = coord.to_string(style='hmsdms', sep=':', precision=3).split()
    data = {'ra': ra, 'dec': dec, 'radius': str(radius)}

    json_file=OrderedDict(data)

    api_key = params['tns']['api_key']
    search_data = {'api_key': api_key, 'data': json.dumps(json_file)}

    url='https://www.wis-tns.org/api/get/search'

    response = requests.post(url, headers=headers, data=search_data)

    if response.status_code==200:
        out=json.loads(response.content)
        if len(out['data']['reply'])>0:
            return(out['data']['reply'][0]['objname'])

    return('')

def get_tns_data(row, table=None):

    headers = get_tns_header()

    data = {'objname': row['Name'], 'spectra': '1', 'photometry': '1'}

    json_file=OrderedDict(data)

    api_key = params['tns']['api_key']
    search_data = {'api_key': api_key, 'data': json.dumps(json_file)}

    url='https://www.wis-tns.org/api/get/object'

    logger.debug("tns request: %s obj=%s", url, row['Name'])

    try:
        r = requests.post(url, headers=headers, data=search_data, timeout=60)
    except requests.RequestException as exc:
        logger.warning("tns request failed for %s: %s", row['Name'], exc)
        return({'error': 'timeout data'})

    if r.status_code==200:
        out = json.loads(r.content)
        out = check_dict(out, ['data','reply'])

        if not out:
            return({'error': 'bad dict'})

        disc = get_tns_source(row, 'discovery')
        clas = get_tns_source(row, 'classification')

        if disc: out['discovery_reference']=disc
        if clas: out['classification_reference']=clas

        objpage = 'https://www.wis-tns.org/object/{0}'
        out['url']=objpage.format(row['Name'])

        return(out)

    try:
        body = json.loads(r.content.decode('utf8') if isinstance(r.content, bytes) else r.content)
    except (json.JSONDecodeError, ValueError, TypeError):
        body = r.text[:500] if r.text else ''
    logger.warning("tns http %s for %s: %s", r.status_code, row['Name'], body)
    # Only back off when TNS asks us to. A 404 or 500 used to sleep 60s per object.
    if r.status_code == 429:
        time.sleep(60)

    return({'error': 'timeout data'})


# Staged bulk CSV archives (TNS Newsfeed). Open downloads use the sites/default
# path and a tns_marker User-Agent; the older system/files path now returns 401.
TNS_PUBLIC_OBJECTS_BASE_URL = (
    "https://www.wis-tns.org/sites/default/files/tns_public_objects"
)
_TNS_PUBLIC_CACHE_NAME = "tns_public_objects.pkl.zst"
_TNS_PUBLIC_STAMP_NAME = "tns_public_objects_stamp.json"
_TNS_WINDOW_RE = re.compile(
    r"(?P<start>\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})"
    r"(?:\s*-\s*(?P<end>(?:\d{4}-\d{2}-\d{2} )?\d{2}:\d{2}:\d{2}))?"
)


def _tns_csv_user_agent():
    bot_id = (params["tns"]["bot_id"] or "").strip()
    bot_name = (params["tns"]["bot_name"] or "").strip()
    if bot_id and bot_name:
        return get_tns_header()["User-Agent"]
    return 'tns_marker{"tns_id":0,"type": "guest", "name":"progenitors"}'


def fetch_tns_public_objects_zip_bytes(
    filename="tns_public_objects.csv.zip",
    *,
    base_url=TNS_PUBLIC_OBJECTS_BASE_URL,
    timeout=900,
):
    """
    Download a staged TNS public-objects CSV archive (zip).

    Parameters
    ----------
    filename : str
        Archive name under ``.../tns_public_objects/``, e.g.
        ``tns_public_objects.csv.zip`` (full list),
        ``tns_public_objects_YYYYMMDD.csv.zip`` (daily delta), or
        ``tns_public_objects_HH.csv.zip`` (hourly delta).
    base_url : str
        Directory URL (no trailing slash required).
    timeout : float
        Request timeout in seconds (full list can be tens of MB).

    Returns
    -------
    bytes
        Raw zip payload.
    """
    url = f"{base_url.rstrip('/')}/{filename.lstrip('/')}"
    headers = {"User-Agent": _tns_csv_user_agent()}
    api_key = (params["tns"]["api_key"] or "").strip()
    last_error = None
    attempts = [("GET", None)]
    if api_key:
        attempts.append(("POST", {"api_key": api_key}))
    for method, data in attempts:
        try:
            if method == "GET":
                r = requests.get(url, headers=headers, timeout=timeout)
            else:
                r = requests.post(url, headers=headers, data=data, timeout=timeout)
            r.raise_for_status()
            payload = r.content
            if len(payload) >= 4 and payload[:2] == b"PK":
                return payload
            preview = payload[:300].decode("utf-8", errors="replace")
            last_error = ValueError(
                "TNS response is not a zip file (expected PK header). "
                f"First bytes: {payload[:40]!r} … text preview: {preview!r}"
            )
        except Exception as exc:
            last_error = exc
    raise last_error


def parse_tns_public_objects_zip(zip_bytes: bytes):
    """Return ``(table, stamp_line)`` from a TNS public-objects zip."""
    if len(zip_bytes) < 4 or zip_bytes[:2] != b"PK":
        raise ValueError("Expected a zip archive (PK header)")
    bio = io.BytesIO(zip_bytes)
    with zipfile.ZipFile(bio) as zf:
        csv_names = [n for n in zf.namelist() if n.lower().endswith(".csv")]
        if not csv_names:
            raise ValueError(f"No .csv member in zip; members={zf.namelist()!r}")
        raw = zf.read(csv_names[0])
    text = raw.decode("utf-8-sig", errors="replace")
    lines = text.splitlines()
    if len(lines) < 2:
        return Table(), (lines[0] if lines else "")
    body = "\n".join(lines[1:])
    df = pandas.read_csv(io.StringIO(body), low_memory=False)
    return Table.from_pandas(df), lines[0].strip()


def parse_tns_public_objects_zip_bytes(zip_bytes: bytes) -> Table:
    """
    Parse a ``tns_public_objects*.csv.zip`` archive into an `~astropy.table.Table`.

    The CSV begins with a date-time header line, then a standard header row
    (see TNS Newsfeed column list), then data rows.
    """
    table, _stamp = parse_tns_public_objects_zip(zip_bytes)
    return table


def _parse_tns_stamp_datetime(text, default_date=None):
    from datetime import datetime

    raw = str(text or "").strip()
    if not raw:
        return None
    if default_date is not None and re.fullmatch(r"\d{2}:\d{2}:\d{2}", raw):
        raw = f"{default_date} {raw}"
    try:
        return datetime.strptime(raw, "%Y-%m-%d %H:%M:%S")
    except ValueError:
        return None


def tns_catalog_window(stamp_line):
    """Parse a TNS CSV stamp into ``(start, end)`` datetimes."""
    from datetime import timedelta

    match = _TNS_WINDOW_RE.search(str(stamp_line or ""))
    if not match:
        return None, None
    start = _parse_tns_stamp_datetime(match.group("start"))
    end_raw = match.group("end")
    if not end_raw:
        return start, start
    end = _parse_tns_stamp_datetime(
        end_raw, default_date=start.strftime("%Y-%m-%d") if start else None
    )
    if start is not None and end is not None and end < start:
        end = end + timedelta(days=1)
    return start, end


def merge_tns_public_tables(tables):
    """Merge TNS catalogs by ``name``. Later tables replace earlier rows."""
    ordered = []
    seen_cols = []
    by_name = {}
    for table in tables:
        if table is None or len(table) == 0 or "name" not in getattr(table, "colnames", ()):
            continue
        for col in table.colnames:
            if col not in seen_cols:
                seen_cols.append(col)
        for row in table:
            name = str(row["name"]).strip() if row["name"] is not None else ""
            if not name:
                continue
            if name not in by_name:
                ordered.append(name)
            by_name[name] = {col: row[col] if col in table.colnames else None for col in seen_cols}
    if not ordered:
        return Table()
    columns = {col: [by_name[name].get(col) for name in ordered] for col in seen_cols}
    return Table(columns)


def _tns_cache_paths(cache_dir):
    if not cache_dir:
        return None, None
    return (
        os.path.join(cache_dir, _TNS_PUBLIC_CACHE_NAME),
        os.path.join(cache_dir, _TNS_PUBLIC_STAMP_NAME),
    )


def _load_tns_public_cache(cache_path):
    if not cache_path or not os.path.isfile(cache_path):
        return None
    from .sheets.sheetproc import _decompress_metadata_blob

    with open(cache_path, "rb") as handle:
        cached = _decompress_metadata_blob(handle.read())
    if isinstance(cached, Table) and len(cached) > 0:
        return cached
    return None


def _load_tns_stamp(stamp_path):
    if not stamp_path or not os.path.isfile(stamp_path):
        return {}
    try:
        with open(stamp_path, encoding="utf-8") as handle:
            data = json.load(handle)
        return data if isinstance(data, dict) else {}
    except Exception:
        return {}


def _save_tns_stamp(stamp_path, payload):
    if not stamp_path:
        return
    os.makedirs(os.path.dirname(stamp_path) or ".", exist_ok=True)
    tmp = stamp_path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")
    os.replace(tmp, stamp_path)


def _download_tns_table(filename, *, base_url, timeout):
    zip_bytes = fetch_tns_public_objects_zip_bytes(
        filename=filename, base_url=base_url, timeout=timeout
    )
    return parse_tns_public_objects_zip(zip_bytes)


def fetch_tns_public_objects_table(
    filename="tns_public_objects.csv.zip",
    *,
    base_url=TNS_PUBLIC_OBJECTS_BASE_URL,
    timeout=900,
    cache_dir=None,
) -> Table:
    """Download the full TNS catalog, merge daily/hourly deltas, cache the result.

    The full file is a midnight-UTC snapshot. Hourly files cover the last 24
    hours and overwrite on a 24-hour cycle, so every cron run downloads the
    currently staged hourlies and applies only windows that start at or after
    the catalog coverage time. Daily deltas fill a gap when the last successful
    merge is older than one day.
    """
    from datetime import datetime, timedelta, timezone

    if cache_dir is None:
        cache_dir = params.get("metadata") or os.environ.get("PROGENITORS_METADATA_DIR")
    cache_path, stamp_path = _tns_cache_paths(cache_dir)

    pieces = []
    covered_until = None
    full_stamp = None
    used_full = False
    try:
        full_table, full_stamp = _download_tns_table(
            filename, base_url=base_url, timeout=timeout
        )
        pieces.append(full_table)
        _start, covered_until = tns_catalog_window(full_stamp)
        used_full = True
        logger.info(
            "TNS public catalog full list: %d object(s), stamp %s",
            len(full_table), full_stamp,
        )
    except Exception as exc:
        logger.warning("TNS full catalog download failed (%s); using local cache", exc)
        cached = None
        try:
            cached = _load_tns_public_cache(cache_path)
        except Exception as cache_exc:
            logger.warning("TNS public catalog cache unreadable (%s)", cache_exc)
        if cached is None:
            raise
        pieces.append(cached)
        stamp = _load_tns_stamp(stamp_path)
        covered_until = _parse_tns_stamp_datetime(stamp.get("covered_until"))
        full_stamp = stamp.get("full_stamp")
        logger.info(
            "TNS public catalog cache fallback (%d object(s), covered_until %s)",
            len(cached), stamp.get("covered_until"),
        )

    now_utc = datetime.now(timezone.utc).replace(tzinfo=None)
    if covered_until is None:
        covered_until = now_utc - timedelta(days=1)

    daily_names = []
    if (now_utc - covered_until) > timedelta(hours=24):
        day = covered_until.date()
        last_day = (now_utc - timedelta(days=1)).date()
        while day <= last_day:
            daily_names.append(f"tns_public_objects_{day.strftime('%Y%m%d')}.csv.zip")
            day += timedelta(days=1)

    deltas = []
    for daily_name in daily_names[-14:]:
        try:
            table, stamp = _download_tns_table(
                daily_name, base_url=base_url, timeout=min(timeout, 120)
            )
            start, end = tns_catalog_window(stamp)
            deltas.append((start or datetime.min, end, daily_name, table, stamp))
        except Exception as exc:
            logger.warning("TNS daily delta %s skipped (%s)", daily_name, exc)

    for hour in range(24):
        hourly_name = f"tns_public_objects_{hour:02d}.csv.zip"
        try:
            table, stamp = _download_tns_table(
                hourly_name, base_url=base_url, timeout=min(timeout, 60)
            )
            start, end = tns_catalog_window(stamp)
            deltas.append((start or datetime.min, end, hourly_name, table, stamp))
        except Exception as exc:
            logger.warning("TNS hourly delta %s skipped (%s)", hourly_name, exc)

    applied = []
    skipped_covered = 0
    for start, end, name, table, stamp in sorted(deltas, key=lambda item: (item[0], item[1] or item[0])):
        if start is not None and covered_until is not None and start < covered_until:
            skipped_covered += 1
            continue
        pieces.append(table)
        applied.append({"file": name, "stamp": stamp, "rows": int(len(table))})
        if end is not None and (covered_until is None or end > covered_until):
            covered_until = end
        logger.info(
            "TNS delta applied: %s (%d row(s), %s)",
            name, len(table), stamp,
        )

    table = merge_tns_public_tables(pieces)
    logger.info(
        "TNS public catalog merged: %d object(s) from full=%s plus %d delta file(s) "
        "(%d downloaded, %d already covered by the full snapshot)",
        len(table), used_full, len(applied), len(deltas), skipped_covered,
    )
    if cache_path and len(table) > 0:
        try:
            from .sheets.sheetproc import _atomic_metadata_zstd_dump
            os.makedirs(os.path.dirname(cache_path) or ".", exist_ok=True)
            _atomic_metadata_zstd_dump(table, cache_path)
            _save_tns_stamp(
                stamp_path,
                {
                    "full_stamp": full_stamp,
                    "covered_until": covered_until.strftime("%Y-%m-%d %H:%M:%S")
                    if covered_until is not None else None,
                    "n_rows": int(len(table)),
                    "used_full": used_full,
                    "deltas": applied,
                    "updated_utc": now_utc.strftime("%Y-%m-%d %H:%M:%S"),
                },
            )
        except Exception as exc:
            logger.warning("TNS public catalog cache write failed: %s", exc)
    return table


def normalize_spectral_classification(objtype):
    """
    Map a raw TNS/OSC-style type string to the sheet ``Classification`` token.

    Used by ``get_classification`` and by TNS public-catalog crossmatching.
    """
    if not objtype:
        return ""
    objtype = str(objtype).strip()
    if not objtype:
        return ""
    objtype = objtype.replace("?", "").replace(".", "")
    if objtype.upper() in [
        "NOVA",
        "LBV",
        "LRN",
        "CANDIDATE",
        "ILRT",
        "LBV TO IIN",
        "TDE",
        "FRB",
        "OTHER",
        "CV",
        "VARSTAR",
    ]:
        pass
    elif not objtype.upper().startswith("SN"):
        objtype = f"SN {objtype}"

    objtype_map = {
        "SN Ib (Ca rich)": ["SN Ib/Ic (Ca rich)", "SN Ib-Ca-rich"],
        "SN II-P": ["SN IIP", "SN II P"],
        "LBV": ["LBV to IIn", "SN IIn/LBV"],
        "SN Iax": ["SN Ia-02cx", "SN Iax[02cx-like]"],
    }
    for key in objtype_map.keys():
        if objtype in objtype_map[key]:
            objtype = key
            break
    return objtype


def _norm_name_key(name):
    if name is None:
        return None
    s = str(name).strip()
    if not s:
        return None
    return re.sub(r"\s+", "", s).upper()


def _sheet_name_lookup_keys(sheet_name):
    """Keys shared with TNS ``name`` / ``internal_names`` indexing."""
    if not sheet_name or not str(sheet_name).strip():
        return []
    name = str(sheet_name).strip()
    if is_number(name[0]):
        variants = [f"SN{name}", f"AT{name}", name]
    else:
        variants = [name, f"SN{name}", f"AT{name}"]
    out = []
    seen = set()
    for v in variants:
        k = _norm_name_key(v)
        if k and k not in seen:
            seen.add(k)
            out.append(k)
    return out


def _tns_type_blank(typ):
    if typ is None:
        return True
    try:
        if isinstance(typ, float) and np.isnan(typ):
            return True
    except (TypeError, ValueError):
        pass
    try:
        if hasattr(typ, "item") and isinstance(typ.item(), float):
            if np.isnan(typ.item()):
                return True
    except (ValueError, TypeError, AttributeError):
        pass
    return not str(typ).strip()


def prepare_tns_public_crossmatch(tns_table):
    """
    Build a name lookup from the TNS public-objects table (``name`` and
    ``internal_names`` only; no sky matching).

    Returns
    -------
    tuple
        ``(types, redshifts)``. Each is a dict of normalized name key to the
        raw TNS ``type`` string or a positive catalog redshift.
    """
    if tns_table is None or len(tns_table) == 0:
        return {}, {}

    col = {c.lower(): c for c in tns_table.colnames}
    for required in ("name", "type"):
        if required not in col:
            raise ValueError(
                f"TNS public table missing {required!r} column; have {tns_table.colnames!r}"
            )

    name_c = col["name"]
    type_c = col["type"]
    int_c = col.get("internal_names")
    z_c = col.get("redshift")

    lookup = {}
    redshifts = {}

    for row in tns_table:
        typ = row[type_c]
        if _tns_type_blank(typ):
            continue
        typ_str = str(typ).strip()
        redshift = _positive_redshift(row[z_c]) if z_c else None

        names_to_index = [row[name_c]]
        if int_c:
            internals = row[int_c]
            if internals is not None and str(internals).strip():
                for part in str(internals).split(","):
                    p = part.strip()
                    if p:
                        names_to_index.append(p)

        for nm in names_to_index:
            k = _norm_name_key(nm)
            if k:
                lookup[k] = typ_str
                if redshift is not None:
                    redshifts[k] = redshift

    return lookup, redshifts


def _set_tns_bulk_meta(meta, objname, raw_tns_type, redshift=None):
    """Attach TNS object type from bulk catalog so later ``get_classification`` agrees."""
    if objname not in meta:
        meta[objname] = {}
    meta[objname].setdefault("tns", {})
    meta[objname]["tns"]["object_type"] = {"name": str(raw_tns_type).strip()}
    if redshift is not None:
        meta[objname]["tns"]["redshift"] = _format_redshift(redshift)


def _ensure_catalog_redshift(table, index, redshift):
    """Fill a blank redshift, and a blank distance derived from it.

    Column filling runs before the public catalog is applied, so a TNS-only
    redshift is still empty at that point and the distance cell is cleared.
    Write both back before reclassification and the alert email.
    """
    redshift_text = _format_redshift(redshift)
    if "Redshift" in table.colnames and _positive_redshift(table["Redshift"][index]) is None:
        table["Redshift"][index] = redshift_text
    if "Distance" not in table.colnames or str(table["Distance"][index]).strip():
        return
    output = _best_distance_uncached(table[index], table)
    if "distance" not in output or "distance_error" not in output:
        return
    table["Distance"][index] = "{0} ({1})".format(
        output["distance"], output["distance_error"]
    )
    if "Distance Method" in table.colnames and not str(table["Distance Method"][index]).strip():
        table["Distance Method"][index] = output.get("method") or ""
    if "Ref. (Distance)" in table.colnames and not str(table["Ref. (Distance)"][index]).strip():
        ref = output.get("reference") or ""
        if ref and not str(ref).startswith("http"):
            ref = "https://ui.adsabs.harvard.edu/abs/{0}".format(ref)
        table["Ref. (Distance)"][index] = ref


def apply_tns_public_catalog_to_sndata(sndata, tns_table):
    """
    Crossmatch sheet transients to the TNS public-objects catalog by **name**
    only (``name`` and ``internal_names`` in the catalog vs sheet ``Name``),
    and set ``Classification`` (and per-object ``meta`` TNS type) from the TNS
    ``type`` field. A positive catalog redshift fills a blank ``Redshift``.
    """
    lookup, redshifts = prepare_tns_public_crossmatch(tns_table)
    if not lookup:
        logger.warning("TNS public catalog crossmatch: empty name lookup")
        return

    n_name = 0

    for _tab_key, table in sndata.items():
        if "Name" not in table.colnames or "Classification" not in table.colnames:
            continue

        for i in range(len(table)):
            raw_match = None
            matched_key = None
            for lk in _sheet_name_lookup_keys(table["Name"][i]):
                if lk in lookup:
                    raw_match = lookup[lk]
                    matched_key = lk
                    break
            if raw_match is None:
                continue
            cls = normalize_spectral_classification(raw_match)
            if not cls:
                continue
            redshift = redshifts.get(matched_key)
            current = str(table["Classification"][i]).strip()
            if current == cls:
                # Classification already matches; only fill a blank redshift.
                if redshift is not None:
                    _set_tns_bulk_meta(table.meta, table["Name"][i], raw_match, redshift)
                    _ensure_catalog_redshift(table, i, redshift)
                continue
            table["Classification"][i] = cls
            _set_tns_bulk_meta(table.meta, table["Name"][i], raw_match, redshift)
            if redshift is not None:
                _ensure_catalog_redshift(table, i, redshift)
            n_name += 1

    logger.info("TNS public catalog applied: %d classification update(s)", n_name)


def get_coord(row):

    coord = None
    try:
        if 'RA' in row.colnames and 'Dec' in row.colnames:
            coord = parse_coord(row['RA'], row['Dec'])
    except AttributeError:
        try:
            if 'RA' in row.keys() and 'Dec' in row.keys():
                coord = parse_coord(row['RA'], row['Dec'])
        except:
            pass

    return(coord)

def get_osc(row, table=None):

    url = check_dict(table.meta, [row['Name'],'osc','url'])
    if url: return(url)

    return('')

def tns_object_url(name):
    """Public TNS object page. The path is the sheet name, with no SN/AT prefix."""
    name = "" if name is None else str(name).strip()
    if not name:
        return ""
    return "https://www.wis-tns.org/object/{0}".format(name)


def get_tns(row, table=None):
    """TNS object page. The API reply is used when it has one; the name always works."""
    url = None
    if table is not None:
        url = check_dict(table.meta, [row['Name'], 'tns', 'url'])
    if url:
        return url
    return tns_object_url(row['Name'])

def get_yse(row, table=None):

    url = check_dict(table.meta, [row['Name'],'yse','url'])
    if url: return(url)

    return('')

def get_yse_data(row, table=None):
    name = row['Name']
    user = params['yse']['user']
    password = params['yse']['password']

    url = 'https://ziggy.ucolick.org/yse/download_data/{0}'
    url = url.format(name.strip())

    page = url.replace('download_data', 'transient_detail')

    out = {}
    try:
        r = requests.get(page, auth=(user, password), timeout=180)
        if r.status_code==200:
            out['url']=page
    except requests.exceptions.ReadTimeout:
        logger.warning("yse page timeout: %s", row['Name'])
        return({'error': 'timeout data'})
    except requests.exceptions.ConnectionError:
        logger.warning("yse page connection error: %s", row['Name'])
        return({'error': 'timeout data'})

    return(out)

def add_data(table, add_key):

    if add_key not in get_data.keys():
        # Don't need to do anything - these are in table by default
        return(table)

    if add_key not in table.keys():
        newcol = []
        for row in table:
            newcol.append(get_data[add_key](row, table=table))

        table.add_column(Column(newcol, name=add_key))
    else:
        table[add_key]=table[add_key].astype(np.dtype('<U320'))
        for i,row in enumerate(table):
            row_data = get_data[add_key](row, table=table)
            table[i][add_key] = str(row_data)

    return(table)


def check_NED(row):
    coord = get_coord(row)
    if not coord:
        return({'error': 'no coordinate'})

    try:
        data = Ned.query_region(coord, radius=8*u.arcmin)
    except requests.exceptions.ConnectionError:
        return({'error': 'failed search'})

    # Get only data points with redshifts
    mask = (~data['Redshift'].mask) & (data['Type']==b'G')
    data = data[mask]

    if len(data)==0:
        return({'error': 'no candidates'})

    # Assume best is roughly smallest physical separation
    # Should be roughly in kpc
    best = np.argmin(data['Separation']*data['Redshift']*1262.)
    best = data[best]
    url='https://ned.ipac.caltech.edu/?q=byname&objname={0}'
    url=url.format(best['Object Name'].replace(' ','+'))
    output = {'name': best['Object Name'], 'ra': best['RA'],
              'DEC': best['DEC'], 'redshift': best['Redshift'],
              'error': None,
              'separation': best['Separation']*best['Redshift']*1262.,
              'url': url}

    return(output)

def _local_group_by_name():
    return {str(h["name"]).strip().upper(): h for h in LOCAL_GROUP_HOSTS}


def _glade_empty_table():
    return Table(
        names=("GWGC", "HyperLEDA", "z", "RAJ2000", "DEJ2000", "Dist", "BMAG", "Bmag"),
        dtype=("U64", "U64", float, float, float, float, float, float),
    )


def _transient_redshift(row, table=None):
    """Best available transient redshift (TNS, then sheet), ignoring host NED z."""
    meta = getattr(table, "meta", None) if table is not None else None
    if isinstance(meta, dict):
        found = _positive_redshift(check_dict(meta, [row["Name"], "tns", "redshift"]))
        if found is not None:
            return found
    try:
        found = _positive_redshift(row["Redshift"])
    except (KeyError, TypeError, IndexError):
        found = None
    return found


def _host_redshift_consistent(z_sn, z_gal):
    """True when there is no trustworthy conflict between transient and host z."""
    z_sn = _positive_redshift(z_sn)
    if z_sn is None:
        return True
    if z_gal is None or not is_number(z_gal):
        return True
    z_gal = float(z_gal)
    if not np.isfinite(z_gal):
        return True
    # Local Group galaxies often have ~0 or slightly negative recession velocities.
    z_gal_cmp = max(z_gal, 0.0)
    dz = abs(z_sn - z_gal_cmp)
    tol = max(HOST_REDSHIFT_VETO_MIN_DZ, HOST_REDSHIFT_VETO_FRAC * abs(z_sn))
    return dz <= tol


def _glade_max_sep_deg(dist_mpc):
    """Angular association ceiling from assoc radius / distance, capped globally."""
    if dist_mpc is None or not is_number(dist_mpc):
        return float(GLADE_MAX_SEP_DEG)
    dist_kpc = float(dist_mpc) * 1000.0
    if not np.isfinite(dist_kpc) or dist_kpc <= 0:
        return float(GLADE_MAX_SEP_DEG)
    size_deg = float(np.degrees(GLADE_ASSOC_RADIUS_KPC / dist_kpc))
    if not np.isfinite(size_deg) or size_deg <= 0:
        return float(GLADE_MAX_SEP_DEG)
    return float(min(GLADE_MAX_SEP_DEG, size_deg))


def _append_local_group_hosts(result, coord):
    """Add LMC/SMC/M31/M33 only when the transient is inside their footprint."""
    if coord is None:
        return result
    existing = set()
    if len(result) and "GWGC" in result.colnames:
        existing = {
            str(name).strip().upper()
            for name in result["GWGC"]
            if name is not None and str(name).strip() and str(name).strip() != "---"
        }
    for host in LOCAL_GROUP_HOSTS:
        name = str(host["name"]).strip()
        if name.upper() in existing:
            continue
        host_coord = SkyCoord(host["ra"], host["dec"], unit="deg")
        if coord.separation(host_coord).degree > float(host["footprint_deg"]):
            continue
        result.add_row(
            [
                name,
                name,
                host["z"],
                host["ra"],
                host["dec"],
                host["dist_mpc"],
                host["bmag"],
                99.0,
            ]
        )
        existing.add(name.upper())
    return result


def _stale_local_group_ned(row, table, ned_block):
    """
    True when cached NED host is an LG galaxy that fails footprint or redshift veto.

    Warm runs otherwise keep these forever; clear them so Host/z/distance rebuild.
    """
    if not isinstance(ned_block, dict):
        return False
    name = ned_block.get("name")
    if name is None or not str(name).strip():
        return False
    host = _local_group_by_name().get(str(name).strip().upper())
    if host is None:
        return False
    coord = get_coord(row)
    if coord is None:
        return True
    host_coord = SkyCoord(host["ra"], host["dec"], unit="deg")
    if coord.separation(host_coord).degree > float(host["footprint_deg"]):
        return True
    z_sn = _transient_redshift(row, table)
    z_gal = ned_block.get("redshift", host.get("z"))
    if not _host_redshift_consistent(z_sn, z_gal):
        return True
    sep_deg = ned_block.get("sep_deg")
    if sep_deg is None or not is_number(sep_deg):
        sep_deg = coord.separation(host_coord).degree
    if float(sep_deg) > _glade_max_sep_deg(host.get("dist_mpc")):
        # Footprint can be larger than the GLADE angular ceiling; still allow
        # in-footprint LG hosts that pass redshift, but reject if somehow both
        # outside the size-scaled angle and missing footprint context.
        if coord.separation(host_coord).degree > float(host["footprint_deg"]):
            return True
    return False


def glade_directory():
    return os.path.join(params["metadata"], "glade")


def check_glade(row, table=None):
    coord = get_coord(row)
    if not coord:
        return({'error': 'no coordinate'})

    z_sn = _transient_redshift(row, table)

    catalog = glade.load_catalog(glade_directory())
    if catalog is not None:
        result = [glade.query_region(catalog, coord, 1.0)]
    else:
        try:
            result = Vizier.query_region(coord, radius=60*u.arcmin,
                catalog='VII/281/glade2')
        except requests.RequestException as exc:
            # A 404 here is a VizieR outage, not an empty field, so retry it too.
            logger.warning("glade: query failed for %s (%s)", row["Name"], exc)
            return({'error': 'timeout data'})

    if len(result) == 0:
        result = _glade_empty_table()
    else:
        result = result[0]
        # Get rid of columns that we won't use
        result = result['GWGC','HyperLEDA','z','RAJ2000','DEJ2000','Dist','BMAG',
            'Bmag']

        mask = result['Bmag']>0
        result = result[mask]

        for i, grow in enumerate(result):
            if ((result['GWGC'].mask[i] or grow['GWGC']=='---')
                and ~result['HyperLEDA'].mask[i]):
                result[i]['GWGC']=grow['HyperLEDA']
                result['GWGC'].mask[i]=False

        for i, grow in enumerate(result):
            if (result['BMAG'].mask[i] and ~result['Bmag'].mask[i] and
                ~result['Dist'].mask[i]):
                dm=5.0*np.log10(result['Dist'][i])+25.0
                result['BMAG'][i]=result['Bmag'][i]-dm
                result['BMAG'].mask[i]=False

    # GLADE omits Magellanic Clouds / M31 / M33; add only inside footprints.
    result = _append_local_group_hosts(result, coord)

    if len(result) == 0:
        return({'error': 'no candidates'})

    def _col_unmasked(col):
        if hasattr(col, "mask"):
            return ~np.asarray(col.mask, dtype=bool)
        return np.ones(len(col), dtype=bool)

    name_ok = _col_unmasked(result["GWGC"]) | _col_unmasked(result["HyperLEDA"])
    z_ok = _col_unmasked(result["z"])
    result = result[name_ok & z_ok]
    if len(result) == 0:
        return({'error': 'no candidates'})

    sep = []
    sep_deg = []
    max_ang = []
    # Approximate separation in kpc (small-angle); pair with an angular ceiling.
    dist_ok = _col_unmasked(result["Dist"])
    separations = SkyCoord(
        np.asarray(result['RAJ2000'], dtype=float),
        np.asarray(result['DEJ2000'], dtype=float), unit='deg',
    ).separation(coord)
    for i, grow in enumerate(result):
        if dist_ok[i]:
            dist = grow['Dist'] * 1000.0
            dist_mpc = grow['Dist']
        # Ignore rows that have negative redshift - probably not host anyway
        elif grow['z']<0.0:
            dist = 9.0e9
            dist_mpc = None
        else:
            dist = grow['z']*100.0*43.4*1000.0
            dist_mpc = dist / 1000.0
        ang = separations[i].degree
        sep.append(float(separations[i].radian * dist))
        sep_deg.append(float(ang))
        # In-footprint LG hosts may exceed GLADE_MAX_SEP_DEG; allow their footprint.
        lg = _local_group_by_name().get(str(grow['GWGC']).strip().upper())
        if lg is not None:
            max_ang.append(float(lg["footprint_deg"]))
        else:
            max_ang.append(_glade_max_sep_deg(dist_mpc))

    result.add_column(Column(sep, name='Separation'))
    result.add_column(Column(sep_deg, name='Separation degree'))
    result.add_column(Column(max_ang, name='Max separation degree'))

    result = result[result['Separation'] < GLADE_MAX_SEP_KPC]
    result = result[result['Separation degree'] <= result['Max separation degree']]

    if z_sn is not None and len(result):
        keep = np.array([
            _host_redshift_consistent(z_sn, grow['z']) for grow in result
        ], dtype=bool)
        result = result[keep]

    if len(result)==0:
        return({'error': 'no candidates'})

    # Try easy case where there's only one obvious candidate
    if len(result)==1:
        best = result[0]
        url='https://ned.ipac.caltech.edu/?q=byname&objname={0}'
        url=url.format(best['GWGC'].replace(' ','+'))
        output = {'name': best['GWGC'], 'ra': best['RAJ2000'],
                  'DEC': best['DEJ2000'], 'redshift': best['z'],
                  'error': None, 'distance': best['Dist'],
                  'separation': best['Separation'], 'url': url,
                  'sep_deg': best['Separation degree']}

        return(output)

    gwgc_ok = _col_unmasked(result["GWGC"])
    z_ok = _col_unmasked(result["z"])
    bmag_ok = _col_unmasked(result["BMAG"])
    not_blank = np.array(
        [str(name).strip() != "---" for name in result["GWGC"]], dtype=bool
    )
    result = result[gwgc_ok & z_ok & bmag_ok & not_blank]
    if len(result)==0:
        return({'error': 'no candidates'})

    Lb = 3.839e33

    # For optimization statistic, use B-band luminosity / separation**2
    newcol = Column(Lb*10**(
        -0.4*(result['BMAG']-5.48))/result['Separation']**2,
        name='Surface Brightness')
    result.add_column(newcol)

    best = np.argmax(result['Surface Brightness'])
    best = result[best]

    url='https://ned.ipac.caltech.edu/?q=byname&objname={0}'
    url=url.format(best['GWGC'].replace(' ','+'))
    output = {'name': best['GWGC'], 'ra': best['RAJ2000'],
              'DEC': best['DEJ2000'], 'redshift': best['z'],
              'error': None, 'distance': best['Dist'],
              'separation': best['Separation'], 'url': url,
              'sep_deg': best['Separation degree']}

    return(output)

def get_hst_data(row, table=None):
    coord = get_coord(row)
    radius = 2.0 * u.arcmin

    try:
        productlist = get_productlist(coord, radius, table=table)
    except MastQueryError as exc:
        logger.warning("mast hst: query failed for %s (%s)", row["Name"], exc)
        return({'error': 'timeout data'})

    if productlist is None:
        return({'error': 'bad dict'})
    else:
        return({'data': productlist})

def get_jwst_data(row, table=None):
    coord = get_coord(row)
    radius = 2.0 * u.arcmin

    try:
        productlist = get_productlist(coord, radius, obstype='JWST',
            insts=['MIRI','MIRI/IMAGE','NIRCAM','NIRCAM/IMAGE',
                   'NIRISS','NIRISS/IMAGE'],
            table=table)
    except MastQueryError as exc:
        logger.warning("mast jwst: query failed for %s (%s)", row["Name"], exc)
        return({'error': 'timeout data'})

    if productlist is None:
        return({'error': 'bad dict'})
    else:
        return({'data': productlist})


# Missions whose cached exposures can appear in an alert. Product tables use
# the shared instrument_name / filter / start_time / exptime schema.
_PREEXPLOSION_MISSIONS = (
    ("hst", "HST"),
    ("jwst", "JWST"),
    ("roman", "Roman"),
    ("euclid", "Euclid"),
)
# Sheet / meta keys used by the progenitor cut: any mission with pre-explosion
# exposure time > 0 passes the imaging requirement.
_PREEXPLOSION_CUT_MISSIONS = (
    ("HST (pre-explosion)", "hst"),
    ("JWST (pre-explosion)", "jwst"),
    ("Roman (pre-explosion)", "roman"),
    ("Euclid (pre-explosion)", "euclid"),
)
# A Euclid deep field can cover a position with thousands of calibrated frames.
# The alert lists the earliest exposures and says how many were left out.
_PREEXPLOSION_EMAIL_LIMIT = 30
# The archive rejects INTERSECTS(POINT, fov). A 1-arcsec circle finds frames
# whose indexed footprint comes near the supernova. Coverage itself is the
# calibrated-frame stc_s polygon, which is the detector area.
_EUCLID_SEARCH_RADIUS = 1.0 * u.arcsec
_EUCLID_MAX_ROWS = 10000
# One survey pass over a field lasts less than a day. A later return is a new visit.
_EUCLID_VISIT_GAP_DAYS = 1.0
# Roman WFI FOV is ~0.28° on a side; cone on pointing centers needs this scale.
_ROMAN_SEARCH_RADIUS = 0.4 * u.deg
_ROMAN_SCIENCE_EXPOSURE_TYPES = frozenset({"WFI_IMAGE"})


def _euclid_frame_query(ra_deg, dec_deg, radius_deg):
    """Calibrated VIS and NISP frames near this position.

    ``fov`` is the column the archive can search. ``stc_s`` is the detector
    footprint, in the same polygon form as a MAST ``s_region``.
    """
    return (
        "SELECT instrument_name, filter_name, technique, category, "
        "start_time_mjd, duration, ra, dec, stc_s "
        "FROM dr1.calibrated_frame "
        "WHERE technique = 'IMAGE' "
        "AND category = 'SCIENCE' "
        "AND duration > 0 "
        "AND instrument_name IN ('VIS', 'NISP') "
        f"AND INTERSECTS(CIRCLE({ra_deg:.8f}, {dec_deg:.8f}, {radius_deg:.8f}), fov)=1"
    )


def _euclid_tap(query, ra_deg, dec_deg):
    from astroquery.esa.euclid import Euclid
    from astroquery.utils.tap.core import TapPlus

    last_error = None
    for attempt in range(4):
        try:
            # Euclid.launch_job drops maxrec, and the client default is 50 rows.
            job = TapPlus.launch_job(
                Euclid, query=query, verbose=False, maxrec=_EUCLID_MAX_ROWS
            )
            if job is None:
                raise RuntimeError("Euclid TAP query failed")
            table = job.get_results()
            if table is None:
                raise RuntimeError("Euclid TAP query returned no table")
            if len(table) >= _EUCLID_MAX_ROWS:
                logger.warning(
                    "euclid: result hit the %d-row cap at ra=%.5f dec=%.5f",
                    _EUCLID_MAX_ROWS, ra_deg, dec_deg,
                )
            return table
        except Exception as exc:
            last_error = exc
            if attempt == 3:
                break
            delay = 5.0 * (2 ** attempt)
            logger.warning(
                "euclid: query failed (%s); sleeping %.0fs then retry %d/4",
                exc, delay, attempt + 1,
            )
            time.sleep(delay)
    raise last_error


def _query_euclid_frames(ra_deg, dec_deg, radius_deg):
    """Calibrated science VIS and NISP frames near this position.

    Raw frames and MER mosaics are not used. Their footprints are the whole
    instrument or the whole tile, including gaps between detectors, so a
    match does not mean the supernova was imaged. Observations that DR1 has
    not published as calibrated frames are left uncounted. Grism exposures
    (``SPECTROIMAGE``) and calibration frames are left out.
    """
    frames = _euclid_tap(
        _euclid_frame_query(ra_deg, dec_deg, radius_deg),
        ra_deg, dec_deg,
    )
    # The archive closes the connection when every object is queried back to back.
    time.sleep(0.5)
    return frames


def _euclid_rows_to_products(frames, coord):
    """One row per science exposure whose detector footprint contains ``coord``.

    Detectors that share a start time collapse.
    """
    products = Table(
        names=("instrument_name", "ra", "dec", "exptime", "filter", "start_time"),
        dtype=("<U32", float, float, float, "<U32", float),
    )
    if frames is None or len(frames) == 0:
        return products
    has_category = "category" in frames.colnames
    seen = set()
    for frame in frames:
        technique = str(frame["technique"]).strip().upper()
        instrument = str(frame["instrument_name"]).strip().upper()
        if technique != "IMAGE" or instrument not in ("VIS", "NISP"):
            continue
        if has_category:
            category = str(frame["category"]).strip().upper()
            if category and category != "SCIENCE":
                continue
        if not footprint_contains(frame["stc_s"], coord):
            continue
        try:
            mjd = float(frame["start_time_mjd"])
            exptime = float(frame["duration"])
            ra = float(frame["ra"])
            dec = float(frame["dec"])
        except (TypeError, ValueError, KeyError):
            continue
        if not all(np.isfinite(value) for value in (mjd, exptime, ra, dec)) or exptime <= 0:
            continue
        filt = _euclid_filter_name(instrument, frame["filter_name"])
        key = (instrument, filt, round(mjd, 5), round(exptime, 2))
        if key in seen:
            continue
        seen.add(key)
        products.add_row((instrument, ra, dec, exptime, filt, mjd))
    return products


def _euclid_filter_name(instrument, filt):
    text = "" if filt is None else str(filt).strip().upper()
    if text in {"NAN", "NONE", "--"}:
        text = ""
    if instrument == "VIS" and text in {"", "OPEN", "VIS"}:
        return "VIS"
    if instrument == "NISP" and text in {"Y", "J", "H"}:
        return f"NIR_{text}"
    return text or "-"


def get_euclid_data(row, table=None):
    """Public Euclid DR1 science imaging whose detector footprint contains this position.

    NIR is the NISP imager. Only calibrated frames count, and only when
    ``stc_s`` contains the supernova. Raw frames and mosaics are omitted
    because their footprints are larger than the area that was imaged.
    Calibration and grism frames are omitted. A failed query is stored as an
    error so a later run retries it.
    """
    coord = get_coord(row)
    if not coord:
        return {"error": "no coordinate"}
    radius_deg = _EUCLID_SEARCH_RADIUS.to(u.deg).value
    try:
        frames = _query_euclid_frames(coord.ra.deg, coord.dec.deg, radius_deg)
    except Exception as exc:
        logger.warning("euclid: query failed for %s (%s)", row["Name"], exc)
        return {"error": "timeout data"}
    return {"data": _euclid_rows_to_products(frames, coord)}


def _query_roman_frames(coord, radius):
    """MAST Roman/WFI cone search near this position."""
    from astroquery.mast import MastMissions

    mission = MastMissions(mission="roman")
    radius_deg = radius.to(u.deg).value
    return mission.query_region(coordinates=coord, radius=radius_deg)


def _roman_rows_to_products(frames, coord):
    """One science WFI exposure per filter/start time (detectors collapse).

    Only detectors whose footprint contains ``coord`` count.
    """
    products = Table(
        names=("instrument_name", "ra", "dec", "exptime", "filter", "start_time"),
        dtype=("<U32", float, float, float, "<U32", float),
    )
    if frames is None or len(frames) == 0:
        return products
    seen = set()
    for frame in frames:
        exp_type = str(frame["exposure_type"]).strip().upper()
        if exp_type not in _ROMAN_SCIENCE_EXPOSURE_TYPES:
            continue
        category = str(frame["dataset_category"]).strip().lower()
        if category and category != "detector":
            continue
        region = frame["s_region"] if "s_region" in frames.colnames else ""
        if not footprint_contains(region, coord):
            continue
        filt = str(frame["optical_element"]).strip().upper()
        if not filt or filt in {"DARK", "NONE", "--", "NAN"}:
            continue
        try:
            exptime = float(frame["exposure_time"])
            ra = float(frame["ra"])
            dec = float(frame["dec"])
            mjd = float(Time(str(frame["exposure_start_time"])).mjd)
        except (TypeError, ValueError, KeyError):
            continue
        if not all(np.isfinite(value) for value in (mjd, exptime, ra, dec)) or exptime <= 0:
            continue
        key = (filt, round(mjd, 5), round(exptime, 3))
        if key in seen:
            continue
        seen.add(key)
        products.add_row(("WFI", ra, dec, exptime, filt, mjd))
    return products


def get_roman_data(row, table=None):
    """Public Roman/WFI science imaging that covers this position, from MAST.

    Detector-level ``WFI_IMAGE`` rows are kept; darks, flats, and skycell
    mosaics are omitted. Duplicate detectors that share a filter and start
    time collapse to one product row. A failed query is stored as an error so
    a later run retries it.
    """
    coord = get_coord(row)
    if not coord:
        return {"error": "no coordinate"}
    try:
        frames = _query_roman_frames(coord, _ROMAN_SEARCH_RADIUS)
    except Exception as exc:
        logger.warning("roman: query failed for %s (%s)", row["Name"], exc)
        return {"error": "timeout data"}
    return {"data": _roman_rows_to_products(frames, coord)}


def _instrument_label(telescope, raw):
    text = "" if raw is None else str(raw).strip()
    upper = text.upper()
    if telescope == "Euclid":
        if upper.startswith("NISP") or upper.startswith("NIR"):
            return "NIR"
        if upper.startswith("VIS"):
            return "VIS"
    if telescope == "Roman":
        if upper.startswith("WFI") or upper in {"", "-"}:
            return "WFI"
    labels = {
        "NIRCAM": "NIRCam",
        "NIRCAM/IMAGE": "NIRCam",
        "MIRI": "MIRI",
        "MIRI/IMAGE": "MIRI",
        "NIRISS": "NIRISS",
        "NIRISS/IMAGE": "NIRISS",
        "WFI": "WFI",
    }
    return labels.get(upper, text or "-")


def _discovery_mjd(row):
    try:
        return float(Time(row["Discovery Date"]).mjd)
    except (ValueError, TypeError):
        return None


def _exposure_table_before(data, discovery_mjd):
    if not data or "start_time" not in getattr(data, "colnames", ()):
        return []
    if discovery_mjd is None:
        return []
    kept = []
    for prod in data:
        try:
            mjd = float(prod["start_time"])
            exptime = float(prod["exptime"])
        except (TypeError, ValueError, KeyError):
            continue
        if not np.isfinite(mjd) or not np.isfinite(exptime) or exptime <= 0:
            continue
        if mjd >= discovery_mjd:
            continue
        kept.append(prod)
    return kept


def _summarize_preexplosion_frames(telescope, frames):
    """Alert lines for one mission.

    Euclid frames from one visit share a filter and fall within a day of each
    other. Those exposures are one total. HST and JWST stay one line per frame.
    """
    parsed = []
    for prod in frames:
        instrument = _instrument_label(telescope, prod["instrument_name"])
        filt = str(prod["filter"]).strip() or "-"
        mjd = float(prod["start_time"])
        exptime = float(prod["exptime"])
        parsed.append((mjd, instrument, filt, exptime))
    if telescope != "Euclid":
        lines = []
        seen = set()
        for mjd, instrument, filt, exptime in parsed:
            line = f"{telescope} {instrument} {mjd:.2f} {filt} {exptime:.1f}"
            if line in seen:
                continue
            seen.add(line)
            lines.append((mjd, telescope, line))
        return lines

    parsed.sort(key=lambda item: (item[1], item[2], item[0]))
    grouped = []
    for mjd, instrument, filt, exptime in parsed:
        if (
            grouped
            and grouped[-1]["instrument"] == instrument
            and grouped[-1]["filter"] == filt
            and mjd - grouped[-1]["last_mjd"] <= _EUCLID_VISIT_GAP_DAYS
        ):
            grouped[-1]["exptime"] += exptime
            grouped[-1]["last_mjd"] = mjd
            continue
        grouped.append({
            "mjd": mjd,
            "last_mjd": mjd,
            "instrument": instrument,
            "filter": filt,
            "exptime": exptime,
        })
    return [
        (
            group["mjd"],
            telescope,
            f"{telescope} {group['instrument']} {group['mjd']:.2f} "
            f"{group['filter']} {group['exptime']:.1f}",
        )
        for group in grouped
    ]


def ensure_imaging_data(row, table=None, directory=None):
    """Load sidelined HST/JWST/Euclid/Roman product tables for one object if needed."""
    if table is None:
        table = getattr(row, "table", None)
    if table is None:
        return False
    if directory is None:
        directory = params.get("metadata") or os.environ.get("PROGENITORS_METADATA_DIR")
    if not directory:
        return False
    from .sheets.sheetproc import load_object_imaging
    return load_object_imaging(table.meta, row["Name"], directory)


def preexplosion_imaging_lines(row, table=None):
    """Lines like ``JWST NIRCam 60201.21 F200W 359.0`` for cached pre-explosion frames."""
    if table is None:
        table = getattr(row, "table", None)
    if table is None:
        return []
    ensure_imaging_data(row, table=table)
    discovery_mjd = _discovery_mjd(row)
    if discovery_mjd is None:
        return []
    lines = []
    for key, telescope in _PREEXPLOSION_MISSIONS:
        data = check_dict(table.meta, [row["Name"], key, "data"])
        frames = _exposure_table_before(data, discovery_mjd)
        lines.extend(_summarize_preexplosion_frames(telescope, frames))
    lines.sort()
    body = [line for _, _, line in lines]
    extra = len(body) - _PREEXPLOSION_EMAIL_LIMIT
    if extra <= 0:
        return body
    return body[:_PREEXPLOSION_EMAIL_LIMIT] + [
        f"... and {extra} more pre-explosion exposures"
    ]


def preexplosion_seconds(row, table, mission):
    """Total cached exposure time, in seconds, taken before discovery."""
    if table is None:
        return 0.0
    block = check_dict(table.meta, [row["Name"], mission])
    if isinstance(block, dict) and is_number(block.get("preexplosion_seconds")):
        return float(block["preexplosion_seconds"])
    discovery_mjd = _discovery_mjd(row)
    if discovery_mjd is None:
        return 0.0
    data = check_dict(table.meta, [row["Name"], mission, "data"])
    from .sheets.sheetproc import mission_pre_post_seconds
    pre_post = mission_pre_post_seconds(data, discovery_mjd)
    return pre_post[0] if pre_post is not None else 0.0


def _osc_github_repo_list(disc_year):
    """
    Year-bucket repo names on github.com/astrocatalogs for Open Supernova Catalog JSON.

    Individual events live in these repos; sne.space mirroring is no longer reliable.
    """
    if disc_year < 1990:
        primary = 'sne-pre-1990'
    elif disc_year < 2000:
        primary = 'sne-1990-1999'
    elif disc_year < 2005:
        primary = 'sne-2000-2004'
    elif disc_year < 2010:
        primary = 'sne-2005-2009'
    elif disc_year < 2015:
        primary = 'sne-2010-2014'
    elif disc_year < 2020:
        primary = 'sne-2015-2019'
    else:
        primary = 'sne-2020-2024'
    return [primary, 'sne-boneyard']


def _osc_fetch_event_json(objname, repo_list, timeout=60):
    """
    Load one OSC JSON object from astrocatalogs/* GitHub raw URLs.

    Returns
    -------
    tuple
        (inner_event_dict, url) or (None, None) if not found / network error.
    """
    for lt in repo_list:
        for branch in ('master', 'main'):
            url = ('https://raw.githubusercontent.com/astrocatalogs/{0}/{1}/{2}.json'
                   .format(lt, branch, objname))
            try:
                r = requests.get(url, timeout=timeout)
            except requests.RequestException:
                continue
            if r.status_code != 200:
                continue
            try:
                payload = json.loads(r.content)
            except (json.JSONDecodeError, ValueError):
                continue
            if objname not in payload:
                continue
            return payload[objname], url
    return None, None


def _parse_osc_discoverdate(val):
    """
    Parse Open Supernova Catalog discoverdate value for astropy Time.

    OSC JSON sometimes has year-only strings (e.g. ``'2014'``), which Time()
    cannot infer without an explicit format.
    """
    if val is None:
        return None
    s = str(val).strip().replace('/', '-')
    if not s:
        return None
    try:
        return Time(s)
    except (ValueError, TypeError):
        pass
    if re.fullmatch(r'\d{4}', s):
        try:
            return Time(s + '-01-01')
        except (ValueError, TypeError):
            return None
    return None


def get_osc_data(row, table=None):

    output = {'url':None, 'json': None,
            'discovery_date':row['Discovery Date'],
            'redshift':[],
            'sources':[],
            'classification_reference':[],
            'classification':[],
            'discovery_reference':[]}

    name = row['Name']
    if is_number(name[0]):
        tries = ['SN'+name,'AT'+name,name]
    else:
        tries = [name,'SN'+name,'AT'+name]

    if not row['Discovery Date'].strip():
        return(output)

    t = Time(row['Discovery Date'])

    # OSC repo does not contain new events after Apr 8, 2022, so return default
    # if date is larger than Apr 8, 2022
    if t > Time('2022-04-08T00:00:00'):
        return(output)

    # Can also ignore FRBs since they are not populated in OSC
    classification = get_classification(row, table=table)
    if classification in ['FRB']:
        return(output)

    disc_year = float(t.datetime.strftime('%Y'))
    list_tries = _osc_github_repo_list(disc_year)

    for objname in tries:
        if 'ASASSN' in objname and 'ASASSN-' not in objname:
            objname = objname.replace('ASASSN','ASASSN-')

        data, url = _osc_fetch_event_json(objname, list_tries)
        if data is not None:
            output['url'] = url

            if 'alias' in data.keys():
                for alias in data['alias']:
                    val = alias['value']
                    if val == objname:
                        continue
                    newdata, _ = _osc_fetch_event_json(val, list_tries)
                    if newdata is None:
                        continue
                    data.update(newdata)

            # Split off relevant metadata into a single dictionary
            if 'photometry' in data.keys():
                table = None
                for phot in data['photometry']:
                    photkeys=['time', 'band', 'magnitude', 'e_magnitude']
                    if all([k in phot.keys() for k in photkeys]):
                        newrow = []
                        for k in photkeys:
                            if k in phot.keys():
                                if not isinstance(phot[k], list):
                                    newrow.append(phot[k])
                        if len(newrow)==len(photkeys):
                            if not table:
                                newrow=[[el] for el in newrow]
                                table = Table(newrow, names=photkeys)
                            else:
                                table.add_row(newrow)

                output['photometry'] = table

            if 'discoverdate' in data.keys():
                t_osc = _parse_osc_discoverdate(data['discoverdate'][0].get('value'))
                if t_osc is not None:
                    date_str = t_osc.datetime.strftime('%Y-%m-%d %H:%M:%S')
                    output['discovery_date'] = date_str

            if 'redshift' in data.keys():
                output['redshift'] = data['redshift'][0]['value']

            if 'spectra' in data.keys():
                output['spectra'] = data['spectra']

            if 'sources' in data.keys():
                sources = {}
                for source in data['sources']:
                    if 'bibcode' in source.keys() and 'alias' in source.keys():
                        sources[source['alias']]=source['bibcode']

                output['sources'] = sources

            if 'claimedtype' in data.keys():
                typs=[]
                classes=[]
                for typ in data['claimedtype']:
                    typs.append(typ['source'])
                    classes.append(typ['value'])

                output['classification_reference']=','.join(typs)
                output['classification']=','.join(classes)

            if 'discoverdate' in data.keys():
                disc_refs=[]
                for dat in data['discoverdate']:
                    disc_refs.append(dat['source'])

                output['discovery_reference']=','.join(disc_refs)

            break

    return(output)

def get_classification(row, table=None):

    tns_class = check_dict(table.meta, [row['Name'],'tns','object_type','name'])
    osc_class = check_dict(table.meta, [row['Name'],'osc','classification'])

    objtype=''
    if osc_class:
        osc_class = osc_class.split(',')[0]
        osc_class = osc_class.strip()
        objtype = osc_class

    if tns_class and (not objtype or objtype.upper()=='CANDIDATE'):
        tns_class = tns_class.strip()
        objtype = tns_class

    return normalize_spectral_classification(objtype)

def _preexplosion_seconds_from_column(value):
    """Parse a sheet pre-explosion exposure cell without touching the product table."""
    try:
        seconds = float(value)
    except (TypeError, ValueError):
        return 0.0
    if not np.isfinite(seconds) or seconds <= 0.0:
        return 0.0
    return seconds


def get_classification_mask(table):

    if 'Classification' not in table.keys():
        return(None)

    # Single pass: previously this scanned the table four times (very slow for
    # >1k rows) calling get_hst_pre / get_redshift / get_best_distance per row each time.
    loose_class = frozenset(
        ['CANDIDATE', 'NOVA', 'SN', '', 'CV', 'VARSTAR', 'OTHER']
    )
    n = len(table)
    class_m = np.zeros(n, dtype=bool)
    pre_m = np.zeros(n, dtype=bool)
    rz_m = np.zeros(n, dtype=bool)
    dist_m = np.zeros(n, dtype=bool)
    pre_colnames = {
        col: (col in table.colnames) for col, _mission in _PREEXPLOSION_CUT_MISSIONS
    }

    for i, row in enumerate(table):
        cls = row['Classification']
        cls_s = str(cls) if cls is not None else ''
        cu = cls_s.upper()
        if cu in loose_class or not cls_s.strip():
            class_m[i] = True
        else:
            class_m[i] = False

        # Any of HST / JWST / Roman / Euclid pre-explosion imaging passes.
        # Prefer filled sheet columns; otherwise use cached mission scalars.
        has_preexplosion = False
        for col, mission in _PREEXPLOSION_CUT_MISSIONS:
            if pre_colnames[col]:
                seconds = _preexplosion_seconds_from_column(row[col])
            else:
                seconds = preexplosion_seconds(row, table, mission)
            if seconds > 0.0:
                has_preexplosion = True
                break
        pre_m[i] = not has_preexplosion

        redshift = get_redshift(row, table=table)
        if not redshift or not is_number(redshift) or float(redshift) > 0.02:
            rz_m[i] = True
        else:
            rz_m[i] = False

        output = get_best_distance(row, table=table)
        if (
            'distance' not in output.keys()
            or 'distance_error' not in output.keys()
        ):
            dist_m[i] = True
        elif float(output['distance']) - float(output['distance_error']) > 80.0:
            dist_m[i] = True
        else:
            dist_m[i] = False

    return class_m | pre_m | rz_m | dist_m


def get_ads_data(row, table=None):

    baseurl='https://api.adsabs.harvard.edu/v1/search/query?q={0}'
    baseurl+='&fq=database:astronomy&fl=bibcode,title'

    if is_number(row['Name'][0]):
        tries = [row['Name'],'AT'+row['Name'],'SN'+row['Name']]
    else:
        tries = [row['Name']]

    return_val = {}
    for t in tries:
        url = baseurl.format(requests.utils.quote(str(t)))
        try:
            r = requests.get(url, headers=ads_headers, timeout=60)
        except requests.RequestException:
            return({'error': 'timeout error'})

        if r.status_code==200 and 'response' in r.json().keys():
            output = r.json()['response']
            if 'docs' in output.keys() and output['numFound']>0:
                return_val = output
                return_val['error'] = None
                return return_val
            return_val['error'] = None

    return(return_val)

NED_DISTANCE_TRIES = 4
NED_DISTANCE_WAIT = 3.0  # seconds between tries

def get_host_distance(row, table=None):

    name = check_dict(table.meta, [row['Name'],'ned','name'])

    df = []
    if name is None or not name:
        name = row['Host']

    # If there is not host data then can't do a search for NED data
    if name is None or not name or name in ['---']:
        return({'error': 'no host'})

    url = 'https://ned.ipac.caltech.edu/cgi-bin/nDistance?name={0}'
    name_fmt = name.strip().replace(' ','+')
    url = url.format(name_fmt)

    # NED often answers 503 for a few seconds. Try again, and if it still fails
    # record a retryable error: an empty table would be cached for good and
    # leave the object with its redshift distance.
    for attempt in range(NED_DISTANCE_TRIES):
        if attempt > 0:
            time.sleep(NED_DISTANCE_WAIT)
        try:
            r = requests.get(url, timeout=60)
        except requests.exceptions.RequestException:
            logger.warning("ned distance connection error: %s", row['Name'])
            return({'error': 'timeout data'})
        if r.status_code != 429 and r.status_code < 500:
            break
    else:
        logger.warning("ned distance: HTTP %s for %s, will retry next run",
                       r.status_code, row['Name'])
        return({'error': 'timeout data'})

    if r.status_code==200:
        try:
            # Passing raw bytes/str makes some pandas+lxml versions treat HTML as a
            # file path ("open this URL"), which raises OSError. Use a file object.
            df = pandas.read_html(io.StringIO(r.text))
        except Exception as exc:
            logger.warning(
                "ned distance: HTML parse failed for %s (host=%s): %s",
                row['Name'],
                name_fmt,
                exc,
            )
            df = []

    if len(df)>1:
        try:
            at = Table.from_pandas(df[1])
            return({'table': at})
        except Exception as exc:
            logger.warning(
                "ned distance: could not build table for %s (host=%s): %s",
                row['Name'],
                name_fmt,
                exc,
            )
            return({'table': None})
    return({'table': None})

def get_best_distance(row, table=None):
    """Distance for one row.

    The column pipeline and the classification mask both ask for this. Cache
    the result on the parent table so a later call for the same name does not
    walk the distance catalog again. The cache is not stored in ``meta`` and
    is not written to the metadata files.
    """
    parent = table
    name = None
    cache = None
    if parent is not None:
        try:
            name = row['Name']
        except Exception:
            name = None
    if parent is not None and name is not None:
        cache = getattr(parent, "_best_distance_cache", None)
        if cache is None:
            cache = {}
            setattr(parent, "_best_distance_cache", cache)
        if name in cache:
            return cache[name]

    output = _best_distance_uncached(row, parent)
    if cache is not None:
        cache[name] = output
    return output


def _best_distance_uncached(row, table):
    if table is None:
        return {}

    from .sheets.sheetproc import ensure_astropy_table

    dist_table = ensure_astropy_table(
        check_dict(table.meta, [row['Name'], 'distance', 'table'])
    )

    if dist_table:
        mask = dist_table['err(m-M)'] > 0
        dist_table = dist_table[mask]

        for m in dm_hierarchy:
            if any([t in dist_table['Method'] for t in m['keys']]):
                mask = np.array([l in m['keys'] for l in dist_table['Method']])
                best = dist_table[mask]
                idx = np.argmax([r['REFCODE'][0:4] for r in best])
                best = best[idx]

                dist = 10**(0.2*(best['(m-M)']-25.0))
                dmerr = best['err(m-M)']
                disterr = 4.6052e-6*np.exp(0.46052*best['(m-M)'])*dmerr

                output = {'distance': round_to_n(dist, 2),
                    'distance_error': round_to_n(disterr, 2),
                    'method': m['name'], 'reference': best['REFCODE']}

                return(output)

    if (row['Redshift'] and is_number(row['Redshift']) and
        float(row['Redshift'])>0):

        dist = cosmo.luminosity_distance(float(row['Redshift'])).value

        # error is dominated by H0 with H0=67.8+/-0.9
        # https://arxiv.org/pdf/1502.01589.pdf
        unc_factor = 0.9/67.8
        disterr = dist * unc_factor

        # Add systematic uncertainty from Scolnic+2018
        # https://arxiv.org/pdf/1710.00845.pdf
        sys_velo = 250.0/2.998e5 # km/s
        sys_unc_factor = sys_velo / float(row['Redshift'])
        sys_disterr = dist * sys_unc_factor

        disterr = np.sqrt(disterr**2 + sys_disterr**2)

        output = {'distance': round_to_n(dist, 2),
                'distance_error': round_to_n(disterr, 2),
                'method': 'Redshift', 'reference': '2016A%26A...594A..13P'}

        return(output)

    return({})


def get_host(row, table=None):

    name = check_dict(table.meta, [row['Name'], 'ned', 'name'])
    if name: return(name)

    return('')

def format_date(date):
    t = Time(date)
    date_str = t.datetime.strftime('%Y-%m-%d %H:%M')
    sec_str  = str(int(np.round(float(t.datetime.strftime('%S'))))).zfill(2)
    date_str = date_str+':'+sec_str

    return(date_str)


def get_disc_date(row, table=None):

    date = check_dict(table.meta, [row['Name'], 'tns','discoverydate'])
    if (date and date.strip() and ('20' in date or '19' in date)):
        return(format_date(date))

    date = check_dict(table.meta, [row['Name'], 'osc', 'discovery_date'])
    if (date and date.strip() and ('20' in date or '19' in date)):
        return(format_date(date))

    date = check_dict(table.meta, [row['Name'], 'yse', 'discoverydate'])
    if (date and date.strip() and ('20' in date or '19' in date)):
        return(format_date(date))

    return('')

def _positive_redshift(value):
    """Finite redshift above zero, or None when the cell is blank or not numeric."""
    if value is None or not is_number(value):
        return None
    redshift = float(value)
    if not np.isfinite(redshift) or redshift <= 0:
        return None
    return redshift


def _format_redshift(value):
    return round_to_n(value, 6)


def get_redshift(row, table=None):
    """Transient redshift: TNS, then sheet, then OSC; NED host z only as fallback.

    Host (NED) redshift must not override a trustworthy transient redshift when
    the two disagree (e.g. high-z SN falsely tied to the LMC).
    """
    meta = getattr(table, "meta", None) if table is not None else None
    tns_z = None
    osc_z = None
    ned_z = None
    if isinstance(meta, dict):
        tns_z = _positive_redshift(check_dict(meta, [row["Name"], "tns", "redshift"]))
        osc_z = _positive_redshift(check_dict(meta, [row["Name"], "osc", "redshift"]))
        ned_z = _positive_redshift(check_dict(meta, [row["Name"], "ned", "redshift"]))
    try:
        row_z = _positive_redshift(row["Redshift"])
    except (KeyError, TypeError, IndexError):
        row_z = None

    for found in (tns_z, row_z, osc_z):
        if found is not None:
            return _format_redshift(found)
    if ned_z is not None:
        # Use host z only when no transient z exists, or they are consistent.
        transient = tns_z if tns_z is not None else row_z
        if transient is None or _host_redshift_consistent(transient, ned_z):
            return _format_redshift(ned_z)
    return ""

def get_yse_targets(yse_sql_query='160'):
    """Deprecated: YSE explorer CSV requires a browser session and is unused.

    Target ingest now uses :func:`fetch_tns_public_objects_table` via
    :func:`add_yse_targets`. Kept for call-site compatibility.
    """
    logger.warning(
        "get_yse_targets is deprecated; progenitors ingest uses the TNS public "
        "objects cache instead of YSE explorer query %s",
        yse_sql_query,
    )
    return None

def get_yse_target_photometry():
    url = 'https://ziggy.ucolick.org/yse/explorer/218/download?format=csv'
    try:
        r = requests.get(url)
    except requests.exceptions.ConnectionError:
        return(None)
    if r.status_code==200:
        table = ascii.read(r.text)
        for key in table.keys():
            if 'name' in key:
                table.rename_column(key, 'name')
        return(table)
    else:
        return(None)


# Sheet bins used when merging newly discovered catalog targets (matches gather_type).
_TARGET_SHEET_TYPE_INDEX = {
    "Type Ia": [
        "SN Ia", "SN Ia Pec", "SN Ia-91bg", "SN Ia-02cx", "SN Ia-91bg-like",
        "SN Ia-91T", "SN Ia-pec", "SN I", "SN Iax[02cx-like]", "SN Ia-91T-like",
        "SN Ia-CSM", "SN Iax",
    ],
    "Type Ib/c": [
        "SN Ib", "SN Ic", "SN Ib/c", "SN Ic BL", "SN Ic-BL", "SN Ib-pec",
        "SN Ibn", "SN Ib Pec", "SN Ib-Ca-rich", "SN Icn", "SN Ib (Ca rich)",
        "SN Ib/Ic (Ca rich)",
    ],
    "Type II-P/II-L": [
        "SN II", "SN II P", "SN IIP", "SN II Pec", "SN II-P", "SN II-L",
    ],
    "Type IIn": [
        "LBV", "SN IIn", "SN IIn/LBV", "SN IIn-pec/LBV", "SN LBV to IIn",
        "LBV to IIn", "SN IIn-pec",
    ],
    "Type IIb": ["SN IIb"],
}


def _sheet_key_for_classification(specclass, available_keys):
    """Map a TNS/OSC type string onto an existing sheet tab name."""
    norm = normalize_spectral_classification(specclass) or ""
    other_key = "Other" if "Other" in available_keys else next(iter(available_keys), "Other")
    if not norm:
        return other_key
    for sheet_key, tokens in _TARGET_SHEET_TYPE_INDEX.items():
        if sheet_key in available_keys and norm in tokens:
            return sheet_key
    return other_key


def _existing_sheet_names(sndata):
    """Name set for O(1) membership tests when merging catalog targets."""
    names = set()
    for table in sndata.values():
        if "Name" not in getattr(table, "colnames", ()):
            continue
        for name in table["Name"]:
            text = str(name).strip()
            if text:
                names.add(text)
    return names


def _tns_discovery_date_str(value):
    if value is None:
        return ""
    text = str(value).strip()
    if not text or text in ("--", "nan", "None"):
        return ""
    try:
        return Time(text).datetime.strftime("%Y-%m-%d %H:%M:%S")
    except (ValueError, TypeError):
        return text


_SN_INGEST_TYPES = frozenset(
    token for tokens in _TARGET_SHEET_TYPE_INDEX.values() for token in tokens
)


def _tns_type_is_supernova(typ):
    """True when TNS ``type`` maps to a core SN sheet class (not AGN/TDE/etc.)."""
    if _tns_type_blank(typ):
        return False
    norm = normalize_spectral_classification(typ)
    return bool(norm) and norm in _SN_INGEST_TYPES


def add_yse_targets(sndata, yse_sql_query="160", tns_table=None):
    """
    Merge new transients into the sheet tables from the TNS public-objects cache.

    Historically this pulled YSE-PZ explorer query ``yse_sql_query`` (all YSE
    transients). That endpoint now requires a logged-in session, so ingest uses
    the same TNS public catalog already cached for classification updates.

    Triage (see ``TNS_INGEST_*`` in settings): by default only spectroscopically
    classified supernovae with redshift ``< TNS_INGEST_MAX_REDSHIFT`` are added,
    so the cold merge stays tractable. ``yse_sql_query`` is ignored.
    """
    del yse_sql_query  # legacy CLI/pipeline argument; TNS cache replaces explorer SQL.
    if tns_table is None:
        tns_table = fetch_tns_public_objects_table()
    if tns_table is None or len(tns_table) == 0:
        logger.warning("tns ingest: empty public catalog; no new targets merged")
        return sndata

    required = {"name", "ra", "declination", "discoverydate", "type", "redshift"}
    missing = sorted(required - set(tns_table.colnames))
    if missing:
        logger.warning(
            "tns ingest: public catalog missing columns %s; skipping merge", missing
        )
        return sndata

    available_keys = list(sndata.keys())
    if not available_keys:
        return sndata

    existing = _existing_sheet_names(sndata)
    new_targets = 0
    skipped_untyped = 0
    skipped_not_sn = 0
    skipped_redshift = 0
    z_max = float(TNS_INGEST_MAX_REDSHIFT)

    for row in tns_table:
        name = str(row["name"]).strip() if row["name"] is not None else ""
        if not name or name in existing:
            continue
        if _tns_type_blank(row["type"]):
            skipped_untyped += 1
            continue
        if TNS_INGEST_REQUIRE_SUPERNOVA_TYPE and not _tns_type_is_supernova(row["type"]):
            skipped_not_sn += 1
            continue
        z = _positive_redshift(row["redshift"])
        if z is None or not (z < z_max):
            skipped_redshift += 1
            continue
        date_str = _tns_discovery_date_str(row["discoverydate"])
        if not date_str:
            continue
        try:
            ra_deg = float(row["ra"])
            dec_deg = float(row["declination"])
        except (TypeError, ValueError):
            continue
        if not np.isfinite(ra_deg) or not np.isfinite(dec_deg):
            continue

        specclass = normalize_spectral_classification(row["type"])
        add_key = _sheet_key_for_classification(specclass, available_keys)
        coord = SkyCoord(ra_deg, dec_deg, unit="deg")
        ra, dec = coord.to_string(style="hmsdms", sep=":", precision=3).split()
        redshift = _format_redshift(z)

        new_row = []
        for tab_key in sndata[add_key].colnames:
            if tab_key == "Name":
                new_row.append(name)
            elif tab_key == "RA":
                new_row.append(ra)
            elif tab_key == "Dec":
                new_row.append(dec)
            elif tab_key == "Redshift":
                new_row.append(redshift)
            elif tab_key == "Discovery Date":
                new_row.append(date_str)
            elif tab_key == "Classification":
                new_row.append(specclass or "")
            else:
                new_row.append("")
        sndata[add_key].add_row(new_row)
        existing.add(name)
        new_targets += 1

    logger.info(
        "tns ingest: %d new SN target(s) with z<%s merged "
        "(skipped unclassified=%d, non-SN=%d, redshift=%d)",
        new_targets,
        z_max,
        skipped_untyped,
        skipped_not_sn,
        skipped_redshift,
    )
    return sndata

ALERT_LEDGER_FILENAME = "alerted.json"


def alert_ledger_path(directory):
    """Local record of supernovae already known to be in the alert sample."""
    return os.path.join(directory, ALERT_LEDGER_FILENAME)


def load_alert_ledger(directory):
    """Return known names, or None when the ledger has not been created yet."""
    path = alert_ledger_path(directory)
    if not os.path.isfile(path):
        return None
    with open(path, encoding="utf-8") as handle:
        data = json.load(handle)
    return {str(name).strip() for name in data.get("names", []) if str(name).strip()}


def save_alert_ledger(directory, names):
    """Atomically write the known-name ledger next to the metadata cache."""
    os.makedirs(directory, exist_ok=True)
    path = alert_ledger_path(directory)
    payload = {"names": sorted({str(name).strip() for name in names if str(name).strip()})}
    fd, tmp_path = tempfile.mkstemp(prefix=".alerted.", suffix=".tmp", dir=directory)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp_path, path)
    except Exception:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass
        raise
    return path


def qualifying_alert_rows(tables, sheet_keys):
    """Rows that pass the progenitor cut on a core science tab, one per name."""
    chosen = []
    seen = set()
    for key in sheet_keys:
        table = tables.get(key)
        if table is None:
            continue
        mask = table.meta.get("mask")
        if mask is None:
            continue
        for ii, row in enumerate(table):
            if mask[ii]:
                continue
            name = str(row["Name"]).strip()
            if not name or name in seen:
                continue
            seen.add(name)
            chosen.append(row)
    return chosen


def mast_portal_url(coord):
    """MAST portal search centered on this coordinate, 2 arcmin across."""
    query = "{0:.6f},{1:.6f};radius=0.033333".format(coord.ra.deg, coord.dec.deg)
    return (
        "https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html?searchQuery="
        + quote(query, safe="")
    )


def esa_sky_euclid_url(coord):
    """ESA Sky on the Euclid DR1 colour HiPS at this coordinate."""
    target = "{0:.6f} {1:.6f}".format(coord.ra.deg, coord.dec.deg)
    return (
        "https://sky.esa.int/esasky?target="
        + quote(target)
        + "&fov=0.5&hips="
        + quote("Euclid DR1 Colour Wide")
        + "&sci=true"
    )


def _alert_link(url):
    return '<a href="{0}">{0}</a>'.format(url)


def post_alert(row):
    """Email one newly classified in-volume transient. Return True on success."""
    from_addr = email_args['from_addr']
    smtpserver = email_args['smtpserver']
    gmail_login = email_args['gmail_login']
    gmail_password = email_args['gmail_password']
    email = email_args['to_addr']

    email_summary = 'New Supernova Progenitor Target<br>'
    email_summary += '{0}<br>'.format(row['Name'])
    email_summary += '{0} {1}<br>'.format(row['RA'], row['Dec'])
    email_summary += '{0}<br>'.format(row['Classification'])
    email_summary += '{0}<br>'.format(row['Host'])
    email_summary += 'z={0}<br>'.format(row['Redshift'])
    email_summary += '{0} Mpc<br>'.format(row['Distance'])
    email_summary += '{0}<br>'.format(row['Discovery Date'])
    email_summary += '{0}<br>'.format(row['YSEPZ'])
    tns_url = str(row['TNS']).strip() or tns_object_url(row['Name'])
    email_summary += 'TNS: {0}<br>'.format(_alert_link(tns_url))
    coord = get_coord(row)
    if coord is not None:
        email_summary += 'MAST: {0}<br>'.format(_alert_link(mast_portal_url(coord)))
        email_summary += 'ESA Sky: {0}<br>'.format(_alert_link(esa_sky_euclid_url(coord)))
    imaging = preexplosion_imaging_lines(row)
    email_summary += '<br>Pre-explosion imaging:<br>'
    if imaging:
        email_summary += '<br>'.join(imaging)
    else:
        email_summary += 'none in the HST, JWST, or Euclid cache'

    return sendEmail(from_addr, email, email_args['subject'],
        email_summary, gmail_login, gmail_password, smtpserver)

# Only transient failures are retried. Permanent misses (no host, 404 catalog,
# empty GLADE, empty TNS object reply) used to refetch every warm cron and
# force a full sheet rewrite.
_RETRYABLE_META_ERRORS = frozenset(("timeout", "timeout data", 403))


def add_metadata(table, method, redo=False, redo_obj=None):

    method=method.lower()

    if method=='hst' and 'hst' not in table.meta.keys():
        table.meta['hst']=None
    if method=='jwst' and 'jwst' not in table.meta.keys():
        table.meta['jwst']=None
    if method=='euclid' and 'euclid' not in table.meta.keys():
        table.meta['euclid']=None
    if method=='roman' and 'roman' not in table.meta.keys():
        table.meta['roman']=None

    if method not in get_metadata.keys():
        logger.warning("metadata: unknown method %r", method)
        return(table)

    if redo_obj is not None:
        redo_obj = list(redo_obj.split(','))
    else:
        redo_obj = []

    objs = list(table.meta.keys())

    orig_redo = copy.copy(redo)
    n_fetch = 0
    for row in table:
        redo = copy.copy(orig_redo)

        if row['Name'] in redo_obj:
            redo = True

        # A one-object redo should not query Euclid/Roman for the whole sample.
        # Euclid's archive drops the connection after a few hundred rapid queries.
        # A normal run still fills in objects that do not have that metadata.
        if (
            method in ("euclid", "roman")
            and redo_obj
            and row["Name"] not in redo_obj
            and not orig_redo
        ):
            continue

        if row['Name'] not in objs:
            redo = True
            table.meta[row['Name']] = {}
            logger.debug("metadata %s: new cache entry for %s", method, row['Name'])
        elif method not in table.meta[row['Name']].keys():
            redo = True
            logger.debug("metadata %s: missing key for %s", method, row['Name'])
        elif (table.meta[row['Name']][method] is None or
              table.meta[row['Name']][method] == {}):
            redo = True
            logger.debug("metadata %s: empty cache for %s", method, row['Name'])
        elif ('error' in table.meta[row['Name']][method].keys() and
              (table.meta[row['Name']][method]['error'] in _RETRYABLE_META_ERRORS)):
            redo = True
            logger.debug("metadata %s: retry after error for %s (%s)", method,
                         row['Name'], table.meta[row['Name']][method].get('error'))
        elif (
            method == "ned"
            and _stale_local_group_ned(row, table, table.meta[row["Name"]].get("ned"))
        ):
            redo = True
            # Host distance was fetched for the bad LG association; force refresh.
            table.meta[row["Name"]].pop("distance", None)
            logger.info(
                "metadata ned: clearing stale Local Group host for %s (%s)",
                row["Name"],
                table.meta[row["Name"]].get("ned", {}).get("name"),
            )

        if redo:
            logger.debug("metadata %s: fetch %s", method, row['Name'])
            metadata = get_metadata[method](row, table=table)
            table.meta[row['Name']][method] = metadata
            n_fetch += 1

    logger.info("metadata %s: %d rows, %d fetches", method, len(table), n_fetch)
    prev = int(getattr(table, "_metadata_fetch_count", 0) or 0)
    table._metadata_fetch_count = prev + n_fetch

    return(table)

get_metadata = {'osc': get_osc_data,
                'tns': get_tns_data,
                'yse': get_yse_data,
                'ned': check_glade,
                'distance': get_host_distance,
                'ads': get_ads_data,
                'hst': get_hst_data,
                'jwst': get_jwst_data,
                'euclid': get_euclid_data,
                'roman': get_roman_data,}

def get_ads_ref(row, table, typ):

    ads_dict = check_dict(table.meta, [row['Name'], 'ads'])
    if not ads_dict:
        return('')

    if 'numFound' not in ads_dict.keys() or ads_dict['numFound']==0:
        return('')

    url = 'https://ui.adsabs.harvard.edu/abs/{0}'

    refs = ads_dict['docs']
    idx = []
    if typ=='discovery':
        idx = [i for i,val in enumerate(refs)
            if ((len(val['title'])>0) and
                ('discovery' in val['title'][0].lower()))]
    elif typ=='classification':
        idx = [i for i,val in enumerate(refs)
            if ((len(val['title'])>0) and
                ('classification' in val['title'][0].lower()) or
                ('spectroscopic' in val['title'][0].lower()) or
                ('spectroscopy' in val['title'][0].lower()))]

    if len(idx)>0:
        idx = np.max(idx)
        url = url.format(refs[idx]['bibcode'])
        return(url)

    return('')

def get_distance(row, table=None):

    out_fmt = '{0} ({1})'
    output = get_best_distance(row, table=table)
    if 'distance' in output.keys() and 'distance_error' in output.keys():
        out = out_fmt.format(output['distance'], output['distance_error'])
        return(out)

    return('')

def get_host_url(row, table=None):
    url = check_dict(table.meta, [row['Name'], 'ned', 'url'])
    if url: return(url)

    return('')

def get_distance_method(row, table=None):
    output = get_best_distance(row, table=table)
    if output and 'method' in output.keys():
        return(output['method'])

    return('')

def get_distance_ref(row, table=None):
    output = get_best_distance(row, table=table)
    if output and 'reference' in output.keys():
        ref = output['reference']
        return('https://ui.adsabs.harvard.edu/abs/{0}'.format(ref))

    return('')

def get_osc_source(row, table, refname):
    sources = check_dict(table.meta, [row['Name'],'osc','sources'])
    ref = check_dict(table.meta, [row['Name'],'osc',refname])

    if sources and ref:
        # Resolve references into bibcodes
        all_sources = []
        for r in ref.split(','):
            if r in sources.keys():
                all_sources.append(sources[r])

        if len(all_sources)>0:
            all_sources = sorted(all_sources, key=lambda s: s[0:4])
            # Take the most recent source
            source = all_sources[-1]

            url='https://ui.adsabs.harvard.edu/abs/{0}'
            return(url.format(source))

    return('')

def get_tns_source(row, tns_cert_type):

    if tns_cert_type.lower()=='discovery':
        url='https://www.wis-tns.org/object/{0}/discovery-cert'
    elif tns_cert_type.lower()=='classification':
        url='https://www.wis-tns.org/object/{0}/classification-cert'
    else:
        return('')

    source = ''

    url = url.format(row['Name'])
    headers={'User-Agent': 'Mozilla/5.0 (Macintosh; Intel Mac OS X 10_11_5) '+\
        'AppleWebKit/537.36 (KHTML, like Gecko) Chrome/50.0.2661.102 '+\
        'Safari/537.36'}
    try:
        r = requests.get(url, headers=headers, timeout=20)
    except requests.RequestException:
        return(source)

    if r.status_code==200:
        reg = r'"https://ui\.adsabs\.harvard\.edu/search/q=.*"'
        matches = re.findall(reg, r.text)
        if len(matches)>0:
            source = matches[0].split()[0].replace('\"','')

    return(source)

def get_discovery_ref(row, table=None):
    tns_source = None ; osc_source = None ; ads_source = None
    osc_source = get_osc_source(row, table, 'discovery_reference')
    if table:
        tns_source = check_dict(table.meta, [row['Name'],'tns',
            'discovery_reference'])
    ads_source = get_ads_ref(row, table, 'discovery')

    if osc_source: return(osc_source)
    if tns_source: return(tns_source)
    if ads_source: return(ads_source)
    return('')

def get_type_ref(row, table=None):
    tns_source = None ; osc_source = None ; ads_source = None
    osc_source = get_osc_source(row, table, 'classification_reference')
    if table:
        tns_source = check_dict(table.meta, [row['Name'],'tns',
                'classification_reference'])
    ads_source = get_ads_ref(row, table, 'classification')

    if osc_source: return(osc_source)
    if tns_source: return(tns_source)
    if ads_source: return(ads_source)
    return('')

def get_spectra(row, table):

    all_spectra = []

    spec_osc = check_dict(table.meta, [row['Name'],'osc','spectra'])
    if spec_osc:
        for spec in spec_osc:
            if ('u_wavelengths' in spec.keys() and
                'time' in spec.keys() and
                'u_time' in spec.keys() and
                spec['u_time']=='MJD' and
                spec['u_wavelengths'].lower()=='angstrom'):
                time = Time(float(spec['time']), format='mjd')
                data = spec['data']

                spectrum = [[float(d[0]),float(d[1])] for d in data]
                all_spectra.append({'time': time, 'data': spectrum})

    return(all_spectra)

def gather_type(sndata, sn_type):

    type_index = {'Type Ia': ['SN Ia', 'SN Ia Pec', 'SN Ia-91bg',
                    'SN Ia-02cx','SN Ia-91bg-like','SN Ia-91T',
                    'SN Ia-pec','SN I','SN Iax[02cx-like]',
                    'SN Ia-91T-like','SN Ia-CSM', 'SN Iax'],
                  'Type Ib/c': ['SN Ib','SN Ic','SN Ib/c','SN Ic BL',
                    'SN Ic-BL','SN Ib-pec','SN Ibn','SN Ib Pec',
                    'SN Ib-Ca-rich','SN Icn','SN Ib (Ca rich)',
                    'SN Ib/Ic (Ca rich)'],
                  'Type II-P/II-L': ['SN II','SN II P','SN IIP', 'SN II Pec',
                    'SN II-P','SN II-L'],
                  'Type IIn': ['LBV','SN IIn','SN IIn/LBV','SN IIn-pec/LBV',
                    'SN LBV to IIn','LBV to IIn','SN IIn-pec'],
                  'Type IIb': ['SN IIb'],
                  'Other': ['ILRT','LRN','SN','Nova','TDE','--','AGN',
                    'Other','SLSN-I','CV','Varstar','FRB'],}

    meta = {}
    # Copy over previous metadata not associated with a specific object
    for key in ['all_sndata', 'curr_table', 'mask', 'jwst', 'hst']:
        if key in sndata[sn_type].meta.keys():
            meta[key] = sndata[sn_type].meta[key]

    seen = set()
    pieces = []
    home = _take_classified_rows(
        sndata[sn_type],
        frozenset(type_index[sn_type] + ['Candidate', '']),
        seen,
        meta,
    )
    if home is not None:
        pieces.append(home)
    strict = frozenset(type_index[sn_type])
    for typ, table in sndata.items():
        if typ == sn_type:
            continue
        part = _take_classified_rows(table, strict, seen, meta)
        if part is not None:
            pieces.append(part)

    if not pieces:
        new_table = sndata[sn_type][:0].copy()
    elif len(pieces) == 1:
        new_table = pieces[0]
    else:
        new_table = vstack(pieces, metadata_conflicts='silent')
    new_table.meta = meta
    return new_table


def _take_classified_rows(table, allowed, seen, meta):
    """Rows whose classification is allowed and whose name is not yet seen."""
    if table is None or len(table) == 0:
        return None
    if 'Name' not in table.colnames or 'Classification' not in table.colnames:
        return None
    keep = []
    names = table['Name']
    classes = table['Classification']
    for i in range(len(table)):
        if str(classes[i]) not in allowed:
            continue
        nm = names[i]
        if nm in seen:
            continue
        seen.add(nm)
        keep.append(i)
        if nm in table.meta:
            meta[nm] = table.meta[nm]
    if not keep:
        return None
    # Slicing keeps the parent meta, including every object's imaging tables.
    # Drop it before vstack; object meta was already copied into ``meta``.
    part = table[keep]
    part.meta = {}
    return part


def place_unbinned_rows(sndata, new_sndata, other_key='Other'):
    """Move names that no science tab accepted onto ``other_key`` in one stack.

    ``Table.add_row`` copies the whole table each call. Doing that once per
    leftover transient dominated the reclassification step.
    """
    if other_key not in new_sndata:
        return new_sndata
    placed = set()
    for table in new_sndata.values():
        if 'Name' in table.colnames:
            placed.update(str(x) for x in table['Name'])
    other = new_sndata[other_key]
    other_meta = other.meta
    pieces = []
    for key, table in sndata.items():
        if table is None or len(table) == 0 or 'Name' not in table.colnames:
            continue
        keep = []
        for i, nm in enumerate(table['Name']):
            nm_s = str(nm)
            if nm_s in placed:
                continue
            placed.add(nm_s)
            keep.append(i)
            if nm in table.meta:
                other_meta[nm] = table.meta[nm]
        if keep:
            part = table[keep]
            # Avoid vstack merging multi-thousand-key imaging metas from each piece.
            part.meta = {}
            pieces.append(part)
    if not pieces:
        return new_sndata
    # ``Table.copy()`` deep-copies ``.meta``. With thousands of HST/JWST/Euclid
    # product tables that alone takes tens of seconds. Slice the rows instead.
    if len(other):
        base = other[list(range(len(other)))]
    else:
        base = other[:0].copy()
    base.meta = {}
    merged = vstack([base, *pieces], metadata_conflicts='silent')
    merged.meta = other_meta
    new_sndata[other_key] = merged
    return new_sndata

def get_hst(row, table=None):
    data = check_dict(table.meta, [row['Name'],'hst','data'])
    if data:
        exptime = np.sum(data['exptime'].data)
        if not is_number(exptime):
            return('0.00')
        exptime = '%10.2f'%exptime
        exptime = exptime.strip()
        return(exptime)

    return('0.00')

def _mission_exposure_total(row, table, mission, before_discovery):
    """Sum cached exposure time before or after discovery without building Time arrays."""
    block = check_dict(table.meta, [row['Name'], mission])
    if isinstance(block, dict):
        key = "preexplosion_seconds" if before_discovery else "postexplosion_seconds"
        if key in block and is_number(block[key]):
            return ('%10.2f' % float(block[key])).strip()
    data = check_dict(table.meta, [row['Name'], mission, 'data'])
    if not data or 'start_time' not in getattr(data, 'colnames', ()):
        return '0.00'
    discovery_mjd = _discovery_mjd(row)
    if discovery_mjd is None:
        return '0.00'
    from .sheets.sheetproc import mission_pre_post_seconds
    try:
        pre, post = mission_pre_post_seconds(data, discovery_mjd)
    except (TypeError, ValueError):
        return '0.00'
    total = pre if before_discovery else post
    if not is_number(total):
        return '0.00'
    return ('%10.2f' % total).strip()


def get_hst_pre(row, table=None):
    return _mission_exposure_total(row, table, 'hst', before_discovery=True)

def get_hst_post(row, table=None):
    return _mission_exposure_total(row, table, 'hst', before_discovery=False)

def get_jwst(row, table=None):
    data = check_dict(table.meta, [row['Name'],'jwst','data'])
    if data:
        exptime = np.sum(data['exptime'].data)
        if not is_number(exptime):
            return('0.00')
        exptime = '%10.2f'%exptime
        exptime = exptime.strip()
        return(exptime)

    return('0.00')

def get_jwst_pre(row, table=None):
    return _mission_exposure_total(row, table, 'jwst', before_discovery=True)

def get_jwst_post(row, table=None):
    return _mission_exposure_total(row, table, 'jwst', before_discovery=False)

def get_roman_pre(row, table=None):
    return _mission_exposure_total(row, table, 'roman', before_discovery=True)

def get_roman_post(row, table=None):
    return _mission_exposure_total(row, table, 'roman', before_discovery=False)

def get_euclid_pre(row, table=None):
    return _mission_exposure_total(row, table, 'euclid', before_discovery=True)

def get_euclid_post(row, table=None):
    return _mission_exposure_total(row, table, 'euclid', before_discovery=False)

get_data = {'OSC': get_osc,
            'TNS': get_tns,
            'YSEPZ': get_yse,
            'Host': get_host,
            'Discovery Date': get_disc_date,
            'Distance': get_distance,
            'Redshift': get_redshift,
            'HST (pre-explosion)': get_hst_pre,
            'HST (post-explosion)': get_hst_post,
            'JWST (pre-explosion)': get_jwst_pre,
            'JWST (post-explosion)': get_jwst_post,
            'Roman (pre-explosion)': get_roman_pre,
            'Roman (post-explosion)': get_roman_post,
            'Euclid (pre-explosion)': get_euclid_pre,
            'Euclid (post-explosion)': get_euclid_post,
            'NED': get_host_url,
            'Distance Method': get_distance_method,
            'Ref. (Distance)': get_distance_ref,
            'Ref. (Discovery)': get_discovery_ref,
            'Ref. (Classification)': get_type_ref,
            'Classification': get_classification,}

_MAST_ENRICH_COLS = frozenset({
    'instrument_name',
    'ra',
    'dec',
    'exptime',
    'filter',
    'start_time',
    'downloadFilename',
})


def _mast_strip_enrich_collisions(product_table):
    """Remove product-table columns that share names with observation-derived columns."""
    for name in list(product_table.colnames):
        if name in _MAST_ENRICH_COLS:
            product_table.remove_column(name)


def _mast_row_numeric_coords(prod):
    """Require numeric sky coords and exposure time after enrichment (catch schema drift)."""
    try:
        float(prod['ra'])
        float(prod['dec'])
        float(prod['exptime'])
        return True
    except (TypeError, ValueError, KeyError):
        return False


def _mast_vstack_append(productlist, row_tables, obstype_label):
    """Vertically stack single-row tables onto productlist; skip bad chunks."""
    if not row_tables:
        return productlist
    try:
        new_chunk = vstack(row_tables, join_type='outer')
    except Exception as exc:
        logger.warning(
            "mast %s: skipping %d product row(s); in-observation stack failed (%s)",
            obstype_label,
            len(row_tables),
            exc,
        )
        return productlist
    try:
        if productlist is None or len(productlist) == 0:
            return new_chunk
        return vstack([productlist, new_chunk], join_type='outer')
    except Exception as exc:
        logger.warning(
            "mast %s: skipping %d product row(s); merge with existing products failed (%s)",
            obstype_label,
            len(new_chunk),
            exc,
        )
        return productlist


def footprint_contains(s_region, coord):
    """True when any POLYGON or CIRCLE in an STC-S ``s_region`` contains ``coord``.

    Vertices are projected onto the tangent plane at ``coord``, so the archive's
    negative right ascensions and fields that straddle 0h need no special case.
    A missing or unreadable footprint cannot confirm coverage and returns False.
    """
    text = re.sub(r"\b(ICRS|FK5|FK4|J2000|B1950)\b", " ", str(s_region).upper())
    ra0, dec0 = coord.icrs.ra.rad, coord.icrs.dec.rad
    # Splitting on a captured keyword gives [prefix, shape, numbers, shape, ...].
    parts = re.split(r"(POLYGON|CIRCLE)", text)
    for shape, body in zip(parts[1::2], parts[2::2]):
        values = np.array(
            [float(v) for v in re.findall(r"[-+]?\d+\.?\d*(?:E[-+]?\d+)?", body)]
        )
        if shape == "CIRCLE":
            # Some missions list circles with out-of-range declinations.
            if len(values) >= 3 and abs(values[1]) <= 90:
                center = SkyCoord(values[0], values[1], unit="deg")
                if coord.icrs.separation(center).deg <= values[2]:
                    return True
            continue
        if len(values) < 6:
            continue
        ra, dec = np.radians(values[: len(values) // 2 * 2].reshape(-1, 2)).T
        cos_sep = (np.sin(dec0) * np.sin(dec)
                   + np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0))
        if np.any(cos_sep <= 0):
            continue
        x = np.cos(dec) * np.sin(ra - ra0) / cos_sep
        y = (np.cos(dec0) * np.sin(dec)
             - np.sin(dec0) * np.cos(dec) * np.cos(ra - ra0)) / cos_sep
        # Even-odd rule for a ray along +x from the target, which is the origin.
        x2, y2 = np.roll(x, -1), np.roll(y, -1)
        crosses = (y > 0) != (y2 > 0)
        x_cross = x[crosses] - y[crosses] * (x2 - x)[crosses] / (y2 - y)[crosses]
        if np.count_nonzero(x_cross > 0) % 2:
            return True
    return False


def _is_detection_filter(filt):
    """True for the HAP/HLA multi-band "total" product, which is not a bandpass."""
    return str(filt).strip().lower() == 'detection'


class MastQueryError(Exception):
    """MAST did not answer, so coverage is unknown rather than absent."""


def get_productlist(coord, search_radius, obstype='HST',
    insts=['ACS','WFC','WFPC2'], table=None):

    productlist = Table([['X'*100],[0.],[0.],[0.],['X'*20],
        ['X'*20]],names=('instrument_name','ra','dec','exptime','filter',
            'start_time')).copy()[:0]

    # Check for coordinate and exit if it does not exist
    if not coord:
        error = 'ERROR: coordinate was not provided.'
        return(productlist)

    try:
        obsTable = Observations.query_region(coord, radius=search_radius)
    except (astroquery.exceptions.RemoteServiceError,
        requests.exceptions.ConnectionError,
        astroquery.exceptions.TimeoutError,
        requests.exceptions.ChunkedEncodingError,
        TimeoutError,
        requests.exceptions.RequestException) as exc:
        raise MastQueryError(f"query_region: {exc}") from exc

    # Get rid of all masked rows (they aren't HST data anyway)
    obsTable = obsTable.filled()

    # Construct masks for telescope, data type, detector, and data rights
    masks = []
    masks.append([t.upper()==obstype for t in obsTable['obs_collection']])
    masks.append([p.upper()=='IMAGE' for p in obsTable['dataproduct_type']])
    masks.append([any(l) for l in list(map(list,zip(*[[det in inst.upper()
                for inst in obsTable['instrument_name']]
                for det in insts])))])

    # Get rid of short exposures (defined as 15s or less)
    masks.append([t > 15. for t in obsTable['t_exptime']])

    # HAP "total" products stack every filter of a visit and share raw frames
    # with the per-filter products. Left in, they win the filename dedup below
    # and relabel real F814W/F475W frames as "detection".
    masks.append([not _is_detection_filter(f) for f in obsTable['filters']])

    # Flats, darks, and other calibration exposures carry sky coordinates too.
    masks.append([str(i).strip().lower() != 'calibration'
                  for i in obsTable['intentType']])

    # The cone search also returns pointings that only come near the target.
    masks.append([footprint_contains(s, coord) for s in obsTable['s_region']])

    # Apply the masks to the observation table
    mask = [all(l) for l in list(map(list, zip(*masks)))]
    obsTable = obsTable[mask]

    # Frames shared by several products keep the first label after the filename
    # dedup. Longest first makes that the full visit, for every frame alike.
    if len(obsTable) > 1:
        obsTable = obsTable[np.argsort(-np.asarray(obsTable['t_exptime'], dtype=float),
                                       kind='stable')]

    all_products = None
    # Iterate through each observation and download the correct product
    # depending on the filename and instrument/detector of the observation
    for obs in obsTable:
        use_cached_products = False
        # First check if we've already queried for these data, can skip those
        if (table is not None and obstype.lower() in table.meta.keys() and
            table.meta[obstype.lower()] is not None):
            obstype_table = table.meta[obstype.lower()]
            # Same start time is not enough: another object on this sheet can
            # share it. The filter has to match as well.
            mask = np.array([
                start == obs['t_min']
                and str(filt).strip() == str(obs['filters']).strip()
                and not _is_detection_filter(filt)
                for start, filt in zip(obstype_table['start_time'],
                                       obstype_table['filter'])
            ], dtype=bool)
            if len(obstype_table[mask])>0:
                cached_slice = obstype_table[mask]
                try:
                    if not productlist:
                        productlist = cached_slice
                    else:
                        productlist = vstack([productlist, cached_slice],
                                             join_type='outer')
                    use_cached_products = True
                except Exception as exc:
                    logger.warning(
                        "mast %s: cached products failed to merge; refetching (%s)",
                        obstype.lower(),
                        exc,
                    )
        if use_cached_products:
            continue
        try:
            # One request for every observation; MAST takes seconds per request.
            if all_products is None:
                logger.info("mast %s: requesting products for %d observation(s)",
                            obstype.lower(), len(obsTable))
                all_products = Observations.get_product_list(obsTable)
            mask = (np.asarray(all_products['parent_obsid']).astype(str)
                    == str(obs['obsid']))
            # Ignore the 'C' type products
            if obstype=='HST':
                mask &= np.asarray(all_products['type']) == 'S'
            productList = all_products[mask]
        except Exception as exc:
            raise MastQueryError(f"get_product_list: {exc}") from exc

        _mast_strip_enrich_collisions(productList)

        instrument = obs['instrument_name']
        s_ra = obs['s_ra']
        s_dec = obs['s_dec']
        exptime = obs['t_exptime']
        filt = obs['filters']
        start = obs['t_min']

        instcol = Column([instrument]*len(productList), name='instrument_name')
        racol = Column([s_ra]*len(productList), name='ra')
        deccol = Column([s_dec]*len(productList), name='dec')
        expcol = Column([exptime]*len(productList), name='exptime')
        filtcol = Column([filt]*len(productList), name='filter')
        startcol = Column([start]*len(productList), name='start_time')

        productList.add_column(instcol)
        productList.add_column(racol)
        productList.add_column(deccol)
        productList.add_column(expcol)
        productList.add_column(filtcol)
        productList.add_column(startcol)

        downloadFilenames = []
        for p in productList:
            filename = p['productFilename']

            # Cut down new HST filenames that start with hst_PROGID. JWST names
            # stay whole: their last parts repeat between separate visits.
            if filename.lower().startswith('hst_'):
                filename = '_'.join(filename.split('_')[-2:])
            downloadFilenames.append(filename)

        dlfilenamecol = Column(downloadFilenames, name='downloadFilename')
        productList.add_column(dlfilenamecol)

        row_tables = []
        for prod in productList:
            filename = prod['productFilename']

            if obstype=='HST':
                if (('c0m.fits' in filename and 'WFPC2' in instrument) or
                    ('c1m.fits' in filename and 'WFPC2' in instrument) or
                    ('c0m.fits' in filename and 'PC/WFC' in instrument) or
                    ('c1m.fits' in filename and 'PC/WFC' in instrument) or
                    ('flc.fits' in filename and 'ACS/WFC' in instrument) or
                    ('flt.fits' in filename and 'ACS/HRC' in instrument) or
                    ('flc.fits' in filename and 'WFC3/UVIS' in instrument) or
                    ('flt.fits' in filename and 'WFC3/IR' in instrument)):
                    if not _mast_row_numeric_coords(prod):
                        logger.warning(
                            "mast HST: skipping product %r; non-numeric coordinates/exptime",
                            filename,
                        )
                        continue
                    row_tables.append(Table(prod))

            elif obstype=='JWST':
                if prod['productType']!='SCIENCE':
                    continue
                if 'i2d.fits' not in prod['productFilename']:
                    continue
                if prod['calib_level']!=3:
                    continue
                if prod['type']!='D':
                    continue
                if not _mast_row_numeric_coords(prod):
                    logger.warning(
                        "mast JWST: skipping product %r; non-numeric coordinates/exptime",
                        prod['productFilename'],
                    )
                    continue
                row_tables.append(Table(prod))

        productlist = _mast_vstack_append(productlist, row_tables, obstype.lower())

    if not productlist:
        return(productlist)

    # Check that all files to have unique downloadFilename
    if productlist and len(productlist)>1:
        productlist = unique(productlist, keys='downloadFilename')

    # If the table was passed, add these to metadata
    if table is not None:
        try:
            if table.meta[obstype.lower()] is None:
                table.meta[obstype.lower()]=productlist
            else:
                table.meta[obstype.lower()]=vstack([table.meta[obstype.lower()],
                    productlist], join_type='outer')
                table.meta[obstype.lower()] = unique(table.meta[obstype.lower()],
                    keys='downloadFilename')
        except Exception as exc:
            logger.warning(
                "mast %s: could not merge product list into sheet metadata; leaving cached meta unchanged (%s)",
                obstype.lower(),
                exc,
            )

    # Sort by obsID in case we need to reference
    productlist.sort('obsID')

    return(productlist)
