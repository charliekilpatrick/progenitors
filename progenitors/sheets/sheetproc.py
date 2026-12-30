"""Google Sheets integration for progenitor data download/upload.

Downloads use the public CSV export and need no Google credential. Uploads use
a service-account key (``PROGENITORS_SERVICE_ACCOUNT_JSON``). Settings: sheet
column names and API scopes in progenitors/settings/sheets.py.
"""
from googleapiclient.discovery import build
from googleapiclient.errors import HttpError
from google.oauth2 import service_account
from astropy.table import Table
import csv
import io
import json
import logging
import math
import os
import copy
import pickle
import random
import re
import requests
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime

import numpy as np
import zstandard as zstd

from ..settings.sheets import SHEET_COLUMNS, SCOPES

logger = logging.getLogger(__name__)

# Per-sheet Table.meta cache: zstd-compressed pickle (smaller/faster on slow FS).
METADATA_FILE_SUFFIX = ".pkl.zst"
LEGACY_METADATA_SUFFIX = ".pkl"
METADATA_BACKUP_SUFFIX = ".backup.pkl.zst"
LEGACY_BACKUP_SUFFIX = ".backup.pkl"
_ZSTD_MAGIC = b"\x28\xb5\x2f\xfd"
# Product tables (HST/JWST/Euclid/Roman) live under imaging/ so warm sheet loads stay small.
IMAGING_SUBDIR = "imaging"
_IMAGING_MISSIONS = ("hst", "jwst", "euclid", "roman")
_SHEET_META_KEEP = frozenset(
    {"all_sndata", "curr_table", "mask", "jwst", "hst", "euclid", "roman", "name"}
)

# Default Sheets API v4 write quota is 60/min per user; pace bursts + retry 429/503.
_DEFAULT_MIN_WRITE_INTERVAL = float(os.environ.get("PROGENITORS_SHEETS_WRITE_INTERVAL", "1.05"))
_last_write_time = 0.0


def _pace_sheets_writes():
    """Space write calls to reduce 429 WriteRequestsPerMinutePerUser bursts."""
    global _last_write_time
    now = time.monotonic()
    wait = _DEFAULT_MIN_WRITE_INTERVAL - (now - _last_write_time)
    if wait > 0:
        time.sleep(wait)
    _last_write_time = time.monotonic()


def _http_status(err):
    r = getattr(err, "resp", None)
    if r is None:
        return None
    return getattr(r, "status", None)


def _retry_after_seconds(err):
    r = getattr(err, "resp", None)
    if r is None or not hasattr(r, "get"):
        return None
    for key in ("retry-after", "Retry-After"):
        val = r.get(key)
        if val is not None:
            try:
                return float(val)
            except (TypeError, ValueError):
                continue
    return None


def _execute_sheets_read(request_fn, max_attempts=8, base_delay=1.0):
    """Run a Sheets read (get, values.get); retry on 429/503 without write pacing."""
    for attempt in range(max_attempts):
        try:
            return request_fn()
        except HttpError as e:
            status = _http_status(e)
            if status not in (429, 503):
                raise
            delay = base_delay * (2 ** attempt) + random.uniform(0, 0.5)
            ra = _retry_after_seconds(e)
            if ra is not None:
                delay = max(delay, ra)
            logger.warning(
                "Google Sheets read %s; sleeping %.1fs (retry %d/%d)",
                status,
                delay,
                attempt + 1,
                max_attempts,
            )
            time.sleep(delay)
    raise RuntimeError("Google Sheets API: read retries exhausted")


def _execute_sheets_write(request_fn, max_attempts=12, base_delay=2.0):
    """
    Run a Sheets write (batchUpdate, values.update, etc.); retry on rate limit.

    Handles HTTP 429 and 503 with exponential backoff and optional Retry-After.
    """
    for attempt in range(max_attempts):
        _pace_sheets_writes()
        try:
            return request_fn()
        except HttpError as e:
            status = _http_status(e)
            if status not in (429, 503):
                raise
            delay = base_delay * (2 ** attempt) + random.uniform(0, 1.0)
            ra = _retry_after_seconds(e)
            if ra is not None:
                delay = max(delay, ra)
            logger.warning(
                "Google Sheets write %s (rate limit or unavailable); sleeping %.1fs then retry %d/%d",
                status,
                delay,
                attempt + 1,
                max_attempts,
            )
            time.sleep(delay)
    raise RuntimeError("Google Sheets API: exceeded retries after rate limits")

# Repo root: from progenitors/sheets/sheetproc.py go up to repo
_here = os.path.abspath(os.path.dirname(__file__))
basedir = os.path.dirname(os.path.dirname(_here))

# Public exports. The spreadsheet must be shared so anyone with the link can view.
# htmlview keeps the real tab titles. The xlsx export cannot: Excel sheet names
# drop "/" (so "Type Ib/c" would become "Type Ibc").
_HTMLVIEW_URL = "https://docs.google.com/spreadsheets/d/{spreadsheet_id}/htmlview"
_CSV_EXPORT_URL = "https://docs.google.com/spreadsheets/d/{spreadsheet_id}/export?format=csv&gid={gid}"
_TAB_RE = re.compile(r'name: "((?:\\.|[^"\\])*)", pageUrl:.*?gid: "(\d+)"')
_PLACEHOLDER_COLUMN = re.compile(r"Column \d+")
_HTTP_HEADERS = {"User-Agent": "progenitors"}
# Google's public CSV export answers 400 on the temporary googleusercontent
# redirect often enough to fail an otherwise healthy cron. Retry those.
_PUBLIC_FETCH_ATTEMPTS = 5
_PUBLIC_RETRY_STATUS = {400, 408, 429, 500, 502, 503, 504}

params = {
    "SHEET": os.environ.get("PROGENITORS_SHEET", ""),
    "target": basedir,
    "yse": {
        "user": os.environ.get("YSE_USER", ""),
        "password": os.environ.get("YSE_PASSWORD", ""),
    },
    "cols": list(SHEET_COLUMNS),
}


def transpose(data):
    return list(map(list, zip(*data)))


def _atomic_pickle_dump(obj, path, protocol=None):
    """
    Pickle ``obj`` to ``path`` atomically: write a temp file in the same
    directory, fsync, then ``os.replace`` into place so an interrupted or
    failed write never truncates an existing ``path``.
    """
    if protocol is None:
        protocol = pickle.HIGHEST_PROTOCOL
    path = os.path.abspath(path)
    directory = os.path.dirname(path) or os.getcwd()
    os.makedirs(directory, exist_ok=True)
    basename = os.path.basename(path)
    fd, tmp_path = tempfile.mkstemp(
        prefix=f".{basename}.", suffix=".tmp", dir=directory
    )
    try:
        with os.fdopen(fd, "wb") as f:
            pickle.dump(obj, f, protocol=protocol)
            f.flush()
            try:
                os.fsync(f.fileno())
            except OSError:
                pass
        os.replace(tmp_path, path)
    except BaseException:
        try:
            if os.path.exists(tmp_path):
                os.unlink(tmp_path)
        except OSError:
            pass
        raise


def _metadata_zstd_level() -> int:
    """Default 1 (fast); raise for smaller files (e.g. 3–6) via env."""
    try:
        return int(os.environ.get("PROGENITORS_METADATA_ZSTD_LEVEL", "1"))
    except ValueError:
        return 1


def _metadata_decompress_max_bytes() -> int:
    """Upper bound for one-shot zstd output; avoids 'Destination buffer is too small'."""
    default = 2 * 1024**3
    try:
        n = int(os.environ.get("PROGENITORS_METADATA_MAX_DECOMPRESS_BYTES", str(default)))
    except ValueError:
        n = default
    return max(n, 1)


# zstd contexts are not thread-safe; load/save metadata uses ThreadPoolExecutor.
_zstd_tls = threading.local()


def _thread_zstd_compressor(level: int) -> zstd.ZstdCompressor:
    d = getattr(_zstd_tls, "compressors", None)
    if d is None:
        d = {}
        _zstd_tls.compressors = d
    if level not in d:
        d[level] = zstd.ZstdCompressor(level=level)
    return d[level]


def _thread_zstd_decompressor() -> zstd.ZstdDecompressor:
    d = getattr(_zstd_tls, "decompressor", None)
    if d is None:
        d = zstd.ZstdDecompressor()
        _zstd_tls.decompressor = d
    return d


def _compress_metadata_obj(obj: object) -> bytes:
    level = _metadata_zstd_level()
    raw = pickle.dumps(obj, protocol=pickle.HIGHEST_PROTOCOL)
    return _thread_zstd_compressor(level).compress(raw)


def _decompress_zstd_to_bytes(dctx: zstd.ZstdDecompressor, blob: bytes) -> bytes:
    """Decompress zstd; large pickles need max_output_size (default one-shot buffer is small)."""
    max_out = _metadata_decompress_max_bytes()
    last_zerr: zstd.ZstdError | None = None
    for kwargs in ({"max_output_size": max_out}, {}):
        try:
            return dctx.decompress(blob, **kwargs)
        except TypeError:
            continue
        except zstd.ZstdError as e:
            last_zerr = e
            break
    if last_zerr is not None:
        low = str(last_zerr).lower()
        if "too small" in low or "destination buffer" in low:
            reader = dctx.stream_reader(io.BytesIO(blob))
            out = bytearray()
            chunk = 8 * 1024 * 1024
            while True:
                block = reader.read(chunk)
                if not block:
                    break
                out.extend(block)
            return bytes(out)
        raise last_zerr
    raise RuntimeError("zstd decompress: no compatible decompress() signature")


def _decompress_metadata_blob(blob: bytes) -> object:
    if len(blob) >= 4 and blob[:4] == _ZSTD_MAGIC:
        raw = _decompress_zstd_to_bytes(_thread_zstd_decompressor(), blob)
    else:
        raw = blob
    return pickle.loads(raw)


def _atomic_metadata_zstd_dump(obj: object, path: str) -> None:
    """Atomic write of zstd-compressed pickle (same replace semantics as _atomic_pickle_dump)."""
    blob = _compress_metadata_obj(obj)
    path = os.path.abspath(path)
    directory = os.path.dirname(path) or os.getcwd()
    os.makedirs(directory, exist_ok=True)
    basename = os.path.basename(path)
    fd, tmp_path = tempfile.mkstemp(
        prefix=f".{basename}.", suffix=".tmp", dir=directory
    )
    try:
        with os.fdopen(fd, "wb") as f:
            f.write(blob)
            f.flush()
            if os.environ.get("PROGENITORS_METADATA_FSYNC", "1").strip().lower() not in (
                "0",
                "false",
                "no",
            ):
                try:
                    os.fsync(f.fileno())
                except OSError:
                    pass
        os.replace(tmp_path, path)
    except BaseException:
        try:
            if os.path.exists(tmp_path):
                os.unlink(tmp_path)
        except OSError:
            pass
        raise


def _metadata_savekey(key):
    return key.replace(" ", "_").replace("-", "_").replace("/", "_")


def _load_one_metadata_file(key, path):
    try:
        with open(path, "rb") as f:
            blob = f.read()
        meta = _decompress_metadata_blob(blob)
        return key, meta, None
    except (
        EOFError,
        MemoryError,
        pickle.UnpicklingError,
        OSError,
        zstd.ZstdError,
        ValueError,
    ) as e:
        return key, None, (path, e)


def _metadata_fallback_chain(directory: str, savekey: str) -> list[tuple[str, str]]:
    """Ordered (path, label) candidates; only existing paths are tried by the loader."""
    return [
        (os.path.join(directory, savekey + METADATA_FILE_SUFFIX), "main"),
        (
            os.path.join(directory, "backup", savekey + METADATA_BACKUP_SUFFIX),
            "backup",
        ),
        (os.path.join(directory, savekey + LEGACY_METADATA_SUFFIX), "legacy"),
        (
            os.path.join(directory, "backup", savekey + LEGACY_BACKUP_SUFFIX),
            "legacy_backup",
        ),
    ]


def _metadata_any_candidate_exists(directory: str, savekey: str) -> bool:
    return any(
        os.path.isfile(p) for p, _ in _metadata_fallback_chain(directory, savekey)
    )


def _maybe_quarantine_corrupt_primary(primary_path: str) -> None:
    """
    After a successful load from backup/legacy, move an unreadable primary .pkl.zst
    aside so the next run does not retry decompression on it every time.
    Disable with PROGENITORS_METADATA_QUARANTINE_CORRUPT=0.
    """
    if not os.path.isfile(primary_path):
        return
    if os.environ.get("PROGENITORS_METADATA_QUARANTINE_CORRUPT", "1").strip().lower() in (
        "0",
        "false",
        "no",
    ):
        return
    bad = primary_path + ".corrupt"
    try:
        if os.path.isfile(bad):
            os.remove(bad)
        os.replace(primary_path, bad)
        logger.warning(
            "metadata: quarantined corrupt primary to %s (loaded from backup/legacy)",
            os.path.basename(bad),
        )
    except OSError as e:
        logger.warning("metadata: could not quarantine %s: %s", primary_path, e)


def _load_metadata_with_fallbacks(key, directory: str, savekey: str):
    """
    Try main .pkl.zst, then backup .backup.pkl.zst, then legacy .pkl, then
    legacy backup. Returns (key, meta, None) on success, or (key, None, errors).
    """
    primary = os.path.join(directory, savekey + METADATA_FILE_SUFFIX)
    errors = []
    for path, label in _metadata_fallback_chain(directory, savekey):
        if not os.path.isfile(path):
            continue
        _k, meta, err = _load_one_metadata_file(key, path)
        if err is None:
            if label != "main":
                logger.warning(
                    "metadata: recovered %r from %s (%s); primary cache was unreadable. "
                    "Run the pipeline once to rewrite %s. Common causes: cloud sync "
                    "(e.g. Dropbox) serving a partial file, interrupted save, or "
                    "conflicted copy — check the host app’s version history if needed.",
                    savekey,
                    os.path.basename(path),
                    label,
                    METADATA_FILE_SUFFIX,
                )
                if os.path.isfile(primary) and path != primary:
                    _maybe_quarantine_corrupt_primary(primary)
            return (key, meta, None)
        errors.append(err)
    return (key, None, errors)


def _service_account_path():
    return os.environ.get("PROGENITORS_SERVICE_ACCOUNT_JSON", "").strip()


def _sheets_api():
    """Sheets API client for uploads. Reads do not use this."""
    key_path = _service_account_path()
    if not key_path or not os.path.isfile(key_path):
        raise FileNotFoundError(
            "Google Sheets uploads need a service-account JSON key. "
            "Set PROGENITORS_SERVICE_ACCOUNT_JSON to that file and share the "
            "spreadsheet with the service-account email as Editor. "
            f"Path: {key_path or '(unset)'}"
        )
    with open(key_path, encoding="utf-8") as handle:
        key_data = json.load(handle)
    if isinstance(key_data, dict) and ("web" in key_data or "installed" in key_data):
        kind = "web" if "web" in key_data else "installed"
        raise ValueError(
            "PROGENITORS_SERVICE_ACCOUNT_JSON points at an OAuth client secret "
            f"({kind} client), not a service-account key. In Google Cloud, open "
            "the service account, choose Keys → Add key → JSON, and use that "
            f"file. Path: {key_path}"
        )
    if not isinstance(key_data, dict) or key_data.get("type") != "service_account":
        raise ValueError(
            "PROGENITORS_SERVICE_ACCOUNT_JSON is not a service-account key "
            '(expected a JSON object with "type": "service_account"). '
            f"Path: {key_path}"
        )
    creds = service_account.Credentials.from_service_account_info(key_data, scopes=SCOPES)
    return build('sheets', 'v4', credentials=creds).spreadsheets()


def _cell_to_text(value):
    """Match Sheets API formatted values: strings, blank cells as ''."""
    if value is None:
        return ""
    if isinstance(value, datetime):
        if (
            value.hour == 0
            and value.minute == 0
            and value.second == 0
            and value.microsecond == 0
        ):
            return value.strftime("%Y-%m-%d")
        return value.strftime("%Y-%m-%d %H:%M:%S")
    if isinstance(value, date):
        return value.strftime("%Y-%m-%d")
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, float):
        if math.isfinite(value) and value.is_integer():
            return str(int(value))
        return str(value)
    if isinstance(value, int):
        return str(value)
    return str(value)


def _row_to_text(row):
    cells = [_cell_to_text(value) for value in row]
    while cells and not cells[-1].strip():
        cells.pop()
    return cells


def _blank_sheet_table():
    """Zero-row table with the progenitor columns. Used for an empty tab."""
    return Table(names=list(params['cols']))


def _is_placeholder_header(header):
    """Google's default 'Column 1'… labels on a tab that has never been filled in."""
    return bool(header) and all(_PLACEHOLDER_COLUMN.fullmatch(cell.strip()) for cell in header)


def _decode_tab_name(raw):
    return raw.replace(r"\/", "/").replace(r"\"", '"')


def _public_get(url, timeout, label):
    """GET a public Sheets export, retrying the transient 400 from its redirect."""
    last_error = None
    for attempt in range(_PUBLIC_FETCH_ATTEMPTS):
        try:
            response = requests.get(url, timeout=timeout, headers=_HTTP_HEADERS)
        except requests.RequestException as exc:
            last_error = exc
            response = None
        else:
            if response.status_code not in _PUBLIC_RETRY_STATUS:
                response.raise_for_status()
                return response
            snippet = " ".join(response.text[:160].split())
            last_error = requests.HTTPError(
                f"{response.status_code} Client Error for url: {response.url} ({snippet})",
                response=response,
            )
        if attempt + 1 == _PUBLIC_FETCH_ATTEMPTS:
            break
        delay = min(30.0, 2.0 ** attempt)
        logger.warning(
            "sheet fetch %s failed (%s); sleeping %.0fs then retry %d/%d",
            label,
            last_error,
            delay,
            attempt + 1,
            _PUBLIC_FETCH_ATTEMPTS,
        )
        time.sleep(delay)
    raise last_error


def _public_tabs(spreadsheet_id):
    url = _HTMLVIEW_URL.format(spreadsheet_id=spreadsheet_id)
    response = _public_get(url, timeout=60, label="tab list")
    tabs = [
        (_decode_tab_name(match.group(1)), match.group(2))
        for match in _TAB_RE.finditer(response.text)
    ]
    if not tabs:
        raise RuntimeError(
            "Could not list spreadsheet tabs. Share the sheet so anyone with "
            "the link can view."
        )
    return tabs


def _table_from_sheet_rows(name, rows):
    cleaned = []
    for row in rows:
        cells = _row_to_text(row)
        if any(cell.strip() for cell in cells):
            cleaned.append(cells)
    if not cleaned or (_is_placeholder_header(cleaned[0]) and len(cleaned) == 1):
        table = _blank_sheet_table()
        table.meta['name'] = name
        return table

    header = cleaned[0]
    body = [cells for cells in cleaned[1:] if cells and cells[0].strip()]
    width = len(header)
    if not body:
        table = Table(names=header)
    else:
        rectangular = []
        for cells in body:
            if len(cells) < width:
                cells = cells + [""] * (width - len(cells))
            else:
                cells = cells[:width]
            rectangular.append(cells)
        table = Table(transpose(rectangular), names=header)
        remove_rows = [i for i, row in enumerate(table) if len(str(row['Name']).strip()) == 0]
        table.remove_rows(remove_rows)
    table.meta['name'] = name
    return table


def _quote_sheet_title(name):
    return "'" + str(name).replace("'", "''") + "'"


def _download_public_csv(spreadsheet_id):
    """Download every tab from the public CSV export. No Google credential."""
    alldata = {}
    for name, gid in _public_tabs(spreadsheet_id):
        url = _CSV_EXPORT_URL.format(spreadsheet_id=spreadsheet_id, gid=gid)
        response = _public_get(url, timeout=180, label=f"csv {name}")
        content_type = response.headers.get("Content-Type", "")
        if "csv" not in content_type and not response.content.startswith(b"Name"):
            raise RuntimeError(
                f"Tab {name!r} did not return a CSV file. Share the sheet so "
                "anyone with the link can view. "
                f"Content-Type: {content_type or '(missing)'}"
            )
        rows = list(csv.reader(io.StringIO(response.text)))
        alldata[name] = _table_from_sheet_rows(name, rows)
    logger.info(
        "spreadsheet %s: %d tab(s) from public csv export",
        spreadsheet_id,
        len(alldata),
    )
    return alldata


def _download_via_sheets_api(spreadsheet_id):
    """Read every tab with the service account. Used when the public export fails."""
    sheet = _sheets_api()
    metadata = _execute_sheets_read(
        lambda: sheet.get(spreadsheetId=spreadsheet_id).execute()
    )
    titles = [
        item.get("properties", {}).get("title")
        for item in metadata.get("sheets", [])
    ]
    titles = [title for title in titles if title]
    if not titles:
        raise RuntimeError(
            f"Sheets API returned no tabs for spreadsheet {spreadsheet_id}"
        )
    alldata = {}
    for name in titles:
        quoted = _quote_sheet_title(name)
        result = _execute_sheets_read(
            lambda quoted=quoted: sheet.values().get(
                spreadsheetId=spreadsheet_id,
                range=quoted,
                valueRenderOption="FORMATTED_VALUE",
            ).execute()
        )
        alldata[name] = _table_from_sheet_rows(name, result.get("values") or [])
    logger.info(
        "spreadsheet %s: %d tab(s) from Sheets API",
        spreadsheet_id,
        len(alldata),
    )
    return alldata


def download_progenitor_data(spreadsheetId):
    """Download every tab. Public CSV first; Sheets API if that export fails."""
    try:
        return _download_public_csv(spreadsheetId)
    except (requests.RequestException, RuntimeError) as exc:
        key_path = _service_account_path()
        if not key_path or not os.path.isfile(key_path):
            raise
        logger.warning(
            "public sheet download failed (%s); reading with the Sheets API",
            exc,
        )
        return _download_via_sheets_api(spreadsheetId)


def convert_table_to_lists(table, mask=None):
    output = [list(params['cols'])]
    for i, row in enumerate(table):
        if mask is not None and mask[i]:
            continue
        add_row = []
        for k in output[0]:
            if k in row.colnames:
                add_row.append('\'' + str(row[k]))
            elif k.lower() in row.colnames:
                add_row.append('\'' + str(row[k.lower()]))
            else:
                add_row.append('')
        output.append(add_row)
    return output


def upload_progenitor_data(spreadsheetId, all_tables, mask=False):
    """
    Upload table(s) to the spreadsheet.

    Pass only the tab(s) you changed when possible: each tab triggers several
    API writes; uploading the full workbook every iteration exceeds the default
    60 writes/minute/user quota.
    """
    sheet = _sheets_api()
    response = _execute_sheets_read(
        lambda: sheet.get(spreadsheetId=spreadsheetId).execute()
    )
    if not response or 'sheets' not in response:
        return
    for key in all_tables.keys():
        mask_vals = all_tables[key].meta.get('mask') if mask else None
        table_data = convert_table_to_lists(all_tables[key], mask=mask_vals)
        sheetid_list = [s['properties']['sheetId'] for s in response['sheets']
                       if s['properties']['title'] == key]
        if len(sheetid_list) == 0:
            body = {'requests': [{'addSheet': {'properties': {'title': key}}}]}
            _execute_sheets_write(
                lambda b=body: sheet.batchUpdate(
                    spreadsheetId=spreadsheetId, body=b
                ).execute()
            )
            response = _execute_sheets_read(
                lambda: sheet.get(spreadsheetId=spreadsheetId).execute()
            )
            sheetid = [s['properties']['sheetId'] for s in response['sheets']
                       if s['properties']['title'] == key][0]
        else:
            sheetid = sheetid_list[0]
        # One batchUpdate instead of two (fewer write quota units per tab).
        prep_body = {
            'requests': [
                {
                    'updateDimensionProperties': {
                        'range': {
                            'sheetId': sheetid,
                            'dimension': 'ROWS',
                            'startIndex': 0,
                            'endIndex': 9999,
                        },
                        'properties': {'hiddenByUser': False},
                        'fields': 'hiddenByUser',
                    }
                },
                {
                    'updateCells': {
                        'range': {'sheetId': sheetid},
                        'fields': 'userEnteredValue',
                    }
                },
            ]
        }
        _execute_sheets_write(
            lambda b=prep_body: sheet.batchUpdate(
                spreadsheetId=spreadsheetId, body=b
            ).execute()
        )
        values_body = {'majorDimension': 'ROWS', 'values': table_data}
        _execute_sheets_write(
            lambda vb=values_body: sheet.values().update(
                spreadsheetId=spreadsheetId,
                range=key,
                valueInputOption='USER_ENTERED',
                body=vb,
            ).execute()
        )


def load_metadata_from_file(all_data, directory):
    loaded = []
    errors = []
    items = []
    for key in all_data.keys():
        savekey = _metadata_savekey(key)
        if _metadata_any_candidate_exists(directory, savekey):
            items.append((key, savekey, directory))

    if not items:
        logger.info(
            "metadata load: no %s / backup / legacy in %s (starting fresh meta)",
            METADATA_FILE_SUFFIX,
            directory,
        )
        return all_data

    if len(items) == 1:
        results = [
            _load_metadata_with_fallbacks(items[0][0], items[0][2], items[0][1])
        ]
    else:
        max_workers = min(16, len(items))
        with ThreadPoolExecutor(max_workers=max_workers) as ex:
            results = list(
                ex.map(
                    lambda t: _load_metadata_with_fallbacks(t[0], t[2], t[1]),
                    items,
                )
            )

    for (key, savekey, _directory), (_k, meta, err_list) in zip(items, results):
        if meta is not None:
            all_data[key].meta = meta
            loaded.append(savekey)
        else:
            for path, err in err_list or []:
                errors.append((path, err))

    if loaded:
        logger.info(
            "metadata load: %d sheet(s) from %s — %s",
            len(loaded),
            directory,
            ", ".join(f"{sk}.pkl.zst" for sk in loaded),
        )
    for path, err in errors:
        logger.warning("metadata load failed %s: %s", path, err)
    return all_data


def imaging_dir(directory):
    return os.path.join(directory, IMAGING_SUBDIR)


def imaging_path(directory, name):
    safe = re.sub(r"[^\w.\-]+", "_", str(name).strip()) or "unknown"
    return os.path.join(imaging_dir(directory), safe + METADATA_FILE_SUFFIX)


def meta_has_fat_imaging(meta):
    """True when any object still embeds HST/JWST/Euclid product tables."""
    if not isinstance(meta, dict):
        return False
    for name, block in meta.items():
        if name in _SHEET_META_KEEP or not isinstance(block, dict):
            continue
        for mission in _IMAGING_MISSIONS:
            mission_block = block.get(mission)
            if isinstance(mission_block, dict) and mission_block.get("data") is not None:
                return True
    return False


# Marker for column-oriented tables stored instead of Astropy Table pickles.
_SLIM_TABLE_FMT = "cols"
# Legacy NED blobs that are never read by the pipeline (drop on save).
_NED_DROP_KEYS = frozenset({"redshift_data"})


def _is_astropy_table(value):
    return isinstance(value, Table) or type(value).__name__ == "Table"


def _is_slim_table(value):
    return isinstance(value, dict) and value.get("_fmt") == _SLIM_TABLE_FMT


def _cell_to_plain(value):
    """Convert numpy/astropy scalars to plain Python for fast pickle."""
    if value is None:
        return None
    if isinstance(value, (bytes, bytearray)):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, np.generic):
        if isinstance(value, np.floating):
            f = float(value)
            return None if math.isnan(f) else f
        if isinstance(value, np.integer):
            return int(value)
        if isinstance(value, np.bool_):
            return bool(value)
        return value.item()
    if isinstance(value, float) and math.isnan(value):
        return None
    return value


def table_to_slim_columns(table):
    """Encode an Astropy Table as plain column lists (fast to pickle/unpickle)."""
    if table is None:
        return None
    if _is_slim_table(table):
        return table
    if not _is_astropy_table(table):
        raise TypeError(f"expected Astropy Table, got {type(table)!r}")
    columns = {}
    for colname in table.colnames:
        col = table[colname]
        mask = getattr(col, "mask", None)
        if mask is not None:
            mask_arr = np.asarray(mask)
            columns[colname] = [
                None if (mask_arr[i] if i < len(mask_arr) else False)
                else _cell_to_plain(col[i])
                for i in range(len(col))
            ]
        else:
            columns[colname] = [_cell_to_plain(v) for v in col]
    return {"_fmt": _SLIM_TABLE_FMT, "columns": columns}


def _infer_masked_column(name, values):
    """Build a Column/MaskedColumn from slim plain-Python values (None = masked)."""
    from astropy.table import Column, MaskedColumn

    n = len(values)
    if n == 0:
        return Column([], name=name)

    present = [v for v in values if v is not None]
    if not present:
        # All masked; default to float so numeric comparisons keep working.
        return MaskedColumn(np.zeros(n, dtype=float), mask=np.ones(n, dtype=bool), name=name)

    sample = present[0]
    mask = np.array([v is None for v in values], dtype=bool)

    if isinstance(sample, bool) and all(isinstance(v, bool) for v in present):
        data = np.array([False if v is None else bool(v) for v in values], dtype=bool)
        return MaskedColumn(data, mask=mask, name=name) if mask.any() else Column(data, name=name)

    if isinstance(sample, (int, np.integer)) and all(
        isinstance(v, (int, np.integer)) and not isinstance(v, bool) for v in present
    ):
        data = np.array([0 if v is None else int(v) for v in values], dtype=int)
        return MaskedColumn(data, mask=mask, name=name) if mask.any() else Column(data, name=name)

    if isinstance(sample, (float, int, np.floating, np.integer)) and all(
        isinstance(v, (float, int, np.floating, np.integer)) and not isinstance(v, bool)
        for v in present
    ):
        data = np.array([np.nan if v is None else float(v) for v in values], dtype=float)
        return MaskedColumn(data, mask=mask, name=name) if mask.any() else Column(data, name=name)

    # Strings / mixed → unicode column; masked slots become empty string.
    data = np.array(["" if v is None else str(v) for v in values], dtype=object)
    if mask.any():
        return MaskedColumn(data, mask=mask, name=name)
    return Column(data, name=name)


def slim_columns_to_table(value):
    """Rebuild an Astropy Table from ``table_to_slim_columns`` output."""
    if value is None:
        return None
    if _is_astropy_table(value):
        return value
    if not _is_slim_table(value):
        raise TypeError(f"expected slim table dict, got {type(value)!r}")
    columns = value.get("columns") or {}
    if not columns:
        return Table()
    return Table([_infer_masked_column(name, values) for name, values in columns.items()])


def ensure_astropy_table(value):
    """Return an Astropy Table from a live Table or slim column dict."""
    if value is None:
        return None
    if _is_astropy_table(value):
        return value
    if _is_slim_table(value):
        return slim_columns_to_table(value)
    return value


def meta_has_fat_object_tables(meta):
    """True when object meta still embeds Astropy Tables (slow to unpickle)."""
    if not isinstance(meta, dict):
        return False
    for name, block in meta.items():
        if name in _SHEET_META_KEEP or not isinstance(block, dict):
            continue
        distance = block.get("distance")
        if isinstance(distance, dict) and _is_astropy_table(distance.get("table")):
            return True
        ned = block.get("ned")
        if isinstance(ned, dict):
            if any(k in ned for k in _NED_DROP_KEYS):
                return True
            if any(_is_astropy_table(v) for v in ned.values()):
                return True
        osc = block.get("osc")
        if isinstance(osc, dict) and _is_astropy_table(osc.get("photometry")):
            return True
    return False


def meta_needs_slim_rewrite(meta):
    """True when save should rewrite cache to the fast on-disk shape."""
    return meta_has_fat_imaging(meta) or meta_has_fat_object_tables(meta)


def slim_object_tables_in_meta(meta):
    """
    Replace per-object Astropy Tables with column dicts; drop unused NED blobs.

    Mutates ``meta`` in place. Returns the number of object blocks changed.
    """
    if not isinstance(meta, dict):
        return 0
    n_changed = 0
    for name, block in meta.items():
        if name in _SHEET_META_KEEP or not isinstance(block, dict):
            continue
        changed = False
        distance = block.get("distance")
        if isinstance(distance, dict) and _is_astropy_table(distance.get("table")):
            distance["table"] = table_to_slim_columns(distance["table"])
            changed = True
        ned = block.get("ned")
        if isinstance(ned, dict):
            for drop_key in _NED_DROP_KEYS:
                if drop_key in ned:
                    ned.pop(drop_key, None)
                    changed = True
            for key, val in list(ned.items()):
                if _is_astropy_table(val):
                    ned[key] = table_to_slim_columns(val)
                    changed = True
        osc = block.get("osc")
        if isinstance(osc, dict) and _is_astropy_table(osc.get("photometry")):
            osc["photometry"] = table_to_slim_columns(osc["photometry"])
            changed = True
        if changed:
            n_changed += 1
    return n_changed


def _discovery_mjd_map(meta, table=None):
    """Map object name -> discovery MJD from the live table and/or ``all_sndata``.

    Mid-loop checkpoint saves run after new TNS ingest rows are appended to the
    live table, but before ``meta['all_sndata']`` is refreshed. Prefer ``table``
    so newly ingested objects get real pre/post-explosion scalars on detach.
    """
    from astropy.time import Time

    out = {}

    def _ingest(snd):
        if snd is None or "Name" not in getattr(snd, "colnames", ()):
            return
        if "Discovery Date" not in snd.colnames:
            return
        for row in snd:
            name = str(row["Name"]).strip()
            if not name or name in out:
                continue
            try:
                out[name] = float(Time(row["Discovery Date"]).mjd)
            except (ValueError, TypeError):
                continue

    _ingest(table)
    _ingest(meta.get("all_sndata") if isinstance(meta, dict) else None)
    return out


def _one_row_per_exposure(data, start):
    """Mask keeping one row per instrument, filter, and start time.

    HST lists every raw frame of a product, and each row carries the exposure
    time of the whole product, so summing rows counts it once per frame.
    """
    keep = np.zeros(len(data), dtype=bool)
    seen = set()
    for i, mjd in enumerate(start):
        if not np.isfinite(mjd):
            continue
        # 1e-4 d is about 9 s; archive copies of one product differ by ~1e-8 d.
        key = (str(data["instrument_name"][i]), str(data["filter"][i]), round(mjd, 4))
        if key not in seen:
            seen.add(key)
            keep[i] = True
    return keep


def mission_pre_post_seconds(data, discovery_mjd):
    if data is None or discovery_mjd is None:
        return None
    if "start_time" not in getattr(data, "colnames", ()):
        return 0.0, 0.0
    start = np.asarray(data["start_time"], dtype=float)
    exptime = np.asarray(data["exptime"], dtype=float)
    ok = np.isfinite(start) & np.isfinite(exptime) & (exptime > 0)
    ok &= _one_row_per_exposure(data, start)
    if not np.any(ok):
        return 0.0, 0.0
    pre = float(np.sum(exptime[ok & (start < discovery_mjd)]))
    post = float(np.sum(exptime[ok & (start > discovery_mjd)]))
    return pre, post


def detach_imaging_from_meta(meta, directory, table=None):
    """Move product tables into imaging/ and keep exposure scalars in sheet meta.

    ``table`` should be the live sheet table when available so discovery dates
    for newly ingested rows are visible even if ``meta['all_sndata']`` is stale.
    """
    disc = _discovery_mjd_map(meta, table=table)
    n_detach = 0
    for name, block in list(meta.items()):
        if name in _SHEET_META_KEEP or not isinstance(block, dict):
            continue
        # A discovery date has since appeared: bring the frames back to total them.
        if disc.get(str(name).strip()) is not None and any(
            isinstance(block.get(mission), dict) and block[mission].get("in_sidecar")
            for mission in _IMAGING_MISSIONS
        ):
            load_object_imaging(meta, name, directory)
        imaging = {}
        changed = False
        for mission in _IMAGING_MISSIONS:
            mission_block = block.get(mission)
            if not isinstance(mission_block, dict):
                continue
            data = mission_block.get("data")
            if data is None:
                continue
            imaging[mission] = {"data": data}
            pre_post = mission_pre_post_seconds(data, disc.get(str(name).strip()))
            slim = {key: val for key, val in mission_block.items() if key != "data"}
            # Only cache scalars when discovery MJD is known. Writing 0.0 for a
            # missing discovery permanently masks real pre-explosion product tables.
            if pre_post is not None:
                slim["preexplosion_seconds"] = pre_post[0]
                slim["postexplosion_seconds"] = pre_post[1]
                slim.pop("in_sidecar", None)
            else:
                slim.pop("preexplosion_seconds", None)
                slim.pop("postexplosion_seconds", None)
                # An empty entry reads as never fetched and is queried every run.
                slim["in_sidecar"] = True
            block[mission] = slim
            changed = True
        if not changed:
            continue
        path = imaging_path(directory, name)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        # Checkpoint saves detach one mission at a time. Keep earlier missions
        # already written to the sidecar instead of replacing the file.
        if os.path.isfile(path):
            try:
                with open(path, "rb") as handle:
                    existing = _decompress_metadata_blob(handle.read())
                if isinstance(existing, dict):
                    merged = dict(existing)
                    merged.update(imaging)
                    imaging = merged
            except Exception as exc:
                logger.warning(
                    "imaging sidecar merge failed for %s (%s): %s", name, path, exc
                )
        _atomic_metadata_zstd_dump(imaging, path)
        n_detach += 1
    return n_detach


def load_object_imaging(meta, name, directory):
    """Merge sidelined product tables into ``meta[name]`` for alert summaries."""
    if not isinstance(meta, dict) or not name:
        return False
    block = meta.get(name)
    if not isinstance(block, dict):
        return False
    already = any(
        isinstance(block.get(mission), dict) and block[mission].get("data") is not None
        for mission in _IMAGING_MISSIONS
    )
    if already:
        return True
    path = imaging_path(directory, name)
    if not os.path.isfile(path):
        return False
    try:
        with open(path, "rb") as handle:
            imaging = _decompress_metadata_blob(handle.read())
    except Exception as exc:
        logger.warning("imaging load failed for %s (%s): %s", name, path, exc)
        return False
    if not isinstance(imaging, dict):
        return False
    for mission, mission_block in imaging.items():
        if not isinstance(mission_block, dict) or mission_block.get("data") is None:
            continue
        dest = block.setdefault(mission, {})
        if not isinstance(dest, dict):
            dest = {}
            block[mission] = dest
        dest["data"] = mission_block["data"]
    return True


def save_metadata_to_file(all_data, directory, make_backup=False):
    os.makedirs(directory, exist_ok=True)
    if make_backup:
        os.makedirs(os.path.join(directory, "backup"), exist_ok=True)
    os.makedirs(imaging_dir(directory), exist_ok=True)

    rows = []
    for key in all_data.keys():
        savekey = _metadata_savekey(key)
        fulloutname = os.path.join(directory, savekey + METADATA_FILE_SUFFIX)
        backupname = os.path.join(directory, "backup", savekey + METADATA_BACKUP_SUFFIX)
        legacy_main = os.path.join(directory, savekey + LEGACY_METADATA_SUFFIX)
        legacy_backup = os.path.join(directory, "backup", savekey + LEGACY_BACKUP_SUFFIX)
        rows.append((key, fulloutname, backupname, legacy_main, legacy_backup))

    def _save_row(row):
        key, fulloutname, backupname, legacy_main, legacy_backup = row
        n_detach = detach_imaging_from_meta(
            all_data[key].meta, directory, table=all_data[key]
        )
        if n_detach:
            logger.info(
                "metadata %s: detached imaging for %d object(s) into %s/",
                key, n_detach, IMAGING_SUBDIR,
            )
        n_slim = slim_object_tables_in_meta(all_data[key].meta)
        if n_slim:
            logger.info(
                "metadata %s: slimmed fat object tables for %d object(s)",
                key,
                n_slim,
            )
        _atomic_metadata_zstd_dump(all_data[key].meta, fulloutname)
        if make_backup:
            _atomic_metadata_zstd_dump(all_data[key].meta, backupname)
        for leg in (legacy_main, legacy_backup):
            if os.path.isfile(leg):
                try:
                    os.remove(leg)
                except OSError:
                    logger.debug("metadata: could not remove legacy file %s", leg)
        return fulloutname

    if len(rows) <= 1:
        paths = [_save_row(r) for r in rows]
    else:
        max_workers = min(16, len(rows))
        with ThreadPoolExecutor(max_workers=max_workers) as ex:
            paths = list(ex.map(_save_row, rows))

    if paths:
        logger.info(
            "metadata save: %d compressed cache file(s)%s — %s",
            len(paths),
            " +backup" if make_backup else "",
            "; ".join(os.path.basename(p) for p in paths),
        )
