#!/usr/bin/env python
"""End-to-end demo: unclassified dummy near NGC 300 later classifies and alerts.

1. Inject an unclassified nearby AT into the TNS catalog and run the cron path.
2. Re-run with TNS type SN II so the object newly enters the alert ledger.
3. Remove the dummy from metadata, imaging, the alert ledger, and the sheet.
"""
from __future__ import annotations

import copy
import json
import logging
import os
import sys
from datetime import datetime, timezone

from astropy.coordinates import SkyCoord
from astropy.table import Table, vstack
import astropy.units as u
import numpy as np

# Ensure package imports work when run as a script.
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from progenitors.env_config import validate_env
from progenitors.pipeline import main as pipeline_main
from progenitors.pipeline_logging import setup_pipeline_logging
from progenitors.settings.pipeline import DEFAULT_METADATA
from progenitors import util
from progenitors.sheets import sheetproc

logger = logging.getLogger("progenitors.test_dummy_alert")

# Keep <= 9 chars to fit the TNS public catalog ``name`` column (dtype <U9).
DUMMY_NAME = "2026tn300"
# NGC 300, offset 30 arcsec east.
_NGC300 = SkyCoord("00h54m53.48s", "-37d41m03.8s")
_DUMMY_COORD = _NGC300.directional_offset_by(90.0 * u.deg, 30.0 * u.arcsec)
DUMMY_RA_DEG = float(_DUMMY_COORD.ra.deg)
DUMMY_DEC_DEG = float(_DUMMY_COORD.dec.deg)
DUMMY_Z = 0.0005  # NGC 300 distance scale
DUMMY_DISC = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S")

_ALERTS = []
_TNS_STATE = {"type": ""}  # blank = unclassified


def _metadata_dir():
    return util.params.get("metadata") or os.environ.get("PROGENITORS_METADATA_DIR")


def _dummy_tns_row(objtype: str) -> dict:
    return {
        "objid": 999999300,
        "name_prefix": "AT" if not objtype else "SN",
        "name": DUMMY_NAME,
        "ra": DUMMY_RA_DEG,
        "declination": DUMMY_DEC_DEG,
        "redshift": DUMMY_Z,
        "typeid": np.nan,
        "type": objtype or "",
        "reporting_groupid": np.nan,
        "reporting_group": "TEST",
        "source_groupid": np.nan,
        "source_group": "TEST",
        "discoverydate": DUMMY_DISC,
        "discoverymag": np.nan,
        "discmagfilter": np.nan,
        "filter": "",
        "reporters": "TEST",
        "time_received": DUMMY_DISC[:19],
        "internal_names": DUMMY_NAME,
        "Discovery_ADS_bibcode": "",
        "Class_ADS_bibcodes": "",
        "creationdate": DUMMY_DISC[:19],
        "lastmodified": DUMMY_DISC[:19],
    }


def _cell_for_column(col, value):
    """Coerce a Python value into something Astropy can insert into ``col``."""
    dtype = getattr(col, "dtype", None)
    kind = getattr(dtype, "kind", None)
    if value is None:
        if kind in ("U", "S", "O"):
            return ""
        if kind in ("i", "u"):
            return 0
        if kind == "f":
            return np.nan
        if kind == "b":
            return False
        return 0
    if kind in ("U", "S"):
        return str(value)
    if kind in ("i", "u"):
        try:
            return int(value)
        except (TypeError, ValueError):
            return 0
    if kind == "f":
        try:
            return float(value)
        except (TypeError, ValueError):
            return np.nan
    return value


def _inject_dummy_into_tns(table: Table, objtype: str) -> Table:
    """Insert or update the dummy row using dtypes from the live TNS table."""
    row = _dummy_tns_row(objtype)
    names = [str(n).strip() for n in table["name"]]
    if DUMMY_NAME in names:
        i = names.index(DUMMY_NAME)
        for key, value in row.items():
            if key not in table.colnames:
                continue
            table[key][i] = _cell_for_column(table[key], value)
        return table

    if len(table) == 0:
        raise RuntimeError("TNS table is empty; cannot inject dummy")
    new = table[:1].copy()
    for key in new.colnames:
        new[key][0] = _cell_for_column(new[key], row.get(key))
    return vstack([table, new], metadata_conflicts="silent")


def _patch_tns_fetch(monkey_state):
    original = util.fetch_tns_public_objects_table

    def _fetch(*args, **kwargs):
        table = original(*args, **kwargs)
        return _inject_dummy_into_tns(table, monkey_state["type"])

    util.fetch_tns_public_objects_table = _fetch
    return original


def _manual_add_dummy(sndata, tns_table, objtype: str):
    """Insert the dummy onto Other with the requested classification (blank or typed)."""
    existing = util._existing_sheet_names(sndata)
    if DUMMY_NAME in existing:
        return sndata
    names = [str(n).strip() for n in tns_table["name"]]
    if DUMMY_NAME not in names:
        raise RuntimeError(f"{DUMMY_NAME} missing from patched TNS table")
    i = names.index(DUMMY_NAME)
    row = tns_table[i]
    available_keys = list(sndata.keys())
    add_key = "Other" if "Other" in available_keys else available_keys[0]
    # Unclassified stays on Other; classified types still start on Other and
    # reclassification moves them after apply_tns_public_catalog.
    if objtype and not util._tns_type_blank(objtype):
        add_key = util._sheet_key_for_classification(objtype, available_keys)
    coord = SkyCoord(float(row["ra"]), float(row["declination"]), unit="deg")
    ra, dec = coord.to_string(style="hmsdms", sep=":", precision=3).split()
    date_str = util._tns_discovery_date_str(row["discoverydate"])
    redshift = util._format_redshift(float(row["redshift"]))
    specclass = ""
    if objtype and not util._tns_type_blank(objtype):
        specclass = util.normalize_spectral_classification(objtype) or ""
    new_row = []
    for tab_key in sndata[add_key].colnames:
        if tab_key == "Name":
            new_row.append(DUMMY_NAME)
        elif tab_key == "RA":
            new_row.append(ra)
        elif tab_key == "Dec":
            new_row.append(dec)
        elif tab_key == "Redshift":
            new_row.append(redshift)
        elif tab_key == "Discovery Date":
            new_row.append(date_str)
        elif tab_key == "Classification":
            new_row.append(specclass)
        else:
            new_row.append("")
    sndata[add_key].add_row(new_row)
    logger.info(
        "manual ingest: added %s to %r with Classification=%r",
        DUMMY_NAME, add_key, specclass,
    )
    return sndata


def _patch_ingest_allow_dummy_unclassified():
    """Run normal SN ingest, then force-add only the dummy if still missing."""
    original = util.add_yse_targets

    def _add(sndata, yse_sql_query="160", tns_table=None):
        if tns_table is None:
            tns_table = util.fetch_tns_public_objects_table()
        sndata = original(sndata, yse_sql_query=yse_sql_query, tns_table=tns_table)
        return _manual_add_dummy(sndata, tns_table, _TNS_STATE["type"])

    util.add_yse_targets = _add
    return original


def _patch_alert_capture():
    original = util.post_alert

    def _post(row):
        ok = original(row)
        _ALERTS.append({"name": str(row["Name"]), "class": str(row["Classification"]), "ok": ok})
        logger.info("ALERT CAPTURE name=%s class=%s ok=%s", row["Name"], row["Classification"], ok)
        return ok

    util.post_alert = _post
    return original


def _run_cron_pipeline():
    metadata = list(DEFAULT_METADATA)
    if "tns" not in metadata:
        metadata.append("tns")
    pipeline_main(
        redo=False,
        download_yse=True,
        update_classification=True,
        alert=True,
        always_update=False,
        trim_metadata=True,
        redo_obj=None,
        metadata=metadata,
        profile=True,
    )


def _find_dummy(sndata):
    hits = []
    for key, table in sndata.items():
        if "Name" not in table.colnames:
            continue
        for i, name in enumerate(table["Name"]):
            if str(name).strip() != DUMMY_NAME:
                continue
            mask = table.meta.get("mask")
            masked = bool(mask[i]) if mask is not None and i < len(mask) else None
            hits.append(
                {
                    "sheet": key,
                    "class": str(table["Classification"][i]) if "Classification" in table.colnames else "",
                    "z": str(table["Redshift"][i]) if "Redshift" in table.colnames else "",
                    "masked": masked,
                    "hst_pre": str(table["HST (pre-explosion)"][i])
                    if "HST (pre-explosion)" in table.colnames
                    else "",
                }
            )
    return hits


def _load_all_metadata():
    directory = _metadata_dir()
    # Rebuild keys from existing cache files via sheet download titles.
    sndata = sheetproc.download_progenitor_data(util.params["SHEET"])
    sndata = sheetproc.load_metadata_from_file(sndata, directory)
    for key in list(sndata.keys()):
        if "all_sndata" in sndata[key].meta:
            meta = copy.copy(sndata[key].meta)
            all_sn = Table(sndata[key].meta["all_sndata"], meta={})
            sndata[key] = all_sn
            sndata[key].meta = meta
    return sndata


def _remove_dummy_from_table(table: Table) -> Table:
    if "Name" not in table.colnames or len(table) == 0:
        return table
    keep = [str(n).strip() != DUMMY_NAME for n in table["Name"]]
    if all(keep):
        return table
    meta = table.meta
    out = table[keep]
    out.meta = {k: v for k, v in meta.items() if k != DUMMY_NAME}
    if DUMMY_NAME in meta:
        # already dropped above
        pass
    # Drop object meta bucket if present.
    out.meta.pop(DUMMY_NAME, None)
    return out


def cleanup():
    directory = _metadata_dir()
    logger.info("Cleaning dummy %s from metadata, ledger, imaging, and sheet", DUMMY_NAME)

    sndata = _load_all_metadata()
    cleaned = {}
    for key, table in sndata.items():
        cleaned[key] = _remove_dummy_from_table(table)
        # Recompute mask after removal.
        cleaned[key].meta["mask"] = util.get_classification_mask(cleaned[key])
        copy_table = copy.copy(cleaned[key])
        copy_table.meta = None
        cleaned[key].meta["all_sndata"] = copy_table

    sheetproc.upload_progenitor_data(util.params["SHEET"], cleaned, mask=True)
    sheetproc.save_metadata_to_file(cleaned, directory, make_backup=False)

    imaging = os.path.join(directory, "imaging", f"{DUMMY_NAME}.pkl.zst")
    if os.path.isfile(imaging):
        os.remove(imaging)
        logger.info("Removed imaging sidecar %s", imaging)

    known = util.load_alert_ledger(directory)
    if known is not None and DUMMY_NAME in known:
        known.discard(DUMMY_NAME)
        util.save_alert_ledger(directory, known)
        logger.info("Removed %s from alert ledger", DUMMY_NAME)

    # Drop dummy from local TNS cache if present.
    cache_path = os.path.join(directory, "tns_public_objects.pkl.zst")
    if os.path.isfile(cache_path):
        try:
            from progenitors.sheets.sheetproc import (
                _atomic_metadata_zstd_dump,
                _decompress_metadata_blob,
            )

            with open(cache_path, "rb") as handle:
                cached = _decompress_metadata_blob(handle.read())
            if isinstance(cached, Table) and "name" in cached.colnames:
                keep = [str(n).strip() != DUMMY_NAME for n in cached["name"]]
                if not all(keep):
                    cached = cached[keep]
                    _atomic_metadata_zstd_dump(cached, cache_path)
                    logger.info("Removed %s from TNS cache (%d rows left)", DUMMY_NAME, len(cached))
        except Exception as exc:
            logger.warning("TNS cache cleanup failed: %s", exc)

    # Verify absence.
    sndata = _load_all_metadata()
    left = _find_dummy(sndata)
    if left:
        raise RuntimeError(f"cleanup failed; still present: {left}")
    logger.info("Cleanup verified: %s gone from all sheet caches", DUMMY_NAME)


def main():
    setup_pipeline_logging(level="INFO")
    validate_env(["sheets", "yse", "sheets_write", "email", "tns", "ads"])

    ra_hms, dec_dms = _DUMMY_COORD.to_string("hmsdms", sep=":", precision=3).split()
    logger.info(
        "Dummy %s at %s %s (%.6f, %.6f), disc=%s, z=%s",
        DUMMY_NAME, ra_hms, dec_dms, DUMMY_RA_DEG, DUMMY_DEC_DEG, DUMMY_DISC, DUMMY_Z,
    )

    orig_fetch = _patch_tns_fetch(_TNS_STATE)
    orig_ingest = _patch_ingest_allow_dummy_unclassified()
    orig_alert = _patch_alert_capture()
    try:
        # --- Run 1: unclassified ---
        _TNS_STATE["type"] = ""
        _ALERTS.clear()
        logger.info("=== RUN 1: unclassified ingest ===")
        _run_cron_pipeline()
        after1 = _find_dummy(_load_all_metadata())
        logger.info("After run 1: %s", after1)
        if not after1:
            raise RuntimeError("dummy was not ingested on run 1")
        if any(h["class"].strip() for h in after1):
            raise RuntimeError(f"run 1 expected blank classification, got {after1}")
        if _ALERTS:
            raise RuntimeError(f"run 1 should not alert, got {_ALERTS}")

        # --- Run 2: classify as SN II ---
        _TNS_STATE["type"] = "SN II"
        _ALERTS.clear()
        logger.info("=== RUN 2: classify as SN II ===")
        _run_cron_pipeline()
        after2 = _find_dummy(_load_all_metadata())
        logger.info("After run 2: %s", after2)
        if not after2:
            raise RuntimeError("dummy missing after run 2")
        if not any("SN II" in h["class"] for h in after2):
            raise RuntimeError(f"run 2 expected SN II classification, got {after2}")

        ledger = util.load_alert_ledger(_metadata_dir()) or set()
        logger.info("Alerts captured: %s", _ALERTS)
        logger.info("Dummy in ledger: %s", DUMMY_NAME in ledger)

        if not _ALERTS:
            # Still clean up, but fail the demo assertion.
            raise RuntimeError(
                "run 2 did not send an alert; check pre-explosion imaging / distance cut. "
                f"state={after2}"
            )
        if DUMMY_NAME not in ledger:
            raise RuntimeError("alert fired but dummy not written to ledger")
        logger.info("SUCCESS: previously known unclassified object alerted on classification")
    except Exception:
        logger.exception("Dummy alert demo failed")
        raise
    finally:
        util.fetch_tns_public_objects_table = orig_fetch
        util.add_yse_targets = orig_ingest
        util.post_alert = orig_alert
        try:
            cleanup()
        except Exception:
            logger.exception("Cleanup failed")
            raise


if __name__ == "__main__":
    main()
