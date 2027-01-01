#!/usr/bin/env python
"""Re-fetch imaging coverage and missing hosts for objects already in the cache.

A normal run never revisits an object that has metadata, so a change to the
coverage rules or a past archive outage needs this.

  fetch    query the archives; write one file per object under --work (resumable)
  compare  apply the results in memory and report what the cut would change
  apply    write the results to the metadata cache

Nothing outside --work is touched by ``fetch`` or ``compare``.
"""
import argparse
import json
import logging
import os
import pickle
import sys
import threading
import time
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed

import astropy.units as u
from astropy.table import Table
from astropy.time import Time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from progenitors import util  # noqa: E402
from progenitors.settings.pipeline import ALERT_RECLASSIFICATION_SHEET_KEYS  # noqa: E402
from progenitors.sheets import sheetproc  # noqa: E402
from mast_footprints import Footprints  # noqa: E402
from mast_products import Products  # noqa: E402

log = logging.getLogger("refresh")
# MAST matches the cone against footprints, so a small cone returns every
# observation that covers the target without the thousands that are only near.
RADIUS = 2 * u.arcsec
EUCLID_START = Time("2023-07-01").mjd
ROMAN_START = Time("2026-08-01").mjd
MISSIONS = ("hst", "jwst", "roman", "euclid")

_local = threading.local()
_euclid_lock = threading.Lock()
_mast = util.Observations
_footprints = None  # local footprints from mast_footprints.py, when given
_products = None  # file lists for the current batch, with local footprints only
BATCH = 250


class SharedQuery:
    """Let the HST and JWST passes for one object share a single cone search."""

    @staticmethod
    def query_region(coord, radius=None):
        key = (coord.ra.deg, coord.dec.deg)
        if getattr(_local, "key", None) != key:
            search = _footprints or _mast
            _local.key, _local.table = None, search.query_region(coord, radius=radius)
            _local.key = key
        return _local.table.copy()

    @staticmethod
    def get_product_list(observations):
        obsids = [str(obsid) for obsid in observations["obsid"]]
        if _products is None or _products.unresolved.intersection(obsids):
            return _mast.get_product_list(obsids)
        return _products.get_product_list(obsids)


def load_tables():
    """Full per-tab tables from the cache, as the pipeline sees them."""
    sndata = sheetproc.download_progenitor_data(util.params["SHEET"])
    sndata = sheetproc.load_metadata_from_file(sndata, util.params["metadata"])
    out = {}
    for key, table in sndata.items():
        full = Table(table.meta["all_sndata"], meta={})
        full.meta = table.meta
        out[key] = full
    return out


def seconds(block, mission):
    data = block.get(mission) or {}
    return (data.get("preexplosion_seconds") or 0.0, data.get("postexplosion_seconds") or 0.0)


def fetch_one(row, table, block, path):
    name, coord = str(row["Name"]), util.get_coord(row)
    result = {}
    if coord:
        result["hst"] = {"data": util.get_productlist(coord, RADIUS)}
        result["jwst"] = {"data": util.get_productlist(
            coord, RADIUS, obstype="JWST",
            insts=["MIRI", "NIRCAM", "NIRISS"])}
        mjd = util._discovery_mjd(row) or 0.0
        if mjd >= ROMAN_START or any(seconds(block, "roman")):
            result["roman"] = util.get_roman_data(row)
        if mjd >= EUCLID_START and not any(seconds(block, "euclid")):
            with _euclid_lock:
                result["euclid"] = util.get_euclid_data(row)
        for mission, value in result.items():
            if "error" in value:
                raise RuntimeError(f"{mission}: {value['error']}")
    ned = block.get("ned") or {}
    if ned.get("error") in ("not found", "no candidates"):
        host = util.check_glade(row, table=table)
        if host.get("name") is not None:
            view = Table(rows=[(row["Name"], "")], names=("Name", "Host"))
            view.meta = {row["Name"]: {"ned": host}}
            distance = util.get_host_distance(view[0], table=view)
            if distance.get("error"):
                raise RuntimeError(f"distance: {distance['error']}")
            result["ned"], result["distance"] = host, distance
    with open(path + ".tmp", "wb") as handle:
        pickle.dump(result, handle)
    os.replace(path + ".tmp", path)
    return name


def covering_obsids(row):
    coord = util.get_coord(row)
    if not coord:
        return []
    return [str(obs["obsid"]) for obs in _footprints.query_region(coord)
            if obs["t_exptime"] > 15 and not util._is_detection_filter(obs["filters"])
            and util.footprint_contains(obs["s_region"], coord)]


def fetch(args):
    global _footprints, _products
    util.Observations = SharedQuery
    if args.footprints:
        _footprints = Footprints(args.footprints)
    os.makedirs(args.work, exist_ok=True)
    jobs = []
    for table in load_tables().values():
        for row in table:
            block = table.meta.get(row["Name"])
            path = os.path.join(args.work, f"{str(row['Name']).replace('/', '_')}.pkl")
            if not isinstance(block, dict) or os.path.isfile(path):
                continue
            # By name, so shards agree however far each has got.
            if zlib.crc32(str(row["Name"]).encode()) % args.shards != args.shard:
                continue
            pre = any(seconds(block, m)[0] > 0 for m in ("hst", "jwst"))
            # Objects that can change the cut first, then post-explosion only.
            rank = 0 if pre else (1 if not any(seconds(block, "hst")) else 2)
            jobs.append((rank, -(util._discovery_mjd(row) or 0), len(jobs), row, table, block, path))
    jobs.sort(key=lambda job: job[:3])
    if args.limit:
        jobs = jobs[: args.limit]
    log.info("fetch: %d object(s) to do", len(jobs))
    start, failed, done = time.time(), 0, 0
    for first in range(0, len(jobs), BATCH):
        batch = jobs[first: first + BATCH]
        if _footprints is not None:
            obsids = {obsid for job in batch for obsid in covering_obsids(job[3])}
            _products = Products(obsids, threads=2)
            log.info("fetch: batch has %d observations, %d need the portal",
                     len(obsids), len(_products.unresolved))
        with ThreadPoolExecutor(args.threads) as pool:
            futures = {pool.submit(fetch_one, *job[3:]): job[3]["Name"] for job in batch}
            for future in as_completed(futures):
                done += 1
                try:
                    future.result()
                except Exception as exc:
                    failed += 1
                    log.warning("fetch: %s failed (%s)", futures[future], str(exc)[:200])
                if done % 50 == 0 or done == len(jobs):
                    rate = (time.time() - start) / done
                    log.info("fetch: %d/%d done, %d failed, %.1f s/object, about %.0f min left",
                             done, len(jobs), failed, rate, rate * (len(jobs) - done) / 60)
    return failed


def merge(tables, work):
    """Put fetched results into ``tables`` and refill the columns they feed."""
    n = 0
    for key, table in tables.items():
        for row in table:
            path = os.path.join(work, f"{str(row['Name']).replace('/', '_')}.pkl")
            block = table.meta.get(row["Name"])
            if not isinstance(block, dict) or not os.path.isfile(path):
                continue
            with open(path, "rb") as handle:
                block.update(pickle.load(handle))
            n += 1
        if hasattr(table, "_best_distance_cache"):
            del table._best_distance_cache
        for column in sheetproc.params["cols"]:
            tables[key] = util.add_data(tables[key], column)
    return n


def qualifying(tables):
    out = {}
    for key, table in tables.items():
        mask = util.get_classification_mask(table)
        for row, masked in zip(table, mask):
            if not masked:
                out[str(row["Name"])] = (key, str(row["Discovery Date"])[:10], str(row["Distance"]))
    return out


def compare(args):
    before = qualifying(load_tables())
    tables = load_tables()
    n = merge(tables, args.work)
    after = qualifying(tables)
    ledger = util.load_alert_ledger(util.params["metadata"]) or set()
    dropped = {k: v for k, v in before.items() if k not in after}
    added = {k: v for k, v in after.items() if k not in before}
    would_alert = sorted(k for k, v in after.items()
                         if v[0] in ALERT_RECLASSIFICATION_SHEET_KEYS and k not in ledger)
    report = {"merged": n, "before": before, "after": after, "dropped": dropped,
              "added": added, "would_alert": would_alert}
    with open(os.path.join(args.work, "report.json"), "w") as handle:
        json.dump(report, handle, indent=1)
    log.info("compare: merged %d; pass cut %d -> %d; dropped %d, added %d, not in ledger %d",
             n, len(before), len(after), len(dropped), len(added), len(would_alert))


def apply(args):
    tables = load_tables()
    n = merge(tables, args.work)
    for table in tables.values():
        snapshot = Table(table, meta={})
        table.meta["mask"] = util.get_classification_mask(table)
        table.meta["all_sndata"] = snapshot
    sheetproc.save_metadata_to_file(tables, util.params["metadata"], make_backup=False)
    log.info("apply: wrote %d refreshed object(s)", n)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stage", choices=("fetch", "compare", "apply"))
    parser.add_argument("--work", required=True)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--shards", type=int, default=1, help="split fetch over this many processes")
    parser.add_argument("--shard", type=int, default=0, help="which part this process does")
    parser.add_argument("--footprints", help="folder written by mast_footprints.py")
    options = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    failures = {"fetch": fetch, "compare": compare, "apply": apply}[options.stage](options)
    sys.exit(1 if failures else 0)
