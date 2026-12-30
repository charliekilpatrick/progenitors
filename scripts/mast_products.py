#!/usr/bin/env python
"""Look up HST and JWST data files for many observations through MAST's TAP service.

Gives ``get_product_list`` results for thousands of observations at once. The
portal service behind astroquery takes seconds to minutes per request; TAP
answers indexed lookups in well under a second.
"""
import collections
import io
import logging
import time
from concurrent.futures import ThreadPoolExecutor

import requests
from astropy.io.votable import parse_single_table
from astropy.table import Table

log = logging.getLogger("products")
URL = "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync"
# The only files the pipeline keeps: calibrated HST frames and JWST mosaics.
SUFFIXES = ("flc.fits", "flt.fits", "c0m.fits", "c1m.fits", "i2d.fits")
# Last letter of an HST exposure name: how the data reached the ground.
EXPOSURE_ENDINGS = "qsjrtmopnkgbx"
COLUMNS = ("obsID", "obs_collection", "dataproduct_type", "obs_id", "description", "type",
           "dataURI", "productType", "productGroupDescription", "productSubGroupDescription",
           "productDocumentationURL", "project", "prvversion", "proposal_id",
           "productFilename", "size", "parent_obsid", "dataRights", "calib_level", "filters")


def _tap(query):
    error = None
    for attempt in range(5):
        try:
            reply = requests.post(URL, timeout=90, data={
                "LANG": "ADQL", "QUERY": query, "MAXREC": 1000000})
            reply.raise_for_status()
            if 'value="OK"' not in reply.text:
                raise ValueError(reply.text[-300:])
            table = parse_single_table(io.BytesIO(reply.content)).to_table(
                use_names_over_ids=True)
            return [{c: ("" if str(row[c]) == "--" else str(row[c])) for c in table.colnames}
                    for row in table]
        except (requests.RequestException, ValueError, IndexError) as exc:
            error = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"TAP query failed: {error}")


def _part(select, source, ids):
    where = source.format(",".join(ids))
    rows = _tap(f"SELECT {select} FROM {where}")
    # The service marks every reply as overflowed, so count to catch a real cut.
    count = int(_tap(f"SELECT COUNT(*) AS n FROM {where}")[0]["n"])
    if len(rows) == count:
        return rows
    if len(ids) == 1:
        raise RuntimeError(f"{len(rows)} of {count} rows for {ids[0]}")
    half = len(ids) // 2
    return _part(select, source, ids[:half]) + _part(select, source, ids[half:])


def _lookup(label, select, source, ids, threads, size=400):
    ids, start = sorted(set(ids)), time.time()
    with ThreadPoolExecutor(threads) as pool:
        parts = pool.map(lambda i: _part(select, source, ids[i:i + size]),
                         range(0, len(ids), size))
        rows = [row for part in parts for row in part]
    log.info("%s: %d ids gave %d rows in %.0f s", label, len(ids), len(rows), time.time() - start)
    return rows


class Products:
    """Data files for ``obsids``, served like ``Observations.get_product_list``."""

    def __init__(self, obsids, threads=4):
        parents = {str(obsid) for obsid in obsids}
        links = collections.defaultdict(set)
        for row in _lookup("members", "derivedtid,simpletid",
                           "dbo.caommembers WHERE derivedtid IN ({})", parents, threads):
            links[row["derivedtid"]].add(row["simpletid"])
        wanted = parents | {o for group in links.values() for o in group}
        fields = "observationtid,observationid,collection,obstype,prpid"
        observed = {row["observationtid"]: row for row in _lookup(
            "observations", fields, "dbo.caomobservation WHERE observationtid IN ({})",
            wanted, threads)}

        # Drizzled products (hst_...) list renamed single exposures. Those carry
        # the raw frame's name without its last letter; find the frame itself.
        stems = {o: row["observationid"].split("_")[-1] for o, row in observed.items()
                 if row["observationid"].startswith("hst_")
                 and len(row["observationid"].split("_")[-1]) == 8}
        # Some of these products have no members listed, only the name.
        for parent in parents & set(stems):
            links[parent].add(parent)
        names = [f"'{stem}{end}'" for stem in set(stems.values()) for end in EXPOSURE_ENDINGS]
        frames = collections.defaultdict(set)
        for row in _lookup("frames", fields, "dbo.caomobservation WHERE observationid IN ({}) "
                           "AND collection='HST'", names, threads, size=390):
            observed[row["observationtid"]] = row
            frames[row["observationid"][:8]].add(row["observationtid"])
        self.unresolved = {parent for parent, group in links.items()
                           if any(o in stems and not frames[stems[o]] for o in group)}
        # Sky-cell mosaics also list no members, but offer no raw frames either.
        for parent in parents - set(links):
            name = observed.get(parent, {}).get("observationid", "hst_")
            if name.startswith("hst_") and not name.startswith("hst_skycell"):
                self.unresolved.add(parent)
        for group in links.values():
            for o in list(group):
                group |= frames.get(stems.get(o), set())
        wanted = parents | {o for group in links.values() for o in group}

        planes = {row["planetid"]: row for row in _lookup(
            "planes", "planetid,observationtid,productid,calibrationlevel,dataproducttype,"
            "prvname,prvversion,datarights,enrbandpassname",
            "dbo.caomplane WHERE observationtid IN ({}) AND calibrationlevel >= 2",
            wanted, threads)}
        like = " OR ".join(f"productfilename LIKE '%{suffix}'" for suffix in SUFFIXES)
        files = collections.defaultdict(list)
        for row in _lookup("files", "planetid,datauri,productfilename,producttype,contentlength",
                           "dbo.caomartifact WHERE planetid IN ({}) AND (" + like + ")",
                           planes, threads):
            plane = planes[row["planetid"]]
            files[plane["observationtid"]].append((row, plane))

        self.rows = {}
        for parent in parents:
            self.rows[parent] = [self._row(parent, observed[o], row, plane)
                                 for o in sorted({parent} | links.get(parent, set()))
                                 for row, plane in files.get(o, ())]

    @staticmethod
    def _row(parent, observation, row, plane):
        name = row["productfilename"]
        return (observation["observationtid"], observation["collection"],
                plane["dataproducttype"], observation["observationid"], "",
                observation["obstype"], row["datauri"], row["producttype"].upper(), "",
                name.rsplit("_", 1)[-1].split(".")[0].upper(), "", plane["prvname"],
                plane["prvversion"], observation["prpid"], name,
                int(row["contentlength"] or 0), parent, plane["datarights"],
                int(plane["calibrationlevel"]), plane["enrbandpassname"])

    def get_product_list(self, obsids):
        rows = [row for obsid in obsids for row in self.rows[str(obsid)]]
        if rows:
            return Table(rows=rows, names=COLUMNS)
        return Table(names=COLUMNS, dtype=["U64"] * 15 + [int] + ["U64"] * 2 + [int, "U64"])
