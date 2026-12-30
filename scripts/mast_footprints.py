#!/usr/bin/env python
"""Download every public HST and JWST imaging footprint from MAST in bulk.

One cone search takes MAST many seconds, so thousands of positions are far
quicker to match locally. Slices are saved separately, so a rerun resumes.
"""
import io
import logging
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from astropy.table import Table
from astropy.time import Time
from scipy.spatial import cKDTree

log = logging.getLogger("footprints")
URL = "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync"
COLUMNS = ("obsid,obs_id,obs_collection,dataproduct_type,intenttype,instrument_name,"
           "filters,s_ra,s_dec,t_min,t_exptime,s_region")
# Search radius, in degrees, around a target for observation centres.
MAX_OFFSET = 0.5
STEP = 10  # days per slice


def _slices():
    # Short date ranges with no product-type filter are what MAST answers in
    # about a second; wider or more selective queries often time out.
    end = int(Time.now().mjd) + 1
    for mission, first in (("JWST", 59580), ("HST", 47900)):
        for mjd in range(first, end, STEP):
            yield mission, float(mjd), float(mjd + STEP)


def _path(folder, job):
    return os.path.join(folder, f"{job[0].lower()}_{job[1]:.3f}.csv")


def _ask(query, timeout):
    reply = requests.get(URL, timeout=timeout, params={
        "LANG": "ADQL", "QUERY": query, "FORMAT": "csv", "MAXREC": 2000000})
    reply.raise_for_status()
    return reply.text


def _rows(mission, low, high, depth=0):
    """Rows observed in [low, high), halving the range when MAST times out."""
    where = f"obs_collection='{mission}' AND t_min >= {low} AND t_min < {high}"
    # A range that times out keeps doing so, but its halves usually answer.
    tries, timeout = (1, 8) if depth < 5 else (5, 60)
    for _ in range(tries):
        try:
            text = _ask(f"SELECT {COLUMNS} FROM dbo.obspointing WHERE {where}", timeout)
            if not text.strip():
                # MAST sends a blank body for no rows; make sure it means that.
                count = _ask(f"SELECT COUNT(*) AS n FROM dbo.obspointing WHERE {where}", timeout)
                if count.split() != ["n", "0"]:
                    raise ValueError(f"blank reply, count says {count.split()}")
                text = COLUMNS + "\n"
            if not text.startswith("obsid,"):
                raise ValueError(text[:200])
            return pd.read_csv(io.StringIO(text), dtype=str, keep_default_na=False)
        except (requests.RequestException, ValueError) as exc:
            error = exc
            time.sleep(2)
    if depth >= 5:
        raise error
    middle = (low + high) / 2
    return pd.concat([_rows(mission, low, middle, depth + 1),
                      _rows(mission, middle, high, depth + 1)], ignore_index=True)


def _download(job, folder):
    path = _path(folder, job)
    if os.path.isfile(path):
        return True
    start = time.time()
    try:
        rows = _rows(*job)
    except (requests.RequestException, ValueError) as exc:
        log.warning("%s failed: %s", os.path.basename(path), str(exc)[:150])
        return False
    rows.to_csv(path + ".tmp", index=False)
    os.replace(path + ".tmp", path)
    log.info("%s: %d rows in %.1f s", os.path.basename(path), len(rows), time.time() - start)
    return True


def download(folder, threads=3):
    os.makedirs(folder, exist_ok=True)
    jobs = list(_slices())
    with ThreadPoolExecutor(threads) as pool:
        done = list(pool.map(lambda job: _download(job, folder), jobs))
    missing = [_path(folder, job) for job, ok in zip(jobs, done) if not ok]
    log.info("%d of %d slices saved; missing %s", sum(done), len(jobs), missing or "none")
    return missing


def _unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.column_stack((np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)))


def _extent(region, center):
    """Degrees from ``center`` to the farthest edge; infinite when unreadable."""
    farthest = 0.0
    for shape in region.upper().replace("POLYGON", "|P ").replace("CIRCLE", "|C ").split("|")[1:]:
        try:
            values = np.array([v for v in shape[1:].split() if v not in ("ICRS", "J2000")], float)
            pad = values[2] if shape[0] == "C" else 0.0
            points = values[:2] if shape[0] == "C" else values
            chord = np.linalg.norm(_unit(points[0::2], points[1::2]) - center, axis=1).max()
        except (ValueError, IndexError):
            return np.inf
        farthest = max(farthest, np.degrees(2 * np.arcsin(min(chord / 2, 1.0))) + pad)
    return farthest or np.inf


class Footprints:
    """Local stand-in for a MAST cone search over the downloaded footprints."""

    def __init__(self, folder):
        paths = [_path(folder, job) for job in _slices()]
        missing = [path for path in paths if not os.path.isfile(path)]
        if missing:
            raise RuntimeError(f"footprint slices missing: {missing}")
        frame = pd.concat([pd.read_csv(path, dtype=str, keep_default_na=False)
                           for path in paths], ignore_index=True)
        frame = frame[frame["dataproduct_type"].str.lower() == "image"].copy()
        numbers = ["s_ra", "s_dec", "t_min", "t_exptime"]
        frame[numbers] = frame[numbers].apply(pd.to_numeric, errors="coerce")
        frame = frame.dropna(subset=numbers).drop_duplicates("obsid")
        self.frame = frame.rename(columns={"intenttype": "intentType"}).reset_index(drop=True)
        self.centers = _unit(self.frame["s_ra"].to_numpy(float), self.frame["s_dec"].to_numpy(float))
        self.extent = np.array([_extent(region, center) for region, center
                                in zip(self.frame["s_region"], self.centers)])
        # A few old WF/PC entries reach farther from their listed centre.
        self.oversized = np.flatnonzero(self.extent > MAX_OFFSET)
        self.tree = cKDTree(self.centers)

    def query_region(self, coord, radius=None):
        target = _unit(coord.ra.deg, coord.dec.deg)[0]
        near = self.tree.query_ball_point(target, 2 * np.sin(np.radians(MAX_OFFSET) / 2))
        near = np.union1d(near, self.oversized).astype(int)
        offset = np.degrees(np.linalg.norm(self.centers[near] - target, axis=1))
        # A little slack: the exact test is footprint_contains, on what is left.
        return Table.from_pandas(self.frame.iloc[near[offset <= self.extent[near] * 1.02 + 0.001]])


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    sys.exit(1 if download(sys.argv[1]) else 0)
