#!/usr/bin/env python3
"""Fill in the position QC flags of docs/data/trails.geojson.

The GDAC profile index that harvest.py reads has no position QC, so for floats
with unflagged points this reads the float's multi-profile file
(<dac>/<wmo>/<wmo>_prof.nc) and matches its profiles to the trail on cycle,
date and position. Flags are Argo reference table 2 as integers (1 good, 8
estimated: interpolated, as under sea ice); points not matched stay null.

A float is read when none of its points has a flag, or a point without one is
recent (retry_days): older ones that did not match are not asked for again
until the float reports a new cycle.

Needs: numpy, netCDF4.
"""
import argparse
import json
import os
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone

import netCDF4
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
JULD0 = datetime(1950, 1, 1, tzinfo=timezone.utc)
MAX_HOURS = 1.0
MAX_DEG = 0.01


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def get_bytes(urls, timeout=60):
    last = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "nuyina-argo trail_qc"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:  # try the next mirror
            last = e
    raise RuntimeError("%s" % last)


def parse_iso(s):
    return datetime.strptime(s, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)


def read_positions(blob):
    """{cycle: [(days since 1950, lon, lat, qc), ...]} from a _prof.nc file."""
    ds = netCDF4.Dataset("inmemory.nc", memory=blob)
    try:
        v = {}
        for name in ("CYCLE_NUMBER", "JULD", "LONGITUDE", "LATITUDE", "POSITION_QC"):
            ds.variables[name].set_auto_mask(False)
            v[name] = ds.variables[name][:]
        qc = np.asarray(v["POSITION_QC"]).astype("S1")
        out = {}
        for c, t, lon, lat, q in zip(v["CYCLE_NUMBER"], v["JULD"], v["LONGITUDE"], v["LATITUDE"], qc):
            if q.isdigit():
                out.setdefault(int(c), []).append((float(t), float(lon), float(lat), int(q)))
        return out
    finally:
        ds.close()


def match(profiles, date, lon, lat):
    """The flag of the profile at this date and position, or None."""
    day = (parse_iso(date) - JULD0).total_seconds() / 86400.0
    best = None
    for t, plon, plat, q in profiles:
        dt = abs(t - day) * 24
        dlon = abs((plon - lon + 180) % 360 - 180)
        if dt <= MAX_HOURS and dlon <= MAX_DEG and abs(plat - lat) <= MAX_DEG and (best is None or dt < best[0]):
            best = (dt, q)
    return best[1] if best else None


def wanted(props, cutoff):
    qc = props["position_qc"]
    return all(q is None for q in qc) or any(
        q is None and parse_iso(d) >= cutoff for q, d in zip(qc, props["date"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default=os.path.join(ROOT, "config.json"))
    ap.add_argument("--data", default=os.path.join(ROOT, "docs", "data"))
    ap.add_argument("--retry-days", type=float, default=15)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    with open(args.config) as f:
        cfg = json.load(f)
    path = os.path.join(args.data, "trails.geojson")
    with open(path) as f:
        trails = json.load(f)
    cutoff = datetime.now(timezone.utc) - timedelta(days=args.retry_days)
    todo = [ft for ft in trails["features"] if wanted(ft["properties"], cutoff)]

    def work(ft):
        p = ft["properties"]
        rel = "%s/%s/%s_prof.nc" % (p["dac"], p["wmo"], p["wmo"])
        try:
            blob = get_bytes([b + rel for b in cfg["argo_prof_urls"]])
            cycles = read_positions(blob)
        except Exception as e:
            log("  %s: %s" % (p["wmo"], e))
            return 0
        # the whole trail is looked up again: flags are revised too
        for i, ((lon, lat), d, c) in enumerate(zip(ft["geometry"]["coordinates"], p["date"], p["cycle"])):
            q = match(cycles.get(c, []), d, lon, lat)
            if q is not None:
                p["position_qc"][i] = q
        return len(blob)

    with ThreadPoolExecutor(args.workers) as ex:
        sizes = list(ex.map(work, todo))
    with open(path, "w", encoding="ascii") as f:
        json.dump(trails, f, separators=(",", ":"), ensure_ascii=True)
        f.write("\n")
    qc = [q for ft in trails["features"] for q in ft["properties"]["position_qc"]]
    log("read %d of %d floats, %.0f MB; points %d, flagged %d, estimated %d" % (
        sum(s > 0 for s in sizes), len(trails["features"]), sum(sizes) / 1e6,
        len(qc), sum(q is not None for q in qc), qc.count(8)))


if __name__ == "__main__":
    main()
