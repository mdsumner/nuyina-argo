#!/usr/bin/env python3
"""Fetch recent Argo profiles for the nearby floats and write small JSON files.

Reads docs/data/profile_files.json (written by harvest.py), downloads the
single-cycle netCDF files from the GDAC that are not already cached, and
writes docs/data/profiles/<wmo>.json with pressure, temperature and salinity.

Each profile is also matched to the MUR sea surface temperature analysis
(GHRSST MUR v4.1 COGs on Source Cooperative, ausantarctic/ghrsst-mur-v2) at the
profile's position on its UTC date, and docs/data/mur_compare.json collects
float near-surface temperature against MUR SST for every profile.

Needs: numpy, netCDF4; rasterio for the MUR match (skipped without it).

Values: the adjusted variables are used when the profile's DATA_MODE is A or D
and they hold data, otherwise the raw ones. Levels are kept when the pressure
and temperature QC flags are good (1, 2, 5 or 8); salinity is null where its
flag is not good. Only the primary profile (N_PROF index 0) is read.
"""
import argparse
import json
import os
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import netCDF4
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
GOOD = (b"1", b"2", b"5", b"8")


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def get_bytes(urls, timeout=120):
    last = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "nuyina-argo profiles"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last = e
    raise RuntimeError("%s" % last)


def column(ds, name, i):
    """Values (float, NaN where missing) and good-QC mask for one profile."""
    v = ds.variables[name][i, :]
    vals = np.ma.filled(np.ma.masked_invalid(v).astype("f8"), np.nan)
    qname = name + "_QC"
    if qname in ds.variables:
        q = ds.variables[qname]
        q.set_auto_mask(False)
        qc = np.asarray(q[i, :]).astype("S1")
        good = np.isin(qc, GOOD)
    else:
        good = np.ones(vals.shape, bool)
    return vals, good & np.isfinite(vals)


def pick(ds, name, i, adjusted):
    """Prefer the adjusted variable when asked for and it holds any good data."""
    if adjusted and name + "_ADJUSTED" in ds.variables:
        vals, good = column(ds, name + "_ADJUSTED", i)
        if good.any():
            return vals, good, True
    vals, good = column(ds, name, i)
    return vals, good, False


def read_profile(blob, max_levels):
    ds = netCDF4.Dataset("inmemory.nc", memory=blob)
    try:
        i = 0
        mode = "R"
        if "DATA_MODE" in ds.variables:
            dm = ds.variables["DATA_MODE"]
            dm.set_auto_mask(False)
            mode = np.asarray(dm[:]).astype("S1")[i].decode("ascii", "replace")
        adj = mode in ("A", "D")
        pres, pgood, padj = pick(ds, "PRES", i, adj)
        temp, tgood, _ = pick(ds, "TEMP", i, adj)
        if "PSAL" in ds.variables:
            psal, sgood, _ = pick(ds, "PSAL", i, adj)
        else:
            psal, sgood = np.full(pres.shape, np.nan), np.zeros(pres.shape, bool)
        keep = pgood & tgood
        pres, temp = pres[keep], temp[keep]
        psal = np.where(sgood[keep], psal[keep], np.nan)
        order = np.argsort(pres, kind="stable")
        pres, temp, psal = pres[order], temp[order], psal[order]
        n = int(pres.size)
        if n > max_levels:
            idx = np.unique(np.linspace(0, n - 1, max_levels).round().astype(int))
            pres, temp, psal = pres[idx], temp[idx], psal[idx]

        def lst(a, nd):
            return [None if not np.isfinite(x) else round(float(x), nd) for x in a]

        return {"data_mode": mode, "adjusted": bool(padj), "n_levels": n,
                "surf_pres": round(float(pres[0]), 1) if n else None,
                "surf_temp": round(float(temp[0]), 3) if n else None,
                "pres": lst(pres, 1), "temp": lst(temp, 3), "psal": lst(psal, 3)}
    finally:
        ds.close()


def mur_url(base, date, var):
    ymd = date.replace("-", "")
    return "/vsicurl/%s%s/%s/%s/%s090000-JPL-L4_GHRSST-SSTfnd-MUR-GLOB-v02.0-fv04.1_%s.tif" % (
        base, date[:4], date[5:7], date[8:10], ymd, var)


def sample_mur(base, date, points):
    """MUR values at (lon, lat) points for one date.

    Returns a list of dicts, or None when that date's analysis is not
    published yet (it lags by a day or two), so it is retried next run.
    """
    import rasterio
    out = [{"date": date} for _ in points]
    for var, key, nd in (("analysed_sst", "sst", 3), ("analysis_error", "err", 2),
                         ("sea_ice_fraction", "ice", 2)):
        try:
            with rasterio.open(mur_url(base, date, var)) as ds:
                scale, offset, nodata = ds.scales[0], ds.offsets[0], ds.nodata
                for o, raw in zip(out, ds.sample(points)):
                    v = raw[0]
                    o[key] = None if (nodata is not None and v == nodata) else round(float(v) * scale + offset, nd)
        except Exception as e:
            if var == "analysed_sst":
                log("  MUR not available for", date, str(e)[:80])
                return None
            for o in out:
                o[key] = None
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default=os.path.join(ROOT, "config.json"))
    ap.add_argument("--data", default=os.path.join(ROOT, "docs", "data"))
    ap.add_argument("--local-dac", help="directory holding dac/... files (testing)")
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()

    with open(args.config) as f:
        cfg = json.load(f)
    with open(os.path.join(args.data, "profile_files.json")) as f:
        wanted = json.load(f)["floats"]
    out_dir = os.path.join(args.data, "profiles")
    os.makedirs(out_dir, exist_ok=True)
    max_levels = cfg.get("profile_max_levels", 160)

    # what is already on disk, keyed by file path
    cache = {}
    for wmo in wanted:
        path = os.path.join(out_dir, wmo + ".json")
        if os.path.exists(path):
            try:
                with open(path) as f:
                    for p in json.load(f)["profiles"]:
                        cache[p["file"]] = p
            except Exception:
                pass

    todo = [m for metas in wanted.values() for m in metas if m["file"] not in cache]
    log("floats:", len(wanted), "profiles wanted:", sum(len(v) for v in wanted.values()),
        "to fetch:", len(todo))

    def work(meta):
        try:
            if args.local_dac:
                with open(os.path.join(args.local_dac, meta["file"]), "rb") as f:
                    blob = f.read()
            else:
                blob = get_bytes([base + meta["file"] for base in cfg["argo_dac_urls"]])
            return meta, blob, None
        except Exception as e:
            return meta, None, str(e)

    # downloads run in threads; netCDF parsing stays in this thread because
    # the netCDF/HDF5 libraries are not thread-safe
    failed = 0
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        for meta, blob, err in ex.map(work, todo):
            if not err:
                try:
                    prof = read_profile(blob, max_levels)
                    prof.update(meta)
                    cache[meta["file"]] = prof
                except Exception as e:
                    err = str(e)
            if err:
                failed += 1
                log("  skipped", meta["file"], err)

    # ---- MUR SST at each profile; only profiles not matched yet ----
    need = {}
    for metas in wanted.values():
        for m in metas:
            p = cache.get(m["file"])
            if p is not None and "mur" not in p:
                need.setdefault(p["date"][:10], []).append(p)
    if need and cfg.get("mur_base"):
        try:
            import rasterio  # noqa: F401
            os.environ.setdefault("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
            os.environ.setdefault("GDAL_HTTP_MAX_RETRY", "3")
            log("MUR dates to sample:", len(need))
            for date in sorted(need):
                profs = need[date]
                res = sample_mur(cfg["mur_base"], date, [(p["lon"], p["lat"]) for p in profs])
                if res is None:
                    continue
                for p, r in zip(profs, res):
                    p["mur"] = r
        except ImportError:
            log("rasterio not installed, MUR match skipped")

    surf_max = cfg.get("surface_max_dbar", 20)
    rows = []
    for wmo, metas in wanted.items():
        for m in metas:
            p = cache.get(m["file"])
            if not p or not p.get("mur") or p["mur"].get("sst") is None:
                continue
            if p.get("surf_pres") is None or p["surf_pres"] > surf_max:
                continue
            rows.append({"wmo": wmo, "cycle": p["cycle"], "date": p["date"],
                         "float_temp": p["surf_temp"], "float_pres": p["surf_pres"],
                         "mur_sst": p["mur"]["sst"], "mur_err": p["mur"].get("err"),
                         "mur_ice": p["mur"].get("ice")})
    with open(os.path.join(args.data, "mur_compare.json"), "w", encoding="ascii") as f:
        json.dump({"surface_max_dbar": surf_max, "source": cfg.get("mur_base"), "rows": rows},
                  f, separators=(",", ":"))
        f.write("\n")
    log("MUR comparisons:", len(rows))

    written = 0
    for wmo, metas in wanted.items():
        profs = [cache[m["file"]] for m in metas if m["file"] in cache and cache[m["file"]]["pres"]]
        path = os.path.join(out_dir, wmo + ".json")
        if not profs:
            if os.path.exists(path):
                os.remove(path)
            continue
        text = json.dumps({"wmo": wmo, "profiles": profs}, separators=(",", ":"), ensure_ascii=True) + "\n"
        old = None
        if os.path.exists(path):
            with open(path) as f:
                old = f.read()
        if text != old:
            with open(path, "w", encoding="ascii") as f:
                f.write(text)
            written += 1
    # drop floats that are no longer nearby
    for name in os.listdir(out_dir):
        if name.endswith(".json") and name[:-5] not in wanted:
            os.remove(os.path.join(out_dir, name))
    with open(os.path.join(out_dir, "index.json"), "w", encoding="ascii") as f:
        have = sorted(n[:-5] for n in os.listdir(out_dir) if n.endswith(".json") and n != "index.json")
        json.dump({"floats": have}, f, separators=(",", ":"))
        f.write("\n")
    log("files written:", written, "fetch failures:", failed)


if __name__ == "__main__":
    main()
