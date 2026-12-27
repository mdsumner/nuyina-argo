#!/usr/bin/env python3
"""Find Argo floats near RSV Nuyina and write small GeoJSON files for the map.

Standard library only. Inputs:
  - the Nuyina track from mdsumner/nuyina-underway (release asset, 10-minute JSON)
  - the Argo GDAC global profile index (ar_index_global_prof.txt.gz)
  - optionally the synthetic (BGC) profile index, for sensor parameters

"Nearby" means either of:
  - latest position inside the AAT sector box (config: aat), or
  - latest position within near_km of the current voyage track.

Outputs (in --out, default docs/data):
  floats.geojson  latest position of each friend, with properties
  trails.geojson  recent trajectory of each friend, with the date, cycle and
                  position QC of each point (new QC comes from trail_qc.py)
  track.geojson   the current voyage track and ship position
  summary.json    counts, ship position, config, sources, timestamps
  profile_files.json  recent profile file paths per friend (for profiles.py)
"""
import argparse
import gzip
import json
import math
import os
import re
import shutil
import sys
import tempfile
import urllib.request
from datetime import datetime, timedelta, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

# Partial copies of Argo reference tables 4 (institution) and 8 (float type).
# Unknown codes are passed through as-is.
INSTITUTION = {
    "AO": "AOML, USA", "BO": "BODC, UK", "CS": "CSIRO, Australia",
    "GE": "BSH, Germany", "HZ": "CSIO, China", "IF": "Ifremer, France",
    "IN": "INCOIS, India", "JA": "JMA, Japan", "JM": "JAMSTEC, Japan",
    "KM": "KMA, Korea", "KO": "KIOST, Korea", "ME": "MEDS, Canada",
    "NM": "NMDIS, China", "PM": "PMEL, USA", "SI": "Scripps, USA",
    "UW": "University of Washington, USA", "WH": "WHOI, USA",
}
FLOAT_TYPE = {
    "836": "PROVOR-II", "838": "ARVOR-D", "841": "PROVOR", "844": "ARVOR",
    "846": "APEX", "849": "APEX-D", "851": "SOLO", "853": "SOLO-II",
    "854": "S2A", "862": "SOLO-D", "863": "NAVIS-A", "865": "NOVA",
    "872": "S2X", "873": "ALTO",
}

CYCLE_RE = re.compile(r"_(\d+)D?\.nc$")
DESCENDING_RE = re.compile(r"_\d+D\.nc$")
R_EARTH_KM = 6371.0088


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def haversine_km(lon1, lat1, lon2, lat2):
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dlat = p2 - p1
    dlon = math.radians(lon2 - lon1)
    a = math.sin(dlat / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dlon / 2) ** 2
    return 2 * R_EARTH_KM * math.asin(min(1.0, math.sqrt(a)))


def fetch(urls, dest, timeout=60):
    """Download the first URL that works to dest. Returns the URL used.

    timeout is per connect/read, not for the whole file: a stalled server must
    not use up the job before the last mirror is tried.
    """
    last = None
    for url in urls:
        try:
            log("fetching", url)
            req = urllib.request.Request(url, headers={"User-Agent": "nuyina-argo harvest"})
            with urllib.request.urlopen(req, timeout=timeout) as r, open(dest, "wb") as f:
                shutil.copyfileobj(r, f, 1 << 20)
            return url
        except Exception as e:  # try the next mirror
            last = e
            log("  failed:", e)
    raise RuntimeError("no source worked for %s: %s" % (os.path.basename(dest), last))


def parse_dt(s):
    """Track datetimes: 'YYYY-MM-DD HH:MM:SS' (UTC), tolerate T and Z."""
    s = s.replace("T", " ").replace("Z", "")[:19]
    return datetime.strptime(s, "%Y-%m-%d %H:%M:%S").replace(tzinfo=timezone.utc)


def iso(dt):
    return dt.strftime("%Y-%m-%dT%H:%M:%SZ")


def load_voyage(track_path, cfg):
    """Return the current voyage: points since the ship last left home port."""
    with open(track_path) as f:
        raw = json.load(f)
    pts = []
    for r in raw:
        lon, lat = r.get("longitude"), r.get("latitude")
        if lon is None or lat is None:
            continue
        pts.append((parse_dt(r["datetime"]), float(lon), float(lat)))
    pts.sort(key=lambda p: p[0])
    home = cfg["home_port"]

    def at_home(p):
        return haversine_km(p[1], p[2], home["lon"], home["lat"]) <= home["radius_km"]

    # last point away from home, then the last at-home point before it
    i = len(pts) - 1
    while i >= 0 and at_home(pts[i]):
        i -= 1
    last_away = i
    while i >= 0 and not at_home(pts[i]):
        i -= 1
    start = max(i, 0)
    voyage = pts[start:]
    max_days = cfg.get("max_voyage_days", 120)
    cutoff = pts[-1][0] - timedelta(days=max_days)
    voyage = [p for p in voyage if p[0] >= cutoff]
    return voyage, pts[-1], last_away == len(pts) - 1


def thin(points, step):
    out = points[::step]
    if out and out[-1] != points[-1]:
        out.append(points[-1])
    return out


def read_index(path):
    """Yield dict rows from an Argo index file (gz), using its own header."""
    cols = None
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            line = line.rstrip("\n")
            if cols is None:
                cols = line.split(",")
                continue
            parts = line.split(",")
            if len(parts) != len(cols):
                continue
            yield cols, parts


def scan_profiles(path, cfg, now):
    """One pass over the profile index.

    Returns (stats, region) where stats[wmo] holds whole-of-life facts and
    region[wmo] is the list of positioned profiles inside the search box and
    trail window.
    """
    box = cfg["search_box"]
    t_trail = (now - timedelta(days=cfg["trail_days"])).strftime("%Y%m%d%H%M%S")
    stats, region = {}, {}
    ix = None
    n = 0
    for cols, p in read_index(path):
        if ix is None:
            ix = {c: i for i, c in enumerate(cols)}
            i_file, i_date = ix["file"], ix["date"]
            i_lat, i_lon = ix["latitude"], ix["longitude"]
            i_type, i_inst = ix["profiler_type"], ix["institution"]
        n += 1
        fpath, date = p[i_file], p[i_date]
        if len(date) != 14:
            continue
        seg = fpath.split("/")
        if len(seg) < 4:
            continue
        wmo = seg[1]
        try:
            lat, lon = float(p[i_lat]), float(p[i_lon])
        except ValueError:
            lat = lon = None
        if lat is not None and (abs(lat) > 90 or abs(lon) > 180):
            lat = lon = None
        s = stats.get(wmo)
        if s is None:
            s = stats[wmo] = {"dac": seg[0], "n": 0, "first": None, "last": date,
                              "type": p[i_type], "inst": p[i_inst]}
        s["n"] += 1
        if date > s["last"]:
            s["last"] = date
        if lat is not None and (s["first"] is None or date < s["first"][0]):
            s["first"] = (date, lon, lat)
        if lat is None or date < t_trail:
            continue
        if lat > box["lat_max"] or lon < box["lon_min"] or lon > box["lon_max"]:
            continue
        m = CYCLE_RE.search(fpath)
        region.setdefault(wmo, []).append((date, lon, lat, int(m.group(1)) if m else None, fpath))
    log("profile index rows:", n, "floats:", len(stats), "floats in box:", len(region))
    return stats, region


def scan_parameters(path, wmos):
    """Latest sensor parameter list per float from the synthetic profile index."""
    out = {}
    ix = None
    for cols, p in read_index(path):
        if ix is None:
            ix = {c: i for i, c in enumerate(cols)}
            if "parameters" not in ix:
                return out
        seg = p[ix["file"]].split("/")
        if len(seg) < 4 or seg[1] not in wmos:
            continue
        date = p[ix["date"]]
        cur = out.get(seg[1])
        if cur is None or date >= cur[0]:
            out[seg[1]] = (date, p[ix["parameters"]].split())
    core = {"PRES", "TEMP", "PSAL"}
    return {w: sorted(set(v[1]) - core) for w, v in out.items()}


def known_qc(path):
    """Position QC already in the last trails.geojson, by float and point.

    A point is only recognised with the same date, cycle and position, so a
    position revised at the GDAC loses its flag and is looked up again.
    """
    out = {}
    try:
        with open(path) as f:
            feats = json.load(f)["features"]
        for ft in feats:
            p = ft["properties"]
            for xy, d, c, q in zip(ft["geometry"]["coordinates"], p["date"], p["cycle"], p["position_qc"]):
                if q is not None:
                    out[(p["wmo"], d, c, xy[0], xy[1])] = q
    except (OSError, ValueError, KeyError) as e:
        log("no position QC carried over:", repr(e))
    return out


def argo_dt(s):
    return datetime.strptime(s, "%Y%m%d%H%M%S").replace(tzinfo=timezone.utc)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default=os.path.join(ROOT, "config.json"))
    ap.add_argument("--out", default=os.path.join(ROOT, "docs", "data"))
    ap.add_argument("--track-file", help="local copy of nuyina_track_hourly.json")
    ap.add_argument("--index-file", help="local copy of ar_index_global_prof.txt.gz")
    ap.add_argument("--synthetic-index-file", help="local synthetic profile index (gz)")
    ap.add_argument("--no-bgc", action="store_true", help="skip the synthetic index")
    ap.add_argument("--now", help="override current time, ISO UTC (testing)")
    args = ap.parse_args()

    with open(args.config) as f:
        cfg = json.load(f)
    now = parse_dt(args.now) if args.now else datetime.now(timezone.utc)
    os.makedirs(args.out, exist_ok=True)
    tmp = tempfile.mkdtemp(prefix="nuyina-argo-")
    sources = {}

    # --- ship ---------------------------------------------------------------
    track_path = args.track_file
    if not track_path:
        track_path = os.path.join(tmp, "track.json")
        sources["track"] = fetch([cfg["track_url"]], track_path, timeout=300)
    voyage, ship, at_sea = load_voyage(track_path, cfg)
    vthin = thin(voyage, cfg.get("track_thin", 6))
    v_start = voyage[0][0]
    log("voyage points:", len(voyage), "from", iso(v_start), "ship at", ship[1:], iso(ship[0]))

    # --- argo ---------------------------------------------------------------
    index_path = args.index_file
    if not index_path:
        index_path = os.path.join(tmp, "prof.txt.gz")
        sources["argo_index"] = fetch(cfg["argo_index_urls"], index_path)
    stats, region = scan_profiles(index_path, cfg, now)

    aat = cfg["aat"]
    t_active = (now - timedelta(days=cfg["max_age_days"])).strftime("%Y%m%d%H%M%S")
    friends = []
    for wmo, profs in region.items():
        profs.sort()
        date, lon, lat, cycle, _ = profs[-1]
        if date < t_active:
            continue
        in_aat = aat["lon_min"] <= lon <= aat["lon_max"] and lat <= aat["lat_max"]
        d_track, t_track = None, None
        for t, tlon, tlat in vthin:
            d = haversine_km(lon, lat, tlon, tlat)
            if d_track is None or d < d_track:
                d_track, t_track = d, t
        near = d_track is not None and d_track <= cfg["near_km"]
        if not (in_aat or near):
            continue
        s = stats[wmo]
        # probable launch from the ship this voyage: the float's first ever
        # position is close to where the ship had already been
        launched, d_launch = False, None
        if s["first"] is not None and argo_dt(s["first"][0]) >= v_start:
            fdate, flon, flat = s["first"]
            ft = argo_dt(fdate)
            for t, tlon, tlat in vthin:
                if t > ft:
                    break
                d = haversine_km(flon, flat, tlon, tlat)
                if d_launch is None or d < d_launch:
                    d_launch = d
            launched = d_launch is not None and d_launch <= cfg["launch_km"]
        group = "launched" if launched else ("track" if near else "aat")
        friends.append({
            "wmo": wmo, "group": group, "in_aat": in_aat, "near_track": near,
            "lon": lon, "lat": lat, "cycle": cycle,
            "last_profile": iso(argo_dt(date)),
            "age_days": round((now - argo_dt(date)).total_seconds() / 86400.0, 1),
            "n_profiles": s["n"],
            "first_profile": iso(argo_dt(s["first"][0])) if s["first"] else None,
            "dac": s["dac"],
            "institution": INSTITUTION.get(s["inst"], s["inst"]),
            "float_type": FLOAT_TYPE.get(s["type"], ""),
            "float_type_code": s["type"],
            "km_to_ship": round(haversine_km(lon, lat, ship[1], ship[2]), 1),
            "km_to_track": round(d_track, 1),
            "track_closest_time": iso(t_track),
            "km_launch": round(d_launch, 1) if d_launch is not None else None,
            "bgc": [],
        })
    friends.sort(key=lambda r: r["km_to_ship"])
    log("friends:", len(friends))

    # --- BGC parameters (optional) --------------------------------------------
    bgc_ok = False
    if not args.no_bgc and friends:
        try:
            spath = args.synthetic_index_file
            if not spath:
                spath = os.path.join(tmp, "synth.txt.gz")
                sources["argo_synthetic_index"] = fetch(cfg["argo_synthetic_index_urls"], spath)
            params = scan_parameters(spath, {r["wmo"] for r in friends})
            for r in friends:
                r["bgc"] = params.get(r["wmo"], [])
            bgc_ok = True
        except Exception as e:
            log("BGC parameters skipped:", e)

    # --- write ----------------------------------------------------------------
    def dump(name, obj):
        with open(os.path.join(args.out, name), "w", encoding="ascii") as f:
            json.dump(obj, f, separators=(",", ":"), ensure_ascii=True)
            f.write("\n")

    def r5(x):
        return round(x, 5)

    dump("floats.geojson", {"type": "FeatureCollection", "features": [
        {"type": "Feature",
         "geometry": {"type": "Point", "coordinates": [r5(r["lon"]), r5(r["lat"])]},
         "properties": {k: v for k, v in r.items() if k not in ("lon", "lat")}}
        for r in friends]})

    # date, cycle and position_qc run parallel to the coordinates
    qc = known_qc(os.path.join(args.out, "trails.geojson"))
    trails = []
    for r in friends:
        wmo, profs = r["wmo"], region[r["wmo"]]
        if len(profs) < 2:
            continue
        xy = [[r5(p[1]), r5(p[2])] for p in profs]
        dates = [iso(argo_dt(p[0])) for p in profs]
        cycles = [p[3] for p in profs]
        trails.append({"type": "Feature",
                       "geometry": {"type": "LineString", "coordinates": xy},
                       "properties": {"wmo": wmo, "dac": r["dac"], "date": dates, "cycle": cycles,
                                      "position_qc": [qc.get((wmo, d, c, x, y))
                                                      for (x, y), d, c in zip(xy, dates, cycles)]}})
    dump("trails.geojson", {"type": "FeatureCollection", "features": trails})

    # the most recent ascending profile files per float, for scripts/profiles.py
    n_prof = cfg.get("profiles_per_float", 3)
    pf = {}
    for r in friends:
        asc = [p for p in region[r["wmo"]] if not DESCENDING_RE.search(p[4])]
        pf[r["wmo"]] = [{"file": p[4], "date": iso(argo_dt(p[0])), "cycle": p[3],
                         "lon": r5(p[1]), "lat": r5(p[2])} for p in asc[-n_prof:]]
    dump("profile_files.json", {"generated": iso(now), "floats": pf})

    dump("track.geojson", {"type": "FeatureCollection", "features": [
        {"type": "Feature",
         "geometry": {"type": "LineString",
                      "coordinates": [[r5(p[1]), r5(p[2])] for p in vthin]},
         "properties": {"kind": "voyage", "start": iso(v_start), "end": iso(voyage[-1][0])}},
        {"type": "Feature",
         "geometry": {"type": "Point", "coordinates": [r5(ship[1]), r5(ship[2])]},
         "properties": {"kind": "ship", "name": "RSV Nuyina", "datetime": iso(ship[0])}}]})

    dump("summary.json", {
        "generated": iso(now),
        "ship": {"lon": r5(ship[1]), "lat": r5(ship[2]), "datetime": iso(ship[0]),
                 "at_sea": at_sea},
        "voyage_start": iso(v_start),
        "counts": {"friends": len(friends),
                   "aat": sum(r["in_aat"] for r in friends),
                   "near_track": sum(r["near_track"] for r in friends),
                   "launched": sum(r["group"] == "launched" for r in friends),
                   "bgc": sum(bool(r["bgc"]) for r in friends)},
        "bgc_checked": bgc_ok,
        "config": {k: cfg[k] for k in ("aat", "near_km", "launch_km", "max_age_days",
                                       "trail_days", "search_box")},
        "sources": sources,
    })
    shutil.rmtree(tmp, ignore_errors=True)
    log("wrote", args.out)


if __name__ == "__main__":
    main()
