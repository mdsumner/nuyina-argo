# nuyina-argo

Argo floats near RSV Nuyina: a small harvest job and a map page.

Map: https://mdsumner.github.io/nuyina-argo/

Every float on the map was once lowered over a ship's side. This repo keeps
track of the ones currently working the waters around the Nuyina.

## What "nearby" means

A float is included when its most recent positioned profile is recent
(`max_age_days`, default 45) and either

- inside the AAT sector: 45 E to 160 E, south of 60 S (`aat`), or
- within `near_km` (default 400 km) of the current voyage track.

The sector is treated as one span for this purpose; the map also draws the
136 E and 142 E meridians that bound Adelie Land.

The current voyage is the ship track since it last left Hobart (`home_port`),
read from the 10-minute track published by
[mdsumner/nuyina-underway](https://github.com/mdsumner/nuyina-underway).

A float is flagged "probably launched this voyage" when its first ever
positioned profile is dated after the voyage began and lies within `launch_km`
(default 75 km) of somewhere the ship had already been. That is an inference
from positions and dates, not a deployment record. A new float only appears
once its first profile reaches the GDAC, typically a day or more after launch.

All thresholds are in `config.json`.

## How it works

`scripts/harvest.py` (Python standard library only):

1. downloads `nuyina_track_hourly.json` and cuts out the current voyage
2. streams the Argo GDAC global profile index (`ar_index_global_prof.txt.gz`,
   Ifremer first, US GODAE as fallback) and keeps, per float, whole-of-life
   facts plus recent positions in a broad search box
3. selects the nearby floats and computes distance to the ship now and the
   closest approach to the voyage track
4. reads the synthetic profile index for BGC sensor parameters (optional;
   skipped if unavailable)
5. writes `docs/data/`:

| file | what |
|---|---|
| `floats.geojson` | latest position per float, with properties (WMO, group, distances, cycle, float type, institution, DAC, BGC parameters) |
| `trails.geojson` | each float's positions over the last `trail_days` |
| `track.geojson` | the voyage track and the ship's latest position |
| `summary.json` | counts, ship position, config and sources used |

`.github/workflows/harvest.yml` runs this every 6 hours and commits
`docs/data` when it changes. `docs/index.html` is a static page (d3,
south polar stereographic) served by GitHub Pages from `/docs`.

## Run locally

```sh
python scripts/harvest.py
python -m http.server -d docs 8000
```

Use `--track-file` and `--index-file` to work from local copies, and
`--no-bgc` to skip the synthetic index.

## Limits

- Positions are last surfacings, usually up to 10 days old; the float has
  drifted since.
- Floats under sea ice often report no position, or an interpolated one much
  later, so the far south is undercounted in the ice season.
- Float type and institution names are partial copies of Argo reference
  tables 8 and 4; unknown codes are shown as codes.

## Acknowledgement

These data were collected and made freely available by the International Argo
Program and the national programs that contribute to it
(https://argo.ucsd.edu, https://www.ocean-ops.org). The Argo Program is part
of the Global Ocean Observing System. Argo data DOI:
https://doi.org/10.17882/42182

Coastline on the map: Natural Earth, via the world-atlas package.
