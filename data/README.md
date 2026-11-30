# Data

`export_Building.*` — building footprints for a neighbourhood of Lauttasaari,
Helsinki, used by `wods city` and by the explainer's city figure.

| | |
|---|---|
| Source | 3D models of Helsinki — CityGML `Building` objects at level of detail 1, exported to a shapefile |
| Maintainer | City of Helsinki (Helsingin kaupunginkanslia) |
| Obtained | Helsinki Region Infoshare, downloaded 29.11.2026 |
| Licence | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) — attribution required wherever a figure made from it is published |
| Reference | <http://www.hel.fi/www/helsinki/fi> (`externalReference` on every feature) |
| CRS | ETRS89 / GK25FIN, [EPSG:3879](https://epsg.io/3879), Gauss-Krüger on the 25°E meridian, **units are metres** |
| Extent | origin `(25492779.592, 6671404.088)`; 1177 × 869 m once shifted to a local origin |
| Features | 249 buildings, 206 with a VTJ permanent building id |
| Last modified | 2026-10-09 (per-feature), shapefile written 2026-11-27 |
| Encoding | UTF-8 (`.cpg`); attribute names are truncated to 10 characters by the DBF format, and the Finnish-language `class`, `function` and `usage` fields are free text |

## Citation

> Source: 3D models of Helsinki. Maintainer: City of Helsinki (Helsingin
> kaupunginkanslia). Downloaded from Helsinki Region Infoshare on 29.11.2026
> under CC BY 4.0.

CC BY 4.0 is an attribution licence, so this line travels with anything derived
from the data: the city figure in the explainer, and any reuse of
`out/city.json`.

## What the features carry

* **Height** — `Height{0}`, `topOfConstruction` above `lowestGroundPoint`,
  measured, in metres: 0.5 to 29.5 m, median 17.4.
* **Storeys** — `storeysAbo`, 1 to 7, median 4.
* **Built** — `dateOfCons`, 1837 to 2026, median 1959.
* **Use** — mostly `Asuinrakennus` (housing, 169 of 249), then outbuildings and
  storage.
* **Demolished** — 14 features carry a `dateOfDemo` between 2016 and 2026.
  They are *not* filtered out. The point of the scene is a plausible street
  layout to push wind through, not a register of what stands today.

## What the solver uses, and what it discards

Only the outlines. `wods-geom`'s `footprints::prepare_obstacles` reprojects to a
local origin, merges footprints whose walls are within `--merge-gap` (0.5 m by
default), fills courtyards, simplifies to `--simplify` (0.05 m) and drops
pieces under `min_area`. On this file that turns 249 footprints into **217
obstacles with 2924 vertices**, closing +0.6 m² of area in the process.

Everything else goes: the height column above all. The solver is
two-dimensional, so every building is its outline extruded without limit — a
29 m tower and a 5 m shed block the wind identically, and nothing passes over a
roof. That is the single biggest reason to read the city figure as a toy rather
than as a wind assessment.

```sh
target/release/wods footprints data/export_Building.shp      # report only
target/release/wods city data/export_Building.shp --out out/city.json
```
