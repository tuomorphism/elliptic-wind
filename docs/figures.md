# Blog figures

Scripts live in `blog/figures/`. This file sits in `docs/` rather than beside
them because the site's exporter treats every `blog/**/*.md` as a post.

Seven figures for the explainer. Each carries its own key — line colours, a
contour interval, a ticked colour bar — but no caption: the words belong in
the post, around the image.

Two colour conventions run through all of them: **blue means geometry, or the
Monte Carlo itself**, and **a filled magnitude ramp is ochre** — the speed
figure's hue, shared exactly rather than approximated. Where width already
carries a magnitude (the transition fan, the panel tally) the hue stays blue,
because it has nothing left to say.

* **flow net** (`flow_net.py`) — equipotentials of the solved potential with
  streamlines traced through it, crossing at right angles, past a circle and a
  square. Drawn from the potential, which is what the solver estimates, so it
  comes out smooth.
* **gradient field** (`gradient_field.py`) — speed by central differences on
  the same grid, banded about the free stream. Differencing amplifies the
  Monte Carlo noise, so this one is speckled; that is the honest picture of
  what a gradient taken this way costs.
* **wake** (`wake.py`) — potential flow past a cylinder beside a sketch of the
  separated flow it leaves out, both drawn as level sets of a stream function
  so only the physics differs between them. The right panel is a drawing, not
  a simulation: there is no Navier-Stokes solver in this repository, and the
  figure says so on its face. `--check` reports the reversed-flow region that
  makes the bubble close, as a guard against the sketch quietly losing it.
* **panels** (`panels.py`) — a schematic of a row being built: real Walk on
  Spheres paths from a point on a shared interface, with their exits tallied
  into the panels of the surrounding outline.
* **city** (`city.py`) — a veering wind through 217 merged Helsinki footprints.
  Shading is speed *relative to the far-field wind at the same point*, because
  the inflow is non-uniform and absolute speed would mostly redraw the boundary
  data; blue is sheltered, ochre channelled. The arrows are the solved
  direction on a coarse subgrid, and they are what shows the veer — north-east
  along the south-west edge, swung toward the east by the far side. Buildings
  are outlined rather than filled: 217 filled blocks at this scale read as a
  smear, and the shading already says where they are.
* **city flow net** (`city_streamlines.py`) — the same solve as the city
  figure, read as streamlines over equipotentials instead of bands.
  Equipotentials are contours of the potential at 40 m, the same marching
  squares the flow net uses; a check on the drawn geometry puts the contour
  tangents at a median 88.5° to the velocity, against the 90° the relation
  demands. Evenly spaced by Jobard and
  Lefebvre's rule rather than seeded at the inflow, because lines released at
  the edge deflect around the built area as one block and leave the streets
  empty. The bilinear stencil threshold is dropped well below the flow net's,
  since at 7 m cells nearly every point between two buildings has a masked
  neighbour; the cost is that lines close to a wall are steered by one-sided
  differences, so they are indicative rather than quantitative there.
* **markov** (`markov.py`) — what the global operator does: one row of `P` on
  the left, the probabilities a single interface panel hands to the panels
  around it, every target inside the two tiles sharing that interface; one
  column of `N·R` on the right, the whole domain's response to unit Dirichlet
  data on a single boundary panel, on a log scale over four decades.

```sh
# the two scenes, about 30 s each
cargo build --release -p wods-cli
target/release/wods wind --obstacle circle --tiles 16 --panels 8 --samples 8192 \
    --out out/wind-circle.json
target/release/wods wind --obstacle square --tiles 16 --panels 8 --samples 8192 \
    --out out/wind-square.json

python3 blog/figures/flow_net.py --format both
python3 blog/figures/gradient_field.py --format both

# the operator figure needs its own export, a few seconds
target/release/wods operator --out out/operator.json
python3 blog/figures/markov.py --format both

# the city, on the real footprints — a few minutes
target/release/wods city data/export_Building.shp --tiles 24 --panels 8 \
    --samples 512 --out out/city.json
python3 blog/figures/city.py --format both
python3 blog/figures/city_streamlines.py --format both

# the two schematics need no inputs at all
python3 blog/figures/wake.py --format both
python3 blog/figures/panels.py --format both
```

Output lands in `blog/figures/`. `--format svg|pdf|png|both|all`, `--out DIR`,
`--theme auto|light|dark`.

* **PNG is the published form** and the only one committed, because the site's
  exporter copies whatever the post links to and needs real files in the repo.
  144 dpi, about 1300 px across, 1.6 MB for all seven. Truecolour rather than
  `png256`: a palette halves the bytes but ghostscript dithers the
  quantisation, and these figures are mostly flat bands, so the dither shows
  as a crosshatch over every one. Needs `gs` on PATH.
* **SVG** follows the reader's light/dark setting, but the vector forms run to
  4.8 MB for the same seven, since they are tens of thousands of little
  rectangles that a browser has to parse one at a time. Git-ignored.
* **PDF** is single-theme and what LaTeX wants. Git-ignored.

All three come from the same drawing code in `svgkit.py`, which needs nothing
outside the standard library except `gs` for the raster.

The prose lives in `blog/wods-explainer.md`.
