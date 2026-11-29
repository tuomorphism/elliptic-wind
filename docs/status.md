# Status

Where this project stands, for picking it up on another machine.
Last updated 2026-11-29.

## What exists
- **Solver crates:**
  - `wods-geom`: geometry, BVH and the shapefile loader.
  - `wods-mc`: Walk on Stars with source and wall flux, gradients and mirror balls.
  - `wods-solver`: the tiled interface solve, cache and replicate error bars.
  - `wods-wind`: RK4 streamlines.
  - `wods-cli`: the command-line tool.
- **Pages:** `viz/` builds the Helsinki Wind Field and the Walk Explorer pages (see `viz/README.md`).
- **Blog figures:** `blog/figures/` generates the explainer figures (see `blog/README.md`).
- **Math walkthrough:** six PDFs in `docs/walkthrough/pdf/`. Each marks what is derived, cited, assumed or only tested, and compares with the paper.
- **Literature review:** `docs/research/novelty-review.md`, with its source notes in
  `docs/research/notes/`.
- **The paper:** `wods.pdf` in the repo root (Jambon et al., *Walk on Decomposed Subdomains*, TOG 2026). It is git-ignored; download it separately.

## Current scene
Three buildings in Helsinki: an L-shape, a rotated slab and a staggered terrace.

```sh
target/release/wods urban data/export_Building --window 570,250,710,370 --margin 40 \
    --tile 20 --spacing 1 --samples 128 --out out/helsinki-block.json --grid 1 --pairs 512
```

Small windowed scenes are the default for experiments. The full 217-building district fits poorly next to its short, cornered façades.

## Open items, in order
1. **F1: fix the wall-flux visibility bug** (`crates/wods-mc/src/walk.rs`, around line 215).
   - Count a flux sample z only if it is visible from x:
     - when x is on a wall, require (z − x)·n_in ≥ −1e-9·|z − x|, so the walker's own face counts;
     - the ray x → z, skipping the walker's own segment, must hit nothing before z.
   - Turn `crates/wods-mc/examples/flux_visibility.rs` (thin slab, manufactured solution) into a regression test.
   - Then rerun the Helsinki scene. See walkthrough part 2.
2. **G1–G3:**
   - G1: the minimum star-radius clamp is unchecked on the Helsinki scene.
   - G2: no invertibility proof for cubic interface weights.
   - G3: no independent reference solution (FEM or boundary elements) for the urban scenes.
3. **Paper plan** (from the literature review): a Eurographics short paper on affine WoDS operators (nonzero f, h) plus the disturbance split φ = U·x + ψ, posted to arXiv early.
   - Validation needed first: a manufactured solution with f, h ≠ 0, then flow past a cylinder against the exact solution.

## Reading the paper together
We are reading the WoDS paper section by section, with questions as they come up. Covered so far:
- §3: two decompositions. Tiles have artificial Dirichlet interfaces, and Hᵢ maps Dirichlet data to the interior, with the walls built into the operator.
- The Poisson kernel as a first-exit probability density (§4.2, App. A): why it is ≥ 0 and integrates to 1, the 1D gambler's-ruin example, Kakutani's theorem, and estimating it by counting exits.

Next: §4.2, the panel discretisation, then §5.1 on absorbing Markov chains (Fig. 9).

## Done since the last update
- **F2 (closed):** the replicate error-bar doc comment in `crates/wods-solver/src/lib.rs`
  now says what the spread does and does not estimate (variance to first order; not
  the `E[Ĝ⁻¹] ≠ G⁻¹` bias, nor the interpolation bias).
- Docs reorganised: `docs/paper-map.md` maps the paper to the code and marks every
  extension; the literature review moved under `docs/research/`.

## Conventions
- **Signs and data:** −Δu = f; ∂u/∂n = h with n pointing out of the domain, into the building; obstacles are counter-clockwise.
- **Validation:** check every estimator change against a manufactured solution, not only internal consistency.
- **Pages:** run `node viz/check_page.js <page>` before publishing.
