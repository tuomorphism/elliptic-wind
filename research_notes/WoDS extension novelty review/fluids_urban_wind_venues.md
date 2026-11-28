# Grid-free Monte Carlo for fluids / potential flow, fast urban-wind models, and venues for a WoDS extension

(Research notes, compiled 2026-11-28. A small budget of web searches; for limits see the Gaps sections.)

## 1. What grid-free Monte Carlo fluid / potential-flow work exists (especially exterior flow / uniform stream)?

### Takeaway
Grid-free MC fluids are an active graphics line: Rioux-Lavoie/Sugimoto et al. 2022, Sugimoto et al. 2023 walk-on-boundary, Sugimoto et al. 2024 velocity-based, and Jain et al. 2024 neural MC. Exterior or unbounded handling exists through the walk-on-boundary method and Kelvin transforms. The closest prior work is WoDS itself (Jambon, Nabizadeh, Konaković Luković, SIGGRAPH 2026). It already shows "potential flow around a real city", but it uses a bounded box with Dirichlet 0/1 data, no source term and only zero Neumann. It lists nonzero Neumann and source terms as future work. I found no paper that does a uniform-stream disturbance split phi = U·x + psi as MC variance reduction.

### Cited Findings
- **WoDS (base paper):** Jambon, Nabizadeh, Konaković Luković (MIT), "Walk on Decomposed Subdomains: A Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs", ACM TOG 45(4), Art. 132, July 2026 (SIGGRAPH 2026). The project page lists a Best Paper Award. — [Project page](https://clementjambon.github.io/wods); [PDF](https://clementjambon.github.io/wods/refs/wods.pdf)
- WoDS covers Laplace with Dirichlet and mixed Dirichlet/zero-Neumann. Its analysis states "With no source term and zero Neumann conditions (Section 3)". It reports walks of 16 steps on average versus 635 for Walk on Stars. — [WoDS PDF](https://clementjambon.github.io/wods/refs/wods.pdf); [project page](https://clementjambon.github.io/wods)
- **WoDS city/wind example (Fig. 4):** "a city-scale layout derived from real-world data" with "steady-state potential streamlines". The setup is "In all examples, we compute a potential field with Dirichlet values 0 on the left boundary, 1 on the right, and interpolated values along the horizontal axis". Figure 4 used T=96, B=8, 2500 samples per panel and took 23.2 s. Streamlines are traced with a midpoint ODE integrator. So there is no exterior/far-field formulation, no disturbance potential, and no validation against CFD or measured wind. — [WoDS PDF, Sec. 7–8](https://clementjambon.github.io/wods/refs/wods.pdf)
- **WoDS future work (verbatim):** "Extending the framework to more general boundary conditions (e.g., non-zero Neumann or Robin conditions), source terms, and broader classes of elliptic operators (e.g., spatially varying coefficients) is a natural next step." The stated limitations also include a fixed resolution-dependent discretization bias, non-symmetric sparse global matrices, and a naive operator precomputation. — [WoDS PDF](https://clementjambon.github.io/wods/refs/wods.pdf); [project page](https://clementjambon.github.io/wods)
- **Rioux-Lavoie, Sugimoto, Özdemir, Shimada, Batty, Nowrouzezahrai, Hachisuka**, "A Monte Carlo Method for Fluid Simulation", ACM TOG 41(6), 2022 (SIGGRAPH Asia 2022). It is a recursive MC estimator of the Biot–Savart law, with a stream-function formulation that handles free-slip boundaries via Walk on Spheres. It needs no global solve or boundary discretization. It also designs and compares variance-reduction schemes and uses temporal grid caching. — [PDF](https://cs.uwaterloo.ca/~thachisu/mcfluid.pdf); [UWSpace](https://uwspace.uwaterloo.ca/handle/10012/20464)
- **Sugimoto, Chen, Jiang, Batty, Hachisuka**, "A Practical Walk-on-Boundary Method for Boundary Value Problems", ACM TOG 42(4), 2023. It handles Dirichlet, Robin, Neumann and mixed conditions "for both interior and exterior problems under the same framework". — [PDF](https://cs.uwaterloo.ca/~thachisu/wob.pdf)
- **Sugimoto, Batty, Hachisuka**, "Velocity-Based Monte Carlo Fluids", SIGGRAPH 2024 Conference Papers (arXiv:2404.16274). It uses operator splitting of Navier–Stokes with a pointwise MC estimator per substep, and walk-on-boundary for projection and diffusion. It notes that the 2022 vorticity method "cannot simulate harmonic velocity components", which gives incorrect results in some scenes. — [arXiv](https://arxiv.org/abs/2404.16274); [PDF](https://cs.uwaterloo.ca/~thachisu/velmcfluid.pdf)
  - The harmonic-component point is directly relevant to the U·x term in phi = U·x + psi, since the uniform stream is a harmonic velocity component.
- **Jain, Qu, Chen, Stein**, "Neural Monte Carlo Fluid Simulation", SIGGRAPH 2024 Conference Papers, DOI 10.1145/3641519.3657438. It combines neural fields with explicitly enforced BCs and an MC pressure solver. By the authors' own account it does not reach grid-solver accuracy, but it beats prior mesh-free neural methods on intricate boundaries. — [Project](https://pranav-jain.github.io/projects/nmcfs/index.html); [SIGGRAPH archive](https://history.siggraph.org/?p=164163)
- Sugimoto's 2025 Waterloo PhD thesis consolidates the MC fluid line: WoS Navier–Stokes and Projected WoS for surface PDEs. — [UWSpace thesis PDF](https://dspacemainprd01.lib.uwaterloo.ca/server/api/core/bitstreams/ab43db46-18c1-45e9-8346-cb10657a3cd9/content)
- **Exterior / unbounded domains with WoS:** Nabizadeh, Ramamoorthi, Chern, "Kelvin Transformations for Simulations on Infinite Domains", ACM TOG 2021. It maps Laplace/Poisson on an unbounded domain to a Poisson problem on a compact region. Its motivation: plain WoS on infinite domains has spheres that grow and walks that may diverge. Nabizadeh is also a WoDS co-author. — [Project](https://cseweb.ucsd.edu/~viscomp/projects/SIG21KelvinTransform/); [PDF](https://cseweb.ucsd.edu/~ravir/KelvinMonteCarlo.pdf)
- **Math-side MC flow past obstacles:** Cherepanov & Qian, "Monte-Carlo method for incompressible fluid flows past obstacles", arXiv:2304.09152 (April 2023, physics.flu-dyn, no journal listed). It is a random-vortex representation for wall-bounded viscous flow. — [arXiv](https://arxiv.org/abs/2304.09152)
- **Other WoS-family context:**
  - Walk on Stars (Sawhney, Miller, Crane, Gkioulekas, TOG/SIGGRAPH 2023) — [NVIDIA](https://research.nvidia.com/labs/prl/publication/sawhney2023wost)
  - Boundary Value Caching (TOG 42(4) Art. 82, 2023) — [SIGGRAPH archive](https://history.siggraph.org/?p=132416)
  - Walkin' Robin (SIGGRAPH 2024 best paper) — [NVIDIA](https://research.nvidia.com/publication/2024-07_walkin-robin-walk-stars-robin-boundary-conditions)
  - "Walking on Spheres and Talking to Neighbors: Variance Reduction for Laplace's Equation" (arXiv:2404.17692) — [arXiv](https://arxiv.org/html/2404.17692v2)
  - Late-2026 arXiv items in the same space: "Walk on Multiscale Media" (arXiv 2610.35952) and "From Walks to Skeletons" (arXiv 2610.36931) — [arXiv](https://arxiv.org/pdf/2610.35952); [arXiv](https://arxiv.org/pdf/2610.36931)

### Inferences
- **Novelty of the four contributions against WoDS:**
  - Nonzero source and Neumann data (affine local operators) are explicitly flagged as open in WoDS, so this is a direct, well-motivated extension.
  - The disturbance split phi = U·x + psi is classical aerodynamics. Its use as variance reduction inside a WoS/WoDS estimator appears unpublished. It resembles control-variate ideas, so reviewers will likely ask for a comparison with Kelvin-transform or truncated-box exterior handling.
  - Mirror-ball gradients near straight walls relate to reflection and image methods. I did not search specifically for prior art on this; see Gaps.
  - WoDS already shows a "real-world city" potential-flow figure. An urban-wind demo is only novel if it adds a correct exterior/uniform-stream formulation, quantitative accuracy (against a reference solver, ideally a CFD/RANS comparison), or a scale/performance point.
- **Baselines:** panel/BEM (deterministic, exact for 2D exterior potential flow around polygons) and FEM/FDM give natural reference solutions for convergence studies.

### Gaps
- I could not verify whether any 2025–2026 SIGGRAPH/EG paper applies WoS/WoSt specifically to exterior uniform-stream potential flow. Searches found none, but a full ACM DL search was not done.
- I did not search for prior art on "mirror-ball"/reflection estimators for WoS gradients near planar walls.
- I did not check the full related-work lists of the late-2026 arXiv papers (2610.35952, 2610.36931) for overlap with the proposed contributions.

## 2. Has 2D potential flow around real building footprints been used for urban wind, and how does it compare to CFD/RANS?

### Takeaway
Fast urban-wind practice is dominated by Röckle-type diagnostic, mass-consistent models (QUIC-URB, URock), with RANS/LES (e.g., PALM) as the reference. Plain potential flow appears mainly as a crude baseline: it goes around buildings but produces no wakes. In one UAV study it added little over a log-profile wind. I found no study validating 2D potential flow on real footprints against CFD for pedestrian-level wind, so the urban demo should be framed as a qualitative or fast-screening illustration with its limitations stated.

### Cited Findings
- **Röckle-type models:** Röckle (1990) first proposed empirical laws to initialize wind around buildings. QUIC-URB is the first and "most validated" implementation, and URock (open source) reuses its zones. URock was evaluated against wind-tunnel data and QUIC-URB, with high correlation. Both "overestimate the wind speed downstream of the upwind edges of wide buildings". — [Bernard et al., GMD 16, 5703, 2023](https://gmd.copernicus.org/articles/16/5703/2023/)
- QUIC-URB (LANL) is a fast diagnostic urban wind solver, and LANL lists numerous evaluation studies. — [LANL QUIC-URB](https://www.lanl.gov/projects/quic/quicurb.shtml)
- **Potential flow as a baseline:** in a UAV energy-planning study (GeoWind2Plan, arXiv 2609.36056, 2026), the potential-flow correction made the flow pass around buildings "but has no wakes". It gave results essentially identical to a plain vertical-profile wind, because its simplified physics "cannot reproduce the complex flow structures around buildings". — [arXiv 2609.36056](https://arxiv.org/pdf/2609.36056)
- **Physics potential flow omits:** urban flow is shaped by separation, recirculation bubbles, corner vortices, street-canyon channelling and wake interactions. — [Generative Urban Flow Modeling, arXiv 2512.14725](https://arxiv.org/pdf/2512.14725)
- **Limits of 2D/planar models:** their validity depends on urban density. Sparse layouts and slender towers are dominated by 3D horseshoe vortices and roof downwash. (Source: the same search batch; attribution to a specific paper among those results was not pinned down — treat as indicative.) — [arXiv 2512.14725](https://arxiv.org/pdf/2512.14725)
- **Cost motivation:** an LES-trained U-Net surrogate cut evaluation time from ~10 h on 32 CPUs per LES to ~1 s on a GPU, illustrating how expensive the reference is. — [arXiv 2512.14725 (same batch; attribution indicative)](https://arxiv.org/pdf/2512.14725)
- **CFD reference practice (Blocken et al.):**
  - Steady RANS is the routine pedestrian-level wind (PLW) approach. LES is used less because of cost and complexity.
  - Steady RANS and wind-tunnel methods reach ~10% accuracy where amplification factors are above 1, and accuracy degrades below 1. This does not necessarily compromise comfort assessment.
  - Adherence to best-practice guidelines is "moderate to poor even in peer-reviewed papers".
  - Sources: [Blocken 2018, Building Simulation (LES vs RANS)](https://link.springer.com/article/10.1007/s12273-018-0459-3); [Blocken WES2024 keynote abstract](https://personal.soton.ac.uk/zxie/WES2024/Keynote_Abstracts/71_WES2024_Abstract_BBlocken.pdf); [Blocken 2014 JWEIA review preprint](https://lirias.kuleuven.be/bitstream/123456789/503192/1/2014_JWEIA_Blocken_Review__Preprint.pdf)
- **PLW modelling review:** 58% of surveyed urban-microclimate CFD studies did not validate against experimental data. — [Recent advances in modeling turbulent wind flow at pedestrian-level (PMC9336517)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9336517/)
- **Helsinki work:**
  - Kurppa et al. (2018) used PALM LES of city-block layouts along a planned Helsinki boulevard (Hämeenlinnanväylä). Varied building heights plus cross streets lowered mean pedestrian-level concentrations by 7–9%. — [Atmosphere 9(2), 65, 2018](https://www.mdpi.com/2073-4433/9/2/65/xml)
  - A 2023 Helsinki PALM study looked at aerosols and radiation. — [ACP 23, 9347, 2023](https://acp.copernicus.org/articles/23/9347/2023/acp-23-9347-2023.pdf)
  - A 2022 study evaluated modelled Helsinki winds against Doppler lidar. — [Meteorological Applications 2022](https://doaj.org/article/35bae342fa5f44a494641c293e812246)

### Inferences
- Potential flow is symmetric fore/aft and has no separation, wakes or channelling losses. It will tend to overpredict speed-ups at corners and in gaps, and it misses sheltered low-speed wake zones. Those low-amplification regions are exactly where even RANS is weakest.
- **Honest framing for the demo:** "fast geometric screening / visualization of blockage and channelling", not "pedestrian wind comfort". A small qualitative comparison against a RANS/LES or URock field for a few blocks would materially strengthen a CGF/EG-type paper.
- Helsinki PALM studies could provide a qualitative reference if their data are available. The Kurppa et al. 2018 boulevard dataset appears on research.fi, though I did not verify that it is openly downloadable.

### Gaps
- I found no paper that directly quantifies 2D potential flow error against CFD/RANS for real building footprints or street canyons.
- I found no specific Finnish study using the Helsinki building register footprints with potential flow.
- I did not find mass-consistent or Lattice-Boltzmann accuracy numbers specific to pedestrian level.

## 3. Venues and their norms for a short WoDS-extension paper

### Takeaway
The WoS/WoSt family is published overwhelmingly in ACM TOG (SIGGRAPH / SIGGRAPH Asia), and EGSR has had at least one WoS caching paper. An incremental extension with a demo fits a Eurographics short paper (strict 4 pages including references in 2025–2026). It would also fit a CGF/EGSR/Pacific Graphics full paper, if expanded with convergence studies and reference-solver validation, or an arXiv preprint. Full SIGGRAPH/TOG would likely want a larger conceptual step beyond the four listed items.

### Cited Findings
- **Eurographics short papers:** 2026 required papers "strictly limited to 4 pages, INCLUDING all references", and 2025 also had a 4-page maximum. EG 2027 full papers recommend up to 10 pages excluding references. I did not find the EG 2027 short-paper call (likely similar, unconfirmed). — [EG 2026 short paper instructions (SRM)](https://srmv2.eg.org/COMFy/Conference/EG_2026S/Instruction); [EG 2025 call for short papers](https://eg25.cs.ucl.ac.uk/main/callforshortpapers.html); [EG 2027 site](https://eg2027.isti.cnr.it/?p=1538)
- **WoS follow-ups in TOG/SIGGRAPH:**
  - Walk on Stars (SIGGRAPH 2023) — [NVIDIA](https://research.nvidia.com/labs/prl/publication/sawhney2023wost)
  - Boundary Value Caching (TOG 2023) — [SIGGRAPH archive](https://history.siggraph.org/?p=132416)
  - Walkin' Robin (SIGGRAPH 2024) — [NVIDIA](https://research.nvidia.com/publication/2024-07_walkin-robin-walk-stars-robin-boundary-conditions)
  - Walk-on-boundary (TOG 2023) — [PDF](https://cs.uwaterloo.ca/~thachisu/wob.pdf)
  - Velocity-based MC fluids and Neural MC fluids (both SIGGRAPH 2024 Conference Papers, i.e., the shorter conference-paper track) — [arXiv](https://arxiv.org/abs/2404.16274); [SIGGRAPH archive](https://history.siggraph.org/?p=164163)
  - Kelvin transforms (TOG 2021) — [project](https://cseweb.ucsd.edu/~viscomp/projects/SIG21KelvinTransform/)
  - WoDS (TOG 2026) — [project](https://clementjambon.github.io/wods)
- **EGSR:** Bakbouk & Peers, "Mean Value Caching for Walk on Spheres", EGSR 2023. This is cited in SIGGRAPH-archive references; its content was not verified. — [SIGGRAPH archive (citing page)](https://history.siggraph.org/?p=164162)
- **arXiv:** Several WoS extensions appeared first or only on arXiv, e.g., Projected WoS (2410.03844), implicit-surface WoSt queries (2510.07275), and the 2026 items 2610.35952 / 2610.36931. — [arXiv 2410.03844](https://arxiv.org/html/2410.03844v2); [arXiv 2510.07275](https://arxiv.org/html/2510.07275v1)
- **Evidence-quality norm in the field:** WoDS reports RMSE vs. reference, DoFs, timing tables and comparisons with WoSt and homogenization. The Neural MC paper openly states its accuracy gap to grid solvers. — [WoDS PDF](https://clementjambon.github.io/wods/refs/wods.pdf); [Neural MC project](https://pranav-jain.github.io/projects/nmcfs/index.html)

### Inferences
- **EG short paper (4 pp incl. refs):** best fit for "affine local operators + disturbance split variance reduction (2–4x std reduction) + one demo". Four pages including references leaves room for one convergence/variance plot and one urban figure, so the mirror-ball gradient may need to go to supplementary material.
- **CGF (journal or via EGSR / Pacific Graphics / SGP):** suitable if expanded with:
  - error vs. samples/resolution against a BEM/panel reference for exterior flow (e.g., the closed-form flow past a cylinder in 2D)
  - a comparison of exterior handling (truncated box vs. Kelvin transform vs. the disturbance split)
  - timings
  - SGP is a plausible geometry/PDE venue, though I did not verify its scope here.
- **JCP / SISC / Monte Carlo Methods and Applications:** these would expect rigorous analysis: variance bounds for the split, consistency of the affine operator estimates, and bias/variance convergence rates. A graphics-style demo alone would be insufficient. These norms are inferred, not checked against calls.
- **arXiv preprint:** a low-cost way to establish priority quickly, given rapid activity in late 2026.

### Gaps
- I did not retrieve official scope or expectations pages for JCP, SIAM SISC, Monte Carlo Methods and Applications, EGSR 2027 or SIGGRAPH 2027. Deadlines and page limits for 2027 are unverified.
- I did not verify whether Eurographics/CGF have published any WoS-family short papers beyond EGSR 2023.
