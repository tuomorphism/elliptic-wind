# Walk on Stars: Neumann and Source Terms; Monte Carlo Domain Decomposition and Tabulated Operators (prior art for a WoDS extension to f, h != 0)

Research date: 2026-11-28. Primary sources: the WoSt arXiv HTML (v3), the Zombie source code (cloned at commit b232b1c, dated 2026-09-01), the WoDS paper PDF (local copy `wods.pdf`, ACM TOG 45(4) Art. 132, July 2026), and arXiv abstract/HTML pages for papers from 2026 that cite it.

## Q1. How does Walk on Stars (SIGGRAPH 2023) incorporate the source f and the Neumann data h?

### Takeaway
WoSt fully supports both a source f and nonzero Neumann data h. Its recursive estimator adds two non-recursive terms at each step: a Neumann term N̂ (G^B·h at a separately sampled boundary point) and a source term Ŝ (G^B·f at an interior point). Both are restricted to the star-shaped region St(x,r), the connected component of B(x,r) ∩ Ω that contains x.

### Cited Findings
- The governing BIE (Eq. 17, Sec. 4.2) has three parts: a term in u over the spherical and Neumann parts of the star boundary, weighted by the Poisson kernel P^B; a Neumann term in h over the Neumann part of the star boundary, weighted by the ball Green's function G^B; and an interior term in f over St(x,r). On the spherical part only u is needed, because G^B vanishes there. — [Walk on Stars, arXiv 2302.11815v3](https://arxiv.org/html/2302.11815v3)
- The recursive estimator (Sec. 4.7, Eq. 21) returns g at Dirichlet ε-shell points. Otherwise it returns the next-step estimate minus the Neumann term plus the source term. N̂ and Ŝ are non-recursive (Algorithm lines 23 and 27). The appendix's interior term (Eq. 45) has the form G^B(x_k, y_{k+1}) f(y_{k+1}) / (α(x_k) p^{St}(y_{k+1})), with α = 2 on the boundary and 1 in the interior. — [WoSt arXiv HTML](https://arxiv.org/html/2302.11815v3)
- **Two separate samples (Appendix D).** "We use two separate samples x_{k+1} and z_{k+1} to estimate the first and second terms." Using the direction-sampled point x_{k+1} for the Neumann term as well would be biased, because direction sampling "never samples a point x_{k+1} on a flat Neumann boundary" when x_k lies on ∂Ω_N: the Poisson kernel is zero there, while h may not be. Reweighting by G^B/P^B also has high variance. — [WoSt arXiv HTML](https://arxiv.org/html/2302.11815v3)
- **Source sampling (Sec. 4.6).** y_{k+1} is sampled inside B(x_k, r). It reuses the ray direction v from the boundary step and draws the distance from the Green's function. If y_{k+1} lies beyond the first-hit distance along v, it is rejected as outside the star-shaped region, so f is in effect set to zero outside St. — [WoSt arXiv HTML](https://arxiv.org/html/2302.11815v3)
- Sec. 7 lists Robin conditions among the limitations. Walkin' Robin (Miller et al. 2024) later added them, and Zombie implements both papers. — [WoSt arXiv HTML](https://arxiv.org/html/2302.11815v3); [Zombie walk_on_stars.h header](https://github.com/rohan-sawhney/zombie/blob/main/include/zombie/point_estimation/walk_on_stars.h)

### Inferences
- In WoSt the source and Neumann contributions are additive, non-recursive terms carried along with the walk's throughput. This is exactly the affine structure u = (boundary operator)·g + (source/Neumann response) that a tabulated local operator would have to capture. WoSt itself never phrases it as an operator, though.

### Gaps
- The full text of Eq. 21 and Sec. 4.4.1 came through a summarizing fetch, so the equation should be checked verbatim against the PDF before it is quoted in a paper.

## Q2. How is the Neumann term sampled inside the star-shaped region, and is visibility enforced? What does Zombie do?

### Takeaway
Yes, visibility is enforced. The paper samples z_{k+1} on the Neumann boundary by hierarchical BVH importance sampling, restricted to BVH nodes whose bounds intersect the ball. h(z) is counted only if z lies in the star-shaped Neumann part: inside the ball radius and with an unoccluded line of sight from x_k. Zombie does the same: it samples by BVH traversal of a sphere query (`sampleReflectingBoundary`), then rejects the sample unless `distToSample < starRadius` and `!intersectsWithReflectingBoundary(x, z)`, which is an FCPW `hasLineOfSight` test. Ignoring visibility would add h from hidden boundary parts that are not in St and so bias the estimate.

### Cited Findings
- Sec. 4.5: z_{k+1} is sampled on the Neumann boundary, and h(z_{k+1}) is added only if z lies in the star-shaped Neumann part. Sampling the whole boundary uniformly gives high variance, and rejection sampling is "prohibitively expensive." — [WoSt arXiv HTML](https://arxiv.org/html/2302.11815v3)
- Sec. 5.2 uses hierarchical importance sampling over the BVH. At each node it picks a random child whose bounding box intersects the star-shaped region (ball), weights children by the free-space Green's function, and samples leaf triangles uniformly by area. Appendix E, Algorithm 6 (`SampleTriangleInSphere`) tests `IntersectTriangleSphere(t, x, r)`. Algorithm 5 (`NeumannBoundarySample`) returns `pdf_t · pdf_z`. — [WoSt arXiv HTML](https://arxiv.org/html/2302.11815v3)
- Algorithm line 22 keeps the Neumann sample only if the ray from x to z is not blocked by the Neumann boundary, which is an explicit visibility check. — [WoSt arXiv HTML](https://arxiv.org/html/2302.11815v3)
- **Hidden boundary and bias (Sec. 4.4.1 and Appendix C).** "the BIE has no visibility term". Branching over all ray intersections grows exponentially, and picking one random intersection gives "extremely high variance" because "the Poisson kernel alternates sign along consecutive intersection points". "using just the first intersection leads to a biased estimator" unless the region is shrunk. Appendix C explains the bias with "crepuscular rays": the boundary of the visible region contains segments along silhouette-tangent rays, where the normal derivative would be unknown. The fix is to shrink the radius to min(d_Dirichlet, d_silhouette), so the region B(x, r) ∩ Ω contains no crepuscular rays. "using just the first intersection then evades the aforementioned problems." — [WoSt arXiv HTML](https://arxiv.org/html/2302.11815v3)
- **Zombie, Neumann term** (`WalkOnStars::computeReflectingBoundaryContribution`, walk_on_stars.h lines 190–250). It calls `queries.sampleReflectingBoundary(currentPt, starRadius, rand, sample)`. It then accepts only if `boundarySample.pdf > 0 && distToSample < starRadius && !queries.intersectsWithReflectingBoundary(currentPt, sample.pt, currentNormal, sampleNormal, onReflectingBoundary, true)`. The accepted contribution is `throughput * alpha * G(max(rClamp, dist)) * h / pdf`, with alpha = 2 on the boundary and 1 otherwise. The code comment reads: "compute the non-zero reflecting boundary contribution inside the star-shaped region (defined to be zero outside this region)". Here h comes from `pde.robin(...)`, so the same code path serves Neumann and Robin. — [Zombie source](https://github.com/rohan-sawhney/zombie/blob/main/include/zombie/point_estimation/walk_on_stars.h)
- **Zombie, sampler and visibility** (fcpw_geometric_queries.h ~L1218–1243). `sampleReflectingBoundary` runs an FCPW `intersect(BoundingSphere(x, r²), interaction, randNums, branchTraversalWeight)`. This is a stochastic BVH traversal restricted to the sphere, with a user-supplied branch weight, and the pdf is returned in `interaction.d`. `intersectsWithReflectingBoundary` is `!aggregate->hasLineOfSight(p1, p2)`, with both endpoints offset along their normals. — [Zombie fcpw_geometric_queries.h](https://github.com/rohan-sawhney/zombie/blob/main/include/zombie/utils/fcpw_geometric_queries.h)
- **Zombie, source term** (`computeSourceContribution`). It calls `greensFn->sampleVolume(direction, rng, r, pdf)`, using the same direction as the walk step, and accepts only if `sourceRadius <= intersectionDist`, the first-hit distance. The contribution is `throughput * greensFn->norm() * f(y)`: importance sampling by G cancels everything except the Green's function norm. The code comment reads: "compute the source contribution inside the star-shaped region; define the source value to be zero outside this region". — [Zombie source](https://github.com/rohan-sawhney/zombie/blob/main/include/zombie/point_estimation/walk_on_stars.h)
- Zombie's reverse walk solver also checks visibility: "ensure evaluation points are visible from current random walk position" (reverse_walk_solver.h L244). — [Zombie reverse_walk_solver.h](https://github.com/rohan-sawhney/zombie/blob/main/include/zombie/variance_reduction/reverse_walk_solver.h)

### Inferences
- Visibility enforcement is standard practice in both the paper and the reference code. An extension that samples Neumann points within a ball must also restrict to St(x,r) (ball ∩ line-of-sight) to stay unbiased. Treating visibility checking as a novelty would therefore not hold up; reproducing it is required for correctness.
- Because the source sample reuses the step direction and is accepted only within the first-hit distance, it lies inside St automatically, with no separate visibility ray needed. The Neumann sample is drawn independently of the step direction, so it needs an explicit visibility ray.
- In a tiled decomposition the "star" also has to be clipped at the artificial subdomain interfaces, which are Dirichlet for the local problem. In WoSt the star radius is capped by the distance to the Dirichlet boundary, so an extension inherits this automatically if tile edges are treated as Dirichlet in the local WoSt.

### Gaps
- I did not check Zombie's default `branchTraversalWeight`, so I can't say whether it is Green's-function-based as in the paper.
- Walkin' Robin (2024) presumably uses the same boundary sampler for Robin, since Zombie shares the code path. I did not read the paper itself.

## Q3. Follow-ups and alternatives: Walk on Boundary, Robin, Velocity-based MC fluids, hidden boundaries

### Takeaway
Walk on Boundary (Sugimoto et al. 2023) handles Dirichlet, Neumann, Robin and mixed conditions natively through boundary integral formulations. It has no star or visibility construction of the WoSt kind, but it is restricted to certain PDE classes. Walkin' Robin (Miller et al. 2024) extends WoSt to Robin conditions. The only explicit hidden-boundary bias analysis found is WoSt's own Appendix C.

### Cited Findings
- Sugimoto, Chen, Jiang, Batty, Hachisuka, "A Practical Walk-on-Boundary Method for Boundary Value Problems," ACM TOG 42(4), Aug 2023. It is grid-free, handles Dirichlet/Neumann/Robin/mixed conditions for interior and exterior domains, and is closer to light transport, allowing bidirectional estimators, MIS and MCMC. — [arXiv 2305.04403](https://arxiv.org/pdf/2305.04403); [UWSpace](https://uwspace.uwaterloo.ca/handle/10012/20015)
- Velocity-Based Monte Carlo Fluids (Sugimoto et al., 2024) also exists in this line. — [arXiv 2404.16274](https://arxiv.org/pdf/2404.16274)
- WoDS cites WoSt and Walkin' Robin [Miller et al. 2024] as the source of Neumann and Robin support in WoS. — [WoDS PDF](https://clementjambon.github.io/wods/refs/wods.pdf)

### Inferences
- Walk on Boundary is a different estimator family. It does not supply a decomposed or tabulated operator with source and Neumann data.

### Gaps
- I did not read the full Walk on Boundary or Velocity-based fluids texts, so their exact handling of source and Neumann terms is unverified here. I did not fetch Sabelfeld's classical walk-on-boundary literature.

## Q4. Monte Carlo domain decomposition and tabulated or cached operators: do any handle source or Neumann data?

### Takeaway
Probabilistic Domain Decomposition (Acebrón et al. 2005+) uses MC at a few interface points, then deterministic subdomain solves, and it handles Poisson/Helmholtz with sources. But it tabulates no operator: MC estimates interface values for one specific right-hand side. WoDS (2026) tabulates operators but is explicitly f = 0, h = 0. Of the recent follow-ups (Oct 2026 arXiv), "From Walks to Skeletons" adds Poisson source terms to reusable walk graphs, but not Neumann data and not a decomposed affine operator. "Walk on Multiscale Media" is homogeneous and Dirichlet-only. I found no work combining tabulated local MC operators with nonzero f and h as affine operators.

### Cited Findings
- **Acebrón, Busico, Lanucara, Spigler (2005).** "Probabilistically induced domain decomposition methods for elliptic boundary-value problems," J. Comput. Phys., DOI 10.1016/j.jcp.2005.04.014. MC/QMC estimates a few interfacial values in 2D, interpolation gives boundary data for decoupled subproblems, and any deterministic solver handles each subdomain. "Examples concern Helmholtz and Poisson equations", and the abstract notes these are harder than homogeneous problems without potential or source. — [UC3M page](https://numa.uc3m.es/publication/acebron-2005421/)
- There are related PDD papers: SIAM 2005 (MC and QMC), "A New Probabilistic Approach to the Domain Decomposition Method" (2007), and a multigrid-like PDD with control variates (Bernal & Acebrón, arXiv 1512.02818). — [UC3M 2006440](https://numa.uc3m.es/publication/acebron-2006440/); [UC3M 2007473](https://numa.uc3m.es/publication/acebron-2007473/); [arXiv 1512.02818](https://ar5iv.labs.arxiv.org/html/1512.02818); [DD16 proceedings](https://cims.nyu.edu/dd16/proceedings/acebron_contributed_10.pdf)
- **WoDS scope (2026).** "With no source term and zero Neumann conditions (Section 3), the solution of Problem (1) admits the representation u(x) = ∫ P^Ω(x,z) g(z) dz (5)". The paper also states: "although we restrict our treatment to zero-Neumann conditions, we view its extension to more general boundary conditions as a promising direction for future work." Future work in Sec. 8: "Extending the framework to more general boundary conditions (e.g., non-zero Neumann or Robin conditions), source terms, and broader classes of elliptic operators (e.g., spatially varying coefficients) is a natural next step." — [WoDS PDF](https://clementjambon.github.io/wods/refs/wods.pdf) (local copy `wods.pdf`)
- **WoDS related-work positioning.**
  - Caching and variance-reduction methods (BVC [Miller et al. 2023], Bakbouk & Peers 2023, Zhou et al. 2025, neural caches [Li et al. 2023], Gaussian mixtures [Lu et al. 2025], correlated walks [Bao et al. 2025]) "reduce variance for a single solution given specific boundary data and geometry, requiring full recomputation when either changes".
  - Qi et al. [2022] approximate Poisson kernels with "a biased finite-difference approximation arising from the use of reverse walks"; WoDS instead uses unbiased forward exit statistics.
  - Tabulated first-passage kernels: Given et al. 1997; Hwang et al. 2001; Hwang & Mascagni 2003.
  - Closed-form kernels via conformal maps: Himmler & Günther 2025; Han, Rasila, Sottinen 2025.
  - Rendering analogs: Blumer et al. 2016 ASO; Zhao et al. 2013 flux transfer matrices / "Monte Carlo matrix inversion".
  - Non-overlapping DD (Liu et al. 2016) and overlapping DD (Sellán et al. 2019) with grid-based couplings. Martinsson 2015/2019 hierarchical bases are named as future structure.

  — [WoDS PDF](https://clementjambon.github.io/wods/refs/wods.pdf)
- WoDS's operator matrix H: "Row-wise, H_ij represents first-passage probabilities from x_i to the boundary; column-wise, H_ij gives the interior response to a unit source at z_j" (Fig. 8). Here "source" means a unit boundary datum on panel z_j, not a volumetric f. — [WoDS PDF](https://clementjambon.github.io/wods/refs/wods.pdf)
- WoDS Appendix D defines ∇·K∇u = f only for the periodic-homogenization baseline. It is not part of the solver. — [WoDS PDF](https://clementjambon.github.io/wods/refs/wods.pdf)
- **Liao, Wu, Li, "From Walks to Skeletons: A Reusable Transport Architecture for Interactive Monte Carlo PDE Solvers"** (arXiv 2610.36931, 27 Oct 2026). Sec. 3.4 extends the skeletons to Poisson: "Source leaves supply f(y_k) and do not continue walking", and "Changing either field therefore requires only new terminal values". The setup is Dirichlet-only ("domain with Dirichlet boundary data g"), and Neumann appears only in related work. It cites WoDS as coupling "reusable first-passage operators via sparse deterministic systems" and contrasts its own method as working "without fixed probes or discretized interfaces". The hub estimator (Sec. 4.2) is written only in terms of boundary continuations. — [arXiv 2610.36931](https://arxiv.org/html/2610.36931)
- **Liao & Li, "Walk on Multiscale Media: Compiling Editable and Composable Transport Medium Prefabs for Monte Carlo PDE Solvers"** (arXiv 2610.35952, 24 Oct 2026). Interior equations "follow from the homogeneous discrete PDE", the boundary condition is Dirichlet (u|∂K = g), and the prefab tuple has no source-response component. It mentions a Green operator G_K = H_ii⁻¹ that maps "interior source terms to solutions with zero boundary values", but does not use it for f-dependent outputs. It cites WoDS. — [arXiv 2610.35952](https://arxiv.org/html/2610.35952)
- "Walk-on-Ambient-Patch" (arXiv 2610.15573) also cites WoDS, describing it as coupling MC local solution operators to a deterministic global solve. It concerns projected WoS on surfaces. — [arXiv 2610.15573](https://arxiv.org/html/2610.15573)
- WoSt itself mentions that sample reuse "may open the door to domain decomposition strategies … for domains with thin features" (Sec. 7). — [WoSt arXiv HTML](https://arxiv.org/html/2302.11815v3)
- Other papers surfaced in searches and relevant as background: Grid-Free MC for spatially varying coefficients (Sawhney et al. 2022), [arXiv 2201.13240](https://arxiv.org/pdf/2201.13240); Monte Carlo Steklov operators (arXiv 2606.05581), [link](https://arxiv.org/pdf/2606.05581); and Walk-on-Subdomains geometry entrapment (Keyrouz, Hamlin, Thrasher, Mascagni 2019, a different "subdomain" notion from electrostatics), [NIST](https://www.nist.gov/publications/geometry-entrapment-walk-subdomains).

### Inferences
- The gap the extension fills is narrow but real. As of Nov 2026, no work found tabulates per-subdomain MC operators in affine form, u_local = H·g_interface + c(f, h), coupled through a global interface Markov chain or linear system. WoDS names exactly this as future work.
- **Closest prior art for source handling:**
  - PDD (Acebrón et al.) handles sources but has no tabulated operator. Its subdomain solves are deterministic, so sources are handled there in the usual way.
  - From Walks to Skeletons handles sources as separate "leaves", a linear superposition structurally analogous to an affine offset. But it has no Neumann data and no tiled interface Markov chain.
- In the absorbing-chain view, the affine offset corresponds to a per-state "reward" or "running cost" vector. The discrete system becomes (I − Q)u = R·g + c, a standard Markov-chain potential-theory result (Doyle & Snell, cited by WoDS). Reviewers will likely see that step as natural. The novelty would rest on the MC estimation of c per co-edge/tile, which needs the WoSt N̂/Ŝ terms with visibility, and on variance and bias analysis.
- BVC (Miller et al. 2023) and Qi et al. 2022 reverse-walk splatting are point-solution caches tied to specific data, per WoDS's own characterization. They are not reusable affine operators.

### Gaps
- I did not verify whether BVC (Miller, Sawhney, Crane, Gkioulekas 2023), neural caches (Li et al. 2023) or Qi et al. 2022 explicitly support source and Neumann terms. I believe BVC supports Poisson sources through the walk estimates, but did not confirm it in this session.
- I did not retrieve how PDD treats the source term in the interface MC estimate; it is presumably Feynman–Kac/WoS with source integration. That needs the J. Comput. Phys. full text.
- I did not access the Google Scholar citation list for WoDS. Citing works were found by web search only, so others may exist (e.g., SIGGRAPH Asia 2026 papers not on arXiv).
- I did not find any "Walk on Spheres with tabulation" or kinetic-tabulation work beyond the first-passage tabulation literature WoDS cites (Given 1997; Hwang & Mascagni 2001/2003).
