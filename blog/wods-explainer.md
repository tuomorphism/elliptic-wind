---
title: "Wind simulation with Markov Chains"
description: "Solving a simplified model of wind with Walk on Decomposed Subdomains, a hybrid Monte Carlo and deterministic solver for elliptic PDEs."
date: 2026-11-29
draft: true
---

# Introduction

In this blog post, we will explore a very classical partial differential equation. Namely, the flow of wind. However, we don't take the very famous and classical approach of Navier-Stokes equations, but rather a simplified model, which we solve with approach from a very fresh and interesting paper called _Walk on Decomposed Subdomains: A Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs_ by Clément Jambon, Mohammad Sina Nabizadeh, and Mina Konaković Luković.

# Problem

Let's take this as our main problem of interest, we consider a two dimensional plane as our domain, $\Omega \subset \mathbb{R}^2$ with an incompressible and rotation-free "fluid" (in this case wind) flowing through it. Being rotation-free is what lets us write the velocity field $u: \Omega \to \mathbb{R}^2$ as the gradient of a potential $\phi: \Omega \to \mathbb{R}, \ \nabla \phi = u$, and being incompressible, $\nabla \cdot u = 0$, is what turns that potential into a harmonic function.

Formally, we are looking for a solution to a problem

$$
\begin{aligned}
\Delta \phi(x) &= 0, \quad x \in \Omega \\
\phi(x) &= f(x), \quad x \in \partial \Omega_D \\
\frac{\partial \phi}{\partial n_x}(x) &= 0, \quad x \in \partial \Omega_N
\end{aligned}
$$

where we have split the boundary into two parts: $\partial \Omega_D$, the outer frame of the domain where we prescribe the values ourselves, and $\partial \Omega_N$, the obstacles sitting inside it.

Essentially the equations mean that the fluid has no sources or sinks inside the domain, it respects the boundary conditions of the domain and that fluid does not collide with obstacles.

Interpreted physically, these mean in essence that the wind is streaming around obstacles, with no vortices. For simplicity, we take that the outer frame is a square $[0, L_x] \times [0, L_y]$, with lower left coordinate at the origin $(0, 0)$, and $\Omega$ is that square with the obstacles cut out of it.

Realistically, this toy model does not model an actual wind flow, but it serves as a good macro-level approximation of wind, let's say around large buildings, streets, and across the sea. The one thing worth keeping in mind throughout is that potential flow is symmetric front to back around every obstacle, so there is no wake behind anything. What we get is a picture of blockage and channelling, not of turbulence.

## Visualization of a simple result

Before any of the machinery, here is what the solver actually produces. A uniform stream enters from the left, $f(x) = U \cdot x$ on the outer frame, and we put a circle in one domain and a square in the other.

![Flow nets past a circle and a square: streamlines in blue, equipotentials in ochre](figures/flow-net.svg)

The blue curves are streamlines, the ochre ones are contours of the potential $\phi$ drawn every $0.125$. Together they form what is classically called a flow net, and the thing to notice is that the two families always cross at right angles. That is not a drawing trick, it falls straight out of $u = \nabla \phi$: the velocity points along the steepest ascent of the potential, which is by definition perpendicular to its level sets.

Reading the picture is then mostly a matter of reading the spacing. Where the equipotentials bunch up, the potential is changing quickly over a short distance, which means the wind is fast — above and below each obstacle. Where they spread apart, directly in front of and behind the obstacle, the wind has slowed almost to a standstill. The square is the more violent of the two: the flow has to turn a corner rather than follow a curve, and potential flow turns a convex corner with an infinite velocity.

Worth being precise about what is real here, since it matters later. The equipotentials are drawn directly from the solved values on the solver's own grid, nothing smoothed. The streamlines are one step removed: we take differences of the potential to get a velocity, and then integrate through that. They come out smooth because $\phi$ is smooth, not because anything has been filtered.

# Solution pipeline

## The PDE

We could spend pages and pages discussing the theory of elliptic partial differential equations. Therefore, to spare some sense of sanity, here are the main ingredients from the paper, explaining the intuitive idea and the general connections which we will exploit.

As the paper notes (Eq. 5 of the paper), the solution to such a problem in our notation can be found as

$$
\phi(x) = \int_{\partial \Omega_D} P^\Omega(x, z)f(z) \ dz
$$

where $P^\Omega(x, \cdot)$ denotes the Poisson kernel defined on the Dirichlet part of the boundary. This kernel defines a probability distribution there, and the probabilistic reading of it is the one to hold on to: $P^\Omega(x, \cdot)$ is the density of the point at which a Brownian particle released at $x$ first hits the boundary. The obstacles do not appear in the integral because nothing is absorbed on them — a particle meeting a wall reflects off it and carries on.

This Poisson kernel is not known generally for arbitrary geometries, however as the paper notes, this kernel can be approximated by running a sampler like Walk-On-Spheres or Walk-On-Stars.

We can also formalize the problem little further by considering an operator $\mathcal{H}$ which maps the boundary data $f$ to the solution

$$
(\mathcal{H}f)(x) = \int_{\partial \Omega_D} P^\Omega(x, z)f(z) \ dz
$$

this is just a fancier way of saying that the solver takes the given boundary data $f$ and maps it to the solution. However, the notion of this solution operator will come in handy when we next discuss the process of connecting this partial differential equation to Markov chains.

## The Markov Chain

Discretizing the solution operator $\mathcal{H}$ into a matrix by estimation, the paper states that

$$
H_{ij} \approx \int_{\Gamma_j}  P^\Omega(x_i, z)\ dz
$$

where $\Gamma_j$ denotes the collocation panel and $x_i$ is the discretized interior point. In other words, the operator is approximated by cutting the boundary into panels and asking, for each interior point, how much of the first-exit probability lands on each panel. In practice that is done by running a pile of walks from $x_i$ and simply counting which panel each one ended on.

Assuming that $f$ is piecewise constant across each panel, we can obtain this formula for the estimated discrete solution operator

$$
(\hat{H}f)(x_i) = \sum_{j = 1}^m H_{ij} f(z_j)
$$

for $i = 1, 2, \dots, n$ and the estimated solution operator matrix $H \in \mathbb{R}^{n \times m}$. As the paper states, this means that we can evaluate the solution for any boundary data with a simple matrix-vector product.

It is worth being honest that the piecewise constant assumption is a choice rather than a fact. Real boundary data is not constant across a panel, and collapsing it onto the panel centre is where the method picks up a bias which, unlike the Monte Carlo noise, does not shrink no matter how many walks we throw at it. Refining the panels is the only thing that helps.

Then, if we examine this approximation of the solution operator row-wise, we note that it has

$$
\begin{aligned}
H_{ij} &\geq 0 \\
\sum_{j = 1}^m H_{ij} &\approx 1
\end{aligned}
$$

for all interior points $x_i$ and the boundary faces $\Gamma_j$. Therefore, the connection can be made that $H_i$ is a probability distribution over the different faces $\Gamma_j$. This is really the hinge of the whole method, and it is worth noticing that it only holds because we estimated the row by counting: every walk ends on exactly one panel, so the counts cannot come out negative and they cannot sum to anything other than one.

There is one catch before we can make a chain out of this, and it is worth spelling out. Once we cut the domain into tiles, the cuts themselves become boundaries, and a point sitting on a boundary has already exited — there is nothing left to sample. The paper gets around this with a second, overlapping decomposition, the co-edge cover: for every interface we take the union of the two tiles sharing it, so that the interface now lies in the *interior* of that small domain. Walks started on it then have somewhere to go, and where they land gives us a row of transition probabilities onto the neighbouring interfaces.

![One row of the transition matrix beside the response of the whole domain to a single boundary panel](figures/markov.svg)

The left panel is one such row, measured from sixteen thousand walks started at the single highlighted point. All 48 targets sit inside the two tiles sharing that interface, and the probabilities sum to 1.00, with the largest single one being only 0.075 — the mass spreads out rather than concentrating anywhere. This is the local, cheap, measured object, and it is the only place Monte Carlo is involved at all.

Skipping over some of the details, stacking those rows gives us an absorbing Markov chain. Its transient states are the unknown interface values, and its absorbing states are the panels on the physical boundary, where $f$ is already known. Splitting the transition matrix into the transient-to-transient block $Q$ and the transient-to-absorbing block $R$, the value at every interface satisfies

$$
\mathbf{u}_T = Q\mathbf{u}_T + R\mathbf{f} \quad \Longleftrightarrow \quad (I - Q)\mathbf{u}_T = R\mathbf{f}
$$

where

$$
\mathbf{u}_i := \mathbb{E}[f(X_T) \mid X_0 = x_i]
$$

is the expected boundary value a walk started at interface point $x_i$ eventually lands on, for the Markov chain process $X_t$. Writing $N = (I - Q)^{-1}$, which is the fundamental matrix of the chain, the global solution operator is $\mathbf{H}_\text{global} = NR$.

The right panel of the figure above is one column of exactly that operator: we have switched on unit data at a single panel on the left edge and left every other boundary panel at zero. The response spreads out over the whole domain and bends around the obstacle, falling from $0.51$ next to the source down through four decades, which is why the colour scale there is logarithmic. The contrast between the two panels is the point of the method. On the left, one step, measured, local. On the right, every step at once, obtained not by simulating anything but by solving a sparse linear system.

That is the trade in one sentence: the deterministic solve replaces simulating the discrete walks exactly, so it contributes no variance of its own, and in exchange we accept the fixed panel bias from earlier.

One more thing is needed to get back to a picture. The chain only ever gave us values on the interfaces. The inside of each tile is filled in afterwards, by applying that tile's own tabulated operator $\hat{H}$ to the interface values now sitting on its edges — the matrix-vector product from the previous section, one per tile, all independent of each other.

## Note on discretization

There is a lot of further discussion to be had when it comes to the discretization pipeline. Essentially, each tile inherits whatever physical boundary happens to pass through it, and the cuts introduced by the decomposition become *artificial* Dirichlet boundaries — artificial in the sense that nobody prescribed values there, they are unknowns we have to solve for, but they behave like Dirichlet boundaries as far as the local walks are concerned. The Neumann conditions on the obstacles stay exactly as they were.

Practically speaking, both this implementation and the paper use a square tiling approach to the domain. However, as stressed in the paper, the method does generalize to practically any sensible tessellation procedure.

# Visually

The flow net at the top was deliberately a flattering view, because the potential is the quantity the solver actually estimates and it comes out smooth. The wind speed is a different matter: to get it we have to take differences of $\phi$, and differencing amplifies whatever noise is in there.

![Wind speed past a circle and a square, banded about the free stream](figures/gradient-field.svg)

Blue is slower than the free stream, ochre is faster. The large-scale structure is exactly what the flow net told us to expect — stagnation in front of and behind each obstacle, acceleration above and below — but now we can see the Monte Carlo underneath it. Nothing in that image is smoothed; the speckle is the honest residue of having estimated the potential by random walks and then differentiated it.

It is also a reasonable argument for why one would want the gradient estimated directly rather than differenced, which is one of the directions the paper leaves open.

# References

- Clément Jambon, Mohammad Sina Nabizadeh, Mina Konaković Luković, _Walk on Decomposed Subdomains: A Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs_, ACM Transactions on Graphics 45(4), Article 132, July 2026. [doi:10.1145/3811340](https://doi.org/10.1145/3811340), open access under CC BY 4.0. [Project page](https://clementjambon.github.io/wods).
- Mervin E. Muller, _Some continuous Monte Carlo methods for the Dirichlet problem_, 1956 — the original Walk on Spheres.
- Rohan Sawhney, Keenan Crane, _Monte Carlo Geometry Processing_, SIGGRAPH 2020.
- Rohan Sawhney, Bailey Miller, Ioannis Gkioulekas, Keenan Crane, _Walk on Stars_, SIGGRAPH 2023 — the Neumann treatment this all rests on.
- Peter G. Doyle, J. Laurie Snell, _Random Walks and Electric Networks_, 1984 — the Markov chain and potential theory correspondence.
