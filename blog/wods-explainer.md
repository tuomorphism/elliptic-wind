---
title: "Wind simulation with Markov Chains"
description: "Solving a simplified model of wind with Walk on Decomposed Subdomains, a hybrid Monte Carlo and deterministic solver for elliptic PDEs."
date: 2026-11-29
draft: true
---

# Introduction

In this blog post, we will explore a very classical partial differential equation. Namely, the flow of wind. However, we don't take the very famous and classical approach of Navier-Stokes equations, but rather a simplified model, which we solve with approach from a very fresh and interesting paper called _Walk on Decomposed Subdomains: A Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs_ by Clément Jambon, Mohammad Sina Nabizadeh, and Mina Konaković Luković.

# Problem

Let's take this as our main problem of interest, we consider a two dimensional plane as our domain, $\Omega \subset \mathbb{R}^2$ with an incompressible and rotation-free "fluid" (in this case wind) flowing through it. Therefore, the function is a vector field $u: \Omega \to \mathbb{R}^2$ which we can express as the gradient of a potential $\phi: \Omega \to \mathbb{R}, \ \nabla \phi = u$. The potential exists because the flow is rotation-free, and it is harmonic because the flow is incompressible, $\nabla \cdot u = 0$.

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

Realistically, this toy model does not model an actual wind flow, but it serves as a good macro-level approximation of wind, let's say around large buildings, streets, and across the sea. One caveat, since it comes back later: potential flow is symmetric front to back around every obstacle, so there are no wakes in any of these pictures. Essentially we get blockage and channelling, and nothing about turbulence.

![Potential flow past a cylinder beside a sketch of the separated flow it leaves out](figures/wake.svg)

The left panel is what our model gives for a cylinder, and the right one is roughly what happens once viscosity is in play. The flow separates somewhere around the shoulders and closes into a recirculating region behind the body, and the potential model has no way of producing that, which is why the left panel looks the same upstream and downstream. The right panel is a sketch rather than a simulation, there is no Navier-Stokes solver anywhere in this project, so it is the shape of the difference that is meant to be read and not the details of it. Practically speaking, anything the model says downstream of an obstacle should be treated with suspicion.

## Visualization of a simple result

Before getting into the machinery, here is what the solver produces. A uniform stream enters from the left, so $f(x) = U \cdot x$ on the outer frame, and we put a circle in one domain and a square in the other.

![Flow nets past a circle and a square: streamlines in blue, equipotentials in ochre](figures/flow-net.svg)

The blue curves are streamlines and the ochre ones are contours of the potential $\phi$, drawn every $0.125$. Together they form what is classically called a flow net. The two families cross at right angles everywhere, which follows directly from $u = \nabla \phi$, since the velocity points along the steepest ascent of the potential and that direction is perpendicular to its level sets.

Most of the information is in the spacing. Where the equipotentials bunch up, the potential changes quickly over a short distance, so the wind is fast, which happens above and below each obstacle. Where they spread apart, in front of and behind the obstacle, the wind has slowed almost to a standstill. The square does this more sharply than the circle, since the flow has to turn a corner instead of following a curve, and potential flow turns a convex corner with an infinite velocity.

A note on what is actually being plotted, since it matters later. The equipotentials come straight from the solved values on the solver's own grid, with no smoothing. The streamlines are one step removed: we take differences of the potential to get a velocity and then integrate through that. They come out smooth because $\phi$ is smooth, not because anything has been filtered.

# Solution pipeline

## The PDE

We could spend pages and pages discussing the theory of elliptic partial differential equations. Therefore, to spare some sense of sanity, here are the main ingredients from the paper, explaining the intuitive idea and the general connections which we will exploit.

As the paper notes (Eq. 5 of the paper), the solution to such a problem in our notation can be found as

$$
\phi(x) = \int_{\partial \Omega_D} P^\Omega(x, z)f(z) \ dz
$$

where $P^\Omega(x, \cdot)$ denotes the Poisson kernel defined on the Dirichlet part of the boundary. This kernel defines a probability distribution there. Probabilistically, $P^\Omega(x, \cdot)$ is the density of the point where a Brownian particle released at $x$ first hits the boundary. The obstacles do not show up in the integral at all, since nothing is absorbed on them, a particle meeting a wall just reflects and carries on.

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

where $\Gamma_j$ denotes the collocation panel and $x_i$ is the discretized interior point. In other words, the operator is approximated by cutting the boundary into panels and asking, for each interior point, how much of the first-exit probability lands on each panel. Practically speaking this is done by running a large number of walks from $x_i$ and counting which panel each one ends on.

Assuming that $f$ is piecewise constant across each panel, we can obtain this formula for the estimated discrete solution operator

$$
(\hat{H}f)(x_i) = \sum_{j = 1}^m H_{ij} f(z_j)
$$

for $i = 1, 2, \dots, n$ and the estimated solution operator matrix $H \in \mathbb{R}^{n \times m}$. As the paper states, this means that we can evaluate the solution for any boundary data with a simple matrix-vector product.

Then, if we examine this approximation of the solution operator row-wise, we note that it has

$$
\begin{aligned}
H_{ij} &\geq 0 \\
\sum_{j = 1}^m H_{ij} &\approx 1
\end{aligned}
$$

for all interior points $x_i$ and the boundary faces $\Gamma_j$. Therefore, the connection can be made that $H_i$ is a probability distribution over the different faces $\Gamma_j$. Both properties come for free from counting, since every walk ends on exactly one panel. What they cost us is the piecewise constant assumption that got us here, because collapsing the data onto panel centres is a bias that stays put however many walks we run, and only finer panels remove it.

One catch remains before this is a chain. The cuts we made are themselves boundaries, and a walk starting on a boundary has already finished, so there is nothing to sample. The fix is a second, overlapping decomposition called the co-edge cover: we take the two tiles sharing an interface together, and that interface then sits in the interior of the pair.

![Walks from a point on a shared interface, with their exits tallied into the panels around it](figures/panels.svg)

Walks started on the interface now have somewhere to go, and tallying where they land, panel by panel, is exactly the row above.

![One row of the transition matrix beside the response of the whole domain to a single boundary panel](figures/markov.svg)

The left panel below is the same thing on the real geometry, one row measured from sixteen thousand walks started at the highlighted point. All 48 targets sit inside the two tiles sharing that interface, the probabilities sum to 1.00, and the largest single one is only 0.075, so the mass spreads out rather than concentrating anywhere. Everything stochastic in the method happens at this level, inside one pair of tiles at a time.

Skipping over some of the details, stacking those rows gives us an absorbing Markov chain. Its transient states are the unknown interface values, and its absorbing states are the panels on the physical boundary, where $f$ is already known. Splitting the transition matrix into the transient-to-transient block $Q$ and the transient-to-absorbing block $R$, the value at every interface satisfies

$$
\mathbf{u}_T = Q\mathbf{u}_T + R\mathbf{f} \quad \Longleftrightarrow \quad (I - Q)\mathbf{u}_T = R\mathbf{f}
$$

where

$$
\mathbf{u}_i := \mathbb{E}[f(X_T) \mid X_0 = x_i]
$$

is the expected boundary value that a walk started at interface point $x_i$ ends up with, for the Markov chain process $X_t$. Writing $N = (I - Q)^{-1}$, which is the fundamental matrix of the chain, the global solution operator is $\mathbf{H}_\text{global} = NR$.

The right panel of the figure is one column of exactly that operator. We have switched on unit data at a single panel on the left edge and left every other boundary panel at zero. The response spreads over the whole domain and bends around the obstacle, falling from $0.51$ next to the source down through four decades, which is why that colour scale is logarithmic. Essentially both panels show the same operator, one at the level of a single step which we measured with walks, and the other with all of the steps already composed, which we never simulated but got out of a sparse linear solve.

The trade here is that the deterministic solve replaces simulating the discrete walks exactly, so it contributes no variance of its own, and in exchange we accept the fixed panel bias from earlier.

The chain only ever gives us values on the interfaces, so one step is still missing. The inside of each tile is filled in afterwards by applying that tile's own tabulated operator $\hat{H}$ to the interface values now sitting on its edges, which is the matrix-vector product from the previous section, one per tile and all independent of each other.

## Note on discretization

There is a lot of further discussion to be had when it comes to the discretization pipeline. Essentially, each tile inherits whatever physical boundary happens to pass through it, and the cuts introduced by the decomposition become artificial Dirichlet boundaries. They are artificial in the sense that nobody prescribed values there, they are unknowns we have to solve for, but as far as the local walks are concerned they behave like Dirichlet boundaries. The Neumann conditions on the obstacles stay exactly as they were.

Practically speaking, both this implementation and the paper use a square tiling approach to the domain. However, as stressed in the paper, the method does generalize to practically any sensible tessellation procedure.

This post glosses over most of the rest of it, so here is at least what is being skipped. There are two resolutions to pick rather than one, the number of tiles and the number of panels along each tile edge, and they do not behave the same way even when their product is held fixed. Panels that land inside an obstacle, or too close to one, have to be dropped, and walks that end on them get remapped to a valid neighbour, which is a small source of bias of its own. The walks also stop in a thin shell around the boundary rather than exactly on it, and that shell has to be rescaled per tile, since otherwise small tiles absorb every walk the moment it starts. None of it changes the shape of the argument above, but it is where most of the care goes in an implementation.

# Visually

The flow net at the top is a fairly flattering view, since the potential is the quantity the solver estimates and it comes out smooth. The wind speed is a different matter, because to get it we have to take differences of $\phi$, and differencing amplifies whatever noise is in there.

![Wind speed past a circle and a square, banded about the free stream](figures/gradient-field.svg)

Blue is slower than the free stream and ochre is faster. The large-scale structure is the same thing the flow net showed, stagnation in front of and behind each obstacle and acceleration above and below, but now the Monte Carlo is visible underneath it. Nothing in the image is smoothed, so the speckle is just what is left over from estimating the potential with random walks and then differentiating it.

This is also a decent argument for estimating the gradient directly instead of differencing it, which the paper does not do, but other work in the Walk on Spheres family does.

# References

- Clément Jambon, Mohammad Sina Nabizadeh, Mina Konaković Luković, _Walk on Decomposed Subdomains: A Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs_, ACM Transactions on Graphics 45(4), Article 132, July 2026. [doi:10.1145/3811340](https://doi.org/10.1145/3811340), open access under CC BY 4.0. [Project page](https://clementjambon.github.io/wods).
- Mervin E. Muller, _Some continuous Monte Carlo methods for the Dirichlet problem_, 1956. The original Walk on Spheres.
- Rohan Sawhney, Keenan Crane, _Monte Carlo Geometry Processing_, SIGGRAPH 2020.
- Rohan Sawhney, Bailey Miller, Ioannis Gkioulekas, Keenan Crane, _Walk on Stars_, SIGGRAPH 2023. The Neumann treatment this all rests on.
- Peter G. Doyle, J. Laurie Snell, _Random Walks and Electric Networks_, 1984. The Markov chain and potential theory correspondence.
