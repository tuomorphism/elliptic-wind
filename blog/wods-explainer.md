---
title: "Wind simulation with Markov Chains"
description: "Solving a simplified model of wind with Walk on Decomposed Subdomains, a hybrid Monte Carlo and deterministic solver for elliptic PDEs."
publishDate: 2026-11-29
draft: false
tags: ["monte-carlo", "pde", "rust", "simulation"]
---

# Wind simulation with Markov Chains

# Introduction

In this blog post, we will explore a very classical partial differential equation. Namely, the flow of wind. However, we don't take the very famous and classical approach of Navier-Stokes equations, but rather a simplified model, which we solve with approach from a very fresh and interesting paper called _Walk on Decomposed Subdomains: A Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs_ by Clément Jambon, Mohammad Sina Nabizadeh, and Mina Konaković Luković [1].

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

where the boundary is split into two parts: $\partial \Omega_D$, the outer frame of the domain where we prescribe the values ourselves, and $\partial \Omega_N$, the obstacles sitting inside it. For simplicity, we take that the domain is a square $[0, L_1] \times [0, L_2]$, with lower left coordinate at the origin $(0, 0)$, and $\Omega$ is that square with the obstacles cut out of it. We write $x = (x_1, x_2)$ throughout, so a point and its two coordinates carry the same letter.

Interpreted physically, the equations state that the wind is streaming around obstacles, with no vortices. Furthermore, the amount of fluid stays constant, and outside of the domain the fluid behaves in a very simple manner, stated by our boundary condition. Realistically, this toy model does not model an actual wind flow, but it serves as a good macro-level approximation of wind, let's say around large buildings, streets, and across the sea.

![Potential flow past a cylinder beside a sketch of the separated flow it leaves out](figures/wake.png)

The right panel is how a real fluid actually behaves, the flow separates near the shoulders and recirculates behind the body. Our only potential flow model has no way of producing this, so our solution comes out identical upstream and downstream.

# A first look at the result

Before getting into the details of the paper, here is what the implemented solver produces. Let $U \in \mathbb{R}^2$ be a constant free-stream velocity, and prescribe on the outer frame

$$
f(x) = U \cdot x = U_1 x_1 + U_2 x_2
$$

where $U \cdot x$ is the ordinary dot product of the velocity with the position. This is what makes the stream uniform: $\nabla (U \cdot x) = U$, so with the obstacles taken away the wind would be exactly $U$ at every point of the domain. Here we take $U = (1, 0)$, so the wind enters from the left at unit speed, and we put a circle in one domain and a square in the other.

![Flow nets past a circle and a square: streamlines in blue, equipotentials in ochre](figures/flow-net.png)

Streamlines and equipotentials together make what is classically called a flow net, and the two families always cross at right angles since $u = \nabla \phi$. Most of the information is in the spacing: tight contours above and below each obstacle mean fast wind, wide gaps in front of and behind it mean the flow has nearly stopped. Note that in the square case we have these "singularities" in the equipotentials due to the straight corners.

# How to find the wind?

Let us now cover the main ideas of the paper with some formalism but mostly concentrating on getting the general picture.

## From the PDE to a matrix

We could spend pages and pages discussing the theory of elliptic partial differential equations. Therefore, to spare some sense of sanity, here are the main ingredients from the paper, explaining the intuitive idea and the general connections which we will exploit.

As the paper notes (Eq. 5 of [1]), the solution to such a problem in our notation can be found as

$$
\phi(x) = \int_{\partial \Omega_D} P^\Omega(x, z)f(z) \ dz
$$

where $P^\Omega(x, \cdot)$ denotes the Poisson kernel defined on the Dirichlet part of the boundary. This kernel defines a probability distribution there. Probabilistically, $P^\Omega(x, \cdot)$ is the density of the point where a Brownian particle released at $x$ first hits the boundary, its first-exit distribution. The obstacles do not show up in the integral at all, since nothing is absorbed on them, a particle meeting a wall just reflects and carries on.

This Poisson kernel is not known generally for arbitrary geometries, however as the paper notes, it can be approximated by running a sampler like Walk-On-Spheres [2, 3] or Walk-On-Stars [4]. Writing the same thing as an operator $\mathcal{H}$ which maps the boundary data $f$ to the solution,

$$
(\mathcal{H}f)(x) = \int_{\partial \Omega_D} P^\Omega(x, z)f(z) \ dz
$$

is just a fancier way of saying that the solver takes the given boundary data $f$ and maps it to the solution. The reason for writing it this way is that an operator is a thing we can discretize into a matrix.

Doing that, the paper states that

$$
H_{ij} \approx \int_{\Gamma_j}  P^\Omega(x_i, z)\ dz
$$

where $\Gamma_j$ denotes the collocation panel and $x_i$ is the discretized interior point. In other words, we cut the boundary into panels and ask, for each interior point, how much of that first-exit probability lands on each panel. Practically speaking this is done by running a large number of walks from $x_i$ and counting which panel each one ends on.

Assuming that $f$ is piecewise constant across each panel, and collecting the panel values into a vector $\mathbf{f} \in \mathbb{R}^m$, we get

$$
\phi(x_i) \approx (\mathbf{H}\mathbf{f})_i = \sum_{j = 1}^m H_{ij} f(z_j)
$$

for $i = 1, 2, \dots, n$ and the estimated solution operator $\mathbf{H} \in \mathbb{R}^{n \times m}$, so the solution for any boundary data is a simple matrix-vector product. Examining it row-wise, we note that

$$
\begin{aligned}
H_{ij} &\geq 0 \\
\sum_{j = 1}^m H_{ij} &\approx 1
\end{aligned}
$$

for all interior points $x_i$ and the boundary faces $\Gamma_j$. Therefore, the connection can be made that the $i$-th row of $\mathbf{H}$ is a probability distribution over the different faces $\Gamma_j$. Both follow from each walk ending on exactly one panel. The piecewise constant assumption is not free though, since collapsing the data onto panel centres biases the result, and that bias does not go away with more walks, only with finer panels.

## Cutting the domain into tiles

So far this is one domain with one matrix, and the walks still have to cross the whole thing, which is exactly where plain Monte Carlo gets expensive. The decomposition cuts $\Omega$ into non-overlapping tiles,

$$
\mathcal{D} = \{\Omega_i\}_{i \in I}, \qquad \Omega = \bigsqcup_{i \in I} \Omega_i
$$

and the boundary of each tile splits in two,

$$
\partial \Omega_i = \partial \Omega_{i,D} \sqcup \partial \Omega_{i,N}
$$

where $\partial \Omega_{i,N}$ is whatever physical obstacle falls inside that tile, and $\partial \Omega_{i,D}$ collects the physical Dirichlet boundary together with the cuts the decomposition introduced. Those cuts are the interfaces, they don't have prescribed values so they are unknowns we have to solve for.

However, an interface is a boundary of both tiles sharing it, and a walk starting on a boundary has already exited. The co-edge cover is a second decomposition, this time overlapping, which for the interface $e$ shared by $\Omega_{i(e)}$ and $\Omega_{j(e)}$ takes

$$
\mathcal{C} = \{\tilde{\Omega}_e\}_{e \in E}, \qquad \tilde{\Omega}_e := \Omega_{i(e)} \cup \Omega_{j(e)}
$$

so that $e$ ends up in the interior of $\tilde{\Omega}_e$ rather than on its boundary.

![Walks from a point on a shared interface, with their exits tallied into the panels around it](figures/panels.png)

Walks started on the interface now have somewhere to go, and tallying where they land, panel by panel, is exactly the row from the previous section. The difference is that the row is now local, since every panel it can reach lies on the outline of those two tiles, so the walks are short and the matrix comes out sparse.

There is plenty more to the discretization than this: picking the two resolutions, dropping panels that fall inside obstacles, stopping the walks in a shell around the boundary instead of exactly on it [5]. However, all of these are implementation details we prefer to leave to the experts of the paper. Practically speaking, both this implementation and the paper use a square tiling approach to the domain. However, as stressed in the paper, the method does generalize to practically any sensible tessellation procedure.


## The global operator

Stacking those rows gives us an absorbing Markov chain. Its transient states are the unknown interface values, and its absorbing states are the panels on the physical boundary, where $f$ is already known. Splitting the transition matrix into the transient-to-transient block $\mathbf{Q}$ and the transient-to-absorbing block $\mathbf{R}$, and writing $\boldsymbol{\phi}_\Gamma$ for the vector of potential values on the interfaces $\Gamma$, those values satisfy

$$
\boldsymbol{\phi}_\Gamma = \mathbf{Q}\boldsymbol{\phi}_\Gamma + \mathbf{R}\mathbf{f} \quad \Longleftrightarrow \quad (\mathbf{I} - \mathbf{Q})\boldsymbol{\phi}_\Gamma = \mathbf{R}\mathbf{f}
$$

where, writing $(X_t)_{t \geq 0}$ for the chain and $T$ for the first time it lands on an absorbing state,

$$
\phi(x_i) := \mathbb{E}[f(X_T) \mid X_0 = x_i]
$$

is the expected boundary value that a walk started at interface point $x_i$ ends up with. Writing $\mathbf{N} = (\mathbf{I} - \mathbf{Q})^{-1}$, which is the fundamental matrix of the chain [6], the global solution operator is $\mathbf{H}_\text{global} = \mathbf{N}\mathbf{R}$. The correspondence being used here, between absorbing random walks and discrete harmonic functions, is a classical one [7].

![One row of the transition matrix beside the response of the whole domain to a single boundary panel](figures/markov.png)

The left panel is one row on the real geometry, measured from sixteen thousand walks started at the highlighted point. All 48 targets sit inside the two tiles sharing that interface, the probabilities sum to 1.00, and the largest single one is only 0.075, so the mass spreads out rather than concentrating anywhere. Everything stochastic in the method happens at this level, inside one pair of tiles at a time.

The right panel is one column of $\mathbf{H}_\text{global}$. We have switched on unit data at a single panel on the left edge and left every other boundary panel at zero. The response spreads over the whole domain and bends around the obstacle, falling from $0.51$ next to the source down through four decades, which is why that colour scale is logarithmic. Essentially both panels show the same operator, one at the level of a single step which we measured with walks, and the other with all of the steps already composed, which we never simulated but got out of a sparse linear solve.

The chain only ever gives us values on the interfaces, so one step is still missing. The inside of each tile is filled in afterwards by applying that tile's own tabulated operator to the values now sitting on its edges, some of which are interface values we just solved for and some of which were prescribed to begin with. Writing $\mathbf{H}_i$ for the operator of tile $i$, $\mathbf{S}_i$ for the selection of the panels making up $\partial \Omega_{i,D}$, and $\boldsymbol{\phi}^{(i)}$ for the potential at that tile's interior collocation points, the whole pipeline is

$$
\boldsymbol{\phi}_\Gamma = \mathbf{N}\mathbf{R}\mathbf{f}, \qquad
\boldsymbol{\phi}^{(i)} = \mathbf{H}_i \mathbf{S}_i \begin{pmatrix} \boldsymbol{\phi}_\Gamma \\ \mathbf{f} \end{pmatrix}
$$

The first is one sparse solve for the entire domain. The second is a small matrix-vector product per tile, independent of every other tile, and the only part that has to be redone if we want the solution somewhere we did not ask for it before.

# The tradeoff

The flow net at the top is a fairly nice view, since the potential $\phi$ is the quantity the solver estimates and it comes out smooth. The wind speed, formally $\|\nabla \phi\|$, is a different matter, because to get it we have to compute the gradient of $\phi$ numerically, amplifying any noise we have in the estimated potential.

![Wind speed past a circle and a square, banded about the free stream](figures/gradient-field.png)

Blue is slower than the free stream and ochre is faster. The large-scale structure is the same thing the flow net showed, stagnation in front of and behind each obstacle and acceleration above and below, but now the Monte Carlo-based estimation is visible underneath it as noise.

# Real-world example

To take an example from the real-world, here we have computed the toy model result for a specific neighbourhood of Lauttasaari, Helsinki. We have made the boundary condition such that windflow is from the south-west, with an eastward bend as we travel.

The footprints are the city's own, from the 3D models of Helsinki [8]: CityGML building objects at level of detail 1, already in metres, covering 249 buildings over about 1177 by 869 metres. They were built between 1837 and 2026, four storeys and 17 metres tall at the median, and most of them are housing. Fourteen carry a demolition date and we have kept those too, since what we want is a plausible street layout rather than a register of what stands today. Walls closer than half a metre are merged before solving, which turns the 249 footprints into 217 obstacles with 2924 vertices between them.

It is worth saying plainly what we throw away. The model is three-dimensional and carries a height for every building, and our solver is not. Each outline gets extruded without limit, so a 29 metre tower and a 5 metre shed block the wind identically, and nothing ever passes over a roof.

Formally, let's make the boundary condition bend. Take the box square, $L_1 = L_2 = L$, and prescribe

$$
f(x) = x_1 \cos \alpha + x_2 \sin \alpha - \kappa \, \frac{x_1 x_2}{L},
\qquad \alpha = 45^\circ, \quad \kappa = 0.492
$$

Drop the last term and this is exactly the $U \cdot x$ from before, with $U = (\cos \alpha, \sin \alpha)$ a unit stream rotated to blow north-east. The cross term is what bends it, and we can afford it because $\Delta (x_1 x_2) = 0$, so the data is still the trace of a harmonic field rather than something we invented on the boundary. That is what lets us read the picture at all: with the buildings taken away the solver hands this field back to us, so whatever departs from it is the neighbourhood's doing. The wind the condition describes is

$$
\nabla f(x) = \left( \cos \alpha - \kappa \frac{x_2}{L}, \ \ \sin \alpha - \kappa \frac{x_1}{L} \right)
$$

blowing at $45^\circ$ in the south-west corner and turning clockwise to $25^\circ$ by the eastern edge.

![A veering wind through the building footprints of Lauttasaari, shaded by speed against the far field](figures/city.png)

We can see in action how the solver behaves. With $T = 24$ and $B = 8$ the collocation grid is $N = 192$ cells of about 7 metres, which separates the buildings but does not resolve a courtyard, and 94% of the grid points land in the open. The 8262 interface panels took four minutes to tabulate at 4096 walks each, and the interior operators another sixteen.

The shading is speed divided by the far-field speed at the same point rather than speed itself, since the inflow is not uniform and plain speed would mostly draw the boundary condition back at us. Against that reference the open ground sits at 0.93, two fifths of the neighbourhood falls below 0.9, and only a twentieth is pushed above 1.15. The arrows are the solved direction, and they are what shows the bend: along a band through the middle of the map they run at $62^\circ$ in the west and $34^\circ$ in the east.

The same solve reads differently as a flow net, the way we drew the circle and the square at the start. That one answers where the air goes rather than how fast it is moving.

![Flow net of the same solve: evenly spaced streamlines crossing equipotentials at right angles](figures/city-streamlines.png)

The streamlines are traced through the same velocity grid, spaced 17 metres apart so that the streets get lines of their own. Seeding them only along the inflow edges does not work here, since the built area deflects those lines around itself as a single block and leaves the inside empty. The equipotentials are contours of $\phi$ at 40 metre steps, and they still cross the streamlines at right angles, since that is a property of $u = \nabla \phi$ and not of the geometry we happened to put in the way.

Reading the two families together, the air funnels along the gaps between the rows and crowds where two blocks nearly meet. Out in the open the equipotentials bend round to the north as we move east, which is the veer in the boundary condition drawn in the other family.

There is one thing here that the cylinder at the top could not show us. Stagnation sits on both sides of a building almost equally, with a median ratio of 0.72 in the lee against 0.82 in front, next to 0.93 out in the open. A real wind would leave a long slow wake behind each block and very little in front of it. This is the same missing wake we started the post with, except now it is in a real street layout instead of a drawing.

# References

[1] C. Jambon, M. S. Nabizadeh, and M. Konaković Luković. Walk on Decomposed Subdomains: A Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs. *ACM Transactions on Graphics*, 45(4), Article 132, July 2026. [doi:10.1145/3811340](https://doi.org/10.1145/3811340). [Project page](https://clementjambon.github.io/wods).

[2] M. E. Muller. Some continuous Monte Carlo methods for the Dirichlet problem. *The Annals of Mathematical Statistics*, 27(3):569–589, 1956.

[3] R. Sawhney and K. Crane. Monte Carlo geometry processing: a grid-free approach to PDE-based methods on volumetric domains. *ACM Transactions on Graphics*, 39(4), 2020.

[4] R. Sawhney, B. Miller, I. Gkioulekas, and K. Crane. Walk on stars: a grid-free Monte Carlo method for PDEs with Neumann boundary conditions. arXiv:2302.11815, 2023.

[5] I. Binder and M. Braverman. The rate of convergence of the walk on spheres algorithm. *Geometric and Functional Analysis*, 22(3):558–587, 2012.

[6] J. G. Kemeny and J. L. Snell. *Finite Markov Chains*. Springer, 1976.

[7] P. G. Doyle and J. L. Snell. *Random Walks and Electric Networks*. Carus Mathematical Monographs 22, Mathematical Association of America, 1984.

[8] *3D models of Helsinki*. Maintainer: City of Helsinki (Helsingin kaupunginkanslia). Downloaded from [Helsinki Region Infoshare](https://hri.fi/) on 29.11.2026 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

---
__Disclaimer__

This is blog post and my implementation are a small weekend-project, therefore they might not reflect the original paper exactly. For a more thorough implementation and technical specification, please refer to the original published articles.