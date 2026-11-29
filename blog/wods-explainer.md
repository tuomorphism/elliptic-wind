---
title: "Wind simulation with Markov Chains"
description: ""
date: 2026-11-29
draft: true
---

# Introduction

In this blog post, we will explore a very classical partial differential equation. Namely, the flow of wind. However, we don't take the very famous and classical approach of Navier-Stokes equations, but rather a simplified model, which we solve with approach from a very fresh and interesting paper called _Walk on Decomposed Subdomains: A Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs_ by Clément Jambon, Mohammad Sina Nabizadeh, and Mina Konaković Luković.

# Problem

Let's take this as our main problem of interest, we consider a two dimensional plane as our domain, $\Omega \subset \mathbb{R}^2$ with an incompressible and rotation-free "fluid" (in this case wind) flowing through it. Therefore, the function is a vector field $u: \Omega \to \mathbb{R}^2$ which we can express as the gradient of a potential $\phi: \Omega \to \mathbb{R}, \ \nabla \phi = u$.

Formally, we are looking for a solution to a problem

$$
\begin{equation}
\begin{align*}
\Delta \phi(x) &= 0, \ \forall x \in \Omega \\
\phi(x)       &= f(x), \ \forall x \in \partial \Omega \\
\frac{\partial}{\partial n_x} \phi(x)       &= 0, \text{ on obstacle boundaries with normal } n_x \\
\end{align*}
\end{equation}
$$

essentially the equations mean that the fluid has no sources or sinks inside the domain, it respects the boundary conditions of the domain and that fluid does not collide with obstacles.

Intrepreted physically, these mean in essense that the wind is streaming around obstacles, with no vortices. For simplicity, we take that the domain $\Omega = [0, L_x] \times [0, L_y]$, essentially a square grid with lower left coordinate at the origin $(0, 0)$.

Realistically, this toy model does not model an actual wind flow, but it serves as a good macro-level approximation of wind, let's say around large buildings, streets, and accross the sea.

## Visualization of a simple result

This is the result of having a very simple 

# Solution pipeline

## The PDE

We could spend pages and pages discussing the theory of elliptic partial differential equations. Therefore, to spare some sense of sanity, here are the main ingredients from the paper, explaining the intuitive idea and the general connections which we will exploit.

As the paper notes (Eq. 5 of the paper), the solution to such a problem in our notation can be found as

$$
\phi(x) = \int_{\partial \Omega} P^\Omega(x, z)f(z) \ dz
$$

where $P^\Omega(x, \cdot)$ denotes the Poisson kernel defined on the boundary of the domain. This kernel defines a probability distribution on $\partial \Omega$. 

This Poisson kernel is not known generally for arbitrary geometries, however as the paper notes, this kernel can be approximated by running a sampler like Walk-On-Spheres or Walk-On-Stars.

We can also formalize the problem little further by considering an operator $\mathcal{H}$ which maps the boundary data $f$ to the solution

$$
(\mathcal{H}f)(x) = \int_{\partial \Omega} P^\Omega(x, z)f(z) \ dz
$$

this is just a fancier way of saying that the solver takes the given boundary data $f$ and maps it to the solution. However, the notion of this solution operator will come in handy when we next discuss the process of connecting this partial differential equation to Markov chains.

## The Markov Chain

Discretizing the solution operator $\mathcal{H}$ into a matrix by estimation, the paper states that

$$
H_{ij} \approx \int_{\Gamma_j}  P^\Omega(x_i, z)\ dz
$$

where $\Gamma_j$ denotes the collocation panel and $x_i$ is the discretized interior point. In other words, the operator is approximated by sampling the solution at discrete points.

Assuming that $f$ is piecewise constant, which it practically speaking is since we assume it can be discretized, we can obtain this formulae for the estimated discrete solution operator

$$
(\hat{H}f)(x_i) = \sum_{j = 1}^m H_{ij} f(z_j)
$$

for $i = 1, 2, \dots, n$ and the estimated solution operator matrix $H \in \mathbb{R}^{n \times m}$. As the paper states, this means that we can evaluate the solution for any boundary data with a simple matrix-vector product.

Then, if we examine this approximation of the solution operator row-wise, we note that it has

$$
\begin{equation*}
\begin{align*}
H_{ij} &\geq 0 \\
\sum_{i = j}^m H_{ij} &\approx 1  
\end{align*}
\end{equation*}
$$

for all interior points $x_i$ and the boundary faces $\Gamma_j$. Therefore, the connection can be made that $H_i$ is a probability distribution over the different faces $\Gamma_j$

Skipping over some of the details, we can obtain a global solution operator $\mathbf{H}_\text{global}$ which maps the discrete boundary values $\mathbf{f}$ to the expected values of the discrete internal points $\mathbf{u}_\tau = \mathbf{H}_\text{global}\mathbf{f}$, where $u(i)$ is the expected value of the walk at boundary when starting at internal collocation point $x_i$. Formally,

$$
\mathbf{u}_i := \mathbb{E}[f(X_T) | X_0 = x_i]
$$

for a Markov chain process $X_t$. $\mathbf{u}_\tau$ denotes the expected values of the transient states of $X_t$, in other words, the internal values.


## Note on discretization

There is a lot of further discussion to be had when it comes to the discretization pipeline, essentially the paper breaks down the physical boundaries of the domain and the Neumann conditions into "artificial ones", without restrictions on the specific space tesselation procedure in mind.

Practically speaking, both this implementation and the paper use a square tiling approach to the domain. However, as stressed in the paper, the method does generalize to practically any sensible tesselation procedure.

# Visually



# References

<!--
- The paper: Jambon, Nabizadeh, Konakovic Lukovic, ACM TOG 45(4) Art. 132,
  July 2026, doi:10.1145/3811340. Open access, CC BY 4.0.
  Project page: https://clementjambon.github.io/wods
- Background: Muller 1956 (Walk on Spheres); Sawhney & Crane 2020 (Monte Carlo
  Geometry Processing); Sawhney et al. 2023 (Walk on Stars, the Neumann
  treatment); Miller et al. 2024 (Robin); Doyle & Snell 1984 (Random Walks and
  Electric Networks, the Markov-chain/potential-theory correspondence).
- This implementation: docs/paper-map.md, and docs/walkthrough/ for derivations.
-->