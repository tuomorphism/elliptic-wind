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



## The Markov Chain

## Combination

## Note on discretization

There is a lot of further discussion to be had when it comes to the discretization pipeline, essentially the paper breaks down the physical boundaries of the domain and the Neumann conditions into "artificial ones", without restrictions on the specific space tesselation procedure in mind.

Practically speaking, both this implementation and the paper use a square tiling approach to the domain. However, as stressed in the paper, the method does generalize to practically any sensible tesselation procedure.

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