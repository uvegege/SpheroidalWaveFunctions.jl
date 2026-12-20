# SpheroidalWaveFunctions.jl

[![](https://img.shields.io/badge/docs-latest-blue.svg)](https://uvegege.github.io/SpheroidalWaveFunctions.jl/dev/)

A Julia implementation for computing angular and radial spheroidal wave functions ($S_{mn}$, $R_{mn}^{(i)}$) and their associated eigenvalues ($\lambda_{mn}$).

## Background

This package was created to support the development of [AnalyticEMModes.jl](https://github.com/uvegege/AnalyticEMModes.jl), where spheroidal wave functions are needed for electromagnetic mode calculations. Since no native Julia implementation was available at the time (or at least none could be found after searching through various channels), this package provides the necessary functionality based on standard references and established numerical methods.


## Features

- **Angular spheroidal wave functions**: Both Legendre expansion and power series methods
- **Radial spheroidal wave functions**: First and second kind
- **Characteristic values (eigenvalues)**: Individual and sequence computation
- **Prolate and oblate cases**: Support for both coordinate systems
- **Pure Julia implementation**: No external dependencies for core computations

## Installation

```julia
using Pkg
Pkg.add("SpheroidalWaveFunctions.jl")
```

## Quick Start

```julia
using SpheroidalWaveFunctions

# Compute angular function (prolate case)
m, n, c = 1, 2, 0.5
x = 0.3
S, dS = prolate_angular_leg(m, n, c, x)

# Compute characteristic value
λ = prolate_cv(m, n, c)

# Compute radial function (first kind)
ξ = 1.5
R, dR = prolate_radial1(m, n, c, ξ)

# Oblate case
S_obl, dS_obl = oblate_angular_ps(m, n, c, x)
λ_obl = oblate_cv(m, n, c)
```

## Explicit angular expansions

| Plan evaluator | Expansion | Use |
|---|---|---|
| `angular_leg` | Associated Legendre polynomials | General use. Cancellation can be severe near the oblate equator. |
| `angular_ps` | Powers of 1−η² | Near the endpoints. High degrees may lead to cancellation. |
| `angular_ps_center` | Powers of η², with an extra η for odd parity | Near the equator, especially for oblate functions. Requires abs(η) < 1. |

The oblate normalization of the Legendre coefficients may itself use the 
central series for matching. Away from the equator cancellation may dominate, 
particularly for large prolate c.

```julia
p = oblate_plan(0, 8, 48.0)
S, dS = angular_ps_center(p, 0, 0.1)
xs = [-0.1, 0.0, 0.1]
V = zeros(length(xs), 9)
D = similar(V)
evaluate!(V, D, angular_ps_center, p, xs)
S, dS = oblate_angular_ps_center(0, 0, 48.0, 0.1)
S, dS = prolate_angular_ps_center(0, 0, 2.0, 0.1)
```
