<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo-dark.svg">
    <img src="docs/logo-light.svg" alt="gr-particles" width="500">
  </picture>
</p>

<p align="center">
  <strong>Charged particles in curved spacetime</strong><br>
  Test-particle integration in GRMHD simulation snapshots
</p>

<p align="center">
  <img src="https://img.shields.io/badge/C%2B%2B-20-00599C?style=flat-square&logo=cplusplus&logoColor=white" alt="C++20">
  <img src="https://img.shields.io/badge/CMake-3.24%2B-2ea44f?style=flat-square&logo=cmake&logoColor=white" alt="CMake 3.24+">
  <a href="https://github.com/phyzan/odecraft"><img src="https://img.shields.io/badge/integration-OdeCraft-f97316?style=flat-square" alt="OdeCraft"></a>
  <a href="https://github.com/phyzan/diffeo"><img src="https://img.shields.io/badge/geometry-Diffeo-7c3aed?style=flat-square" alt="Diffeo"></a>
</p>

<p align="center">
  <a href="#overview">Overview</a> &nbsp;·&nbsp;
  <a href="#getting-started">Getting started</a> &nbsp;·&nbsp;
  <a href="#equations-of-motion">Equations of motion</a>
</p>

---

# Overview

`gr-particles` integrates orbits of charged test particles in the electromagnetic field of a GRMHD simulation, around a Kerr black hole. It relies on [OdeCraft](https://github.com/phyzan/odecraft) for the integration, and on [Diffeo](https://github.com/phyzan/diffeo) for the metrics, the coordinate transformations and the tensor algebra.

- **Snapshots:** reads `.dat` files of [BHAC](https://bhac.science) (ideal or resistive MHD) on their octree AMR grid.
- **Interpolation:** trilinear, directly on the simulation grid, with no regridding.
- **Coordinates:** orbits are integrated in a user-selected Kerr coordinate system (the safest being Cartesian Kerr-Schild (CKS) coordinates, which are regular on the polar axis), while the fields stay on the modified Kerr-Schild (MKS) grid of the simulation. At every evaluation of the right-hand side, the particle position is mapped to MKS, the fields are interpolated there, and the Jacobian of the same map brings them back to the user-selected coordinate system:

```mermaid
flowchart LR
    P["Particle position (CKS)"] -- "Convert to MKS" --> G["Interpolate on the octree-forest (MKS)"]
    G -- "Convert to CKS" --> F["Fields at the particle (CKS)"]
    F -- "Push" --> P
```

> TODO: scope, status and limitations.

# Getting started

Clone the repository and pull its dependencies:

```sh
git clone --recurse-submodules https://github.com/phyzan/gr-particles
```

## Requirements

- A C++20 compiler (GCC or Clang)
- CMake 3.24 or newer
- The [requirements of OdeCraft](https://github.com/phyzan/odecraft#requirements)

## Building

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

# Equations of motion

The state of a particle is its position $x^i$ and the covariant spatial part $u_i$ of its four-velocity, as functions of the coordinate time $t$. With lapse $\alpha$, shift $\beta^i$ and spatial metric $\gamma_{ij}$,

```math
\frac{dx^i}{dt} = \frac{\alpha}{\Gamma}u^i - \beta^i
```

```math
\frac{du_i}{dt} = -\Gamma\,\partial_i\alpha + u_j\,\partial_i\beta^j + \frac{\alpha}{2\Gamma}u^j u^k\,\partial_i\gamma_{jk} + \alpha\frac{q}{m}\left(E_i + \epsilon_{ijk}\,v^j B^k\right)
```

where $\epsilon_{ijk} = \sqrt{\gamma}\,[ijk]$ is the Levi-Civita tensor, and

```math
\begin{aligned}
\Gamma &= \sqrt{1 + u^i u_i} \\
v^i &= u^i/\Gamma
\end{aligned}
```

In ideal MHD the electric field is $`E_i = -\epsilon_{ijk}\,v_\mathrm{fluid}^j B^k`$. It is computed at the particle from the interpolated $v_\mathrm{fluid}^i$ and $B^i$, so that $E_i B^i = 0$ there as well.

> TODO: units and normalization of `q_over_m`.
