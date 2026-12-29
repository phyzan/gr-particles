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

The executable is `build/gr-particles-run`. Other configurations, each in its own build directory:

```sh
# Debug: -O0, full debug info, assertions on
cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug
cmake --build build-debug -j

# Release with assertions on
cmake -S . -B build-assert -DCMAKE_BUILD_TYPE=Release -DGR_PARTICLES_ASSERTS=ON
cmake --build build-assert -j

# AddressSanitizer + UndefinedBehaviorSanitizer, on a debug build (assertions on)
cmake -S . -B build-asan -DCMAKE_BUILD_TYPE=Debug -DGR_PARTICLES_SANITIZE=ON
cmake --build build-asan -j

# Sanitizers + assertions on an optimized build: faster, but harder-to-read stack traces
cmake -S . -B build-asan-release -DCMAKE_BUILD_TYPE=Release -DGR_PARTICLES_ASSERTS=ON -DGR_PARTICLES_SANITIZE=ON
cmake --build build-asan-release -j
```

| Option | Default | Effect |
|---|---|---|
| `GR_PARTICLES_ASSERTS` | `OFF` | Keeps `assert()` on in optimized builds (always on in `Debug`) |
| `GR_PARTICLES_SANITIZE` | `OFF` | Compiles and links with `-fsanitize=address,undefined` |

# Equations of motion

We use the standard 3 + 1 split of spacetime, such that the 4D line element is

```math
ds^2 = -\alpha^2 dt^2 + \gamma_{ij}\, \left( dx^i + \beta^i dt \right) \left( dx^j + \beta^j dt \right)
```

with the metric tensor being

```math
g_{\mu\nu} =
\begin{pmatrix}
\beta_k \beta^k - \alpha^2 & \beta_j \\
\beta_i & \gamma_{ij}
\end{pmatrix}
```

At each point in spacetime, we attach an *Eulerian* observer, defined as the observer whose four-velocity $n^\mu$ is the future-directed unit normal to the hypersurfaces of constant $t$ ($n_\mu \propto \partial_\mu t$). In the coordinates adapted to the 3+1 split, this is

```math
n_\mu = \left( -\alpha, 0, 0, 0 \right), \qquad
n^\mu = \frac{1}{\alpha} \left( 1, -\beta^i \right), \qquad
n_\mu n^\mu = -1
```

The state of a particle is given by its position $x^i$ and the covariant components $\tilde{u}_i$ of its spatially projected four-velocity, $\tilde{u}^i = \gamma^i{}_\mu u^\mu$, as functions of the coordinate time $t$. The equations of motion are then a system of 6 coupled ODEs:

```math
\frac{dx^i}{dt} = \frac{\alpha}{\Gamma}\,\tilde{u}^i - \beta^i
```

```math
\frac{d\tilde{u}_i}{dt} = -\Gamma\,\partial_i\alpha + \tilde{u}_j\,\partial_i\beta^j + \frac{\alpha}{2\Gamma}\,\tilde{u}^j \tilde{u}^k\,\partial_i\gamma_{jk} + \alpha\frac{q}{m}\left(E_i + \epsilon_{ijk}\,v^j B^k\right)
```

where

```math
\begin{aligned}
\Gamma &= \sqrt{1 + \tilde{u}^2} = \frac{1}{\sqrt{1 - v^2}} \\
v^i &= \tilde{u}^i/\Gamma \\
\epsilon_{ijk} &= \sqrt{\gamma}\,[ijk] \\
\gamma &= \det(\gamma_{ij})
\end{aligned}
```

are the Lorentz factor and three-velocity of the particle measured by the Eulerian observer at $x^i$, and $E^i, B^i$ are the electric and magnetic fields measured by the same observer. The full derivation is in [MATH.md](MATH.md#eq-34).

In ideal MHD the electric field is $`E_i = -\epsilon_{ijk}\,v_\mathrm{fluid}^j B^k`$. When dealing with data interpolated on a grid, $E_i$ is computed at the particle from the interpolated $v_\mathrm{fluid}^i$ and $B^i$ (instead of interpolating it as a standalone field), so that $E_i B^i = 0$ there as well.

## Units

Everything is in the code units of BHAC: $G = c = M = 1$, so lengths are in $GM/c^2$ and times in $GM/c^3$. The magnetic field absorbs a factor $1/\sqrt{4\pi}$, so that $b^2/2$ is the magnetic pressure, and the fields are used as BHAC stores them.

`q_over_m` is therefore dimensionless, and it carries the sign of the charge. Ideal GRMHD is scale-free, so the snapshot alone does not fix it: a physical particle needs a mass $M$ and a density unit $\rho_\mathrm{unit}$ (in g/cm³), the density that a code density of 1 stands for. With $q/m$ in Gaussian units (esu/g),

```math
\left(\frac{q}{m}\right)_\mathrm{code} = \frac{q}{m}\,\frac{GM}{c^3}\,\sqrt{4\pi\rho_\mathrm{unit}}
```

which is the gyrofrequency in the field $B_\mathrm{unit} = c\sqrt{4\pi\rho_\mathrm{unit}}$, in units of $c^3/GM$. For electrons around Sgr A* ($M = 4.1\times10^6\,M_\odot$) with $\rho_\mathrm{unit} = 10^{-17}$ g/cm³, for example, it is about $-1.2\times10^{11}$.

## Choosing `q_over_m`

Ideal MHD is the limit $q/m \to \infty$. As $|q/m|$ grows, a particle moves across the field with the fluid (its $E\times B$ drift equals the fluid's perpendicular velocity) and falls along the field under gravity. It does not feel the pressure of the fluid, so along the field it does not follow the fluid.

- **To mimic the fluid:** the exact value does not matter, as long as the gyroradius $u_\perp/(|q/m|\,B)$ is much smaller than a cell. Increase $|q/m|$ until the trajectory stops changing.
- **To model a physical species in a given source:** use the formula above.

The integrator resolves every gyration, so the cost grows roughly linearly with $|q/m|$, and physical values are out of reach. That limit needs guiding-centre equations, which remove the gyration.
