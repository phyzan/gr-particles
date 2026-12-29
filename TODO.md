# TODO

Roughly in dependency order: block tree → ghost cells → finite differences → guiding-centre pusher. The other sections are independent.

## Units and interface

Some of the code assumes specific coordinate systems (e.g. periodicity in the third direction). even though it has templated `CoordSys`.
This must be abstracted away, using boundary condition abstractions described below. Also, some utilities only work for BHAC data, and a lot of
the interface is specific to BHAC units. For example, the input file should be able to work with KHARMA too, or be able to plug in an interface for
other codes. Instead of [io], the BHAC or KHARMA-specific runtime parameters should be given as e.g. [bhac] or [kharma] sections,
checking that only one of them is given, or something like [analytical_magnetic_field_setup_name] with its section parameters, to integrate in
analytical setups.

A Units class must be given, that has methods which convert the dimensionless scales into physical ones, given the input parameters concerning q/m, $\rho_0$ and the black hole mass.
For example the class should be able to provide `units.length_scale()`, or convert physical units in input parameters to code units. The units class
should be type-erased and different subclasses override its methods (methods not used in hot loops, only for performance non-critical tasks), since BHAC or KHARMA use slightly different conventions for units (absorbing sqrt(4 pi) in the magnetic field, or something similar).
All conventions should be very clear, and each units class should make sure to explicitly document the form of the magnetic field it uses (for example, is the magnetic pressure B^2/2 or B^2/8pi ?), and how that relates to unit codes.

The data read from each code, before integrating, should make sure they are stored in the Eulerian frame, or convert to it.

Should be able to choose to integrate fluid lines instead of magnetic lines.

## Block tree

Topology, boundary conditions and neighbours in [blocktree.hpp](src/amr/blocktree.hpp), which the [ghost cells](#ghost-cells) need.

- Topology, in the forest: each face is either glued to another face or open. A glued face is not a boundary, the domain continues through it.
  - a gluing is a diagonal affine map $x'_d = s_d\,x_d + c_d$ with $s_d = \pm 1$, to a target face. The signs are also the parity of vector and covector components across it, e.g. $v^\vartheta \to -v^\vartheta$ at the pole.
  - periodic is a helper that glues the two faces of a direction to each other with a shift by the period, so it cannot be set on one side only. The pole glues the axis to itself: $\vartheta' = -\vartheta$, $\phi' = \phi + \pi$.
  - BHAC's $(s, \vartheta, \phi)$: $s$ open on both sides, $\vartheta$ pole-glued on both sides, $\phi$ periodic.
  - one forest method, `resolve(x)`, applies the gluings and returns the mapped point, the signs $s_d$, and either inside or the open face it left through. `find_leaf`, the interpolation and the field lines use it, and nothing else assumes a coordinate system.
- Boundary conditions, in each consumer, only for the open faces, since the right one depends on who asks, not on the grid:
  - particles: stop (absorbing) or reflect, as an integrator event.
  - field lines: end at the face.
  - interpolation and ghost fill: clamp, or mirror for a reflecting face.
  - finite differences: one-sided stencils.
- Neighbours, found rather than stored:
  - from the block's integer index at its level, step by $\pm 1$ in any of the $3^{\mathrm{Dim}} - 1$ directions (faces, edges and corners: the ghost cells need all of them).
  - an index outside the domain goes through the gluings above. Across an open face there is no neighbour.
  - then descend from the root to that index: the result is a block of the same level, a coarser leaf (prolongation), or a refined block whose leaves touch the face (restriction).
  - BHAC keeps neighbouring levels within 2:1, so a neighbour is at most one level apart.
  - if the lookups are too slow, cache the same-or-coarser neighbour per direction in each leaf, filled once by the static forest.

## Ghost cells

Each block is stored without its neighbours' data, so the interpolation clamps its stencil inside the block (`fill_weight` in [Octree.cpp](src/interp/Octree.cpp)): within half a cell of a block face, cell-centred fields are held at their edge value. This affects every interpolated field now, for the particles and the field lines, and finite differences need the neighbours too.

- Pad each block with ghost cells, filled from its neighbours:
  - same AMR level: copy,
  - finer neighbour: average its cells (restriction),
  - coarser neighbour: interpolate (prolongation).
- Layers: one for interpolation, two for central differences computed at runtime (the stencil around a particle spans 4 cells).
- Memory: a block of $n^3$ cells grows to $(n + 2g)^3$ with $g$ layers.
- Edges of the domain:
  - $\phi$: periodic (the grid spans $2\pi$), the neighbours wrap around.
  - $\vartheta$ (polar axis): the neighbour across the axis is at $\phi + \pi$, and the $\vartheta$-components of vectors and covectors change sign.
  - Inner and outer radius: no neighbour. The interpolation stays clamped, and differences are one-sided.

## Finite differences

Derivatives of the raw data, for any field: scalar, vector or pseudo-vector, cell- or face-centred. First use: $\partial_i B^j$ for the [guiding-centre pusher](#guiding-centre-pusher).

- Inside a block: central differences.
- At a block face the stencil reaches into the neighbouring block. Either use the [ghost cells](#ghost-cells), or one-sided stencils, which need none. One-sided stencils are second order as well, but the two blocks at a face each estimate the derivative on their own, so it jumps slightly across the face.
- At the inner and outer radius: one-sided stencils in any case.

Second-order one-sided stencils, for a block of $n \ge 3$ cells:

```math
\text{lower edge: } \frac{-3f_0 + 4f_1 - f_2}{2\,\Delta x}, \qquad \text{upper edge: } \frac{3f_{n-1} - 4f_{n-2} + f_{n-3}}{2\,\Delta x}
```

Runtime or precomputed, possibly a runtime option:

- At runtime, from the padded data: no extra memory, and a 4×4×4 stencil per component around the particle.
- Precomputed once, into extra fields: one per component and direction (9 for a vector, 3 for a scalar), each with its own ghost layer.

Both give the same values, since the differences and the trilinear weights are linear: the choice is only memory against speed.

## Guiding-centre pusher

For large $|q/m|$, where resolving every gyration is too expensive (see [Choosing `q_over_m`](README.md#choosing-q_over_m)), integrate the guiding centre instead of the full orbit. It is a new right-hand side for the same solvers and events, not a new integrator.

- State: $(X^i, u_\parallel)$, in a new state type and system descriptor. The magnetic moment $\mu$ is a constant parameter.
- Right-hand side: $dX^i/dt$ is the motion along $\hat b$, plus the $E\times B$ drift and the gradient, curvature and gravitational drifts. $du_\parallel/dt$ is gravity along $\hat b$ plus the mirror force. For the equations in GR, see e.g. Bacchini et al. 2020 (ApJS).
- Field derivatives: build $|B|$, $\hat b$, $\nabla|B|$ and the curvature $\hat b\cdot\nabla\hat b$ in the right-hand side, from $\partial_i B^j$ ([finite differences](#finite-differences)) and the analytic derivatives of the metric, rather than differencing $|B|$ on the grid.
- Initial conditions: convert the particle's $(x^i, u_i)$ to $(X^i, u_\parallel, \mu)$.
- Validity: an event that stops the run, or switches to the full orbit, where $r_L/L$ is no longer small, e.g. at current sheets, where the field is weak or reverses.
- Validation: compare with full orbits at increasing $|q/m|$, which should converge to the guiding-centre motion.

## Particles and field lines

- Initial velocity from the fluid, for runs that mimic it: an option such as `velocity = "fluid"` in `[particle]`. Then $u_i = \Gamma\,\gamma_{ij}v^j$, with $v^i$ interpolated at the initial position and $\Gamma = 1/\sqrt{1 - \gamma_{ij}v^iv^j}$, converted from MKS to the integration coordinates.
- Many particles: replace the single `[particle]` with many, their initial conditions drawn from a random seed.
- Many field lines: seed them the same way, from a separate seed. Now they start on the regular grid of `[streamlines] grid`.
- Integrate in parallel, and write the output thread-safely, e.g. with a mutex around each write.
- Output format and [plot.py](plot.py): several trajectories. `read_output` now expects exactly one.

## Fields

- Analytical EM fields: trajectories in fields given by formulas, with no grid or boundaries, e.g. the Wald solution (a uniform field around Kerr). They plug into the right-hand side as another field getter, and are useful to validate the pushers.
- Time-dependent fields: the fields come from a single snapshot, and the right-hand side ignores $t$ ([odesys.hpp](src/pusher/odesys.hpp)). Allow fields that depend on $t$, e.g. interpolated in time between consecutive snapshots.

## Smaller items

- `get_vector_field` ([streamlines.hpp](src/integrate/streamlines.hpp)): take the finite-difference scale as one `Real`, filled into every component. As `Coordinates`, a missing component silently becomes 0, and the run aborts with "The scale of the state must be positive across all elements".
- README: write the "scope, status and limitations" section.
- Performance: the data layout of the interpolation, for cache locality. See the TODO comments in [BhacInterp.hpp](src/interp/BhacInterp.hpp) and [Octree.cpp](src/interp/Octree.cpp).
