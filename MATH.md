# Equations of motion: derivations

Units $G = c = 1$, metric signature $(-,+,+,+)$.

## Phase space

The motion of a test particle in a general-relativistic environment is described in an 8-dimensional phase space of positions and momenta $(x^\mu(\lambda), p^\mu(\lambda))$, where $\lambda$ is a parameter along the worldline. Since a worldline can be parametrized in any way, we fix $\lambda$ to be affine, with $p^\mu = dx^\mu/d\lambda$. Under an external force $F^\mu(x, p)$, the dynamics then follow from a system of 4 coupled second-order equations

```math
\frac{Dp^\mu}{d\lambda} = F^\mu(x, p)
```

where $D/d\lambda$ is the covariant derivative along the worldline:

```math
\frac{Dp^\mu}{d\lambda} \equiv \frac{dp^\mu}{d\lambda} + \Gamma^\mu{}_{\alpha\beta}\,p^\alpha p^\beta
```

The solutions are subject to the mass-shell condition

```math
g_{\mu\nu}\,p^\mu p^\nu = -m^2
```

If the force is orthogonal to the momentum, $p_\mu F^\mu = 0$ (as the Lorentz force is), then $g_{\mu\nu}p^\mu p^\nu$ is conserved along every solution. The mass-shell condition then only restricts the initial conditions, and the equations of motion preserve it. For $F^\mu = 0$ the equations reduce to the geodesic equation.

## Massive particles

For a timelike trajectory of a massive particle, choose $\lambda = \tau/m$, where $\tau$ is the proper time, and define the four-velocity $u^\mu = dx^\mu/d\tau = p^\mu/m$. The equations of motion become

```math
\frac{Du^\mu}{d\tau} = f^\mu(x, u)
```

where $f^\mu(x, u) = F^\mu(x, m u)/m^2$ is the force per unit mass.

and the mass-shell condition becomes

```math
g_{\mu\nu}\,u^\mu u^\nu = -1
```

## Massless particles

For a null trajectory of a massless particle ($m = 0$, and no external force), the proper time is not defined, because $d\tau = 0$ along the trajectory. The equations are the geodesic equation in the affine parameter $\lambda$:

```math
\frac{Dp^\mu}{d\lambda} = 0
```

with the condition

```math
g_{\mu\nu}\,p^\mu p^\nu = 0
```

## Reduction of the degrees of freedom

An autonomous system $\dot y = f(y)$ in $n$ dimensions has one degree of freedom that is not physical: its solutions trace curves in phase space, and $t$ only labels points along them. Wherever $f_n \neq 0$, the component $y_n$ is monotonic along the curve and can replace $t$ as the parameter, which leaves $n - 1$ equations:

```math
\frac{dy_i}{dy_n} = \frac{f_i(y)}{f_n(y)}, \qquad i = 1, \dots, n-1
```

The equations of motion are autonomous in $\lambda$. Eliminating $\lambda$, together with the mass-shell condition, brings the number of degrees of freedom down from 8 to 6. What remains is to find a coordinate system and an integration parameter in which the equations of motion of a massive particle form a system of 6 coupled first-order ODEs. For a massless particle the path does not depend on the scale of $p^\mu$, so 5 suffice if its energy is not needed.

# 3 + 1 split of spacetime

