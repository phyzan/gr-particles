# Equations of motion: derivations

Units $G = c = 1$, metric signature $(-,+,+,+)$.

# Introduction

The motion of a test particle in a general-relativistic environment is described in an 8-dimensional phase space $(x^\mu(\lambda), p^\mu(\lambda))$, where $p^\mu = dx^\mu/d\lambda$ is the kinetic momentum and $\lambda$ parametrizes the worldline. The parametrization is a gauge freedom, which this choice of $p^\mu$ fixes up to a constant shift of $\lambda$. Under an external force $F^\mu(x, p)$, the dynamics are determined by a system of 4 coupled second-order equations

```math
\frac{Dp^\mu}{d\lambda} = F^\mu(x, p), \qquad \frac{Dp^\mu}{d\lambda} \equiv \frac{dp^\mu}{d\lambda} + \Gamma^\mu{}_{\alpha\beta}\,p^\alpha p^\beta
```

with the mass-shell condition

```math
g_{\mu\nu}\,p^\mu p^\nu = -m^2
```

Since the metric is covariantly constant,

```math
\frac{d}{d\lambda}\left(g_{\mu\nu}\,p^\mu p^\nu\right) = 2\,p_\mu F^\mu
```

so the equations of motion preserve the mass-shell condition if and only if $p_\mu F^\mu = 0$ on the mass shell. The Lorentz force $F^\mu = q\,F^{\mu\nu}p_\nu$ satisfies this, because the electromagnetic tensor $F^{\mu\nu}$ is antisymmetric. The condition then only restricts the initial conditions. For $F^\mu = 0$ the equations reduce to the geodesic equation.

For timelike trajectories of massive particles, $p^\mu = m u^\mu$, where $u^\mu = dx^\mu/d\tau$ is the four-velocity and $\tau$ the proper time. This corresponds to $\lambda = \tau/m$, and the equations of motion and the mass-shell condition become

```math
\frac{Du^\mu}{d\tau} = f^\mu(x, u), \qquad g_{\mu\nu}\,u^\mu u^\nu = -1
```

where $f^\mu(x, u) = F^\mu(x, m u)/m^2$ is the force per unit mass, with $u_\mu f^\mu = 0$.

For null trajectories of massless particles ($m = 0$), the proper time is not defined, since $d\tau = 0$ along the trajectory, but $\lambda$ still is. With no external force, the system is simply

```math
\frac{Dp^\mu}{d\lambda} = 0, \qquad g_{\mu\nu}\,p^\mu p^\nu = 0
```

In both cases, the 8 variables are not independent. The mass-shell condition removes one of them. Another one is removed because the system is autonomous: the solutions of an $n$-dimensional system $\dot y = h(y)$ trace curves in phase space, and the parameter only labels the points along them. Wherever $h_n \neq 0$, the component $y_n$ is monotonic along the curve and can take the place of the parameter, which leaves $n - 1$ equations

```math
\frac{dy_i}{dy_n} = \frac{h_i(y)}{h_n(y)}, \qquad i = 1, \dots, n-1
```

This brings the number of degrees of freedom down from 8 to 6. The only thing that remains is to find a suitable coordinate system and integration parameter that express the equations of motion of a massive particle as a system of 6 coupled first-order ODEs. For a massless particle, the path does not depend on the scale of $p^\mu$, so 5 suffice if its energy is not needed.

# 3 + 1 split of spacetime
