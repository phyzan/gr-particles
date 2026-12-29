# Equations of motion: derivations

Units $G = c = 1$, metric signature $(-,+,+,+)$.

# Introduction

The motion of a test particle in a general-relativistic environment is described in an 8-dimensional phase space $(x^\mu(\lambda), p^\mu(\lambda))$, where $p^\mu = dx^\mu/d\lambda$ is the kinetic momentum and $\lambda$ parametrizes the worldline. The parametrization is a gauge freedom, which this choice of $p^\mu$ fixes up to a constant shift of $\lambda$. Under an external force $\mathcal{F}^\mu(x, p)$, the dynamics are determined by a system of 4 coupled second-order equations

<a id="eq-1"></a>
```math
\frac{Dp^\mu}{d\lambda} = \mathcal{F}^\mu(x, p), \qquad \frac{Dp^\mu}{d\lambda} \equiv \frac{dp^\mu}{d\lambda} + \Gamma^\mu{}_{\alpha\beta}\,p^\alpha p^\beta
\tag{1}
```

with the mass-shell condition

<a id="eq-2"></a>
```math
g_{\mu\nu}\,p^\mu p^\nu = -m^2
\tag{2}
```

Since the metric is covariantly constant,

<a id="eq-3"></a>
```math
\frac{d}{d\lambda}\left(g_{\mu\nu}\,p^\mu p^\nu\right) = 2\,p_\mu \mathcal{F}^\mu
\tag{3}
```

so the equations of motion preserve the mass-shell condition if and only if $p_\mu \mathcal{F}^\mu = 0$ on the mass shell. The Lorentz force $\mathcal{F}^\mu = q\,F^{\mu\nu}p_\nu$ satisfies this, because the electromagnetic tensor $F^{\mu\nu}$ is antisymmetric. The condition then only restricts the initial conditions. For $\mathcal{F}^\mu = 0$ the equations reduce to the geodesic equation.

For timelike trajectories of massive particles, $p^\mu = m u^\mu$, where $u^\mu = dx^\mu/d\tau$ is the four-velocity and $\tau$ the proper time. This corresponds to $\lambda = \tau/m$, and the equations of motion and the mass-shell condition become

<a id="eq-4"></a>
```math
\frac{Du^\mu}{d\tau} = f^\mu(x, u), \qquad g_{\mu\nu}\,u^\mu u^\nu = -1
\tag{4}
```

where $f^\mu(x, u) = \mathcal{F}^\mu(x, m u)/m^2$ is the force per unit mass, with $u_\mu f^\mu = 0$.

For null trajectories of massless particles ($m = 0$), the proper time is not defined, since $d\tau = 0$ along the trajectory, but $\lambda$ still is. With no external force, the system is simply

<a id="eq-5"></a>
```math
\frac{Dp^\mu}{d\lambda} = 0, \qquad g_{\mu\nu}\,p^\mu p^\nu = 0
\tag{5}
```

In both cases, the 8 variables are not independent. The mass-shell condition removes one of them. Another one is removed because the system is autonomous: the solutions of an $n$-dimensional system $\dot y = h(y)$ trace curves in phase space, and the parameter only labels the points along them. Wherever $h_n \neq 0$, the component $y_n$ is monotonic along the curve and can take the place of the parameter, which leaves $n - 1$ equations

<a id="eq-6"></a>
```math
\frac{dy_i}{dy_n} = \frac{h_i(y)}{h_n(y)}, \qquad i = 1, \dots, n-1
\tag{6}
```

This brings the number of degrees of freedom down from 8 to 6. The only thing that remains is to find a suitable coordinate system and integration parameter that express the equations of motion of a massive particle as a system of 6 coupled first-order ODEs. For a massless particle, the path does not depend on the scale of $p^\mu$, so 5 suffice if its energy is not needed.

# Lorentz factor

In any chosen coordinate system, we can always define the Lorentz factor of a particle with four-velocity $u^\mu$ as viewed by a local observer with four-velocity $n^\mu$, since spacetime is locally flat in their tangent space. Specifically, in the coordinate system of the observer, where spacetime is locally flat, the displacement is $dx^{\mu^\prime} = \left(dT, dx^{i^\prime} \right)$ and its own four-velocity is $n_{\mu^\prime} = (-1, 0, 0, 0)$. We notice that $dT = - dx^{\mu^\prime} n_{\mu^\prime}$ and that holds in any coordinate system.

In a similar manner, the covariant formula for the Lorentz factor in special relativity still holds in general relativity. Thus, the Lorentz factor of a particle $u^\mu$ measured by a local observer $n^\mu$ is

<a id="eq-7"></a>
```math
\Gamma = -n_\mu u^\mu
\tag{7}
```

# Equations of motion

The equations of motion for a test particle of charge q and mass m, in covariant form, are

<a id="eq-8"></a>
```math
\frac{dx^\mu}{d\tau} = u^\mu, \qquad
\frac{du^\mu}{d\tau} = -\Gamma^\mu{}_{\alpha\beta}\, u^\alpha u^\beta + \frac{q}{m}\, F^{\mu\nu} u_\nu
\tag{8}
```

or, in terms of $u_\mu$, in which case the Christoffel symbols simplify,

<a id="eq-9"></a>
```math
\frac{dx^\mu}{d\tau} = g^{\mu\nu} u_\nu, \qquad
\frac{du_\mu}{d\tau} = \frac{1}{2}\, \partial_\mu g_{\alpha\beta}\, u^\alpha u^\beta + \frac{q}{m}\, F_{\mu\nu} u^\nu
\tag{9}
```

We want to express these equations not in an arbitrary coordinate system, but in a convenient one, which will naturally reduce the number of equations down to 6. For this purpose, we will rewrite these equations of motion in terms of the velocity of the particle and electromagnetic fields, all as measured from a convenient observer with four-velocity $n^\mu$.

For an observer $n^\mu$, we first define the projection operator
<a id="eq-10"></a>
```math
\gamma_{\mu\nu} = g_{\mu\nu} + n_\mu n_\nu
\tag{10}
```
such that
<a id="eq-11"></a>
```math
\gamma^\mu{}_\nu n^\nu = 0, \qquad \gamma^\mu{}_\alpha \gamma^\alpha{}_\nu = \gamma^\mu{}_\nu
\tag{11}
```
i.e. it removes the component along $n^\mu$ and leaves vectors orthogonal to $n^\mu$ unchanged. Any vector can then be split into a part along $n^\mu$ and a part in the observer's local rest space,
<a id="eq-12"></a>
```math
V^\mu = -\left(n_\nu V^\nu\right) n^\mu + \gamma^\mu{}_\nu V^\nu
\tag{12}
```
For the particle, this gives $u^\mu = \Gamma\left(n^\mu + v^\mu\right)$ with $\Gamma = -n_\mu u^\mu$ and $v^\mu = \gamma^\mu{}_\nu u^\nu / \Gamma$ the velocity measured by the observer, which satisfies $n_\mu v^\mu = 0$.

The reason to define $v^\mu$ is justified using the following reasoning. We want a velocity that describes the displacement measured by the observer $n^\mu$, divided by the time they measure for that displacement. The former is the projection of the displacement in the frame of the observer, $\gamma^\mu{}_\nu dx^\nu$, while the latter is $-dx^\mu n_\mu$, as implied by equation [(7)](#eq-7) (or simply, the "rest" of the displacement). That is,
<a id="eq-13"></a>
```math
v^\mu \equiv \frac{\gamma^\mu{}_\nu\, dx^\nu}{-n_\nu\, dx^\nu} = \frac{\gamma^\mu{}_\nu u^\nu}{\Gamma}
\tag{13}
```

The electric and magnetic fields measured by the observer $n^\mu$ are
<a id="eq-14"></a>
```math
E_\mu \equiv F_{\mu\nu} n^\nu,\quad B^\mu = \frac{1}{2} n_\sigma \epsilon^{\sigma \mu \nu \lambda} F_{\nu\lambda}
\tag{14}
```
where the *Levi-Civita* tensor is defined using the Levi-Civita symbol:
<a id="eq-15"></a>
```math
\epsilon_{\mu\nu\rho\sigma} = \sqrt{-g}\, [\mu\nu\rho\sigma], \qquad
\epsilon^{\mu\nu\rho\sigma} = -\frac{1}{\sqrt{-g}}\, [\mu\nu\rho\sigma], \qquad [0123] = +1
\tag{15}
```

Using the property that
<a id="eq-16"></a>
```math
n^\sigma \epsilon_{\sigma \mu \nu \lambda} n_\rho \epsilon^{\rho \lambda \alpha \beta} = \gamma^\alpha{}_\mu \gamma^\beta{}_\nu - \gamma^\beta{}_\mu \gamma^\alpha{}_\nu
\tag{16}
```

it can be shown that the electromagnetic tensor can be rewritten in terms of the EM-fields as
<a id="eq-17"></a>
```math
F_{\mu\nu} = n_\mu E_\nu - E_\mu n_\nu + n^\sigma \epsilon_{\sigma\mu\nu\lambda} B^\lambda
\tag{17}
```

Then, the electromagnetic term of the equations of motion is
<a id="eq-18"></a>
```math
F_{\mu\nu}u^\nu = \Gamma \left( E_\mu + n^\sigma \epsilon_{\sigma\mu\nu\lambda}\, v^\nu B^\lambda + n_\mu\, E_\nu v^\nu \right)
\tag{18}
```


# 3 + 1 split of spacetime

One natural way to find an ideal coordinate system is to split spacetime in 3 spatial and one temporal coordinate, while using the temporal coordinate as the integration parameter. In the standard 3 + 1 split, the 4D line element is written as

<a id="eq-19"></a>
```math
ds^2 = -\alpha^2 dt^2 + \gamma_{ij}\, \left( dx^i + \beta^i dt \right) \left( dx^j + \beta^j dt \right)
\tag{19}
```

with the metric tensor being

<a id="eq-20"></a>
```math
g_{\mu\nu} =
\begin{pmatrix}
\beta_k \beta^k - \alpha^2 & \beta_j \\
\beta_i & \gamma_{ij}
\end{pmatrix},\quad
g^{\mu\nu} = \frac{1}{\alpha^2}
\begin{pmatrix}
-1 & \beta^j \\
\beta^i & \alpha^2 \gamma^{ij} - \beta^i \beta^j
\end{pmatrix}
\tag{20}
```
and
<a id="eq-21"></a>
```math
\sqrt{-g} = \alpha \sqrt{\gamma}
\tag{21}
```

At each point in spacetime, we attach an *Eulerian* observer, defined as the observer whose four-velocity $n^\mu$ is the future-directed unit normal to the hypersurfaces of constant $t$ ($n_\mu \propto \partial_\mu t$). In the coordinates adapted to the 3+1 split, this is

<a id="eq-22"></a>
```math
n_\mu = \left( -\alpha, 0, 0, 0 \right), \qquad
n^\mu = \frac{1}{\alpha} \left( 1, -\beta^i \right), \qquad
n_\mu n^\mu = -1
\tag{22}
```


We write the Lorentz factor $\Gamma$ of a particle with four-velocity $u^\mu$ as that with respect to the Eulerian observer, as in equation [(7)](#eq-7):

<a id="eq-23"></a>
```math
\Gamma \equiv - u^\mu n_\mu = \alpha u^0
\tag{23}
```

By writing the line element in the local frame of the Eulerian observer, such that

<a id="eq-24"></a>
```math
ds^2 = -dT^2 + d\mathbf{X}^2, \quad dT^2 = \alpha^2 dt^2, \quad d\mathbf{X}^2 = \gamma_{ij}\, d\mathbf{X}^i d\mathbf{X}^j, \quad d\mathbf{X}^i = dx^i + \beta^i dt
\tag{24}
```

it is natural to define the contravariant three-velocity of a particle as that measured by an Eulerian observer:

<a id="eq-25"></a>
```math
v^i \equiv \frac{d\mathbf{X}^i}{dT} = \frac{1}{\alpha}\left(\frac{dx^i}{dt} + \beta^i \right)
\tag{25}
```

so that

<a id="eq-26"></a>
```math
\Gamma = \frac{1}{\sqrt{1 - v^2}} = \alpha u^0, \quad v^2 = \gamma_{ij} v^i v^j
\tag{26}
```

In a covariant form, $v^\mu$ is that defined in equation [(13)](#eq-13):
<a id="eq-27"></a>
```math
v^\mu = \frac{u^\mu}{\Gamma} - n^\mu, \qquad
v^0 = \frac{u^0}{\alpha u^0} - \frac{1}{\alpha} = 0, \qquad
v^i = \frac{u^i}{\alpha u^0} + \frac{\beta^i}{\alpha}
\tag{27}
```
which, since $u^i / u^0 = dx^i/dt$, evaluates to equation [(25)](#eq-25) in the 3+1 coordinate system. Because $v^0 = 0$, its norm is $g_{\mu\nu} v^\mu v^\nu = \gamma_{ij} v^i v^j = v^2$, so the normalization $u_\mu u^\mu = \Gamma^2\left(v^2 - 1\right) = -1$ gives back $\Gamma$ in equation [(26)](#eq-26).

Using the projection operator [(10)](#eq-10) and the decomposition [(12)](#eq-12), we can write the four-velocity of a particle as

<a id="eq-28"></a>
```math
u^\mu = \tilde{u}^\mu + \Gamma n^\mu
\tag{28}
```

where $\tilde{u}^\mu = \gamma^\mu{}_\nu u^\nu = \Gamma v^\mu$ is the spatial four-velocity of the particle, whose division by $\Gamma$ gives the velocity $v^\mu$ measured by the Eulerian observer.

By squaring [(28)](#eq-28), and given that $n_\mu \tilde{u}^\mu = 0$, we can get another expression for the Lorentz factor:

<a id="eq-29"></a>
```math
\Gamma = \sqrt{1 + \tilde{u}^i \tilde{u}_i} = \sqrt{1 + \tilde{u}^2}
\tag{29}
```

## Reduced equations of motion

The $u^2 = -1$ constraint can fully determine $u^0(t)$ when $u_i(t)$ is known. This is why we do not really need the full four-force in the 3 + 1 formalism, but only the $i$-th components. Looking back at equation [(18)](#eq-18), and since $n_i = 0$, we get

<a id="eq-30"></a>
```math
F_{i\nu} u^\nu = \Gamma E_i + \epsilon_{\sigma i \nu \rho} n^\sigma u^\nu B^\rho
\tag{30}
```
From [(28)](#eq-28), $u^\nu = \tilde{u}^\nu + \Gamma n^\nu$, and the part along $n^\nu$ does not contribute, since $\epsilon_{\sigma i \nu \rho} n^\sigma n^\nu = 0$ by antisymmetry. In the 3+1 coordinates only $n^0 = 1/\alpha$ survives the contraction with $\epsilon_{\sigma i j k}$, which gives the spatial Levi-Civita tensor $\epsilon_{ijk} \equiv n^\sigma \epsilon_{\sigma i j k} = \sqrt{-g}\,[ijk]/\alpha = \sqrt{\gamma}\,[ijk]$ by [(15)](#eq-15) and [(21)](#eq-21). Then, with $\tilde{u}^0 = 0$,

<a id="eq-31"></a>
```math
F_{i\nu} u^\nu = \Gamma E_i + \epsilon_{ijk}\, \tilde{u}^j B^k
\tag{31}
```

which is the Lorentz force $\Gamma\left(\mathbf{E} + \mathbf{v} \times \mathbf{B}\right)$ measured by the Eulerian observer, since $\tilde{u}^j = \Gamma v^j$.

Also, since $n_i = 0$, the spatial covariant components of [(28)](#eq-28) are $u_i = \tilde{u}_i$, and the remaining components follow from them:

<a id="eq-32"></a>
```math
\tilde{u}^i = \gamma^{ij} \tilde{u}_j, \qquad
u^0 = \frac{\Gamma}{\alpha}, \qquad
u^i = \tilde{u}^i + \Gamma n^i = \tilde{u}^i - \frac{\Gamma}{\alpha}\beta^i
\tag{32}
```

with $\Gamma = \sqrt{1 + \gamma^{ij}\tilde{u}_i \tilde{u}_j}$ from [(29)](#eq-29). Hence both sides of the spatial components of [(9)](#eq-9) can be written in terms of $\tilde{u}_i$ alone. Writing the gravitational term as $\frac{1}{2}\partial_i g_{\alpha\beta}\, u^\alpha u^\beta = -\frac{1}{2}\partial_i g^{\alpha\beta}\, u_\alpha u_\beta$, substituting $g^{\mu\nu}$ from [(20)](#eq-20), with $u_0 = \beta^j \tilde{u}_j - \alpha \Gamma$, gives

<a id="eq-33"></a>
```math
\frac{dx^i}{d\tau} = \tilde{u}^i - \frac{\Gamma}{\alpha}\beta^i, \qquad
\frac{d\tilde{u}_i}{d\tau} = -\frac{\Gamma^2}{\alpha}\,\partial_i \alpha + \frac{\Gamma}{\alpha}\,\tilde{u}_k\, \partial_i \beta^k - \frac{1}{2}\,\tilde{u}_j \tilde{u}_k\, \partial_i \gamma^{jk} + \frac{q}{m}\left( \Gamma E_i + \epsilon_{ijk}\, \tilde{u}^j B^k \right)
\tag{33}
```

Finally, using $t$ as the integration parameter, $dt/d\tau = u^0 = \Gamma/\alpha$. With $\partial_i \gamma^{jk} = -\gamma^{jl}\gamma^{km}\,\partial_i \gamma_{lm}$ and $v^j = \tilde{u}^j/\Gamma$, the system becomes

<a id="eq-34"></a>
```math
\begin{aligned}
\frac{dx^i}{dt} &= \frac{\alpha}{\Gamma}\,\tilde{u}^i - \beta^i \\
\frac{d\tilde{u}_i}{dt} &= -\Gamma\,\partial_i\alpha + \tilde{u}_j\,\partial_i\beta^j + \frac{\alpha}{2\Gamma}\,\tilde{u}^j \tilde{u}^k\,\partial_i\gamma_{jk} + \alpha\frac{q}{m}\left(E_i + \epsilon_{ijk}\,v^j B^k\right)
\end{aligned}
\tag{34}
```

These are 6 coupled first-order equations for $(x^i, \tilde{u}_i)$, as anticipated in the introduction.

