## Gluing the faces of a grid

Crossing a glued face of the domain leads back into it, through the same face or the opposite one. The points of the two faces are matched by a map $A: x \mapsto x'$, where $x = (x_1, x_2, \dots)$ are the coordinates along the face. Direction $i$ covers $[a_i, b_i]$, with length $L_i = b_i - a_i$, and has $N_i$ cells at the coarsest level. Each refinement level halves the cells.

**Theorem.** Assume that

1. $A$ is one-to-one and onto, and continuously differentiable,
2. $A$ does not mix vector components: $v'^i$ depends only on $v^i$,
3. $A$ maps every cell onto a cell of the same level, at every refinement level.

(Assumptions 2 and 3 are not necessary, but keep the code simpler)

Then, in every direction $i$,

$$x_i' = \sigma_i x_i + c_i, \qquad \sigma_i = \pm 1,$$

with $\sigma_i$ and $c_i$ constant over the whole face (and $x_i'$ taken modulo $L_i$ if direction $i$ is periodic).

**Proof.**

*Each coordinate depends only on itself.* Vectors transform as $v'^i = \sum_j (\partial x_i'/\partial x_j)\, v^j$, so assumption 2 gives $\partial x_i'/\partial x_j = 0$ for $j \neq i$. The face is connected, hence $x_i' = f_i(x_i)$. In a periodic direction, $f_i$ is taken unwrapped, as a continuous function on the real line.

*$f_i$ is monotonic.* Since $A$ is one-to-one, so is $f_i$, and a continuous one-to-one function of one variable is strictly monotonic. Let $\sigma_i = 1$ if it increases, and $-1$ if it decreases.

*The form holds on the cell edges.* Let $h$ be the cell size along $i$ at some level. By assumption 3, a cell $[x, x + h]$ is mapped onto an interval of the same length, so $f_i(x + h) - f_i(x) = \sigma_i h$. Going from edge to edge, $f_i(x) = \sigma_i x + c_i$ on all the edges of that level. The edges of a level are also edges of every finer one, so $c_i$ is the same at all levels.

*It holds everywhere.* The edges of all levels together are dense, and $f_i$ is continuous. $\blacksquare$

**The constants.** The edges of the coarsest level are also mapped onto each other, so

$$c_i = \frac{k_i}{N_i} L_i \quad (\sigma_i = 1), \qquad c_i = a_i + b_i + \frac{k_i}{N_i} L_i \quad (\sigma_i = -1),$$

with $k_i$ an integer. If direction $i$ is not periodic, $[a_i, b_i]$ must be mapped onto itself, so $k_i = 0$. A gluing is therefore given by a *flip* ($\sigma_i = -1$) and a *shift* (the fraction $k_i/N_i$ of the domain) per direction, and the component $v^i$ is multiplied by $\sigma_i$.

**Corollary (a face glued to itself).** Crossing such a face twice must give back the same point, $A^2 = 1$. Where $\sigma_i = 1$, this requires $2c_i = 0$ modulo $L_i$, so the shift is either $0$ or half the domain. Where $\sigma_i = -1$, it holds for any shift. The case $A = 1$ is excluded: the path would be retraced, which is a mirror, and so a boundary condition rather than a gluing.

**Example.** At the pole $\vartheta = 0$ of $(s, \vartheta, \phi)$, the face is glued to itself with $s' = s$ and $\phi' = \phi + \pi$, half of the $2\pi$ range.

**Remarks.**

- Assumption 3 is essential. On $[0, 1]$, the map $x' = (1 - x)/(1 + x)$ satisfies the other two, and even $A^2 = 1$, but it stretches some cells and squeezes others.
- Without assumption 2, directions with the same number of cells and blocks could also be swapped.
- The theorem says which gluings fit the grid, not which are physical. The metric and the fields must also agree across the face, which depends on the spacetime and the coordinates.