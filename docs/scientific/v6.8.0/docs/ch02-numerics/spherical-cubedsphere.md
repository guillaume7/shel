# 2.6 Spherical & Equiangular Cubed-Sphere Numerical Recipes

On a full planet (Modes 5 and 6), classical latitude–longitude grids suffer from the **polar singularity**: zonal grid spacing shrinks as $\Delta x = a\cos\phi\,\Delta\lambda \to 0$ near $\phi = \pm 90^\circ$, forcing either tiny CFL time steps or aggressive polar Fourier filters that break conservation.

SHEL eliminates the polar singularity completely using an **Equiangular Gnomonic Cubed-Sphere** (`src/wasm-engine/src/planetary/grid.rs`, `solver.rs`) with $6$ right-handed panels of $N_c \times N_c$ active cells surrounded by $N_g = 2$ ghost rings.

<figure markdown="span">
  ![Equiangular cubed-sphere 6-panel net and cross-edge Cartesian vector halo stencil](../assets/stencils/stencil-cubedsphere-halo.svg)
  <figcaption markdown="span"><strong>Fig. 2.7:</strong> Spherical cubed-sphere numerical recipes. <strong>(a)</strong> Unfolded 6-panel equiangular gnomonic cubed-sphere ($6 \times N_c \times N_c$, $\xi, \eta_{\mathrm{cs}} \in [-\pi/4, +\pi/4]$) with zero polar singularity. <strong>(b)</strong> Cross-edge halo exchange lifting panel velocities to 3D Cartesian vectors $\mathbf{v} \in \mathbb{R}^3$ for 4-point cubic Lagrange interpolation, paired with exact 12-edge twin flux averaging for machine-precision global mass conservation.</figcaption>
</figure>

---

## 2.6.1 Analytic Gnomonic Metric Tensor & Contravariant/Covariant Basis

Each panel uses uniform central-angle coordinates $(\xi, \eta_{\mathrm{cs}}) \in [-\pi/4, +\pi/4]^2$ with gnomonic tangents $X = \tan\xi$, $Y = \tan\eta_{\mathrm{cs}}$, and radial factor $\delta = \sqrt{1 + X^2 + Y^2}$. A point on the sphere of radius $a$ is $\mathbf{r}(\xi, \eta_{\mathrm{cs}}) = a\,\mathbf{q}(X,Y)/\delta$ (for Panel 0: $\mathbf{q} = (1, X, Y)$).

The exact analytic covariant basis vectors $\mathbf{a}_1 = \partial\mathbf{r}/\partial\xi$ and $\mathbf{a}_2 = \partial\mathbf{r}/\partial\eta_{\mathrm{cs}}$ define the non-orthogonal covariant metric tensor $g_{\alpha\beta} = \mathbf{a}_\alpha \cdot \mathbf{a}_\beta$ and cell Jacobian $\sqrt{g}$:

\begin{align}
g_{11} &= \frac{a^2(1 + X^2)^2(1 + Y^2)}{\delta^4}, \qquad
g_{22} = \frac{a^2(1 + X^2)(1 + Y^2)^2}{\delta^4}, \label{eq:cs-gdiag} \\
g_{12} &= -\frac{a^2 X Y (1 + X^2)(1 + Y^2)}{\delta^4}, \qquad
\sqrt{g} = \frac{a^2 (1 + X^2)(1 + Y^2)}{\delta^3}. \label{eq:cs-sqrtg}
\end{align}

Physical velocities are represented dually by **covariant** components $(u_1, u_2) = (\mathbf{v}\cdot\mathbf{a}_1,\; \mathbf{v}\cdot\mathbf{a}_2)$ and **contravariant** components $(u^1, u^2)$ via the inverse metric $g^{\alpha\beta} = (g_{\alpha\beta})^{-1}$:

\begin{equation}
u^1 = g^{11} u_1 + g^{12} u_2, \qquad
u^2 = g^{12} u_1 + g^{22} u_2, \qquad
\mathbf{v} = u^1 \mathbf{a}_1 + u^2 \mathbf{a}_2.
\label{eq:cs-dual}
\end{equation}

---

## 2.6.2 Zero-Christoffel Vector-Invariant Covariant Equations

Writing spherical momentum in advective component form requires Christoffel symbols $\Gamma^k_{ij} u^i u^j$, which are non-conservative and generate spurious metric-cancellation errors along cube edges. Instead, SHEL solves the **exact vector-invariant covariant spherical equations**:

\begin{align}
\pd{h}{t} &= -\frac{1}{\sqrt{g}}\left[\pd{(\sqrt{g}\,h\,u^1)}{\xi} + \pd{(\sqrt{g}\,h\,u^2)}{\eta_{\mathrm{cs}}}\right], \label{eq:cs-cont} \\
\pd{u_1}{t} &= -\pd{B}{\xi} + \sqrt{g}\,(f + \zeta)\,u^2 + \mathcal{D}_1, \label{eq:cs-u1} \\
\pd{u_2}{t} &= -\pd{B}{\eta_{\mathrm{cs}}} - \sqrt{g}\,(f + \zeta)\,u^1 + \mathcal{D}_2, \label{eq:cs-u2}
\end{align}

where the Bernoulli head $B$ and relative vorticity $\zeta$ are pure coordinate expressions with **zero Christoffel symbols**:

\begin{align}
B &= g(h + h_s) + \Phi_{M_2} + \frac{1}{2}\bigl(u_1 u^1 + u_2 u^2\bigr), \label{eq:cs-bernoulli} \\
\zeta &= \frac{1}{\sqrt{g}}\left(\pd{u_2}{\xi} - \pd{u_1}{\eta_{\mathrm{cs}}}\right). \label{eq:cs-vort}
\end{align}

---

## 2.6.3 3D Cartesian Vector Halo Exchange & 12-Edge Flux Twin Matching

Across any of the $12$ cube edges, the local panel basis $(\mathbf{a}_1, \mathbf{a}_2)$ rotates discontinuously. Directly interpolating $(u_1, u_2)$ across an edge produces severe grid-imprinting noise!

!!! tip "Cubed-Sphere Recipe (`grid.rs` & `solver.rs`)"
    1. **Lift to smooth $\mathbb{R}^3$ Cartesian vectors:** At every interior cell, compute $\mathbf{v} = (v_x, v_y, v_z) = u^1 \mathbf{a}_1 + u^2 \mathbf{a}_2$.
    2. **Cubic Lagrange halo interpolation:** Fill each ghost cell on the receiving panel's $N_g = 2$ halo ring using precomputed 4-point cubic Lagrange taps (`GhostCellMap.taps`) from the owning neighbor panel on $(v_x, v_y, v_z)$, then project onto the receiving panel's analytic covariant basis: $u_\alpha^{\mathrm{ghost}} = \mathbf{v}^{\mathrm{ghost}} \cdot \mathbf{a}_\alpha^{\mathrm{ghost}}$.
    3. **Exact 12-edge twin flux averaging (`EdgeFluxPair`):** Along each shared cube edge, Panel $A$ and Panel $B$ average their independently reconstructed edge mass fluxes with orientation sign $s_{B\to A} \in \{+1, -1\}$:

        \begin{equation}
        F_{\mathrm{avg},\,A} = \frac{1}{2}\bigl(F_A + s_{B\to A}\,F_B\bigr), \qquad
        F_{\mathrm{avg},\,B} = s_{B\to A}\,F_{\mathrm{avg},\,A}.
        \label{eq:cs-flux-twin}
        \end{equation}

        Because flux leaving Panel $A$ identically equals flux entering Panel $B$, global planetary mass $\sum_{p,i,j} \sqrt{g}\,h\,\Delta\xi^2$ is conserved to **machine precision ($\sim 10^{-16}$)**!
    4. **Spherical 4th-order hyperdiffusion:** To suppress grid-scale cube-edge noise without damping planetary Rossby waves, SHEL applies covariant biharmonic hyperdiffusion $-\nu_4 \nabla_s^4 \mathbf{u}$ using the metric Laplace–Beltrami operator $\nabla_s^2 \phi = \frac{1}{\sqrt{g}}\partial_\alpha(\sqrt{g}\,g^{\alpha\beta}\partial_\beta \phi)$ in two masked passes.
