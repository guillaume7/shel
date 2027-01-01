# Chapter 7 — Mode 5: 2D Planetary Shallow Water (`2d_planetary`)

Mode 5 extends SHEL's barotropic shallow-water dynamics to the **entire rotating sphere** without polar singularities, meridian convergence CFL bottlenecks, or zonal Fourier filtering. It runs on an **Equiangular Gnomonic Cubed-Sphere** (`src/wasm-engine/src/planetary/`) composed of 6 identical panels of $N_c \times N_c$ cells ($6 N_c^2$ global cells), advancing the **vector-invariant covariant spherical shallow-water equations** with exact 12-edge telescopic mass conservation and 3-stage SSP-RK3 time integration.

---

## 7.1 Equiangular Gnomonic Cubed-Sphere Geometry

As introduced in [Section 2.6](../ch02-numerics/spherical-cubedsphere.md), each of the six cube faces $p \in \{0,\dots,5\}$ is parameterized by equiangular gnomonic coordinates $(\xi, \eta) \in [-\tfrac{\pi}{4}, +\tfrac{\pi}{4}]^2$ with uniform grid spacing $\Delta\xi = \Delta\eta = \pi / (2 N_c)$. Defining $X = \tan\xi$, $Y = \tan\eta$, and $\delta = \sqrt{1 + X^2 + Y^2}$, the covariant metric tensor $g_{ij}$, contravariant inverse $g^{ij}$, and surface Jacobian $\sqrt{g}$ are identical on all six panels:

$$
\begin{aligned}
g_{ij} &= \frac{R^2}{\delta^4\cos^2\xi\,\cos^2\eta}
\begin{pmatrix}
1 + X^2 & -XY \\
-XY & 1 + Y^2
\end{pmatrix}, \\[8pt]
\sqrt{g} &= \sqrt{\det g_{ij}} = \frac{R^2}{\delta^3\,\cos^2\xi\,\cos^2\eta}, \\[8pt]
g^{ij} &= \frac{\delta^2\,\cos^2\xi\,\cos^2\eta}{R^2}
\begin{pmatrix}
1 + Y^2 & XY \\
XY & 1 + X^2
\end{pmatrix}.
\end{aligned}
$$

The local covariant velocity components $(u_1, u_2)$ and contravariant components $(u^1, u^2)$ are linked at every cell by $u^i = g^{ij} u_j$, so the specific kinetic energy is the exact coordinate-invariant contraction:

$$
K = \tfrac{1}{2}\,\mathbf{u}\cdot\mathbf{u} = \tfrac{1}{2}\bigl(u_1 u^1 + u_2 u^2\bigr).
$$

Because the worst-to-best cell-area ratio across the entire sphere is only $\sqrt{2} \approx 1.414$ (versus $\infty$ on a longitude–latitude grid), explicit time steps remain globally uniform even over the North and South Poles.

---

## 7.2 Vector-Invariant Covariant Spherical SWE

Writing the spherical shallow-water momentum equations in **vector-invariant covariant form** eliminates all Christoffel symbols $\Gamma^k_{ij}$ identically, collapsing advection and metric curvature into a single Bernoulli-head gradient plus an absolute-vorticity cross-product:

$$
\begin{aligned}
\frac{\partial h}{\partial t}
&= -\frac{1}{\sqrt{g}}\!\left[
\frac{\partial}{\partial \xi}\!\bigl(\sqrt{g}\,h\,u^1\bigr)
+ \frac{\partial}{\partial \eta}\!\bigl(\sqrt{g}\,h\,u^2\bigr)
\right]
- \frac{h - h_{\mathrm{eq}}}{\tau_{\mathrm{rad}}}, \\[8pt]
\frac{\partial u_1}{\partial t}
&= +\sqrt{g}\,u^2\,(f + \zeta)
- \frac{\partial E}{\partial \xi}
- \left(r + \frac{C_d\,\lvert\mathbf{u}\rvert}{h}\right) u_1
- \nu_4\,\Delta^4 u_1, \\[8pt]
\frac{\partial u_2}{\partial t}
&= -\sqrt{g}\,u^1\,(f + \zeta)
- \frac{\partial E}{\partial \eta}
- \left(r + \frac{C_d\,\lvert\mathbf{u}\rvert}{h}\right) u_2
- \nu_4\,\Delta^4 u_2,
\end{aligned}
$$

where the Coriolis parameter is $f = 2\Omega\sin\phi$, the relative vorticity and Bernoulli head are:

$$
\begin{aligned}
\zeta &= \frac{1}{\sqrt{g}}\!\left(\frac{\partial u_2}{\partial \xi} - \frac{\partial u_1}{\partial \eta}\right), \\[6pt]
E &= g\,(h + h_s) + \Phi_{M_2}(\lambda, \phi, t) + \tfrac{1}{2}\bigl(u_1 u^1 + u_2 u^2\bigr),
\end{aligned}
$$

and $h_s(\lambda, \phi)$ is bottom topography (or planetary orography). A passive tracer $q$ is advected conservatively alongside mass via $\partial_t(hq) + \nabla_S\cdot(h q \mathbf{u}) = 0$.

### Exact Astronomical $M_2$ Lunar Tidal Potential

For Earth global ocean tides (`preset = "earth_m2_tides"`), SHEL includes the exact semi-diurnal $M_2$ astronomical equilibrium tidal geopotential with Earth's elastic Love-number reduction factor $(1 + k_2 - h_2) \approx 0.69$:

$$
\begin{aligned}
\Phi_{M_2}(\lambda, \phi, t) &= -g\,(1 + k_2 - h_2)\,A_{M_2}\,R_{\mathrm{ramp}}(t) \\
&\quad \times \cos^2\phi\,\cos\!\bigl(2\lambda - \omega_{M_2} t\bigr), \\[6pt]
A_{M_2} &= 0.242\,334\;\mathrm{m}, \\
\omega_{M_2} &= 1.405\,189\times 10^{-4}\;\mathrm{rad\,s^{-1}}\;(T_{M_2} = 12.4206\;\mathrm{h}),
\end{aligned}
$$

where $R_{\mathrm{ramp}}(t) = \min(t / T_{\mathrm{ramp}},\, 1)$ smoothly ramps the tidal forcing over $T_{\mathrm{ramp}} = 12\;\mathrm{h}$ to prevent spurious initial gravity-wave shock.

---

## 7.3 Discrete Stencil, 12-Edge Flux Matching & Coastline Masking

Every stage of the 3-stage Shu–Osher SSP-RK3 integrator (`src/wasm-engine/src/planetary/solver.rs`) executes four clean geometric steps:

1. **Vector Halo Exchange via 3D Cartesian Tangent Projection:** Before computing gradients, ghost rings (`NG = 2`) around each panel are populated by transforming neighbor covariant velocities into 3D geocentric Cartesian vectors $(v_x, v_y, v_z)$, interpolating onto the ghost point using 4th-order Lagrange interpolation along the neighbor panel edge, and projecting back onto the destination panel's covariant basis $(\mathbf{a}_1, \mathbf{a}_2)$.
2. **4th-Order Well-Balanced Mass Flux + Checkerboard Dissipation:** On every interior ocean $\xi$-face (and symmetrically on $\eta$-faces), the flux $F = \sqrt{g}\,h\,u^1$ is reconstructed to 4th order with gentle 4th-order wave-speed dissipation acting solely on the free-surface height $\eta_{\mathrm{tot}} = h + h_s$ (preserving lake-at-rest equilibrium):

$$
\begin{aligned}
F_{i+1/2} &= \frac{7\,(F_L + F_R) - (F_{LL} + F_{RR})}{12} \\
&\quad + \frac{c_4}{12}\,\lambda_{i+1/2}\,\sqrt{g}_{i+1/2}\,\bigl(\eta_{RR} - 3\eta_R + 3\eta_L - \eta_{LL}\bigr),
\end{aligned}
$$

with local wave speed $\lambda_{i+1/2} = \lvert u^1_{i+1/2}\rvert + \sqrt{g\,h_{i+1/2}\,g^{11}_{i+1/2}}$ and $c_4 = 0.10$. Next to masked continents, the stencil automatically degrades to 2nd-order Rusanov, and across any ocean–land face $F_{i+1/2} \equiv 0$ identically.
3. **Exact 12-Edge Telescopic Symmetrization:** Across all 12 shared cube edges, fluxes computed independently from Panel A and Panel B are symmetrized via $F_a \leftarrow \tfrac{1}{2}(F_a + s_{b\to a} F_b)$ and $F_b \leftarrow s_{b\to a} F_a$ (where $s_{b\to a} \in \{-1, +1\}$ aligns outward normals). Every flux leaving one panel enters its neighbor to the last bit, guaranteeing **global mass conservation to $< 10^{-13}$** over multi-week runs.
4. **4th-Order Biharmonic Hyperdiffusion:** To remove grid-scale enstrophy cascade without damping synoptic Rossby waves, SHEL applies a scale-selective 5-point biharmonic operator in $(\xi,\eta)$:

$$
\begin{aligned}
-\nu_4\,\Delta^4 u_m &= -\gamma_{\mathrm{hd}}\,\bigl[
(u_{i+2} - 4u_{i+1} + 6u_i - 4u_{i-1} + u_{i-2}) \\
&\qquad\qquad + (u_{j+2} - 4u_{j+1} + 6u_j - 4u_{j-1} + u_{j-2})
\bigr],
\end{aligned}
$$

with $\gamma_{\mathrm{hd}} = c_{\mathrm{hd}}\,\bigl(\sqrt{g H_0}/(R\,\Delta\xi)\bigr)/16$.

<figure markdown="span">
  ![Mode 5 2D Planetary Cubed-Sphere Vector-Invariant Covariant SWE Stencil](../assets/stencils/stencil-2d-planetary-swe.svg)
  <figcaption markdown="span"><strong>Fig. 7.1:</strong> Master discrete stencil of SHEL Mode 5 (<code>2d_planetary</code>). <strong>(A)</strong> 4th-order mass flux with lake-at-rest wave dissipation and exact 12-edge telescopic flux symmetrization across shared cube seams. <strong>(B)</strong> 5-point cross stencil for 4th-order covariant vorticity $\zeta$, Bernoulli head $E$ (including $M_2$ tidal potential), and scale-selective biharmonic hyperdiffusion $-\nu_4\Delta^4\mathbf{u}$.</figcaption>
</figure>
