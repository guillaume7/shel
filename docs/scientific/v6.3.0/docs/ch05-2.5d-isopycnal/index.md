# Chapter 5 — Mode 3: 2.5D Multi-Isopycnal Layers (`2.5d_isopycnal`)

**Mode Identifier:** `2.5d_isopycnal` · **Rust Core:** `src/wasm-engine/src/two_layer/{mod.rs, rhs.rs, advection.rs, obc.rs}`

Mode 3 bridges 2D barotropic shallow water and full 3D baroclinic oceans by stacking immiscible constant-density isopycnal layers $(\rho_k, h_k, \uvec_k)$ separated by material pycnocline interfaces $\eta_k(x,y,t)$. Because there is **zero numerical diapycnal diffusion across material isopycnals**, Mode 3 resolves sharp internal Rossby adjustment, coastally trapped internal Kelvin waves, and Phillips baroclinic shear instability at a fraction of the computational cost of a 3D mesh.

---

## 5.1 Coupled Two-Layer Governing Equations & Montgomery Potential

From [Section 1.3.2](../ch01-foundations/reduced-models.md#132-mode-3-25d-multi-isopycnal-layer-equations-25d_isopycnal), SHEL's coupled Boussinesq two-layer system evolves upper-layer thickness $h_1 = h_{1,0} + \eta_1 - \eta_2$ (density $\rho_1$), lower-layer thickness $h_2 = h_{2,0} + \eta_2$ (density $\rho_2 > \rho_1$, $h_{2,0} = \max(d - h_{1,0}, h_{\min})$), and layer velocities $(\uvec_1, \uvec_2)$:

\begin{align}
\pd{h_1}{t} + \divh(h_1 \uvec_1) &= 0, \label{eq:m3-h1} \\
\pd{h_2}{t} + \divh(h_2 \uvec_2) &= 0, \label{eq:m3-h2} \\[4pt]
\pd{\uvec_1}{t} + (\uvec_1\cdot\gradh)\uvec_1 + f\khat\times\uvec_1
&= -g\gradh\eta_1 + \nu\nabla_h^2\uvec_1 \nonumber \\
&\quad + \frac{\boldsymbol{\tau}^w}{\rho_1 h_1} - r_i(\uvec_1 - \uvec_2), \label{eq:m3-u1} \\[4pt]
\pd{\uvec_2}{t} + (\uvec_2\cdot\gradh)\uvec_2 + f\khat\times\uvec_2
&= -g\gradh\eta_1 - g'\gradh\eta_2 + \nu\nabla_h^2\uvec_2 \nonumber \\
&\quad + r_i(\uvec_1 - \uvec_2) - \frac{\boldsymbol{\tau}^b}{\rho_2 h_2}, \label{eq:m3-u2}
\end{align}

where $g' = g(\rho_2 - \rho_1)/\rho_2$ is the **reduced gravity** and $r_i$ is the interfacial quadratic/linear drag coupling momentum across the pycnocline.

### Normal-Mode Decomposition: External vs. First Internal Mode

Linearizing $\eqref{eq:m3-h1}$–$\eqref{eq:m3-u2}$ around resting thicknesses $(H_1, H_2)$ yields the fast external barotropic wave speed $c_0$ and the slow first internal baroclinic wave speed $c_1$ (and internal Rossby deformation radius $R_{d,1}$):

\begin{align}
c_0 &\approx \sqrt{g(H_1 + H_2)}, &
c_1 &\approx \sqrt{g'\,\frac{H_1 H_2}{H_1 + H_2}}, \label{eq:m3-speeds} \\[4pt]
R_{d,1} &= \frac{c_1}{\lvert f \rvert}, &
\mathrm{APE}_{\mathrm{int}} &= \frac{1}{2}\iint_{\Omega} \rho_2 g' \eta_2^2 \dd A. \label{eq:m3-rd-ape}
\end{align}

---

## 5.2 Stacked Isopycnal C-Grid Stencil (`U5/MP5` + `Cor4` + `SSP-RK3`)

<figure markdown="span">
  ![Stacked 2.5D isopycnal layer geometry and coupled C-grid Montgomery potential stencil](../assets/stencils/stencil-2.5d-isopycnal.svg)
  <figcaption markdown="span"><strong>Fig. 5.1:</strong> Mode 3 discretization. <strong>(a)</strong> Stacked two-layer isopycnal geometry ($\rho_1 < \rho_2$, free surface $\eta_1$, pycnocline $\eta_2$, interfacial drag $r_i(\uvec_1 - \uvec_2)$). <strong>(b)</strong> Coupled Arakawa C-grid Montgomery potential stencils ($M_1 = g\eta_1$, $M_2 = g\eta_1 + g'\eta_2$) paired with 5th-order Beckers <code>U5/MP5</code> advection and Track 4 4th-order skew-symmetric Kronecker Coriolis.</figcaption>
</figure>

Each layer uses SHEL's full high-order C-grid operator stack:
- **Thickness transport ($h_k \uvec_k$):** 5th-order Beckers `MP5` face reconstruction guarantees strict layer positivity ($h_k \ge h_{\min}$) and exact conservation of both layer volumes $\sum h_1 \Delta A$ and $\sum h_2 \Delta A$.
- **Momentum advection & Coriolis:** Unlimited 5th-order `U5` (exact `C6` + intrinsic $\nabla^6$ hyper-dissipation) paired with Track 4 4th-order Kronecker Coriolis `C4`, allowing zero-explicit-viscosity ($\nu = 0$) internal wave and eddy runs!

---

## Next Section

- **[5.2 Canonical Benchmarks: Phillips Baroclinic Shear Jet & Internal Kelvin Wave](benchmarks.md)** — Genuine Rust `ShelEngine` isolated 2D maps, APE-to-KE eddy conversion, and offshore exponential trapping verification.
