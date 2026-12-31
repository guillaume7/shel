# Chapter 4 — Mode 2: 2D Barotropic Shallow Water (`2d_barotropic`)

**Mode Identifier:** `2d_barotropic` · **Rust Core:** `src/wasm-engine/src/{continuity.rs, momentum.rs, adi.rs, fv_riemann.rs, wetdry.rs, tracer.rs, drifters.rs, obc.rs}`

Mode 2 is the historical foundation of SHEL (dating back to Riflet, 2010) and now encompasses **four distinct time/space solver engines**, 4-sided open boundary conditions, ROMS/Uchiyama wetting & drying, Peregrine Boussinesq dispersion, 5th-order `MP5`/`MUSCL-TVD` passive tracers, and 4th-order Runge–Kutta Lagrangian drifters.

---

## 4.1 Governing Equations & Four Solver Engines

As derived by Leibniz depth-integration in [Section 1.3.1](../ch01-foundations/reduced-models.md#131-mode-2-2d-barotropic-shallow-water-equations-2d_barotropic), the 2D barotropic shallow-water system evolves $(\eta, u, v)$ and optional passive scalar concentration $C(x,y,t)$ over variable seabed $z = -d(x,y)$ ($H = d + \eta$):

\begin{align}
\pd{\eta}{t} + \pd{(Hu)}{x} + \pd{(Hv)}{y} &= 0, \label{eq:m2-cont} \\[4pt]
\pd{(Hu)}{t} + \pd{(Hu^2)}{x} + \pd{(Huv)}{y} - fHv
&= -gH\pd{\eta}{x} + \divh(\nu H\gradh u) \nonumber \\
&\quad - \nu_4 H\nabla_h^4 u + \frac{\tau_x^w - \tau_x^b}{\rho_0}, \label{eq:m2-u} \\[4pt]
\pd{(Hv)}{t} + \pd{(Hvu)}{x} + \pd{(Hv^2)}{y} + fHu
&= -gH\pd{\eta}{y} + \divh(\nu H\gradh v) \nonumber \\
&\quad - \nu_4 H\nabla_h^4 v + \frac{\tau_y^w - \tau_y^b}{\rho_0}, \label{eq:m2-v} \\[4pt]
\pd{(HC)}{t} + \divh(H\uvec C) &= \divh(K_h H \gradh C). \label{eq:m2-tracer}
\end{align}

Quadratic bottom stress uses the logarithmic law of the wall (`bottomstress_loglaw_point` in `momentum.rs`) with von Kármán constant $\kappa = 0.4$ and roughness length $z_0$:

\begin{equation}
\boldsymbol{\tau}^b = \rho_0 C_D \lvert \uvec \rvert \uvec, \qquad
C_D = \left[\frac{\kappa}{\ln\!\left(\dfrac{H/2 + z_0}{z_0}\right)}\right]^2.
\label{eq:m2-drag}
\end{equation}

### Comparison of SHEL Mode 2 Solver Branches

| Solver (`time.integrator`) | Spatial Grid | CFL Gravity Limit | Best Use Cases |
| :--- | :--- | :--- | :--- |
| **`leapfrog_asselin`** | Arakawa C-grid | $\CFL < 1/\sqrt{2}$ | Exact MATLAB/Python calibration parity (`IC-B`, `IC-G`, `C-SU`, `T-FT`), linear waves |
| **`rk2_heun`** | Arakawa C-grid | $\CFL < 1$ | High-order `MP5`/biharmonic wakes (Von Kármán), $\beta$-plane gyres, wetting & drying |
| **`semi_implicit_adi`** | Arakawa C-grid | Unconditional ($\eta$) | Deep basins ($H \sim 4000\;\mathrm{m}$) where barotropic $c_0 \approx 200\;\mathrm{m\,s^{-1}}$ restricts explicit $\Delta t$ |
| **`fv_hll` / `fv_rusanov`** | Cell-centered FV | $\CFL < 0.5$ (`SSP-RK2`) | Supercritical hydraulic jumps ($\Fr > 1$), dam-break bores, steep emergent islands (Audusse Lake-at-Rest) |

---

## 4.2 Peregrine Boussinesq Dispersion & RK4 Lagrangian Drifters

When short coastal waves satisfy $kH \sim \mathcal{O}(0.5\text{–}1.5)$, hydrostatic SWE overestimate phase speed ($c_0 = \sqrt{gH}$ for all $k$) and steepen waves indefinitely. Enabling **Peregrine (1967) Boussinesq dispersion** adds the implicit elliptic operator $(1 - \tfrac{1}{3}d^2\partial_{xx})\partial_t u = \mathrm{RHS}_{\mathrm{SWE}}$, solved cleanly in $\mathcal{O}(N_x N_y)$ via row/column SPD Thomas TDMA to recover the physical dispersion relation $c^2(k) = gH / (1 + \tfrac{1}{3}(kH)^2)$.

Simultaneously, SHEL advects passive Lagrangian floats $\mathrm{d}\xvec_p/\mathrm{d}t = \uvec(\xvec_p, t)$ using 4-stage Runge–Kutta (`drifters.rs`) with independent bilinear interpolation on the staggered U- and V-grids so closed vortices exhibit zero spurious outward spiraling.

<figure markdown="span">
  ![Peregrine Boussinesq dispersive tridiagonal stencil and RK4 Lagrangian drifter stencil](../assets/stencils/stencil-2d-peregrine-rk4.svg)
  <figcaption markdown="span"><strong>Fig. 4.1:</strong> Mode 2 specialized operators. <strong>(a)</strong> Peregrine (1967) weakly dispersive Boussinesq 3-point implicit tridiagonal stencil per row/column recovering physical wave dispersion $c^2(k) = gH/(1 + \tfrac{1}{3}(kH)^2)$. <strong>(b)</strong> 4-stage Runge–Kutta Lagrangian drifter advection with staggered C-grid bilinear interpolation and dry-mask boundary sliding.</figcaption>
</figure>

---

## Next Section

- **[4.2 Canonical Benchmarks & Live Experiment Runs](benchmarks.md)** — Sustained Von Kármán Vortex Street (live screenshot), 3-engine machine-precision calibration table, Dam Break / Shock-Capturing FV, and Stommel/Munk $\beta$-plane gyres.
