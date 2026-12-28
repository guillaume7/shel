# Chapter 3 — Mode 1: 1D Vertical Water Column (`1d_column`)

**Mode Identifier:** `1d_column` · **Rust Core:** `src/wasm-engine/src/hydro3d/{step.rs, baroclinic.rs, numerics.rs}`

Mode 1 resolves vertical momentum mixing, inertial oscillations, Ekman spirals, solar penetrative heating, air–sea heat fluxes, and seasonal mixed-layer deepening in a horizontally homogeneous water column ($\partial_x = \partial_y = 0$, $w = 0$). It serves both as a standalone ocean boundary-layer laboratory (e.g., **Ocean Weather Station Papa**) and as the exact vertical-physics kernel embedded inside every active column of SHEL's 3D baroclinic ocean (Mode 4).

---

## 3.1 Governing 1D Column Equations & Boundary Conditions

From the Reynolds-averaged Boussinesq reduction ([Section 1.3.3](../ch01-foundations/reduced-models.md#133-mode-1-1d-vertical-water-column-1d_column)), the prognostic column state $(u, v, T, S, k, \varepsilon)$ evolves on $N_z$ vertical layers spanning $z \in [-d, 0]$:

\begin{align}
\pd{u}{t} - f v &= \pd{}{z}\!\left(\nu_v \pd{u}{z}\right), &
\pd{v}{t} + f u &= \pd{}{z}\!\left(\nu_v \pd{v}{z}\right), \label{eq:1d-mom} \\[4pt]
\pd{T}{t} &= \pd{}{z}\!\left(K_v \pd{T}{z}\right) + \frac{1}{\rho_0 c_p}\pd{I(z)}{z}, &
\pd{S}{t} &= \pd{}{z}\!\left(K_v \pd{S}{z}\right), \label{eq:1d-ts}
\end{align}

with $c_p = 3985\;\mathrm{J\,kg^{-1}\,K^{-1}}$ (`CP_SEAWATER`) and dynamic surface/bottom flux conditions:

\begin{align}
\left.\nu_v \pd{\uvec_h}{z}\right|_{z=0} &= \frac{\boldsymbol{\tau}^w}{\rho_0}, &
\left.\nu_v \pd{\uvec_h}{z}\right|_{z=-d} &= \frac{\boldsymbol{\tau}^b}{\rho_0} = C_D \lvert \uvec_0 \rvert \uvec_0, \label{eq:1d-bc-mom} \\[4pt]
\left.K_v \pd{T}{z}\right|_{z=0} &= \frac{Q_{\mathrm{net}}}{\rho_0 c_p}, &
\left.K_v \pd{T}{z}\right|_{z=-d} &= 0, \qquad
\left.K_v \pd{S}{z}\right|_{z=0,-d} = 0. \label{eq:1d-bc-ts}
\end{align}

### Analytical Reference: Steady Ekman Spiral & Inertial Period

For constant $\nu_v$ and steady zonal wind stress $\tau_x^w$ in deep water, $\eqref{eq:1d-mom}$ admits the classical **Ekman (1905) spiral** with Ekman depth $\delta_E = \sqrt{2\nu_v / |f|}$:

\begin{equation}
u(z) + \mathrm{i}v(z) = \frac{\tau_x^w}{\rho_0 \sqrt{f\nu_v}}\,e^{-\mathrm{i}\pi/4}\,e^{(1+\mathrm{i})z/\delta_E},
\label{eq:ekman-spiral}
\end{equation}

showing a $45^\circ$ deflection to the right of the wind in the Northern Hemisphere ($f > 0$), while sudden wind impulses excite **inertial oscillations** rotating clockwise with exact inertial period $T_i = 2\pi / |f|$ ($\approx 15.6\;\mathrm{h}$ at $50^\circ\mathrm{N}$).

---

## 3.2 Turbulence Closures (`Pacanowski–Philander` & `GOTM k–ε / MY2.5`)

At every layer $k$, SHEL computes the squared vertical shear $S^2$ and buoyancy frequency squared $N^2$:

\begin{equation}
S^2 = \left(\pd{u}{z}\right)^2 + \left(\pd{v}{z}\right)^2, \qquad
N^2 = -\frac{g}{\rho_0}\pd{\rho'}{z}, \qquad
\Ri_g = \max\!\left(0,\; \frac{N^2}{S^2 + 10^{-10}}\right).
\label{eq:shear-buoy}
\end{equation}

### Option A: Pacanowski & Philander (1981) Algebraic Closure

\begin{equation}
\nu_v = \nu_0 + \frac{\nu_{\max}}{(1 + 5\Ri_g)^2}, \qquad
K_v = K_{v,\mathrm{bg}} + \frac{\nu_v}{1 + 5\Ri_g}.
\label{eq:pp81}
\end{equation}

### Option B: GOTM $k$–$\varepsilon$ & Mellor–Yamada 2.5 (Patankar Positive Update)

For active mixed-layer entrainment (`gotm_keps`, `gotm_my25`), SHEL integrates turbulent kinetic energy $k$ and dissipation rate $\varepsilon$ with shear production $P = \nu_v S^2$ and buoyancy flux $B = -K_v N^2$. Defining $P_+ = P + \max(0, B)$ and $B_- = \max(0, -B)$, SHEL applies a **Patankar linear-implicit update** (`hydro3d/step.rs`):

\begin{align}
k^{n+1} &= \frac{k^n + \Delta t\,P_+}{1 + \Delta t\,(\varepsilon^n + B_-)/k^n}, \label{eq:patankar-k} \\[4pt]
\varepsilon^{n+1} &= \frac{\varepsilon^n + \Delta t\,\max(0,\; c_{\varepsilon 1} P + c_{\varepsilon 3} B)\,(\varepsilon^n / k^n)}{1 + \Delta t\,c_{\varepsilon 2}\,(\varepsilon^n / k^n)}, \label{eq:patankar-eps}
\end{align}

with canonical constants $c_\mu = 0.09$ (`gotm_keps`) or $0.085$ (`gotm_my25`), $c_{\varepsilon 1} = 1.44$, $c_{\varepsilon 2} = 1.92$, and $c_{\varepsilon 3} = -0.4$ for stable stratification ($N^2 > 0$) or $+1.0$ for unstable convection ($N^2 \le 0$). Because every numerator and denominator is strictly positive, **Patankar's recipe guarantees $k^{n+1} \ge k_{\min} = 10^{-6}\;\mathrm{m^2\,s^{-2}}$ and $\varepsilon^{n+1} \ge \varepsilon_{\min} = 10^{-9}\;\mathrm{m^2\,s^{-3}}$ unconditionally** for any $\Delta t$!

Eddy viscosity and diffusivity follow via Galperin/Canuto stratification stability functions:

\begin{align}
S_m &= \frac{1}{1 + 3\Ri_g}, \qquad S_h = \frac{1}{1 + 5\Ri_g}, \label{eq:stab-funcs} \\[4pt]
\nu_v &= \nu_0 + c_\mu S_m \frac{(k^{n+1})^2}{\varepsilon^{n+1}}, \qquad
K_v = K_{v,\mathrm{bg}} + c_\mu S_h \frac{(k^{n+1})^2}{\varepsilon^{n+1}}. \label{eq:eddy-visc}
\end{align}

---

## 3.3 Jerlov Type I Solar Penetration & Implicit Thomas TDMA Stencil

Downward solar irradiance attenuates via a two-band **Jerlov Type I** open-ocean exponential profile ($z_{\mathrm{depth}} \ge 0$ downward from the surface):

\begin{align}
I(z_{\mathrm{depth}}) &= I_0\left(0.58\,e^{-z_{\mathrm{depth}}/0.35} + 0.42\,e^{-z_{\mathrm{depth}}/23.0}\right), \label{eq:jerlov} \\[4pt]
\Delta T_k^{\mathrm{solar}} &= \frac{\Delta t}{\rho_0 c_p \Delta z_k}\bigl[I(z_{\mathrm{top},k}) - I(z_{\mathrm{bot},k})\bigr], \label{eq:jerlov-heat}
\end{align}

with any residual flux at $k = 0$ absorbed cleanly at the seabed (`baroclinic.rs`).

<figure markdown="span">
  ![1D vertical staggered sigma column and SPD Thomas TDMA stencil](../assets/stencils/stencil-1d-thomas-column.svg)
  <figcaption markdown="span"><strong>Fig. 3.1:</strong> Mode 1 vertical discretization. <strong>(a)</strong> Staggered $N_z$-layer $\sigma$-column locating $(u, v, T, S, k, \varepsilon)$ at cell centers and eddy diffusivities $(\nu_v, K_v)$ plus solar irradiance $I(z)$ at layer interfaces. <strong>(b)</strong> Unconditionally stable backward-Euler SPD tridiagonal Thomas TDMA system solved in $\mathcal{O}(N_z)$ operations per column.</figcaption>
</figure>

All vertical diffusive updates solve the strictly diagonally dominant SPD tridiagonal system (`solve_vertical_diffusion_column_f64`):

\begin{equation}
-a_k\,\phi_{k-1}^{n+1} + (1 + a_k + c_k)\,\phi_k^{n+1} - c_k\,\phi_{k+1}^{n+1} = \phi_k^* + \mathrm{BC}_k,
\label{eq:1d-tdma}
\end{equation}

where $a_k = \frac{\Delta t\,K_{v,k-1/2}}{\Delta z_k \Delta z_{k-1/2}}$ and $c_k = \frac{\Delta t\,K_{v,k+1/2}}{\Delta z_k \Delta z_{k+1/2}}$, ensuring exact tracer conservation, zero overshoots (discrete maximum principle), and unconditional stability even for sub-meter surface layers!

---

## Next Section

- **[3.2 Benchmark Experiment: Ocean Weather Station Papa ($50^\circ\mathrm{N}, 145^\circ\mathrm{W}$)](ows-papa.md)** — Live SHEL simulation screenshot, reproducible parameter contract, and mixed-layer entrainment diagnostics.
