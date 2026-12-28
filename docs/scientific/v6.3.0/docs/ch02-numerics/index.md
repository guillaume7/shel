# Chapter 2 — Numerical Recipes & Master Stencil Atlas

This chapter is the complete discrete operator reference for **SHEL `v6.3.0`**. Every term (parcel) of the governing fluid PDEs derived in [Chapter 1](../ch01-foundations/index.md) is documented with its exact discrete formula, truncation-error and stability analysis, Rust/WASM implementation notes, and a dedicated **SVG stencil diagram**.

## 2.1 Arakawa C-Grid Geometry & Operator Map

SHEL discretizes regional and 3D baroclinic domains on an **Arakawa C-grid** (Arakawa & Lamb, 1977), staggering scalar variables ($\eta, H, T, S, \rho', p$) at **T-cell centers** $(i,j)$, zonal velocity $u$ on **U-faces** $(i-\tfrac{1}{2}, j)$, and meridional velocity $v$ on **V-faces** $(i, j-\tfrac{1}{2})$.

| PDE Parcel | Available Schemes in SHEL `v6.3.0` | Order | Stencil Footprint | Section |
| :--- | :--- | :--- | :--- | :--- |
| **Continuity** | C-grid flux divergence (`continuity.rs`) | $\mathcal{O}(\Delta x^2)$ | 5-point (`T` $\leftarrow$ 4 `U`/`V` faces) | [2.1](#211-continuity-barotropic-pressure-gradient-stencils) |
| **Barotropic PG** | Compact 2-point C-grid gradient | $\mathcal{O}(\Delta x^2)$ | 2-point (`U` $\leftarrow$ 2 `T` cells) | [2.1](#211-continuity-barotropic-pressure-gradient-stencils) |
| **Advection** | `CD2`, `U1`, `MUSCL-TVD (MC)`, `U3/Koren`, `U5/MP5` | 1st–5th | 2-, 4-, and 6-point upwind-biased | [2.2 Advection](advection.md) |
| **Coriolis** | 4-pt C-grid, Espelid, **Track 4** 16-pt Kronecker | 2nd / 4th | $2\times 2$ or $4\times 4$ skew-symmetric | [2.3 Coriolis & Viscosity](coriolis-viscosity.md) |
| **Viscosity** | Harmonic $\nabla^2$, Biharmonic $\nabla^4$, Smagorinsky, No-Slip Wall | 2nd / 4th | 5-point / 13-point + wall ghost | [2.3 Coriolis & Viscosity](coriolis-viscosity.md) |
| **Time Integration** | Leapfrog–Asselin, Heun/SSP-RK2, SSP-RK3, ADI, Thomas TDMA | 2nd / 3rd | 3-level / 3-stage / implicit column | [2.4 Time & Godunov FV](time-and-fv.md) |
| **Shock-Capturing FV** | Audusse Hydrostatic Reconstruction + `Rusanov` / `HLL` | 1st / 2nd | Cell-centered Riemann fan | [2.4 Time & Godunov FV](time-and-fv.md) |
| **OBCs & Wet/Dry** | Flather, Active Geostrophic Inflow, Orlanski, Sponge, ROMS Wet/Dry | 1st / 2nd | Boundary strip + wet-face gate | [2.5 OBCs & Wetting/Drying](obc-wetdry.md) |
| **Spherical Cubed-Sphere** | Zero-Christoffel covariant, $\mathbb{R}^3$ vector halo, 12-edge flux twins | 2nd / 4th | $6 \times N_c^2$, $N_g = 2$ cubic halo | [2.6 Spherical Cubed-Sphere](spherical-cubedsphere.md) |
| **Secret Recipes** | 10 battle-tested numerical safeguards (wall shear, `f32` cure, Lake-at-Rest) | All | Code-verified guardrails | [2.7 Secret Recipes](secret-recipes.md) |

---

## 2.1.1 Continuity & Barotropic Pressure-Gradient Stencils

Let the T-cell mesh have dimensions $M \times N$ ($i = 1,\dots,M$, $j = 1,\dots,N$). Then the staggered U-face array has $(M+1)\times N$ nodes and the V-face array has $M\times (N+1)$ nodes. Land masks $m_T \in \{0, 1\}$ enforce exact null normal flux at every dry boundary by setting:

\begin{align}
m_{U;\,i,j} &= m_{T;\,i-1,j}\,m_{T;\,i,j}, \label{eq:mask-u} \\
m_{V;\,i,j} &= m_{T;\,i,j-1}\,m_{T;\,i,j}. \label{eq:mask-v}
\end{align}

<figure markdown="span">
  ![Continuity and Barotropic Pressure Gradient Stencils](../assets/stencils/stencil-cgrid-continuity-pg.svg)
  <figcaption markdown="span"><strong>Fig. 2.1:</strong> Fundamental Arakawa C-grid stencils. <strong>(a)</strong> 5-point finite-volume continuity stencil updating $\eta_{i,j}$ from the four bounding face transports $(Hu)_{i,j}, (Hu)_{i+1,j}, (Hv)_{i,j}, (Hv)_{i,j+1}$. <strong>(b)</strong> Compact 2-point barotropic pressure gradient on U-face $(i,j)$, eliminating the $2\Delta x$ checkerboard pressure mode that plagues collocated A-grids.</figcaption>
</figure>

### Discrete Continuity Equation

Integrating $\partial_t \eta + \partial_x (Hu) + \partial_y (Hv) = 0$ over T-cell $(i,j)$ yields the strictly mass-conserving flux-divergence form:

\begin{equation}
\begin{aligned}
\left.\pd{\eta}{t}\right|_{i,j} = -m_{T;\,i,j}\Biggl[
  &\frac{H_{u;\,i+1,j}\,u_{i+1,j} - H_{u;\,i,j}\,u_{i,j}}{\Delta x} \\
  &+ \frac{H_{v;\,i,j+1}\,v_{i,j+1} - H_{v;\,i,j}\,v_{i,j}}{\Delta y}
\Biggr],
\end{aligned}
\label{eq:disc-cont}
\end{equation}

where face depths are arithmetically centered (or upwinded during wetting & drying):

\begin{align}
H_{u;\,i,j} &= \tfrac{1}{2}\bigl(H_{i-1,j} + H_{i,j}\bigr), \label{eq:hu-def} \\
H_{v;\,i,j} &= \tfrac{1}{2}\bigl(H_{i,j-1} + H_{i,j}\bigr). \label{eq:hv-def}
\end{align}

Because every interior face flux $(Hu)_{i+1,j}$ leaves cell $(i,j)$ with a minus sign and enters cell $(i+1,j)$ with an identical plus sign, summing $\eqref{eq:disc-cont}$ over any closed basin telescopes to **exact machine-precision volume conservation** ($\sum_{i,j} \Delta \eta_{i,j} \Delta x \Delta y = 0$).

### Discrete Barotropic Pressure Gradient

At U-face $(i,j)$ and V-face $(i,j)$, the compact centered pressure-gradient forces are:

\begin{align}
\left.\mathrm{PG}_x\right|_{i,j} &= -m_{U;\,i,j}\,g\,H_{u;\,i,j}\,\frac{\eta_{i,j} - \eta_{i-1,j}}{\Delta x}, \label{eq:disc-pgx} \\
\left.\mathrm{PG}_y\right|_{i,j} &= -m_{V;\,i,j}\,g\,H_{v;\,i,j}\,\frac{\eta_{i,j} - \eta_{i,j-1}}{\Delta y}. \label{eq:disc-pgy}
\end{align}

!!! tip "Why the C-Grid Excels for Gravity Waves"
    For a plane gravity wave $e^{\mathrm{i}(kx - \omega t)}$, the discrete C-grid dispersion relation is $\omega^2 = f^2 \cos^2(k\Delta x/2) + gH\left[\frac{2}{\Delta x}\sin\!\left(\frac{k\Delta x}{2}\right)\right]^2$. Unlike collocated A-grids—where $\sin(k\Delta x) = 0$ at $k = \pi/\Delta x$ creates stationary $2\Delta x$ checkerboard noise—the C-grid gradient $\sin(k\Delta x/2)$ remains strictly nonzero all the way to the Nyquist cutoff!
