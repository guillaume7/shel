# Part 4: Numerical Extensions & Secret Recipes (2010–2026)

| [Part 3: Advanced Analysis](part3-analysis.md) | [HTML Print Edition](html/swe-numerical-extensions.html)

This addendum documents the numerical schemes added to **SHEL** after the original 2010 MATLAB release (barotropic Arakawa C-grid Leapfrog/Asselin, centered momentum advection, Laplacian viscosity, 1st-order upwind tracer, and Flather/GWE open boundaries). Every scheme below is implemented in IEEE-754 `f64` inside `src/wasm-engine/src/` and verified by native regression tests.

---

## 1. Biharmonic Hyperviscosity & True No-Slip Wall Shear Stress

### 1.1 Biharmonic Operator ($-\nu_4 H \nabla^4 \mathbf{u}$)
Laplacian eddy viscosity ($\nu \nabla^2 u$) damps wavenumbers as $\nu k^2$. In eddy-resolving wakes, small vortices of radius $r \sim 3\text{–}5\Delta x$ decay on $\tau_\nu = r^2/\nu$ before crossing the domain, leaving only large-scale undulations. Biharmonic hyperviscosity damps as $\nu_4 k^4$, concentrating dissipation at the grid cutoff $k_{\max} = \pi/\Delta x$ while preserving resolved eddies:

$$\left.\frac{\partial (Hu)}{\partial t}\right|_{\text{biharm}} = -\nu_4 H_u \nabla_h^2\!\left(\nabla_h^2 u^{n-1}\right), \qquad \nu_4 = \frac{1}{4}\,\nu\,\Delta x\,\Delta y.$$

The scaling $\nu_4 = \frac{1}{4}\nu\Delta x\Delta y$ matches Laplacian damping at the $2\Delta x$ Nyquist mode ($k = \pi/\Delta x$) while damping a $4\Delta x$ eddy $4\times$ less and an $8\Delta x$ eddy $16\times$ less.

### 1.2 True No-Slip Tangential Wall Shear Stress
In the canonical 2010 MATLAB stencil (`ComputeSpaceU_CS.m`), the cross-stream viscous flux multiplies the finite difference by the neighbor face mask $m_{u;j\pm 1,i} \in \{0,1\}$:

$$\tau_{y;j-\frac{1}{2}} = \nu\, m_{u;j-1,i}\, H^{n-1}_{j-1,i}\,\frac{u^{n-1}_{j,i} - u^{n-1}_{j-1,i}}{\Delta y}.$$

Whenever cell $(j-1,i)$ is a solid island or headland ($m_{u;j-1,i} = 0$), **this zeroes the wall shear stress**, turning even `noslip = true` walls into free-slip boundaries for viscosity. With `noslipWallStress = true`, active tangential faces adjacent to masked walls enforce Dirichlet $u_{\text{wall}} = 0$ using the positive local wet face depth $H_{u,\text{wet}} = \max\!\left(0,\,\frac{1}{2}(H^{n-1}_{j,i} + H^{n-1}_{j,i-1})\right)$:

$$\left.\frac{\partial (Hu)}{\partial t}\right|_{\text{wall}} = -\frac{\nu\, H_{u,\text{wet}}}{\Delta y^2}\, u^{n-1}_{j,i} \quad (\text{per masked N/S neighbor; mirror in } x \text{ for } v).$$

In biharmonic mode, the wall curvature is included in $\nabla_h^2 u$ and the same $-\nu H_{u,\text{wet}} u^{n-1}/\Delta y^2$ tangential drag is applied on wall-adjacent faces so solid islands shed authentic boundary-layer vorticity sheets while interior eddies experience low $k^4$ damping.

> **Secret Recipe (`momentum.rs`, `rhs_diagnostics.rs`):**
> 1. Never read $H^{n-1}_{j-1,i}$ on a land cell: SHEL encodes static land with $d = -99\text{ m}$, so using the land cell's depth flips the sign of wall drag and causes immediate blow-up. Always use $H_{u,\text{wet}} > 0$.
> 2. Legacy `noslipWallStress = false` is kept as default for bit-exact 2010 MATLAB/Octave parity.
> 3. For non-rotating ($f_0 = 0$) Von Kármán wakes on a centered island, offset the island center by $0.5\Delta y$ (or apply a small initial transverse perturbation); otherwise float64 symmetry traps the flow in the unstable twin-bubble steady state.

---

## 2. 2nd-Order MUSCL-TVD Passive Tracer Advection (MC Limiter + SSP-RK2)

### 2.1 Why 1st-Order Upwind Smears Eddies
First-order upwind tracer advection (`ComputeTracer_FT`) introduces implicit numerical diffusivity

$$K_{\text{num}} = \frac{1}{2}\,|u|\,\Delta x\,(1 - \mathrm{CFL}_u).$$

For a coastal wake ($U_0 = 0.65\text{ m/s}$, $\Delta x = 1000\text{ m}$), $K_{\text{num}} \approx 325\text{ m}^2/\text{s}$, smearing rolled-up dye filaments even when $K = 4\text{ m}^2/\text{s}$.

### 2.2 Monotonized Central (MC) Flux Limiter + SSP-RK2
At an interior wet face $i+\frac{1}{2}$ with velocity $u = u_{i+\frac{1}{2}}$ (assuming $u \ge 0$; symmetric for $u < 0$), let $\Delta_- = C_i - C_{i-1}$ and $\Delta_+ = C_{i+1} - C_i$. The reconstructed face concentration is:

$$C_{i+\frac{1}{2}} = C_i + \frac{1}{2}\,\psi_{\text{MC}}(\Delta_-, \Delta_+),$$

where the division-free **Monotonized Central (MC)** slope limiter (van Leer, 1977) is:

$$\psi_{\text{MC}}(\Delta_-, \Delta_+) = \begin{cases} \operatorname{sgn}(\Delta_+)\,\min\!\left(2|\Delta_-|,\; 2|\Delta_+|,\; \dfrac{|\Delta_-| + |\Delta_+|}{2}\right), & \Delta_-\Delta_+ > 0, \\[6pt] 0, & \Delta_-\Delta_+ \le 0. \end{cases}$$

The conservative face flux (advection + Fickian diffusion) is $F_{i+\frac{1}{2}} = m_u \bar{H}_{i+\frac{1}{2}}\!\left(u_{i+\frac{1}{2}} C_{i+\frac{1}{2}} + K\frac{C_i - C_{i+1}}{\Delta x}\right)$, integrated with two-stage **SSP-RK2 (Heun)**:

$$C^* = C^n + \frac{\Delta t_s}{H}\mathcal{L}(C^n), \qquad C^{n+1} = \frac{1}{2}C^n + \frac{1}{2}\!\left(C^* + \frac{\Delta t_s}{H}\mathcal{L}(C^*)\right).$$

> **Secret Recipe (`tracer.rs`):**
> 1. **Boundary/island fallback:** Whenever the far-upwind cell ($i-1$ for $u \ge 0$, or $i+2$ for $u < 0$) is land or outside the domain, drop $\psi_{\text{MC}} \to 0$ (exact 1st-order upwind). This guarantees strict conservation and zero undershoot near coastlines.
> 2. **Sub-stepping cap:** Automatically sub-step $\Delta t_s = \Delta t / N_s$ whenever $(|u|_{\max}/\Delta x + |v|_{\max}/\Delta y + 2K(\Delta x^{-2}+\Delta y^{-2}))\Delta t > 0.35$, guaranteeing TVD positivity ($0 \le C \le C_{\max}$) on every hydrodynamic step.
> 3. Keep `adaptiveDttr = true` + `advectionScheme = "upwind_first"` only when reproducing 2010 MATLAB `T-FT` golden snapshots.

---

## 3. Mass-Conserving Wetting & Drying (ROMS / Uchiyama Thin-Film)

To handle intertidal flats and coastal run-up without negative water depths ($H < 0$), SHEL implements a thin-film face-gating scheme (Uchiyama, 2004; Warner et al., 2013) controlled by $H_{\text{dry}}$ (default $0.05\text{ m}$), $H_{\min}$ ($10^{-4}\text{ m}$), and $H_{\text{ramp}}$ ($0.25\text{ m}$):

1. **Dynamic wet-face gating:** A U-face between cells $L$ and $R$ is open ($m_{u,\text{wet}} = 1$) if and only if

    $$
    (H_L > H_{\text{dry}} \;\land\; H_R > H_{\text{dry}}) \;\lor\; (H_L > H_{\text{dry}} \;\land\; \eta_L > \eta_R) \;\lor\; (H_R > H_{\text{dry}} \;\land\; \eta_R > \eta_L).
    $$

    Water may flood from a wet cell into a lower dry cell, but a dry cell can never drain further.

2. **Donor-cell drainage flux limiter:** Before updating $\eta$, compute raw outgoing volume flux $Q_{\text{out};i} = \sum_{\text{out}} \max(0, F_{\text{face}})$ per T-cell. If $\Delta t_{\text{eff}}\,Q_{\text{out};i} > \max(0, H_i - H_{\min})\,\Delta x\Delta y$, scale every outgoing face flux of cell $i$ by

    $$
    \alpha_i = \frac{\max(0, H_i - H_{\min})\,\Delta x\Delta y}{\Delta t_{\text{eff}}\,Q_{\text{out};i}} \in [0, 1].
    $$

3. **Shallow-water drag ramp:** On wet faces with $H_{\text{face}} < H_{\text{ramp}}$, bottom drag is ramped smoothly as $(H_{\text{ramp}}/H_{\text{face}})^2$ to suppress unphysical thin-film jets.

> **Secret Recipe (`wetdry.rs`):**
> Never enforce $H \ge H_{\min}$ by post-step clamping (`H = max(H, h_min)`), which creates artificial mass on every receding wave. Scaling the **face fluxes** via $\alpha_i$ before divergence guarantees $H^{n+1} \ge H_{\min}$ while conserving total domain volume to machine precision ($\sim 2.5\times 10^{-15}$).

---

## 4. Shock-Capturing Finite-Volume SWE (`fv_hll`, `fv_rusanov`)

For dam breaks, hydraulic jumps, and bores ($\mathrm{Fr} \gtrsim 0.5$), centered finite differences produce Gibbs oscillations. SHEL includes a conservative collocated finite-volume solver for $\mathbf{U} = (H, q_x, q_y)^T = (H, Hu, Hv)^T$:

$$\frac{\partial \mathbf{U}}{\partial t} + \frac{\partial \mathbf{F}(\mathbf{U})}{\partial x} + \frac{\partial \mathbf{G}(\mathbf{U})}{\partial y} = \mathbf{S}_{\text{bed}} + \mathbf{S}_{\text{cor}} + \mathbf{S}_{\text{fric}} + \mathbf{S}_{\text{wind}},$$

with $\mathbf{F} = (Hu,\; Hu^2 + \frac{1}{2}gH^2,\; Huv)^T$ and bed slope $S_{\text{bed},x} = -gH\,\partial z_b/\partial x$ ($z_b = -d$).

### 4.1 MUSCL-Minmod + Audusse Hydrostatic Reconstruction
Reconstruct $(\eta, H, u, v)$ to left/right cell interfaces using minmod slopes, then enforce **well-balancing** (Audusse et al., 2004) at face $i+\frac{1}{2}$ with $z_b^* = \max(z_{b,L}, z_{b,R})$:

$$H_L^* = \max\!\left(0,\; \eta_L - z_b^*\right), \qquad H_R^* = \max\!\left(0,\; \eta_R - z_b^*\right).$$

Paired with the centered bed-slope source $\frac{1}{2}g\left[(H_L^*)^2 - H_L^2\right]$ (left) and $\frac{1}{2}g\left[H_R^2 - (H_R^*)^2\right]$ (right), a lake at rest ($\eta = \text{const}$, $\mathbf{u} = 0$) over arbitrary topography is preserved to $\le 10^{-14}$ with guaranteed depth positivity $H^* \ge 0$.

### 4.2 HLL & Rusanov Riemann Fluxes + SSP-RK2
With characteristic wave-speed bounds $s_L = \min(u_L - c_L,\, u_R - c_R)$ and $s_R = \max(u_L + c_L,\, u_R + c_R)$ ($c = \sqrt{gH^*}$):

$$\mathbf{F}_{\text{HLL}} = \begin{cases} \mathbf{F}_L, & s_L \ge 0, \\ \dfrac{s_R \mathbf{F}_L - s_L \mathbf{F}_R + s_L s_R (\mathbf{U}_R^* - \mathbf{U}_L^*)}{s_R - s_L}, & s_L < 0 < s_R, \\ \mathbf{F}_R, & s_R \le 0, \end{cases}$$

while Rusanov (Local Lax–Friedrichs) sets $s_{\max} = \max(|u_L|+c_L,\, |u_R|+c_R)$ and $\mathbf{F}_{\text{Rus}} = \frac{1}{2}(\mathbf{F}_L + \mathbf{F}_R) - \frac{1}{2}s_{\max}(\mathbf{U}_R^* - \mathbf{U}_L^*)$. Time stepping uses SSP-RK2.

> **Secret Recipe (`fv_riemann.rs` — Low-Froude Warning):**
> Standard HLL/Rusanov numerical viscosity scales with the gravity-wave speed $c = \sqrt{gH}$, **not** the flow speed $U_0$. For transcritical/supercritical shocks ($\mathrm{Fr} \gtrsim 0.5$, dam breaks), `fv_hll` is ideal. For low-Froude vortical flows ($\mathrm{Fr} = U_0/c \ll 0.1$, e.g. island wakes or gyres), $c \gg U_0$ causes HLL to over-damp eddies; use the Arakawa C-grid centered momentum scheme + biharmonic hyperviscosity instead.

---

## 5. Exact 6-Term Momentum RHS Balance & Spectral Dispersion

### 5.1 Algebraic Force-Balance Identity
When `rhsDiagnostics.enabled = true`, SHEL evaluates each momentum tendency separately on U/V faces:

$$\mathrm{RHS}_{\text{pg}} + \mathrm{RHS}_{\text{adv}} + \mathrm{RHS}_{\text{visc}} + \mathrm{RHS}_{\text{cor}} + \mathrm{RHS}_{\text{wind}} + \mathrm{RHS}_{\text{bot}} \equiv \mathrm{RHS}_{\text{total}} \quad (\|\cdot\|_\infty \le 10^{-14}).$$

Dividing by local face depth yields accelerations ($\text{m/s}^2$) interpolated to T-cells, plus two dimensionless diagnostics:

$$\varepsilon_{\text{geo}} = \frac{\|\mathbf{a}_{\text{pg}} + \mathbf{a}_{\text{cor}}\|}{\|\mathbf{a}_{\text{pg}}\| + \|\mathbf{a}_{\text{cor}}\| + \epsilon}, \qquad \mathrm{Ro}_{\text{loc}} = \frac{\|\mathbf{a}_{\text{adv}}\|}{\|\mathbf{a}_{\text{cor}}\| + \epsilon}.$$

> **Secret Recipe (`rhs_diagnostics.rs`):**
> Because SHEL's log-law bottom drag applies a **nonlinear non-reversing limiter** (`apply_nonreversing_limiter`), $\mathrm{RHS}_{\text{bot}}$ cannot be computed in isolation. It must be recorded as the exact delta $\mathrm{RHS}_{\text{after}} - (\mathrm{RHS}_{\text{pg}} + \mathrm{RHS}_{\text{adv}} + \mathrm{RHS}_{\text{visc}} + \mathrm{RHS}_{\text{cor}})$ to preserve the algebraic identity to machine precision.

### 5.2 Arakawa A/B/C/D Inertia–Gravity Dispersion & von Neumann Factor
For linear inertia–gravity waves ($\omega^2 = f^2 + gH_0 k^2$), the C-grid discrete dispersion relation in 1D is:

$$\omega_C^2(k) = f^2 \cos^2\!\left(\frac{k\Delta x}{2}\right) + \frac{4 g H_0}{\Delta x^2}\sin^2\!\left(\frac{k\Delta x}{2}\right),$$

whereas the unstaggered A-grid produces $\sin^2(k\Delta x)$ (zero group velocity and stationary $2\Delta x$ checkerboard modes at $k\Delta x = \pi$). The C-grid is optimal when the Rossby radius is resolved ($L_R / \Delta x > 2$). For Leapfrog + Robert–Asselin ($\nu_A$), the amplification factor $G(k\Delta x)$ satisfies $G^2 + (2i\sigma - \nu_A)G - (1 - \nu_A) = 0$ (Courant phase $\sigma = \omega\Delta t$), damping the spurious computational mode while remaining neutrally stable for $\sigma \le 1/\sqrt{2}$ in 2D.

---

## 6. Advanced OBCs, $\beta$-Plane Gyres, Live Perturbations & RK4 Drifters

1. **Active Geostrophic Inflow (`inflow_geostrophic`):** Standard passive Flather relaxes $(u, \eta) \to (0, 0)$, collapsing sustained channel jets. Active inflow radiates perturbations around $(U_0, \eta_{\text{geo}}(y))$:

    $$
    u_{\text{west}} = U_0 - \sqrt{\frac{g}{H}}(\eta_{\text{int}} - \eta_{\text{geo}}), \qquad u_{\text{east}} = U_0 + \sqrt{\frac{g}{H}}(\eta_{\text{int}} - \eta_{\text{geo}}),
    $$

    $$
    \eta_{\text{geo}}(y) = -\frac{U_0}{g}\left(f_0 (y - y_c) + \frac{1}{2}\beta (y - y_c)^2\right),
    $$

    optionally paired with a cosine sponge $w(s) = \frac{1}{2}\gamma(1 + \cos(\pi s))$.
2. **Periodic E/W Channels (`periodic`):** Copies wrap-around strips $\eta_{j,0} \leftrightarrow \eta_{j,N_x-1}$ and face transports seamlessly for equatorial/coastal waveguide tests.
3. **$\beta$-Plane Wind Gyres (`forcing_presets.rs`):** With $f(y) = f_0 + \beta(y - y_c)$ and sinusoidal zonal wind curl $\tau_x(y)$, SHEL resolves **Stommel** western intensification ($\delta_S = r / \beta$) and **Munk** recirculation ($\delta_M = (\nu / \beta)^{1/3}$). Resolve $\delta_{S,M} / \Delta x \ge 2.5$ to avoid western-wall grid oscillations.
4. **Holland Moving Cyclone (`live_perturb.rs`):** Symmetric pressure deficit $P(r) = P_c + \Delta P \exp(-(R_{\max}/r)^B)$ drives both inverted-barometer pressure gradient $-H\rho_0^{-1}\nabla P$ and gradient-wind surface stress.
5. **Leapfrog-Safe Dual-Level Perturbation Injection:** Injecting a live $\Delta\eta$ pulse only into time level $n$ excites a persistent $2\Delta t$ Leapfrog computational-mode split. SHEL injects $\Delta\eta$ identically into **both** $(\eta^n, H^n)$ and $(\eta^{n-1}, H^{n-1})$.
6. **Lagrangian RK4 Drifters (`drifters.rs`):** Particle positions $\dot{\mathbf{x}} = \mathbf{u}(\mathbf{x}, t)$ advance via 4th-order Runge–Kutta using **exact staggered C-grid bilinear interpolation** directly on `u[ny, nx+1]` and `v[ny+1, nx]` (avoiding the extra smoothing of T-cell re-averaging), sampling local Okubo–Weiss $W$ along trajectories.

---

## 7. Two-Layer (2.5D) Baroclinic Shallow-Water Equations

To capture pycnocline dynamics, internal waves, and baroclinic shear, `two_layer.rs` integrates two immiscible hydrostatic layers of densities $\rho_1 < \rho_2$, reduced gravity $g' = g(\rho_2 - \rho_1)/\rho_2$, rest thicknesses $H_{1,0}, H_{2,0}(x,y) = d(x,y) - H_{1,0}$, free-surface displacement $\eta_1$, and interface displacement $\eta_2$ (positive upward):

$$H_1 = H_{1,0} + \eta_1 - \eta_2, \qquad H_2 = H_{2,0} + \eta_2,$$

$$\frac{\partial H_1}{\partial t} + \nabla\cdot(H_1 \mathbf{u}_1) = 0, \qquad \frac{\partial H_2}{\partial t} + \nabla\cdot(H_2 \mathbf{u}_2) = 0,$$

$$\frac{\partial \mathbf{u}_1}{\partial t} + (\mathbf{u}_1\cdot\nabla)\mathbf{u}_1 + f\hat{\mathbf{k}}\times\mathbf{u}_1 = -g\nabla\eta_1 + \nu\nabla^2\mathbf{u}_1 + \frac{\boldsymbol{\tau}_w}{\rho_1 H_1} - r_i\frac{\mathbf{u}_1 - \mathbf{u}_2}{H_1},$$

$$\frac{\partial \mathbf{u}_2}{\partial t} + (\mathbf{u}_2\cdot\nabla)\mathbf{u}_2 + f\hat{\mathbf{k}}\times\mathbf{u}_2 = -g\frac{\rho_1}{\rho_2}\nabla\eta_1 - g'\nabla\eta_2 + \nu\nabla^2\mathbf{u}_2 + r_i\frac{\mathbf{u}_1 - \mathbf{u}_2}{H_2} - r_b\frac{\mathbf{u}_2}{H_2}.$$

### Baroclinic Scales & Energy Partition
The first baroclinic gravity-wave speed and internal Rossby deformation radius are:

$$c_1 = \sqrt{g'\,\frac{H_{1,0} H_{2,0}}{H_{1,0} + H_{2,0}}}, \qquad L_{R1} = \frac{c_1}{|f_0|}.$$

Because $g'/g \sim 3\times 10^{-3}$, internal waves propagate $30\text{–}50\times$ slower than surface waves ($c_0 = \sqrt{g(H_{1,0}+H_{2,0})}$) while producing $10\text{–}100\times$ larger pycnocline displacements ($\eta_2$). Total available potential energy splits cleanly into barotropic and baroclinic reservoirs:

$$\mathrm{APE}_{\text{BT}} = \frac{1}{2}\rho_1 g \iint \eta_1^2\,dA, \qquad \mathrm{APE}_{\text{BC}} = \frac{1}{2}\rho_2 g' \iint \eta_2^2\,dA.$$

> **Secret Recipe (`two_layer.rs`):**
> 1. **Explicit CFL is still set by the fast barotropic mode $c_0$** (not $c_1$): $\Delta t < \Delta x / (\sqrt{2}\,c_0)$.
> 2. **RK2 (Heun) integration** is used instead of Leapfrog to avoid two-layer computational-mode coupling between $\eta_1$ and $\eta_2$.
> 3. **Layer thickness guard:** $H_1, H_2$ are clamped away from outcropping singularities ($H_k \ge H_{\text{floor}}$) in pressure/drag division, and open boundaries apply Flather radiation independently to both layers using $c_0$ (upper) and $c_1$ (lower).

---

## 8. Cohesive Sediments, Benthic–Pelagic Coupling & Extended Lagrangian / Oil Weathering

### 8.1 Krone–Partheniades Cohesive Sediment Exchange (`sediments.rs`)
Suspended Particulate Matter $C$ ($\text{kg/m}^3$) is advected and diffused conservatively via MUSCL-TVD (MC) + SSP-RK2 with zero-flux closed walls and telescoping periodic wrap fluxes, coupled to a finite active bed mass $M_b$ ($\text{kg/m}^2$) via local bottom shear stress $\tau_b = \rho_0 C_d |\mathbf{u}|^2$:

$$D = w_s(C)\, C\, \max\!\left(0, 1 - \frac{\tau_b}{\tau_{cd}}\right), \qquad E = M_E\, \max\!\left(0, \frac{\tau_b}{\tau_{ce}} - 1\right),$$

$$\frac{\partial (HC)}{\partial t} + \nabla\cdot(H\mathbf{u}C - K H\nabla C) = E - D, \qquad \frac{\partial M_b}{\partial t} = D - E.$$

Optional flocculation and Richardson–Zaki hindered settling modulate $w_s(C) = w_{s0}\,(C/C_{\text{ref}})^{m_f}\,(1 - C/C_{\text{gel}})^{n_h}$. Cell-local SPM feeds directly into Beer–Lambert light extinction ($k_e = k_{e0} + k_{\text{spm}}\cdot 1000\,C + k_{\text{chl}}\,\text{Chl}$), while benthic sediment oxygen demand ($\text{SOD}$) and $\text{NH}_4$/$\text{PO}_4$ regeneration couple into `WaterQualityState` with Monod oxic/anoxic modulation ($f_{\text{oxic}} = \mathrm{DO}/(\mathrm{DO} + K_{s,\text{O}_2})$, enhanced $\text{PO}_4$ release under hypoxia).

> **Secret Recipe (`sediments.rs`):**
> 1. **Exact exponential Krone deposition:** Instead of explicit Euler $\Delta M_{\text{dep}} = w_s p_d C \Delta t$ (which overshoots $C < 0$ on thin wet/dry cells), SHEL integrates $\Delta M_{\text{dep}} = H C\bigl(1 - e^{-w_s p_d \Delta t / H}\bigr)$ analytically, guaranteeing unconditional $C \ge 0$, exact $C(t) = C_0 e^{-w_s t / H}$ accuracy ($\le 10^{-15}$), and exact water+bed mass closure ($\le 10^{-15}$).
> 2. **Supply-limited erosion:** $\Delta M_{\text{ero}} = \min(E\Delta t,\, M_b)$ guarantees $M_b \ge 0$ without mass creation.

### 8.2 Extended 3D Lagrangian Random Walk, Beaching & Oil Weathering (`drifters.rs`)
Each particle $(\mathbf{x}, z, m, F_e, Y_w)$ advances by staggered C-grid RK4 plus windage leeway $\alpha_w \mathbf{u}_{\text{wind}}$ and deterministic SplitMix64 + Box–Muller turbulent dispersion:

$$\Delta x = \sqrt{2 K_h \Delta t}\,\xi_x, \qquad \Delta y = \sqrt{2 K_h \Delta t}\,\xi_y, \qquad \Delta z = w_b \Delta t + \sqrt{2 K_v \Delta t}\,\xi_z, \qquad \xi \sim \mathcal{N}(0, 1),$$

with vertical reflection $z \in [-H, 0]$, coastline beaching/tidal resuspension, exact 1st-order $T_{90}$ mass decay $m^{n+1} = m^n \exp(-\ln 10 \cdot \Delta t / T_{90})$, and MOHID/Mackay (1980) oil weathering:
- **Evaporation:** Fingas logarithmic distillate loss $F_e(t)$ scaled by API gravity and SST.
- **Emulsification (mousse):** $\mathrm{d}Y_w/\mathrm{d}t = K_e (U_w + 1)^2 (1 - Y_w / Y_{\max})$ integrated via exact exponential relaxation to guarantee $0 \le Y_w \le Y_{\max}$.
- **Vertical dispersion:** Wind-wave entrainment proportional to $U_w^2$ removing slick mass exponentially.

---

## 9. Full 3D Hydrostatic Equations, CSR Packing & Mixed-Precision `Core3D<B>`

To capture 3D Ekman spirals, estuarine gravitational circulation, and stratified coastal shelves inside browser `wasm32` RAM budgets (`< 250 MB` at `512×512×30`), `csr3d.rs` and `hydro3d.rs` implement a mode-split hydrostatic 3D engine:

$$\frac{\partial \mathbf{u}}{\partial t} + f\hat{\mathbf{k}}\times\mathbf{u} = -g\nabla_H\eta - \frac{1}{\rho_0}\nabla_H\!\left(g\int_z^{\eta} \rho'\,dz'\right) + \frac{\partial}{\partial z}\!\left(\nu_V \frac{\partial \mathbf{u}}{\partial z}\right), \qquad \frac{\partial w}{\partial z} = -\nabla_H\cdot\mathbf{u},$$

$$\rho'(T, S) = \rho_{\text{EOS}}(T, S, 0) - \rho_0, \qquad \frac{\partial T}{\partial t} = \frac{\partial}{\partial z}\!\left(K_V \frac{\partial T}{\partial z}\right), \qquad \frac{\partial S}{\partial t} = \frac{\partial}{\partial z}\!\left(K_V \frac{\partial S}{\partial z}\right).$$

Vertical turbulence closures include constant $\nu_V$, **Pacanowski–Philander (1981)** ($\nu_V = \nu_{V,0} + \nu_{\max}(1 + 5\,\mathrm{Ri})^{-2}$, $K_V = K_{V,b} + \nu_V(1 + 5\,\mathrm{Ri})^{-1}$), and compact two-equation **GOTM $k\text{–}\varepsilon$ / Mellor–Yamada 2.5** with Patankar positivity updates.

> **Secret Recipes (`csr3d.rs`, `hydro3d.rs`):**
> 1. **Column-first CSR active-water packing:** Active water cells are stored contiguously in $z$ (`k = 0` seabed to `k = nz - 1` surface) indexed by `(col_offset: u32, col_nz: u16, col_k_bot: u16)`, skipping both land columns and below-seabed Cartesian rock layers (`~0.33` fill on coastal shelves) with **zero 3D `dz` arrays**.
> 2. **Mixed-precision boundary (`Core3D<f32>` vs `Core3D<f64>`):** Bulk 3D fields store `f32` **anomalies** ($\rho' = \rho - \rho_0$ instead of $\rho \approx 1025$), while $\eta, H, \Delta z_k$, EOS polynomials, SPD finite-volume 1D implicit vertical Thomas solves, barotropic mode-split projections, and global volume/salt/heat integrals stay strictly `f64` — giving $L_{2,\text{rel}} \sim 10^{-6}$ against `strict_f64` and volume conservation $\le 10^{-13}$ at half the RAM.
> 3. **Symplectic Forward–Backward Coriolis:** Updating $u^* = u^n + \Delta t\,f v^n$ before U-diffusion and $v^* = v^n - \Delta t\,f u^{n+1}$ before V-diffusion makes $\Delta t$ cancel identically at steady state, recovering the analytical Ekman (1905) spiral ($-45^\circ$ surface deflection, $V_E = -\tau_x / (\rho_0 f)$) with zero operator-splitting drag.
> 4. **Centered Anomaly Storage $(T', S', \rho')$:** Storing $T' = T - T_{\text{ref}}$, $S' = S - S_{\text{ref}}$, and $\rho' = \rho - \rho(T_{\text{ref}}, S_{\text{ref}})$ eliminates `f32` cancellation in 3D scalar advection and hydrostatic pressure gradients.
> 5. **Unified Beckers Vandermonde $n$-th Order (`n = 1, 2, 3, 5`) + Unsplit 3D Shu–Osher SSP-RK3 + 4th-Order Skew-Symmetric Kronecker Coriolis (`hydro3d.rs`, `two_layer.rs`, `tracer.rs`):** Following Cushman-Roisin & Beckers (2011, Ch. 6), Shchepetkin & McWilliams (1998), and Suresh & Huynh (1997), `beckers_face_reconstruct` provides a single-source-of-truth Vandermonde finite-volume stencil hierarchy reused across all three dimensionality regimes:
>    - **3D Hydrostatic (`hydro3d.rs`, interactive `advectionOrder3d: 1 | 2 | 3 | 5` & `coriolisOrder3d: 2 | 4` in Model Builder & 3D Stencil Lab):** Exact divergence-free 2-point symmetric advecting face velocities on U/V cells, **unlimited odd-order `U3` (`[-1/6, 5/6, 1/3]`) / `U5` (`[1/30, -13/60, 47/60, 9/20, -1/20]`)** for advected momentum (exact centered `C4`/`C6` + intrinsic scale-selective biharmonic/6th-order $2\Delta x$ damping with zero jet-peak clipping), **Koren/DST3FL (`n=3`) / Suresh–Huynh MP5 (`n=5`)** monotonicity-preserving reconstruction for scalars $(T, S)$, unsplit 3-stage **Shu–Osher SSP-RK3**, and **4th-order skew-symmetric Kronecker Coriolis** $\mathcal{I}_x^{(4)} \otimes \mathcal{I}_y^{(4)}$ (`[-1/16, 9/16, 9/16, -1/16]`, zero spurious Coriolis work). On the 144-hour Tartinville (1998) NOMADS shootout, stepping `n = 1 → 2 → 3 → 5 + Cor4` reproduces the full **Mode-4 → pure Mode-2** transition (`avg KE: 0.60 → 1.69 GJ` matching IF's `1.68 GJ`, $\Theta: 0.118 \to 0.404$, `m2/m4 = 3.04×`, $u_{\max} = 12.7\ \text{cm/s}$, $S_{\min} = 33.752\ \text{psu}$, and record-low $\Delta\mathrm{RPE} = +0.132\ \text{GJ}$, **4.85× lower** than upwind). Also enabled by default on **Verzicco (1997)** and **Mahdinia (2017)**.
>    - **2.5D Two-Layer Baroclinic (`two_layer.rs`, `advection.scheme = "beckers_u5"`):** Unlimited 5th-order `U5` advective-form momentum ($-\nabla_H\cdot(\tilde{\mathbf{u}}\hat{u}^{(5)}) + u_c\nabla_H\cdot\tilde{\mathbf{u}}$, exact for uniform flow under $\partial h/\partial t \neq 0$) + 5th-order `MP5` telescopic layer continuity ($\sum \mathrm{d}h \equiv 0$ to $\le 10^{-13}$) + 4th-order skew-symmetric Kronecker Coriolis inside the 3-stage SSP-RK3 loop — powering crisp meanders and fronts across `B4-1 Internal Pycnocline Dome`, `B4-2 Coastal Internal Kelvin Wave`, and `B4-3 Baroclinic Shear Jet`.
>    - **2D Barotropic Passive Tracer (`tracer.rs`, `advectionScheme = "koren_u3" | "mp5"`):** 3rd-order Koren/DST3FL and 5th-order Suresh–Huynh MP5 with 3-stage SSP-RK3 (preserving `4/4` GNU Octave golden parity untouched), powering razor-sharp dye filaments on **Von Kármán Sustained**, **Island Wake**, **Stommel Gyre**, and **Munk Double Gyre** (while **Coastal & Equatorial Kelvin** tighten `asselinNu = 0.04` for 2.5× less crest damping).

### 9.1 Peer-Reviewed 1D & 3D Hydrostatic Benchmarks
- **OWS Papa (`50°N, 145°W`, GOTM `ows_papa`):** 1D 50-layer water column ($H = 250\ \text{m}$) with GOTM $k\text{–}\varepsilon$ mixing, storm wind, surface cooling, and Jerlov Type I solar shortwave penetration $I(z) = I_0(0.58 e^{z/0.35} + 0.42 e^{z/23})$.
- **Verzicco, Lalli & Campana (1997, *Phys. Fluids* 9:419–432):** 3D replication of Griffiths & Linden (1981) buoyant cylinder collapse ($R_0 \approx R_d$, $h_0/H = 0.5$): radial slump spins up an anticyclonic upper lens ($\zeta_{\text{surf}} < 0$), cyclonic lower counter-vortex ($\zeta_{\text{bot}} > 0$), and bottom-Ekman baroclinic-to-barotropic mode conversion.
- **Mahdinia, Hassanzadeh, Marcus & Jiang (2017, *J. Fluid Mech.* 824:97–134):** 3D Gaussian anticyclonic pancake vortex $p'(r,z) = p_0\exp(-r^2/L^2 - (z-z_c)^2/H_v^2)$ in exact hydrostatic biconvex density balance ($\rho' = -\frac{1}{g}\partial_z p'$) and thermal-wind swirl ($v_\theta = \frac{1}{\rho_0 f_0}\partial_r p'$) inside a continuously stratified rotating Boussinesq fluid.
- **Tartinville, Deleersnijder, Lazure, Proctor, Ruddick & Uittenbogaard (1998, *Appl. Math. Modelling* 22:165–182 — NOMADS):** Exact 5-model coastal intercomparison of a freshwater cylinder ($R_0 = 3\ \text{km}$, $H_0 = 10\ \text{m}$ in $H = 20\ \text{m}$, $30\times 30\ \text{km}$ + 4-cell parabolic relaxation zone = $38\times 38$, 20 $\sigma$-levels, $f_0 = 1.15\times 10^{-4}\ \text{s}^{-1}$ at $52^\circ\text{N}$, zero wind/drag/explicit viscosity): $S(r) = 1.1(r/R_0)^8 + 33.75\ \text{psu}$ in $S_{\text{amb}} = 34.85\ \text{psu}$ with linear EOS $\rho(S) = 1025 + 0.78(S - 33.75)\ \text{kg/m}^3$ ($R_d = 2.49\ \text{km}$, $Bu = 0.689$, radial buoyancy factor $\frac{4}{5} = 0.80 \implies \mathrm{APE}_{0,\text{exact}} = 9.37\ \text{GJ},\ \mathrm{APE}_\infty = 3.95\ \text{GJ},\ \mathrm{KE}_\infty = 1.07\ \text{GJ}$), testing near-inertial $\mathrm{APE}\leftrightarrow\mathrm{KE}$ exchange, instability wavenumber scaling $n \propto \sqrt{2/\Theta}$ ($\Theta = \mathrm{KE}/\mathrm{APE}$), and diapycnal $\mathrm{RPE}$ mixing.

### 9.2 3D Reference & Available Potential Energy (RPE/APE) and Analytical Cylinder Adjustment (`rpe_ape.rs`)
Following Winters et al. (1995) and Ilıcak et al. (2012), total 3D potential energy splits into a sorted reference state ($\mathrm{RPE}$) and dynamically releasable available potential energy ($\mathrm{APE}$):

$$\mathrm{PE} = \iiint_V g\,\rho\,z\,dV, \qquad \mathrm{RPE} = \iiint_V g\,\rho\,z^*(\rho)\,dV, \qquad \mathrm{APE} = \mathrm{PE} - \mathrm{RPE} \ge 0, \qquad \mathcal{M}_{\text{num}} = \frac{\mathrm{d}(\mathrm{RPE})}{\mathrm{d}t}.$$

Because adiabatic waves and geostrophic adjustment leave $\mathrm{RPE}$ invariant, $\Delta\mathrm{RPE}(t) = \mathrm{RPE}(t) - \mathrm{RPE}(0) \ge 0$ directly diagnoses irreversible explicit + numerical diapycnal mixing. For a buoyant cylinder of radius $R_0$, thickness $H_0$, density deficit $\Delta\rho$, reduced gravity $g' = g\Delta\rho/\rho_2$, deformation radius $R_d = \sqrt{g' H_0}/|f|$, and Burger number $Bu = (R_d/R_0)^2 = \xi_0^{-2}$ in a flat-bottom basin of area $A$, exact initial $\mathrm{APE}_0$ and the PV-conserving 1.5-layer Bessel adjusted state ($r \in [0, R_f]$) are:

$$\mathrm{APE}_0 = \frac{1}{2}\pi R_0^2 H_0^2 g\,\Delta\rho\left(1 - \frac{\pi R_0^2}{A}\right), \qquad h(r) = H_0\!\left[1 - \frac{I_0(r/R_d)}{I_0(R_f/R_d)}\right], \qquad v_\theta(r) = -\sqrt{g'H_0}\,\frac{I_1(r/R_d)}{I_0(R_f/R_d)},$$

$$\xi_f^2 - 2\xi_f\frac{I_1(\xi_f)}{I_0(\xi_f)} = \xi_0^2, \qquad \frac{\mathrm{APE}_\infty}{\mathrm{APE}_{0,\text{wide}}} = \left(\frac{R_f}{R_0}\right)^2\!\left[2 - \frac{4}{\xi_f}\frac{I_1(\xi_f)}{I_0(\xi_f)} - \left(\frac{I_1(\xi_f)}{I_0(\xi_f)}\right)^2\right],$$

with balanced swirl energy $\mathrm{KE}_\infty = \frac{1}{2}\rho_2\int_0^{R_f} h(r)v_\theta(r)^2 2\pi r\,dr$ and Poincaré gravity-wave radiation $\Delta E_{\text{wave}} = \mathrm{APE}_{0,\text{wide}} - (\mathrm{APE}_\infty + \mathrm{KE}_\infty)$.

> **Secret Recipe (`rpe_ape.rs`, `hydro3d.rs`):**
> 1. **Anomaly-centered `f64` sorting + hypsometry:** Sorting $(\rho'_i, \Delta V_i)$ avoids 3–5 digits of cancellation from $\rho_0 \approx 1025\ \text{kg/m}^3$. Grids with $N \le 200{,}000$ use exact $O(N\log N)$ sorting into exact piecewise-constant seabed hypsometry $z^*(V)$; giant `512×512×30` grids switch to a `< 32 KB` 2048-bin histogram sort so `wasm32` RAM stays `< 250 MB`.
> 2. **Rigid-lid divergence projection for Verzicco (1997) & Lock-Exchange (Ilıcak 2012):** A 2D Red-Black SOR solve $\nabla_H\cdot(H\nabla_H\phi) = \nabla_H\cdot(H\bar{\mathbf{u}})$ enforces $w_{\text{top}} = 0$ (exact global heat/salt conservation) while preserving 100% of barotropic swirl vorticity ($\nabla\times\nabla\phi \equiv 0$), ensuring clean $\Delta\mathrm{RPE} > 0$.

---

## 10. Weakly Non-Hydrostatic Peregrine Boussinesq Dispersion (`stepper.rs`) & Wave 9 GFD Atlas

To isolate Korteweg–de Vries (KdV) solitary waves alongside classical hydrostatic shallow-water bores, `stepper.rs` implements an opt-in (`physics.boussinesqDispersion: true`) Peregrine (1967) depth-averaged non-hydrostatic dispersion filter inside `leapfrog_asselin` and both stages of `rk2_heun`:

$$\left(1 - \frac{H_u^2}{3}\frac{\partial^2}{\partial x^2}\right)\frac{\partial u}{\partial t} = \mathrm{RHS}_u^{\text{SWE}}, \qquad \left(1 - \frac{H_v^2}{3}\frac{\partial^2}{\partial y^2}\right)\frac{\partial v}{\partial t} = \mathrm{RHS}_v^{\text{SWE}},$$

$$\eta_{\text{KdV}}(x) = A\,\operatorname{sech}^2\!\left(\sqrt{\frac{3A}{4H_0^3}}(x - x_0)\right), \qquad u_{\text{KdV}}(x) = \frac{\sqrt{g(H_0 + A)}\,\eta}{H_0 + \eta}.$$

> **Secret Recipe (`stepper.rs`, `hydro3d.rs`):**
> 1. **SPD 1D Thomas Tridiagonal Inversion:** Discretizing $1 - \frac{H^2}{3}\partial_{xx}$ along active wet runs yields a strictly diagonally dominant SPD matrix ($b_i = 1 + \frac{2H_i^2}{3\Delta x^2}$, $a_i = c_i = -\frac{H_i^2}{3\Delta x^2}$) inverted in $O(N_x N_y)$ with zero pivoting and zero cost when disabled.
> 2. **3D Freshwater Inflow & Open-Ocean Salinity Sponge (`hydro3d.rs`):** `riverDischarges` conservatively freshens the upper $\sim 1/3$ sigma layers in 3D CSR mode while open-boundary salinity relaxation sustains continuous estuarine salt-wedge gravitational circulation (SIPS), Yankovsky–Chapman buoyant river plumes, and DOME dense-water cascading overflows.
> 3. **Curated 44-Experiment GFD Atlas, Symmetric MOHID `.zip` Blackbox & User Presets Library (`v4.2.0`–`v4.3.0`):** Completes the textbook Vallis / Cushman-Roisin GFD curriculum with 8 capstone benchmarks (**Deep Convection Plumes**, **Internal Soliton Fission & Shoaling Bolus**, **Sill Lee Waves & Hydraulic Jump**, **Holmboe Shear Instability**, **Submesoscale Symmetric Instability**, **3D Taylor–Proudman Column**, **3D Eady Baroclinic Channel**, and **2D Turbulence & Rhines Zonal Jets**) backed by MITgcm's `hFacMin = 0.25` Cartesian `z`-level lopped-cell guard, true 3D/2DV periodic E–W & N–S boundaries, symmetric **MOHID Water Project `.zip` Import & Export** (`Nomfich.dat`, `<BeginGridData2D>`, `Model`/`Geometry`/`Hydrodynamic`/`Atmosphere`/`Discharges`/`WaterProperties`/`Turbulence`/`WaterQuality`), and **Live-Lab Save to Presets Library** with captured 2D/2DV PNG previews, auto-generated parameter descriptions/tags, and editable *"What This Experiment Teaches…"* metadata.
> 4. **Full 3D/2DV Non-Hydrostatic Pressure-Split Line-PCG Solver (`hydro3d.rs`, `stage2.nonHydrostatic: true`):** Following Marshall et al. (1997, MITgcm), splitting $p = p_h + q$ cancels $-g\rho'$ identically in $z$ so prognostic $w^*$ advances via Beckers `U5` unsplit `SSP-RK3` + SPD Thomas vertical viscosity, followed by a cache-local vertical-line-preconditioned Conjugate Gradient (`Line-PCG`) solve of the exact symmetric finite-volume 3D Poisson system $\nabla_{3D}^2\phi = -\nabla_{3D}\cdot\mathbf{u}^*$, enforcing $|\nabla_{3D}\cdot\mathbf{u}^{n+1}|_\infty < 10^{-5}\ \text{s}^{-1}$ and global salt conservation $\sim 5\times 10^{-10}$ while resolving coherent overturning Kelvin–Helmholtz billows.
