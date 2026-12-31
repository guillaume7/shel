# 2.4 Time Integrators & Shock-Capturing Godunov Finite Volume

## 2.4.1 Explicit & Implicit Time-Stepping Recipes

SHEL selects the optimal time integrator for each mode's stiffness and monotonicity requirements:

<figure markdown="span">
  ![Time-stepping stencils and Audusse Godunov HLL Riemann fan](../assets/stencils/stencil-time-and-godunov.svg)
  <figcaption markdown="span"><strong>Fig. 2.5:</strong> <strong>(a)</strong> Time-level stencils comparing 3-level Leapfrog with Robert–Asselin filtering against 3-stage convex Shu–Osher SSP-RK3 and unconditionally stable vertical Thomas TDMA. <strong>(b)</strong> Audusse et al. (2004) hydrostatic reconstruction over a bed step $z_{b,L} \neq z_{b,R}$ paired with the two-wave HLL Riemann fan ($S_L, S_R$).</figcaption>
</figure>

### Leapfrog + Robert–Asselin Filter (2D C-Grid Parity Mode)

Advancing $\phi^{n+1} = \phi^{n-1} + 2\Delta t\,\mathcal{L}(\phi^n)$ is 2nd-order and non-dissipative for pure gravity waves, but admits an unphysical $2\Delta t$ computational mode. After each step, the **Robert–Asselin filter** ($\alpha \in [0.05, 0.1]$) damps the computational mode:

\begin{equation}
\phi_{\mathrm{filt}}^{n} = \phi^n + \alpha\bigl(\phi_{\mathrm{filt}}^{n-1} - 2\phi^n + \phi^{n+1}\bigr).
\label{eq:asselin}
\end{equation}

*(Diffusive and frictional terms are evaluated at time level $n-1$—the Dufort–Frankel / lagged explicit convention—to guarantee stability!)*

### Strong Stability-Preserving Runge–Kutta (`SSP-RK2` & `SSP-RK3`)

For TVD/MP5 advection and Godunov finite-volume solvers, SHEL uses **Shu–Osher SSP-RK3** (Gottlieb et al., 2001), which is a convex combination of forward-Euler steps and therefore preserves any nonlinear stability property (positivity, TVD, monotonicity):

\begin{align}
U^{(1)} &= U^n + \Delta t\,\mathcal{L}(U^n), \label{eq:ssprk3-1} \\
U^{(2)} &= \frac{3}{4}U^n + \frac{1}{4}\bigl[U^{(1)} + \Delta t\,\mathcal{L}(U^{(1)})\bigr], \label{eq:ssprk3-2} \\
U^{n+1} &= \frac{1}{3}U^n + \frac{2}{3}\bigl[U^{(2)} + \Delta t\,\mathcal{L}(U^{(2)})\bigr]. \label{eq:ssprk3-3}
\end{align}

### Unconditionally Stable Implicit Vertical Diffusion (Thomas TDMA)

In Modes 1, 4, and 6, thin surface/bottom boundary layers ($\Delta z \sim 0.5\text{–}2\;\mathrm{m}$) with large eddy diffusivity ($K_v \sim 10^{-2}\;\mathrm{m^2\,s^{-1}}$) would force $\Delta t_{\mathrm{exp}} < \Delta z^2 / (2K_v) \approx 10\;\mathrm{s}$. SHEL solves vertical diffusion **backward-Euler implicitly** via a strictly diagonally dominant tridiagonal matrix per water column:

\begin{equation}
-a_k\,\phi_{k-1}^{n+1} + (1 + a_k + c_k)\,\phi_k^{n+1} - c_k\,\phi_{k+1}^{n+1} = \phi_k^{*},
\label{eq:thomas-tdma}
\end{equation}

where $a_k = \frac{\Delta t\,K_{v;\,k-1/2}}{\Delta z_k \Delta z_{k-1/2}} \ge 0$ and $c_k = \frac{\Delta t\,K_{v;\,k+1/2}}{\Delta z_k \Delta z_{k+1/2}} \ge 0$. Because the matrix is **Symmetric Positive Definite (SPD)** and strictly diagonally dominant, the $\mathcal{O}(N_z)$ **Thomas algorithm** (`solve_vertical_diffusion_column_f64`) requires zero pivoting, is unconditionally stable for all $\Delta t > 0$, and guarantees a discrete maximum principle!

---

## 2.4.2 Shock-Capturing Godunov Finite Volume (`fv_hll`, `fv_rusanov`)

For supercritical flows ($\Fr > 1$), hydraulic jumps, and dam-break bores, SHEL solves the conservative hyperbolic SWE on cell-centered T-cells with state vector $\mathbf{U} = (H, q_x, q_y)^T = (H, Hu, Hv)^T$ and flux $\mathbf{F}(\mathbf{U}) = (Hu,\; Hu^2 + \frac{1}{2}gH^2,\; Huv)^T$.

### Audusse et al. (2004) Hydrostatic Reconstruction (Exact Lake-at-Rest)

At every face $i+\tfrac{1}{2}$ separating left state $(\eta_L, H_L, z_{b,L}, \uvec_L)$ and right state $(\eta_R, H_R, z_{b,R}, \uvec_R)$ with seabed $z_b = -d$:

\begin{align}
z_{b;\,i+1/2}^* &= \max(z_{b,L},\; z_{b,R}), \label{eq:audusse-zb} \\
h_L^* &= \max(0,\; \eta_L - z_{b;\,i+1/2}^*), \qquad
h_R^* = \max(0,\; \eta_R - z_{b;\,i+1/2}^*), \label{eq:audusse-h}
\end{align}

with well-balanced hydrostatic bed-slope source term:

\begin{equation}
S_{b,x;\,i} = \frac{g}{2\Delta x}\Bigl[\bigl((h_{i+1/2,L}^*)^2 - H_{i+1/2,L}^2\bigr) - \bigl((h_{i-1/2,R}^*)^2 - H_{i-1/2,R}^2\bigr)\Bigr].
\label{eq:audusse-src}
\end{equation}

When the lake is at rest ($\eta_L = \eta_R = \eta_0$, $\uvec = \mathbf{0}$), $h_L^* = h_R^*$ identically, so the numerical Riemann flux $\frac{1}{2}g(h^*)^2$ cancels $S_{b,x;\,i}$ to **exact IEEE-754 machine precision ($10^{-16}$)** even over vertical cliffs and dry islands!

### HLL & Rusanov Riemann Fluxes

Using Davis wave-speed bounds $S_L = \min(u_L - \sqrt{gh_L^*},\; u_R - \sqrt{gh_R^*})$ and $S_R = \max(u_L + \sqrt{gh_L^*},\; u_R + \sqrt{gh_R^*})$:

\begin{equation}
\mathbf{F}^{\mathrm{HLL}} =
\begin{cases}
\mathbf{F}(\mathbf{U}_L^*), & 0 \le S_L, \\[4pt]
\dfrac{S_R \mathbf{F}(\mathbf{U}_L^*) - S_L \mathbf{F}(\mathbf{U}_R^*) + S_L S_R (\mathbf{U}_R^* - \mathbf{U}_L^*)}{S_R - S_L}, & S_L < 0 < S_R, \\[6pt]
\mathbf{F}(\mathbf{U}_R^*), & S_R \le 0.
\end{cases}
\label{eq:hll-flux}
\end{equation}

The **Rusanov (Local Lax–Friedrichs)** flux is the symmetric single-speed limit $S_{\max} = \max(|S_L|, |S_R|)$:

\begin{equation}
\mathbf{F}^{\mathrm{Rus}} = \frac{1}{2}\bigl(\mathbf{F}(\mathbf{U}_L^*) + \mathbf{F}(\mathbf{U}_R^*)\bigr) - \frac{1}{2}S_{\max}\bigl(\mathbf{U}_R^* - \mathbf{U}_L^*\bigr).
\label{eq:rusanov-flux}
\end{equation}

To prevent $0/0$ blow-up at wet/dry fronts, velocities are recovered via the **Kurganov–Petrova desingularization**:

\begin{equation}
u = \frac{\sqrt{2}\,H\,q_x}{\sqrt{H^4 + \max(H^4, \epsilon^4)}}, \qquad \epsilon = 10^{-4}\;\mathrm{m}.
\label{eq:kp-desing}
\end{equation}
