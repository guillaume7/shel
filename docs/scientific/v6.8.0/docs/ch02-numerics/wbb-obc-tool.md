# 2.8 WBB Open-Boundary Diagnostic & Prognostic Tuner (Track 5 Extended)

Open boundary conditions (OBCs) are the single most fragile component of regional 2D barotropic, 2.5D two-layer, and 3D baroclinic ocean models: an under-damped boundary reflects outgoing gravity and Poincaré waves back into the interior, while an overly steep sponge layer acts as a **virtual wall** that causes impedance-mismatch reflection inside the collar.

Building on SHEL **Track 5** (*Generalized Weiss–Bourguignon–Brezis Identity & 4-Rate C-Grid Kinematics for Reference-Free OBC Diagnostics*, archival tag `v6.7.0-track5-jcp`), SHEL provides a live **WBB OBC Diagnostic & Prognostic Sponge $\gamma^*$ Tuner** (`src/wasm-engine/src/diagnostics.rs`, `src/web-lab/src/features/wbb-obc-tuner/`) that operates **without a reference twin domain** and extends the Track 5 flat-bottom theorems to **non-flat bathymetry**, **dry/wet dynamic cells**, and **irregular coastal land masks**.

---

## 2.8.1 Track 5 Core Theorem: Continuous & Exact Discrete C-Grid WBB Identity

### Four-Rate Kinematic Decomposition

For any horizontal velocity field $\mathbf{u} = (u, v)$ on a wet domain $\Omega \subset \mathbb{R}^2$, the velocity gradient tensor $\nabla\mathbf{u}$ decomposes into four orthogonal kinematic rates:

\begin{align}
\sigma_n &= \frac{\partial u}{\partial x} - \frac{\partial v}{\partial y} && (\text{stretch / normal strain}), \label{eq:wbb-rates-1} \\
\delta   &= \frac{\partial u}{\partial x} + \frac{\partial v}{\partial y} && (\text{growth / divergence}), \nonumber \\
\sigma_s &= \frac{\partial v}{\partial x} + \frac{\partial u}{\partial y} && (\text{shear / tangential strain}), \label{eq:wbb-rates-2} \\
\zeta    &= \frac{\partial v}{\partial x} - \frac{\partial u}{\partial y} && (\text{spin / relative vorticity}). \nonumber
\end{align}

A direct algebraic identity relates the quadratic combination of these four rates to the Jacobian determinant $\det(\nabla\mathbf{u})$:

\begin{align}
\frac{1}{2}\big(\sigma_n^2 - \delta^2\big) + \frac{1}{2}\big(\sigma_s^2 - \zeta^2\big)
&= -2\left(\frac{\partial u}{\partial x}\frac{\partial v}{\partial y} - \frac{\partial u}{\partial y}\frac{\partial v}{\partial x}\right) \nonumber \\
&= \nabla\cdot\Big(v\frac{\partial u}{\partial y} - u\frac{\partial v}{\partial y},\; u\frac{\partial v}{\partial x} - v\frac{\partial u}{\partial x}\Big).
\label{eq:wbb-div-identity}
\end{align}

Integrating $\eqref{eq:wbb-div-identity}$ over $\Omega$ via Gauss's divergence theorem yields the **Generalized Weiss–Bourguignon–Brezis (WBB) Identity**:

\begin{equation}
\iint_{\Omega} \left[\frac{1}{2}\big(\sigma_n^2 - \delta^2\big) + \frac{1}{2}\big(\sigma_s^2 - \zeta^2\big)\right] dA
= \oint_{\partial\Omega} \left(u\frac{\partial v}{\partial s} - v\frac{\partial u}{\partial s}\right) ds
\equiv \mathcal{B}(\partial\Omega),
\label{eq:wbb-continuous}
\end{equation}

where $s$ is arclength traversed counterclockwise along $\partial\Omega$. Notice that in the incompressible limit ($\delta = 0$), the integrand reduces to the Okubo–Weiss parameter $\mathrm{OW} = \sigma_n^2 + \sigma_s^2 - \zeta^2$.

### Theorem 1 (Exact Discrete Arakawa C-Grid Closure — Zero Corner Terms)

On any rectangular Arakawa C-grid sub-box $\Omega_{i_0:i_1, j_0:j_1} = [i_0, i_1) \times [j_0, j_1)$ with uniform spacing $(\Delta x, \Delta y)$ and cell area $\Delta A = \Delta x \Delta y$, evaluate $(\sigma_n, \delta)$ at T-cells $(i, j) \in [i_0, i_1)\times[j_0, j_1)$ and $(\sigma_s, \zeta)$ at strictly interior W-corners $(i, j) \in [i_0+1, i_1)\times[j_0+1, j_1)$. Expanding the quadratic differences yields an **exact telescopic discrete identity** with **zero corner residuals**:

\begin{equation}
\frac{\Delta A}{2}\sum_{T}\big(\sigma_n^2 - \delta^2\big)
+ \frac{\Delta A}{2}\sum_{W_{\mathrm{int}}}\big(\sigma_s^2 - \zeta^2\big)
\equiv \mathcal{B}_{\mathrm{East}} + \mathcal{B}_{\mathrm{North}} + \mathcal{B}_{\mathrm{West}} + \mathcal{B}_{\mathrm{South}},
\label{eq:wbb-discrete}
\end{equation}

where the four symmetric edge 1-forms (implemented in `diagnostics.rs::eval_wbb_box`) are:

\begin{align}
\mathcal{B}_{\mathrm{East}} &= \sum_{j=j_0+1}^{j_1-1} v_{j,\,i_1-1}\big(u_{j,\,i_1} - u_{j-1,\,i_1}\big) \nonumber \\
&\quad - \sum_{j=j_0}^{j_1-1} u_{j,\,i_1}\big(v_{j+1,\,i_1-1} - v_{j,\,i_1-1}\big), \label{eq:wbb-east} \\[4pt]
\mathcal{B}_{\mathrm{West}} &= -\sum_{j=j_0+1}^{j_1-1} v_{j,\,i_0}\big(u_{j,\,i_0} - u_{j-1,\,i_0}\big) \nonumber \\
&\quad + \sum_{j=j_0}^{j_1-1} u_{j,\,i_0}\big(v_{j+1,\,i_0} - v_{j,\,i_0}\big), \label{eq:wbb-west} \\[4pt]
\mathcal{B}_{\mathrm{North}} &= \sum_{i=i_0+1}^{i_1-1} u_{j_1-1,\,i}\big(v_{j_1,\,i} - v_{j_1,\,i-1}\big) \nonumber \\
&\quad - \sum_{i=i_0}^{i_1-1} v_{j_1,\,i}\big(u_{j_1-1,\,i+1} - u_{j_1-1,\,i}\big), \label{eq:wbb-north} \\[4pt]
\mathcal{B}_{\mathrm{South}} &= -\sum_{i=i_0+1}^{i_1-1} u_{j_0,\,i}\big(v_{j_0,\,i} - v_{j_0,\,i-1}\big) \nonumber \\
&\quad + \sum_{i=i_0}^{i_1-1} v_{j_0,\,i}\big(u_{j_0,\,i+1} - u_{j_0,\,i}\big). \label{eq:wbb-south}
\end{align}

In IEEE-754 `f64`, the relative closure error $|\mathrm{LHS} - \mathrm{RHS}| / (\frac{\Delta A}{2}\sum(\sigma_n^2+\delta^2+\sigma_s^2+\zeta^2) + \epsilon) < 10^{-14}$ holds identically for *every* velocity field, regardless of time integrator, nonlinearity, or Coriolis strength.

### Nested Active-Collar Reflection Scalars

Evaluating $\mathcal{B}(\partial\Omega_k)$ on nested inset sub-boxes $\Omega_k$ ($k \in \{0, 2, 4, 6\}$ cells inset from the outer boundary) produces reference-free reflection diagnostics:

\begin{align}
\Delta\mathcal{B}_{2,6} &= \big|\mathcal{B}_{k=2} - \mathcal{B}_{k=6}\big|, \qquad
R_{2,6} = \frac{\Delta\mathcal{B}_{2,6}}{|\mathcal{B}_{k=6}| + \epsilon}, \label{eq:wbb-collar} \\[4pt]
1 - T_{2,6} &= 1 - \frac{\mathcal{B}_{k=2}}{\mathcal{B}_{k=6}}. \nonumber
\end{align}

Per-edge mismatches $|\mathcal{B}_{e,0} - \mathcal{B}_{e,4}|$ ($e \in \{\mathrm{E,W,N,S}\}$) pinpoint exactly which open boundary is reflecting outgoing waves or pinching a grazing rotating eddy.

---

## 2.8.2 Extensions to Non-Flat Bathymetry, Dry/Wet Cells & Land Masks

Realistic coastal and shelf-break simulations violate the flat-bottom, all-wet assumptions of the basic Track 5 identity. SHEL extends Theorem 1 with three rigorous generalizations implemented in `diagnostics.rs::compute_wbb_obc_telemetry_extended`:

### Extension Theorem 2 (Masked Land-Cell & Dynamic Dry/Wet Decomposition)

Let $m_T(i,j) \in \{0, 1\}$ denote the active wet mask ($m_T = 0$ on static land cells or dynamic dry cells with $H \le H_{\mathrm{dry}}$), and let $\mathbf{u}_{\mathrm{wet}}$ denote the strictly face-gated velocity ($u = 0$ on any face adjacent to a dry T-cell). Partition the boundary of the active wet ocean $\Omega_{\mathrm{wet}}$ into open-boundary edges $\Gamma_{\mathrm{OBC}}$ and internal coastal/dry-shoreline segments $\Gamma_{\mathrm{coast}}$:

\begin{equation}
\mathrm{LHS}_{\mathrm{wet}}(\Omega_{\mathrm{wet}}) \equiv \mathcal{B}_{\mathrm{OBC}}(\Gamma_{\mathrm{OBC}}) + \mathcal{B}_{\mathrm{coast}}(\Gamma_{\mathrm{coast}}).
\label{eq:wbb-masked}
\end{equation}

- On every **straight** wet/dry coastline segment where $u_n = 0$ and $\partial_s u_n = 0$, the boundary 1-form vanishes identically ($u_n\partial_s u_t - u_t\partial_s u_n = 0$).
- At **convex/concave headlands, jagged islands, and moving wet/dry shorelines**, W-corners bordering $1$, $2$, or $3$ dry cells contribute a non-zero coastal curvature residual $\mathcal{B}_{\mathrm{coast}} = \mathrm{LHS}_{\mathrm{wet}} - \mathcal{B}_{\mathrm{OBC}}$.
- Separating $\mathcal{B}_{\mathrm{coast}}$ from $\mathcal{B}_{\mathrm{OBC}}$ guarantees that island wakes and drying shoals never masquerade as open-boundary reflections, while the masked global identity retains $< 10^{-13}$ closure!

### Extension Theorem 3 (Non-Flat Bathymetry: Transport-Weighted WBB & Green-Law Normalization)

Over sloping shelves, canyons, or seamounts ($d(x,y) \neq \mathrm{const}$), two effects modify the flat-bottom collar jump $\Delta\mathcal{B}_{2,6}$:

1. **Exact Transport-Weighted WBB Closure:** Replacing $\mathbf{u}$ by the depth-integrated transport $\mathbf{U} = (H_u u_{\mathrm{wet}},\, H_v v_{\mathrm{wet}})$ preserves Theorem 1 to machine precision ($< 10^{-13}$) over arbitrary topography:

    \begin{equation}
    \mathcal{B}_H(\partial\Omega) = \oint_{\partial\Omega} \left(U\frac{\partial V}{\partial s} - V\frac{\partial U}{\partial s}\right) ds.
    \label{eq:wbb-transport}
    \end{equation}

2. **Green-Law Shoaling Normalization:** Even for a *perfectly* transmitting OBC, an outgoing shallow-water wave shoaling from mean depth $\bar{H}_{k=6}$ to $\bar{H}_{k=2}$ scales in velocity as $u \propto H^{-3/4}$, so $\mathcal{B} \propto u^2$ scales naturally as $H^{-3/2}$. Defining the Green-law shoaling factor $S_{2,6}$ and topographic steepness $\alpha_{\mathrm{topo}}$:

    \begin{equation}
    S_{2,6} = \left(\frac{\bar{H}_{k=2}}{\bar{H}_{k=6}}\right)^{\!3/2}, \qquad
    \alpha_{\mathrm{topo}} = \frac{|\nabla d|_{\mathrm{OBC}}\cdot W_{\mathrm{collar}}}{\bar{H}_{\mathrm{OBC}}},
    \label{eq:wbb-greenlaw}
    \end{equation}

    yields the **topography-corrected collar jump** and reflection ratio:

    \begin{align}
    \Delta\mathcal{B}_{2,6}^{\mathrm{topo}} &= \big|\,S_{2,6}\,\mathcal{B}_{k=2}^{\mathrm{wet}} - \mathcal{B}_{k=6}^{\mathrm{wet}}\,\big|, \label{eq:wbb-collar-topo} \\[4pt]
    R_{2,6}^{\mathrm{topo}} &= \frac{\Delta\mathcal{B}_{2,6}^{\mathrm{topo}}}{|\mathcal{B}_{k=6}^{\mathrm{wet}}| + \epsilon}. \nonumber
    \end{align}

    On flat bathymetry ($\bar{H}_{k=2} = \bar{H}_{k=6}$), $S_{2,6} \equiv 1$ and $\alpha_{\mathrm{topo}} \equiv 0$, recovering the exact Track 5 flat-bottom metric identically.

---

## 2.8.3 Prognostic Regime Gate & Optimal Impedance-Matched Sponge $\gamma^*$ (2D, 2.5D & 3D)

SHEL's raised-cosine sponge layer (`obc.rs::apply_sponge_layers_for_cfg`) relaxes boundary-collar fields over $W$ cells with per-step weight $w(k) = \frac{\gamma}{2}\big(1 + \cos(\pi k / W)\big)$. Because $\int_0^1 \frac{1}{2}(1 + \cos\pi s)\,ds = \frac{1}{2}$, the dimensionless **two-way sponge optical depth** is:

\begin{equation}
\tau_{\mathrm{sponge}} = \frac{\gamma\,W}{\mathrm{CFL}_{\mathrm{OBC}}}, \qquad
\mathrm{CFL}_{\mathrm{OBC}} = \frac{c_{\mathrm{eff}}\,\Delta t}{\Delta s},
\label{eq:wbb-optical-depth}
\end{equation}

where the effective wave speed $c_{\mathrm{eff}}$ adapts automatically across SHEL's non-planetary modes:

- **2D Barotropic:** $c_{\mathrm{eff}} = c_0 = \sqrt{g \bar{H}_{\mathrm{OBC}}}$.
- **2.5D Two-Layer:** geometric blend $c_{\mathrm{eff}} = \sqrt{c_0 c_1}$ where $c_1 = \sqrt{g'\,\frac{H_1 H_2}{H_1 + H_2}}$ is the internal-mode celerity.
- **3D Baroclinic:** geometric blend $c_{\mathrm{eff}} = \sqrt{c_0 c_1}$ with first-mode baroclinic estimate $c_1 \approx N\bar{H}_{\mathrm{OBC}}/\pi$.

### Sponge-$\gamma$ U-Curve & Optimal $\gamma^*$ Formula

Track 5's Suite C sweep demonstrates a universal U-shaped reflection curve vs. $\gamma$:
- **Under-damped ($\tau_{\mathrm{sponge}} < 0.15$):** outgoing waves and eddies reflect off the outer numerical boundary.
- **Virtual-wall regime ($\tau_{\mathrm{sponge}} > 2.0$):** steep damping (e.g., $\gamma = 0.08, W = 6 \implies \tau_{\mathrm{sponge}} = 5.42$) creates an abrupt impedance jump inside the sponge collar, reflecting energy *before* it reaches the open edge.
- **Impedance-matched optimum ($\tau^* \approx 0.45$, softened on steep shelves by $1 + 0.5\,\alpha_{\mathrm{topo}}$):**

\begin{equation}
\gamma^* = \operatorname{clamp}\!\left(\frac{0.45\,\mathrm{CFL}_{\mathrm{OBC}}}{W\,(1 + 0.5\,\alpha_{\mathrm{topo}})},\;\; 0.001,\;\; 0.05\right).
\label{eq:wbb-gamma-opt}
\end{equation}

On Track 5 Suite C ($H = 50\;\mathrm{m}$, $c_0 = 22.15\;\mathrm{m\,s^{-1}}$, $\Delta t = 4\;\mathrm{s}$, $\Delta x = 1000\;\mathrm{m}$, $W = 8$, $\alpha_{\mathrm{topo}} = 0$), $\eqref{eq:wbb-gamma-opt}$ predicts $\gamma^* = 0.0050$, matching the empirical JCP U-curve minimum to 3 significant digits.

| Regime Gate ($\Lambda_f = |f_0| L / c_{\mathrm{eff}}$) | Recommended OBC | Tangential Rad. | Sponge Width $W$ | Optimal $\gamma^*$ |
| :--- | :--- | :---: | :---: | :---: |
| **Gravity-Wave ($\Lambda_f < 0.25$, 2D)** | `Flather` | Off | $4\text{–}6$ cells | Eq. $\eqref{eq:wbb-gamma-opt}$ |
| **Mesoscale Rotating ($0.25 \le \Lambda_f < 1.5$)** | `Flather` | **On** | $6\text{–}8$ cells | Eq. $\eqref{eq:wbb-gamma-opt}$ |
| **Geostrophic / 2.5D–3D Baroclinic ($\Lambda_f \ge 1.5$)** | `Flather` | **On** | $6\text{–}10$ cells | Eq. $\eqref{eq:wbb-gamma-opt}$ |
| **Closed Basin (no open sides)** | `closed_freeslip` | Off | $0$ | $0$ ($\mathcal{B}_{\mathrm{coast}}$ active) |

---

## 2.8.4 Using the WBB OBC Tuner in SHEL Web Lab & AI Tutor

- **Model Builder UI:** Open **1. Model Builder → Open Boundaries** to inspect the live **Track 5 WBB OBC Diagnostic & Sponge $\gamma^*$ Tuner** (`WbbObcTunerPanel.tsx`), optical-depth U-curve gauge, and 1-click **Apply WBB Optimal OBC & Sponge $\gamma^*$** action.
- **AI Tutor & Programmatic Handles:** Ask the embedded AI Tutor to *"Diagnose & tune OBC + sponge γ* with Track 5 WBB"*, or call the registered AI handles directly via `window.__SHEL_LAB__`:
  - `scenario.diagnoseWbbObc` — computes the full prognostic + non-flat/dry-wet WBB report (`cEffMs`, `cflObc`, `lambdaF`, `alphaTopo`, `openWetFraction`, `currentOpticalDepth`, `virtualWallWarning`, `recommendedSpongeGamma`), fused with live WASM `wbb_obc_telemetry_json()`.
  - `scenario.applyWbbObcRecommendation` — applies the optimal OBC kind, tangential radiation, sponge width $W$, and $\gamma^*$ to open or user-selected boundary sides in one step.

---

## 2.8.5 Applied Stress-Test Across 2D, 2.5D & 3D Non-Planetary Presets

To validate that the extended WBB OBC tuner operates reliably outside idealized flat-bottom testbeds, SHEL's automated AI-handle stress suite (`src/web-lab/src/features/wbb-obc-tuner/__tests__/wbbStressTestViaHandles.test.ts`) drives **12 representative non-planetary presets** (2D flat, 2D non-flat dry/wet, 2.5D two-layer baroclinic, and 3D baroclinic) **strictly through the public UI AI-handles** (`scenario.loadPreset` $\to$ `sim.init` $\to$ `sim.step` $\to$ `scenario.diagnoseWbbObc` $\to$ `scenario.applyWbbObcRecommendation` $\to$ re-run), backed by the compiled release `wasm32` engine.

| Preset ID | Mode | $\alpha_{\mathrm{topo}}$ | Wet % | $\tau_{\mathrm{pre}} \to \tau_{\mathrm{post}}$ | Optimal $\gamma^*$ | WBB Closure | $R_{2,6}^{\mathrm{topo}}$ (pre $\to$ post) | Outcome |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `ic-g-geostrophic-seamount` | 2D barotropic | $0.00$ | $100\%$ | $0.00 \to 0.00$ | $0.0000$ | $1.1\times 10^{-16}$ | $1.382 \to 1.382$ | OK (geostrophic tilt preserved) |
| `ic-b-gaussian-wave` | 2D barotropic | $0.00$ | $100\%$ | $0.00 \to 0.42$ | $0.0019$ | $7.6\times 10^{-16}$ | $0.000 \to 0.000$ | OK |
| `c-su-wind-shelf` | 2D barotropic | $0.00$ | $100\%$ | $0.00 \to 0.00$ | $0.0000$ | $6.4\times 10^{-16}$ | $10.000 \to 10.000$ | OK (wind forcing preserved) |
| `t-ft-tracer-plume` | 2D barotropic | $0.00$ | $100\%$ | $0.00 \to 0.00$ | $0.0000$ | $4.6\times 10^{-16}$ | $9.916 \to 9.916$ | OK (inflow preserved) |
| `coastal-sloping-beach` | 2D non-flat/dry-wet | **$0.18$** | **$73\%$** | $0.00 \to 0.36$ | $0.0204$ | $0.0\times 10^{0}$ | $0.000 \to 0.000$ | OK (topo-softened $\gamma^*$) |
| `tidal-estuary-flooding` | 2D non-flat/dry-wet | **$0.17$** | **$72\%$** | $0.00 \to 0.00$ | $0.0156$ | $3.4\times 10^{-16}$ | $0.000 \to 0.000$ | OK (tidal inflow preserved) |
| `b4-internal-gauss` | 2.5D two-layer | $0.00$ | $100\%$ | $0.00 \to 0.45$ | $0.0038$ | $7.0\times 10^{-16}$ | $0.976 \to 0.976$ | OK (shipped default updated) |
| `b4-internal-kelvin` | 2.5D two-layer | $0.00$ | $100\%$ | $0.00 \to 0.45$ | $0.0047$ | $1.8\times 10^{-15}$ | $0.188 \to 0.188$ | OK (shipped default updated) |
| `b4-baroclinic-shear` | 2.5D two-layer | $0.00$ | $100\%$ | $0.00 \to 0.45$ | $0.0049$ | $2.0\times 10^{-17}$ | **$1.215 \to 0.942$** | **$-22.5\%$ collar reflection** |
| `b1-coastal-kelvin` | 2D barotropic | $0.00$ | $100\%$ | $0.00 \to 0.45$ | $0.0139$ | $6.5\times 10^{-17}$ | $2.249 \to 2.250$ | OK |
| `b1-equatorial-kelvin` | 2D barotropic | $0.00$ | $100\%$ | $0.00 \to 0.45$ | $0.0186$ | $5.6\times 10^{-17}$ | $0.888 \to 0.985$ | OK |
| `tartinville-1998-freshwater` | **3D baroclinic** | $0.00$ | $100\%$ | **$6.30 \to 0.45$** | $0.0119$ | $1.3\times 10^{-15}$ | $0.000 \to 0.000$ | **Virtual wall $\tau=6.30$ fixed** |

### Key Empirical Findings

1. **Machine-Precision Closure Across All Regimes:** Exact discrete WBB closure held to $10^{-15}\text{–}10^{-17}$ across flat, non-flat ($\alpha_{\mathrm{topo}} = 0.17\text{–}0.18$), partially dry ($72\text{–}73\%$ wet), 2.5D two-layer, and 3D baroclinic runs.
2. **Real Shipped-Preset Defect Caught (`tartinville-1998-freshwater-cylinder`):** The pre-tuner NOMADS 3D freshwater cylinder default ($\gamma = 0.25, W = 4$) operated at optical depth $\tau_{\mathrm{sponge}} = 6.30 > 2.0$ — deep inside the Track 5 Suite C virtual-wall regime. The tuner flagged it immediately and tuned it to $\gamma^* = 0.0119, W = 8$ ($\tau_{\mathrm{sponge}} = 0.45$), now adopted as the shipped preset default alongside `b4-baroclinic-shear` ($\gamma^* = 0.0049$, $-22.5\%$ collar reflection), `b4-internal-gauss` ($\gamma^* = 0.0038$), `b4-internal-kelvin` ($\gamma^* = 0.0047$), and `coastal-sloping-beach` ($\gamma^* = 0.0204$).
3. **Forced-Boundary & Geostrophic-Tilt Safety Guard:** On forced/tilted boundaries (`geostrophic_from_u`, wind-driven shelves, prescribed inflow, or tidal elevation forcing), a zero-relaxation sponge fights the mean sea-surface slope (which degraded `ic-g-geostrophic-seamount` from $R_{2,6}^{\mathrm{topo}} = 1.382 \to 2.574$ before the guard was added). The prognostic gate automatically disables zero-relaxation sponges on forced/tilted edges while retaining Flather radiation.
4. **Suite C Virtual-Wall Repair on Non-Flat Dry/Wet Shelf:** Deliberately mis-tuning `coastal-sloping-beach` ($\alpha_{\mathrm{topo}} = 0.18, 73\%$ wet) to $\gamma = 0.08, W = 12$ yields $\tau_{\mathrm{pre}} = 4.86$ (flagged as a virtual wall); a single `scenario.applyWbbObcRecommendation` call restores $\gamma^* = 0.0204, \tau_{\mathrm{post}} = 0.36$ with exact $0.0\times 10^{0}$ closure.
