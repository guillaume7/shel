# 2.2 Advection Operators (`CD2`, `U1`, `MUSCL-TVD`, `U3/Koren`, `U5/MP5`)

Advection of momentum ($u, v$) and scalars ($T, S$, passive dye $C$) is the single largest source of both **dispersive ringing** (when the grid Péclet number $\mathrm{Pe}_\Delta = |u|\Delta x / K_h > 2$) and **spurious diapycnal mixing** ($\Delta \RPE > 0$). SHEL `v6.3.0` unifies all finite-volume advection schemes inside a single flux-conservative divergence template:

\begin{equation}
\left.\pd{q}{t}\right|_{\mathrm{adv},\,i} = -\frac{u_{i+1/2}\,q_{i+1/2}^* - u_{i-1/2}\,q_{i-1/2}^*}{\Delta x},
\label{eq:fv-adv-template}
\end{equation}

where $q_{i+1/2}^*$ is the reconstructed face value between cell $i$ and cell $i+1$, oriented dynamically with the sign of the face velocity $u_{i+1/2}$.

!!! note "Why 1D Dimension-by-Dimension Stencils in a 2D/3D Finite-Volume Ocean Model?"
    By Gauss's divergence theorem, the exact 3D finite-volume tendency is the sum of flux differences across the six faces of cell $(i,j,k)$. SHEL evaluates each face flux using a **1D dimension-by-dimension** stencil along the face normal, then sums all three directions **simultaneously inside each `SSP-RK3` stage** (unsplit *Method of Lines*, not Strang directional splitting):

    1. **Multidimensional coupling via `SSP-RK3`:** Because the $x$, $y$, and $z$ flux divergences are evaluated together at every RK stage, the multi-stage update automatically generates the multidimensional cross-derivatives ($\partial_{xy}, \partial_{xz}$) in time without directional-splitting error.
    2. **Cost & cache efficiency ($25\times$ faster in 3D):** A formally 5th-order *fully 3D* tensor-product face quadrature requires $5\times 5$ transverse Gauss points per face (a $125$-point 3D stencil), whereas dimension-by-dimension `U5/MP5` uses only $6$ points per axis ($18$ total) and maps cleanly to WASM/WebGPU memory—the same design used by **ROMS**, **MITgcm**, **NEMO**, **MOHID**, and **MOM6**.
    3. **Complex coastlines & vertical aspect ratio:** Axis-aligned 1D stencils degrade cleanly at irregular coastal land masks ($m_T = 0$) and lopped-$z$ seabed steps without diagonal corner ambiguity, and respect the strong oceanic aspect ratio ($\Delta z \ll \Delta x$).
    4. **Trade-off (Track 4 anisotropy):** Omitting transverse face-midpoint curvature ($\frac{\Delta y^2}{24}\partial_{yy} q$) caps formal multidimensional convergence on oblique fronts at $\mathcal{O}(\Delta x^2)$ and introduces mild axis-vs.-diagonal anisotropy—quantified directly in SHEL **Track 4**'s Beckers anisotropy benchmark (Chapter 6).

<figure markdown="span">
  ![Advection stencil hierarchy from U1 to U5/MP5](../assets/stencils/stencil-advection-family.svg)
  <figcaption markdown="span"><strong>Fig. 2.2:</strong> 1D finite-volume face reconstruction stencils at face $i+\tfrac{1}{2}$ for $u_{i+1/2} > 0$ (mirror symmetrically about the face for $u_{i+1/2} < 0$). Exact Vandermonde polynomial weights are shown inside each cell for <code>U1</code>, <code>MUSCL-TVD (MC)</code>, <code>U3 / Koren</code>, and <code>U5 / MP5</code> (verified against <code>src/wasm-engine/src/hydro3d/numerics.rs</code>).</figcaption>
</figure>

---

## 2.2.1 Centered (`CD2`) vs. First-Order Upwind (`U1`)

- **2nd-Order Centered (`CD2`):** $q_{i+1/2}^* = \frac{1}{2}(q_i + q_{i+1})$. Non-dissipative (zero numerical diffusion), but its leading truncation error is dispersive ($\propto \Delta x^2 \partial^3 q/\partial x^3$), causing negative undershoots and $2\Delta x$ wakes whenever $\mathrm{Pe}_\Delta > 2$.
- **1st-Order Upwind (`U1`):** $q_{i+1/2}^* = q_i$ (for $u > 0$). Strictly monotone (TVD) and positivity-preserving, but its modified equation introduces strong artificial diffusion:

    \begin{equation}
    \nu_{\mathrm{num}} = \frac{1}{2}\lvert u \rvert \Delta x\,(1 - \CFL),
    \label{eq:upwind-diff}
    \end{equation}

    which rapidly smears fronts and eddies.

---

## 2.2.2 2nd-Order MUSCL-TVD with van Leer MC Limiter

To achieve 2nd-order accuracy in smooth regions while strictly suppressing oscillations at sharp fronts (e.g., Von Kármán dye plumes and dam-break bores), SHEL implements **MUSCL** reconstruction with the **Monotonized Central (MC)** slope limiter (van Leer, 1977). Defining the upwind-oriented 3-cell stencil $(q_{-1}, q_0, q_{+1})$ and slopes $d_L = q_0 - q_{-1}$, $d_R = q_{+1} - q_0$:

\begin{align}
q_{i+1/2}^{\mathrm{MC}} &= q_0 + \frac{1}{2}\,\psi_{\mathrm{MC}}(d_L, d_R), \label{eq:muscl-mc} \\
\psi_{\mathrm{MC}}(d_L, d_R) &=
\begin{cases}
\operatorname{sgn}(d_R)\,\min\!\left(2|d_L|,\; 2|d_R|,\; \dfrac{|d_L| + |d_R|}{2}\right), & d_L d_R > 0, \\[6pt]
0, & d_L d_R \le 0.
\end{cases}
\label{eq:mc-limiter}
\end{align}

Because $\psi_{\mathrm{MC}}$ lies inside the Sweby TVD region for all slope ratios $r = d_L / d_R$, pairing $\eqref{eq:muscl-mc}$ with **SSP-RK2** or **SSP-RK3** guarantees strict Total Variation Diminishing ($\mathrm{TV}(q^{n+1}) \le \mathrm{TV}(q^n)$) and zero new extrema.

---

## 2.2.3 Beckers Vandermonde High-Order Family (`U3/Koren` & `U5/MP5`)

Following **Cushman-Roisin & Beckers (2011)**, fitting an $n$-th degree cell-averaged polynomial across an upwind-biased stencil $(q_{-2}, q_{-1}, q_0, q_{+1}, q_{+2})$ via a Vandermonde system yields exact high-order odd-order upwind schemes whose truncation error splits cleanly into an **even-order centered core** plus **intrinsic hyper-dissipation** confined exclusively to the grid cutoff!

### 3rd-Order Beckers `U3` & Koren `DST3FL` Limiter

\begin{equation}
q_{i+1/2}^{\mathrm{U3}} = \frac{-q_{-1} + 5q_0 + 2q_{+1}}{6}
= \underbrace{\frac{-q_{-1} + 7q_0 + 7q_{+1} - q_{+2}}{12}}_{\text{4th-order centered (C4)}}
  - \underbrace{\frac{\Delta x^3}{12}\,\frac{\partial^3 q}{\partial x^3}}_{\text{intrinsic }\nabla^4\text{ damping}}.
\label{eq:beckers-u3}
\end{equation}

For active/passive tracers (`limited = true`), SHEL applies the **Koren (1993) / MITgcm DST3FL** TVD clamp, which recovers exact `U3` everywhere $1/4 \le d_L/d_R \le 4$:

\begin{equation}
\psi_{\mathrm{Koren}}(d_L, d_R) = \operatorname{sgn}(d_R)\,
\min\!\left(2|d_L|,\; 2|d_R|,\; \frac{|d_L| + 2|d_R|}{3}\right), \qquad d_L d_R > 0.
\label{eq:koren-limiter}
\end{equation}

### 5th-Order Beckers `U5` & Suresh–Huynh `MP5`

Using the 5-cell upwind-biased stencil $(q_{-2}, q_{-1}, q_0, q_{+1}, q_{+2})$:

\begin{equation}
q_{i+1/2}^{\mathrm{U5}} = \frac{2q_{-2} - 13q_{-1} + 47q_0 + 27q_{+1} - 3q_{+2}}{60}.
\label{eq:beckers-u5}
\end{equation}

Unlimited `U5` equals exact 6th-order centered advection (`C6`) plus intrinsic 6th-order hyper-dissipation ($\propto \Delta x^5 \nabla^6 q$), making it ideal for momentum in eddy-resolving baroclinic jets (Modes 3 and 4).

For tracers (`limited = true`), SHEL applies the **Suresh & Huynh (1997) MP5** monotonicity-preserving filter:

\begin{align}
q^{\mathrm{UL}} &= q_0 + 4(q_0 - q_{-1}), \qquad
q^{\mathrm{MP}} = q_0 + \operatorname{minmod}_2(q_{+1} - q_0,\; q^{\mathrm{UL}} - q_0), \label{eq:mp5-ul} \\
d_j &= q_{j-1} - 2q_j + q_{j+1}, \qquad
d_{j+1/2}^{\mathrm{M4}} = \operatorname{minmod}_4(4d_0 - d_{+1},\; 4d_{+1} - d_0,\; d_0,\; d_{+1}), \label{eq:mp5-curv} \\
q^{\mathrm{MD}} &= \tfrac{1}{2}(q_0 + q_{+1}) - \tfrac{1}{2}d_{j+1/2}^{\mathrm{M4}}, \qquad
q^{\mathrm{LC}} = q_0 + \tfrac{1}{2}(q_0 - q_{-1}) + \tfrac{4}{3}d_{j-1/2}^{\mathrm{M4}}, \label{eq:mp5-md}
\end{align}

clamping $q_{i+1/2}^{\mathrm{U5}}$ into $[q_{\min}, q_{\max}]$ only if $(q^{\mathrm{U5}} - q_0)(q^{\mathrm{U5}} - q^{\mathrm{MP}}) > 0$. Unlike 2nd-order TVD limiters that clip smooth peaks to 1st order, **MP5 preserves full 5th-order accuracy at smooth crests** (e.g., Gaussian eddies and Rossby waves) while remaining strictly oscillation-free across sharp fronts!


---

## 2.2.4 Full 2D & 3D Multidimensional Stencils (`U1-2D/CTU`, `MUSCL-2D`, `U3-2D`, `U5-2D`) & High-Order Mask-Adaptive 2D SWE

To test whether replacing 1D dimension-by-dimension stencils with genuine multidimensional finite-volume face quadrature pays off in practice—and what happens when *all* terms of the 2D shallow-water system are upgraded together—SHEL implements the full 2D stencil family (`src/wasm-engine/src/advection_2d.rs`) alongside a fully upgraded 5th/6th-order 2D barotropic SWE solver (`src/wasm-engine/src/high_order_2d.rs`, selectable as `ho_2d_rk4`).

### Exact 2D & 3D Face Quadrature and Rational Deconvolution

Across an east face $x_{i+1/2}$, the exact finite-volume face-averaged flux is integrated with $N_g$-point **Gauss–Legendre** quadrature along the transverse face segment $y \in [y_j - \Delta y/2, y_j + \Delta y/2]$:

\begin{equation}
\bar{F}_{i+1/2,j}
= \frac{1}{\Delta y}\int_{y_j - \Delta y/2}^{y_j + \Delta y/2} (H u\, q)(x_{i+1/2}, y)\,dy
= \sum_{g=1}^{N_g} w_g\, H(\xi_g)\, u(\xi_g)\, q(\xi_g) + \mathcal{O}(\Delta y^{2N_g}).
\label{eq:fv-2d-gl-quad}
\end{equation}

1. **`U1-2D` (Colella 1990 Corner-Transport Upwind / CTU):** Adds the transverse upwind cross-flux directly into the donor face state (3-cell L-shaped upwind stencil; 9-cell 2D update; relaxes CFL from $\mathrm{CFL}_x + \mathrm{CFL}_y \le 1$ to $\max(\mathrm{CFL}_x, \mathrm{CFL}_y) \le 1$):

    \begin{equation}
    q_{i+1/2,j}^{\mathrm{CTU}} = q_{i,j} - \frac{\Delta t}{2\Delta y}\left[v^+(q_{i,j} - q_{i,j-1}) + v^-(q_{i,j+1} - q_{i,j})\right].
    \label{eq:u1-2d-ctu}
    \end{equation}

2. **`MUSCL-2D` & `U3-2D` (2-Point Gauss–Legendre, $\xi_\pm = \pm \frac{1}{2\sqrt{3}}$, $w_\pm = \frac{1}{2}$):** Reconstructing 3 transverse rows $(\hat{q}_{j-1}, \hat{q}_j, \hat{q}_{j+1})$ along $x$ and deconvolving to $\xi_\pm$ yields the exact identity (where the quadratic curvature term $c(\xi^2 - \frac{1}{12})$ vanishes identically because $P_2(2\xi_\pm) = 0$):

    \begin{equation}
    q(x_{i+1/2}, y_j \pm \tfrac{\Delta y}{2\sqrt{3}}) = \hat{q}_j \pm \frac{1}{4\sqrt{3}}\left(\hat{q}_{j+1} - \hat{q}_{j-1}\right) + \mathcal{O}(\Delta y^3).
    \label{eq:u3-2d-deconv}
    \end{equation}

3. **`U5-2D` / `MP5-2D` (3-Point Gauss–Legendre, $\xi \in \{-\sqrt{3/20},\, 0,\, +\sqrt{3/20}\}$, $w = (\frac{5}{18}, \frac{4}{9}, \frac{5}{18})$):** Solving the $5\times 5$ cell-average Vandermonde system across 5 transverse rows $(\hat{q}_{-2}, \hat{q}_{-1}, \hat{q}_0, \hat{q}_{+1}, \hat{q}_{+2})$ gives exact rational 5th-order deconvolution weights:

    \begin{align}
    q(0) &= \frac{3}{640}\hat{q}_{-2} - \frac{29}{480}\hat{q}_{-1} + \frac{1067}{960}\hat{q}_0 \nonumber \\
         &\quad - \frac{29}{480}\hat{q}_{+1} + \frac{3}{640}\hat{q}_{+2}, \label{eq:u5-2d-mid} \\[4pt]
    q(\pm\sqrt{3/20}) &= \left(-\frac{3}{800}\hat{q}_{-2} + \frac{29}{600}\hat{q}_{-1} + \frac{1093}{1200}\hat{q}_0 + \frac{29}{600}\hat{q}_{+1} - \frac{3}{800}\hat{q}_{+2}\right) \nonumber \\
         &\quad \pm \sqrt{\frac{3}{20}}\left(\frac{11}{120}\hat{q}_{-2} - \frac{41}{60}\hat{q}_{-1} + \frac{41}{60}\hat{q}_{+1} - \frac{11}{120}\hat{q}_{+2}\right). \label{eq:u5-2d-side}
    \end{align}

    In 3D (`U5-3D`), the same deconvolution tensor-products across both $y$ and $z$, requiring $3\times 3 = 9$ Gauss–Legendre points per face and $5\times 5\times 5 = 125$ upwind cells ($150$ bidirectional).

<figure markdown="span">
  ![Full 2D finite-volume face reconstruction stencils](../assets/stencils/stencil-advection-2d-full.svg)
  <figcaption markdown="span"><strong>Fig. 2.3:</strong> Full 2D multidimensional finite-volume face stencils at face $i+\tfrac{1}{2}$ ($u > 0$) for <code>U1-2D (CTU)</code>, <code>MUSCL-2D</code>, <code>U3-2D</code>, and <code>U5-2D</code>, showing exact Gauss–Legendre transverse quadrature nodes and rational cell-average deconvolution weights.</figcaption>
</figure>

<figure markdown="span">
  ![Full 3D tensor-product finite-volume face stencils](../assets/stencils/stencil-advection-3d-full.svg)
  <figcaption markdown="span"><strong>Fig. 2.4:</strong> Full 3D tensor-product finite-volume face stencils showing the geometric stencil explosion from <code>U1-3D</code> ($9$ upwind / $27$-cell cube) to <code>U5-3D</code> ($5\times 5\times 5 = 125$ upwind cells, $3\times 3 = 9$ Gauss–Legendre face nodes, $\sim 25\times$ slower than 1D <code>U5</code>).</figcaption>
</figure>

### Complete High-Order 2D Barotropic SWE Recipe (`ho_2d_rk4`) & Dry-Land Mask Cascade

Upgrading advection alone inside a 2nd-order C-grid SWE solver hits the **weakest-link ceiling**: $\mathcal{O}(\Delta x^2)$ pressure-gradient, Coriolis, and continuity errors mask the 5th-order advection gain. SHEL's full high-order barotropic recipe (`high_order_2d.rs`) upgrades **every operator simultaneously**:

1. **6th-Order 2D Continuity:**

    \begin{align}
    \left.\pd{\eta}{t}\right|_{i,j} &= -\frac{\bar{M}^x_{i+1/2,j} - \bar{M}^x_{i-1/2,j}}{\Delta x} - \frac{\bar{M}^y_{i,j+1/2} - \bar{M}^y_{i,j-1/2}}{\Delta y}, \label{eq:ho2d-cont} \\[4pt]
    H_{i+1/2}^{\mathrm{C6}} &= \frac{H_{-2} - 8H_{-1} + 37H_0 + 37H_1 - 8H_2 + H_3}{60}, \nonumber
    \end{align}

    with $\bar{M}^x = \sum_{g=1}^3 w_g H(\xi_g) u(\xi_g)$ via $\eqref{eq:u5-2d-mid}$–$\eqref{eq:u5-2d-side}$ (exact mass conservation to $10^{-16}$).

2. **6th-Order 2D Pressure Gradient (Exact Lake-at-Rest):**

    \begin{align}
    \left.\pd{\eta}{x}\right|_{i+1/2}^{\mathrm{S6}} &= \frac{-9\eta_{-2} + 125\eta_{-1} - 2250\eta_0 + 2250\eta_1 - 125\eta_2 + 9\eta_3}{1920\,\Delta x}, \label{eq:ho2d-pgf} \\[4pt]
    \mathrm{PGF}_u &= -g\sum_{g=1}^3 w_g\, H(\xi_g)\,\left(\pd{\eta}{x}\right)_{\xi_g}. \nonumber
    \end{align}

    Because $\sum w_k = 0$ at every cascade level ($O(6), O(4), O(2)$), $\eta = \mathrm{const} \implies \mathrm{PGF} \equiv 0$ to machine precision even around jagged dry islands and variable bathymetry.

3. **6th-Order Skew-Symmetric Kronecker Coriolis ($\mathcal{C}_6 = I_x^{(6)} \otimes I_y^{(6)}$, 36-point stencil):**

    \begin{equation}
    w^{(6)} = \frac{1}{256}\Big[3,\; -25,\; 150,\; 150,\; -25,\; 3\Big], \qquad
    \langle \uvec,\, \mathcal{C}_6 \uvec \rangle = 0.
    \label{eq:ho2d-cor6}
    \end{equation}

4. **5th-Order 2D Momentum Advection (`U5-2D`) + Classical `RK4` + Scale-Selective Diffusion:**
   Pairs `U5-2D` flux divergence (which carries intrinsic $\nabla^6$ hyper-dissipation) with classical 4-stage `RK4` ($\mathcal{O}(\Delta t^4)$) and optional biharmonic ($-\nu_4 \nabla^4$) or 4th-order Laplacian horizontal diffusion.

5. **Order-Adaptive Dry-Land & Wet/Dry Coastline Cascade:**
   Every face and Coriolis operator dynamically inspects its local wet mask (`mask_t`, `mask_u`, `mask_v`) and cascades cleanly:

    \begin{align}
    \mathcal{O}(6)\;[6\times 5\text{ / }6\times 6] &\;\longrightarrow\; \mathcal{O}(4)\;[4\times 3\text{ / }4\times 4] \nonumber \\
    &\;\longrightarrow\; \mathcal{O}(2)\;[2\times 1\text{ / }2\times 2] \;\longrightarrow\; 0\;\text{(dry face)}.
    \label{eq:ho2d-cascade}
    \end{align}

### Quantitative Benchmark Summary (Release Rust Engine)

| Benchmark | 1D / `O(2)` Baseline | Full 2D / `O(6)` Recipe | Measured Improvement & Trade-Off |
| :--- | :--- | :--- | :--- |
| **Sheared 2D Vortex ($f=0$, $N=128$)** | `U5-1D`: $L_2 = 2.01\times 10^{-4}$ ($p=2.00$) | **`U5-2D`**: $L_2 = 7.22\times 10^{-9}$ ($p=5.00$) | **$27{,}800\times$ lower error**; $N=32$ `U5-2D` beats $N=128$ `U5-1D` by $27\times$ in accuracy & $\sim 10\times$ in runtime |
| **$45^\circ$ Oblique Front ($N=64$)** | `U1-1D`: $L_2 = 0.592$, $44.6\;\mathrm{ms}$ | **`U1-2D (CTU)`**: $L_2 = 0.556$, $29.4\;\mathrm{ms}$ | Lower error, lower anisotropy ($1.44\times$ vs $1.53\times$), and **34% faster** via relaxed CFL |
| **Geostrophic Balance Residual ($N=128$)** | `O(2)` C-grid: $7.70\times 10^{-7}$ ($p=1.99$) | **`O(6)` HO-2D**: $1.95\times 10^{-13}$ ($p=5.99$) | **$3.96\times 10^6\times$ tighter balance** ($N=16$ `O(6)` beats $N=128$ `O(2)` by $16\times$) |
| **Dry-Land Archipelago ($N=64$, 120 RK4)** | Lake-at-Rest residual $< 10^{-14}$ | **`HO-6 / U5-2D`** cascade active | Zero coastal leakage; $|\Delta C|_{\max} = 4.03\times 10^{-2}$ in island shear wake |

### 2D Benchmark Maps: Tracer Evolution, 6th-Order Geostrophic Balance & Complex Dry-Land Archipelago

<figure markdown="span">
  ![2D tracer evolution and sheared vortex error maps](../assets/figures/bench-2d-tracer-evolution.png)
  <figcaption markdown="span"><strong>Fig. 2.5:</strong> 2D maps comparing 1D vs. full 2D stencils. <strong>Top:</strong> Passive tracer spiralling in a geostrophically balanced barotropic eddy ($N=64$, $f=10^{-4}\;\mathrm{s^{-1}}$). <strong>Bottom:</strong> Log-scale spatial error on a sheared 2D vortex ($f=0$), exposing the $\mathcal{O}(\Delta x^2)$ ceiling of <code>U5-1D</code> ($5.0\times 10^{-3}$) versus exact $\mathcal{O}(\Delta x^5)$ convergence of <code>U5-2D</code> ($1.2\times 10^{-6}$).</figcaption>
</figure>

<figure markdown="span">
  ![Full O(2) vs O(4) vs O(6) geostrophic SWE convergence and maps](../assets/figures/bench-2d-ho-geostrophic-swe.png)
  <figcaption markdown="span"><strong>Fig. 2.6:</strong> Upgrading <em>all</em> 2D barotropic SWE operators simultaneously (PGF, skew-symmetric Kronecker Coriolis $\mathcal{C}_6$, continuity, <code>U5-2D</code> advection, and <code>RK4</code>) recovers exact $p=5.99$ convergence in the geostrophic balance residual (reaching $1.95\times 10^{-13}$ at $N=128$, $4\times 10^6\times$ tighter than 2nd-order C-grid).</figcaption>
</figure>

<figure markdown="span">
  ![Complex dry-land archipelago mask-adaptive HO-6 SWE and tracer maps](../assets/figures/bench-2d-archipelago-dryland.png)
  <figcaption markdown="span"><strong>Fig. 2.7:</strong> Complex dry-land archipelago (two islands, peninsula, jagged cape, and $2\times 2$ shoal) run with mask-adaptive <code>HO-6 / U5-2D</code> SWE and passive tracer plumes. The stencil cascade automatically downgrades from $O(6)$ (green) $\to O(4)$ (violet) $\to O(2)$ (orange) $\to 0$ (dry land) with exact Lake-at-Rest and zero coastal leakage.</figcaption>
</figure>
