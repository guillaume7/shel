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
