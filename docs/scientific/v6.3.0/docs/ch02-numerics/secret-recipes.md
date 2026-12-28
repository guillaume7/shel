# 2.7 Secret Recipes: Avoiding Subtle GFD Numerical Traps

Real-world ocean and atmosphere solvers rarely fail because of the textbook PDEs—they fail because of **subtle discrete traps** at coastlines, thin films, precision limits, and open boundaries. Below is SHEL `v6.3.0`'s distilled compendium of battle-tested numerical recipes verified directly in `src/wasm-engine/src/`.

| # | Subtle Numerical Trap | Symptom if Missed | SHEL Secret Recipe |
| :--- | :--- | :--- | :--- |
| **1** | **Land-cell depth sentinel ($d = -99\;\mathrm{m}$) in wall shear** | Instantaneous exponential blow-up next to islands | Compute $H_{u,\mathrm{wet}} = \max(0, \tfrac{1}{2}(H_{i-1,j} + H_{i,j})) > 0$ strictly from wet neighbors (`momentum.rs`). |
| **2** | **Perfect IEEE-754 symmetry in non-rotating island wakes** | Von Kármán wake stays symmetrically attached forever ($f_0 = 0$) | Offset obstacle center by $y_0 + 0.5\Delta y$ to break machine symmetry and trigger the physical Hopf bifurcation. |
| **3** | **Centered diffusion ($t^n$) inside Leapfrog** | Unconditional von Neumann instability ($\lvert G \rvert > 1$) | Always evaluate Laplacian, biharmonic, and bottom drag at lagged level **$t^{n-1}$** (Dufort–Frankel rule). |
| **4** | **Explicit quadratic drag overshooting zero velocity** | Velocity flips sign and oscillates wildly in thin water ($H \to 0$) | Apply `apply_nonreversing_limiter` capping drag tendency to $\lvert Hu \rvert / \Delta t$, plus shallow drag ramp $(H_{\mathrm{ramp}}/H)^2$. |
| **5** | **Passive Flather killing sustained channel jets** | Inflow jet decays to $(0,0)$ within one gravity-wave transit | Use Active Geostrophic Inflow (`inflow_geostrophic`) prescribing $U_0$ and $\eta_{\mathrm{geo}}(y) = -(U_0/g)(f_0 \Delta y + \tfrac{1}{2}\beta \Delta y^2)$. |
| **6** | **Thin-film $0/0$ velocity division in Godunov FV** | `NaN` explosion at wet/dry shoreline fronts | Recover $u = \sqrt{2} H q_x / \sqrt{H^4 + \max(H^4, \epsilon^4)}$ (Kurganov–Petrova desingularization, $\epsilon = 10^{-4}\;\mathrm{m}$). |
| **7** | **Spurious pressure-gradient currents over steep seamounts** | Lake-at-Rest develops $\mathcal{O}(0.1\;\mathrm{m\,s^{-1}})$ fake currents | Use Audusse hydrostatic reconstruction (2D FV) or Shchepetkin–McWilliams 4th-order cubic-spline Density-Jacobian PG (3D $\sigma$). |
| **8** | **Single-precision (`f32`) stagnation & spurious $\Delta\RPE$** | WebGPU `f32` tracers stall when $\lvert \Delta T \rvert < \tfrac{1}{2}\mathrm{ulp}(T)$ | **Track 3 Cure:** Store density anomaly $\rho' = \rho - \rho_0$, split 1D vertical background $T = T_{\mathrm{bg}}(z) + \delta T$, and accumulate with Knuth TwoSum + PCG32 stochastic rounding (Chapter 6). |
| **9** | **Interpolating local $(u_1, u_2)$ across cubed-sphere edges** | Severe diamond-shaped wavenumber-4 grid imprinting | Lift to smooth 3D Cartesian vectors $\mathbf{v} \in \mathbb{R}^3$ for cubic Lagrange halo exchange, then project back $u_\alpha = \mathbf{v}\cdot\mathbf{a}_\alpha$, plus 12-edge twin flux averaging. |
| **10** | **C-grid Coriolis energy drift near coastlines** | Unbounded KE growth in long-term eddy runs | Enforce exact transpose symmetry $K_4^T = K_4$ in interior and drop both $(u,v)$ couplings symmetrically to $K_2$ within 1 cell of land. |

!!! tip "How to Verify Any New Recipe in SHEL"
    Every numerical recipe in this table is backed by an automated regression test in `src/wasm-engine/tests/` (including machine-precision Lake-at-Rest $\le 10^{-15}$, calibrated 2D Octave/Python parity $\le 8.7\times 10^{-15}$, Track 3 `f32` $\Delta\RPE$ ablation, Track 4 $\langle \uvec, \mathcal{C}_4 \uvec \rangle \le 10^{-15}$, and planetary mass conservation $\le 10^{-15}$).
