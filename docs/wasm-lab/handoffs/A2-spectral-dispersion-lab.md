# Handoff Brief — Stream `A2`: Interactive von Neumann Stability & Dispersion Analyzer

- **Wave:** 3 (Numerical Algorithms Lab)
- **Git Branch:** `feat/a2-dispersion-lab` (branched from `develop` after Gate `C2`)
- **Language / Stack:** TypeScript, React 19, HTML5 Canvas 2D / uPlot / KaTeX
- **Rust Changes Required:** **None** (pure analytical spectral math engine in TypeScript)
- **Exclusive Owned Paths:** `src/web-lab/src/features/dispersion-lab/**`
- **Read-Only Dependencies:** `src/web-lab/src/contracts/scenario.ts`, `katex` (already installed in `src/web-lab`)

---

## 1. Mission

Give students and numerical ocean modellers an interactive **Spectral & von Neumann Stability Laboratory** directly linked to their active `ScenarioConfig` (`dx`, `dy`, `dt`, `H`, `f`, `nu`, `asselinNu`).

Instead of treating CFL and Arakawa C-grid staggering as textbook abstractions, users slide `dt`, `Δx`, `R_d / Δx`, `ν`, and `γ` (Robert–Asselin) in real time and immediately see:
1. **Why Arakawa C-grid beats A/B/D grids** when $R_d / \Delta x > 1$ (and why B-grid wins for coarse global models with $R_d / \Delta x \ll 1$!).
2. **Exact von Neumann Amplification Factor $|G(\theta_x, \theta_y)|$** in 2D wavenumber space $\theta_x = k_x \Delta x \in [0, \pi]$, highlighting the exact unstable red zone when CFL > 1 or diffusion stability $\nu \Delta t / \Delta x^2$ is exceeded, plus the **computational Leapfrog mode** damped by Robert–Asselin $\gamma$!
3. **Phase Speed ($c_{\text{num}}/c_{\text{exact}}$) & Group Velocity ($c_{g,\text{num}}/c_{g,\text{exact}}$) Dispersion Curves**, including the classic **2Δx checkerboard zero-group-velocity trap** on the A-grid!
4. **SHEL Thesis Energy Half-Life & Numerical Péclet Plot** ($\text{Pe}_{\text{num}} = U \Delta x / (2\nu)$) plotting where physical viscosity overtakes numerical dispersion.

---

## 2. Analytical Formulas to Implement & Unit-Test (`spectralMath.ts`)

1. **Exact Linear Inertia–Gravity Dispersion (Continuous SWE):**
   $$\omega_{\text{exact}}(k_x, k_y) = \sqrt{f^2 + g H (k_x^2 + k_y^2)}, \qquad R_d = \frac{\sqrt{g H}}{|f|}$$
2. **Arakawa A, B, C, D Spatial Dispersion Relations** (Arakawa & Lamb 1977; Cushman-Roisin & Beckers Ch. 9), for $\theta_x = k_x \Delta x$, $\theta_y = k_y \Delta y$:
   - **A-grid (collocated):** $\left(\frac{\omega_A}{f}\right)^2 = 1 + \left(\frac{R_d}{\Delta x}\right)^2 (\sin^2\theta_x + \sin^2\theta_y)$ — note $\omega_A \to f$ at $\theta = \pi$ (spurious $2\Delta x$ checkerboard!).
   - **B-grid ($u,v$ collocated at corners):** $\left(\frac{\omega_B}{f}\right)^2 = 1 + 4\left(\frac{R_d}{\Delta x}\right)^2 \left(\sin^2\frac{\theta_x}{2}\cos^2\frac{\theta_y}{2} + \cos^2\frac{\theta_x}{2}\sin^2\frac{\theta_y}{2}\right)$.
   - **C-grid (SHEL's staggered mesh):** $\left(\frac{\omega_C}{f}\right)^2 = \cos^2\frac{\theta_x}{2}\cos^2\frac{\theta_y}{2} + 4\left(\frac{R_d}{\Delta x}\right)^2 \left(\sin^2\frac{\theta_x}{2} + \sin^2\frac{\theta_y}{2}\right)$ — monotonic when $R_d / \Delta x > 0.5$, zero $2\Delta x$ pressure checkerboard!
   - **D-grid:** $\left(\frac{\omega_D}{f}\right)^2 = \cos^2\frac{\theta_x}{2}\cos^2\frac{\theta_y}{2} + \left(\frac{R_d}{\Delta x}\right)^2 \left(\sin^2\theta_x\cos^2\frac{\theta_y}{2} + \sin^2\theta_y\cos^2\frac{\theta_x}{2}\right)$.
3. **Time-Scheme Amplification Factor $|G|$** (roots of the characteristic polynomial):
   - **Leapfrog + Robert–Asselin ($\gamma$):** solve the exact cubic/quadratic eigenvalue equation for physical & computational modes of $P^{n+1} = \tilde{P}^{n-1} + 2\Delta t\,\lambda P^n$ with $\tilde{P}^n = P^n + \gamma(\tilde{P}^{n-1} - 2 P^n + P^{n+1})$, plotting BOTH $|G_{\text{phys}}|$ and $|G_{\text{comp}}|$!
   - **RK2 / Heun:** $G(z) = 1 + z + \frac{1}{2} z^2$ where $z = (-i\omega - \nu k^2)\Delta t$.
   - **Forward Euler (for contrast):** $G(z) = 1 + z$ (shows unconditional instability for pure oscillatory gravity waves!).
4. **Group Velocity $c_g = \partial \omega / \partial k$** via exact analytical derivative or 4th-order central finite difference in $k$.

---

## 3. Interactive UI Components (`src/web-lab/src/features/dispersion-lab/`)

1. **`DispersionLabWorkspace.tsx`** — Main workspace tab (auto-imports active `ScenarioConfig` parameters via a **"Sync from Current Scenario"** button, plus independent interactive sliders for `dt`, `dx`, `H`, `f`, `nu`, `asselinNu`).
2. **`ArakawaGridCompareChart.tsx`** — 1D (diagonal & axial) dispersion curves comparing Exact vs. Arakawa **A, B, C (highlighted)**, and **D** for $\omega / \omega_{\max}$, $c_p / c$, and $c_g / c$.
3. **`VonNeumannHeatmap.tsx`** — 2D Canvas heatmap over $(\theta_x, \theta_y) \in [0, \pi]^2$ displaying $|G_{\text{phys}}|$, $|G_{\text{comp}}|$, or phase-speed error, with a crisp white contour at $|G| = 1.0$ (stability boundary).
4. **`FormulaCard.tsx`** — Rendered KaTeX equations dynamically substituting the user's current `CFL`, `R_d / Δx`, `Pe_num`, and `|G|_max` stability verdict (`STABLE` / `MARGINAL` / `UNSTABLE`).
5. **`registerDispersionLab.ts`** — Clean export for `labExtensionRegistry.ts`.

---

## 4. Verification & Acceptance Criteria

- [ ] `src/web-lab/src/features/dispersion-lab/__tests__/spectralMath.test.ts`:
  - At long waves ($\theta \to 0$), all four Arakawa grids (A, B, C, D) converge to $\omega_{\text{exact}}$ within `< 1e-4`.
  - At $\theta_x = \pi, \theta_y = 0$, A-grid has $c_g = 0$ (checkerboard), while C-grid retains strictly positive $\omega_C > f$ for $R_d/\Delta x > 0.5$.
  - Leapfrog with $\gamma = 0$ gives $|G_{\text{phys}}| = |G_{\text{comp}}| = 1$ for $\text{CFL} < 1$, and $|G| > 1$ for $\text{CFL} > 1$.
  - Leapfrog with $\gamma = 0.1$ strictly damps $|G_{\text{comp}}| < 1$ while keeping $|G_{\text{phys}}| \le 1$ inside the stability limit.
- [ ] `cd src/web-lab && npm run typecheck && npm run test` — 100% green.
- [ ] Zero edits outside `src/web-lab/src/features/dispersion-lab/**`.
