# 4.2 Canonical Benchmarks & Live Experiment Runs

## 4.2.1 Sustained Von Kármán Vortex Street with MP5 Passive Dye Wake

Flow of speed $U_0$ past a circular island of diameter $D$ undergoes a supercritical **Hopf bifurcation** above critical Reynolds number $\Re = U_0 D / \nu \approx 47$, shedding alternating cyclonic and anticyclonic vortices at dimensionless **Strouhal frequency**:

\begin{equation}
\mathrm{St} = \frac{f_s\,D}{U_0} \approx 0.19\text{–}0.21 \qquad (100 \lesssim \Re \lesssim 1000).
\label{eq:strouhal}
\end{equation}

<figure markdown="span">
  ![SHEL 2D Barotropic Sustained Von Karman Vortex Street isolated 2D map](../assets/figures/von-karman-2d-map.png)
  <figcaption markdown="span"><strong>Fig. 4.2:</strong> Isolated 2D map from SHEL <code>v6.3.0</code>'s <strong>Sustained Von Kármán Vortex Street</strong> in Mode 2 (<code>2d_barotropic</code>, $256\times 96$, $\Re \approx 300$). Alternating opposite-sign vortices shed cleanly from the coastal island using true no-slip tangential wall shear ($H_{u,\mathrm{wet}} > 0$), 13-point biharmonic hyperviscosity ($-\nu_4 H\nabla_h^4\uvec$), active geostrophic inflow/outflow Flather OBCs with cosine sponges, and crisp 5th-order <code>MP5</code> passive dye advection.</figcaption>
</figure>

!!! tip "Reproducing Crisp Vortex Shedding (4 Essential Ingredients)"
    1. **True No-Slip Wall Shear (`noslipWallStress = true`):** Generates the separating boundary-layer vorticity sheets on the island flanks without reading $d = -99\;\mathrm{m}$ land sentinels.
    2. **Biharmonic Hyperviscosity ($\nu_4 = \frac{1}{4}\nu\Delta x\Delta y$):** Preserves wake vortices $16\times$ better at $8\Delta x$ than Laplacian viscosity.
    3. **Active Geostrophic Inflow (`inflow_geostrophic`):** Sustains $U_0$ continuously at the West/East open boundaries while radiating pressure perturbations cleanly.
    4. **Half-Cell Symmetry Offset ($y_0 + 0.5\Delta y$):** Breaks IEEE-754 float64 symmetry on non-rotating ($f_0 = 0$) runs so the physical Hopf instability triggers promptly.

---

## 4.2.2 Three-Engine Machine-Precision Calibration (`IC-B`, `IC-G`, `C-SU`, `T-FT`)

Every release of SHEL verifies bit-for-bit algorithmic parity between the original 2010 **MATLAB/Octave** reference, the **Python** port, and the **Rust/WASM** engine on four canonical 2D barotropic test cases (whose complete legacy validation figures are preserved in the **[Legacy Edition](../../legacy/part2-validation/)**):

| Benchmark ID | Physics Tested | Max L∞ Parity (Rust vs. Octave) |
| :--- | :--- | :--- |
| **`IC-B`** | Closed-basin Gaussian bump, inviscid gravity wave reflection & energy/volume conservation | $\le 8.7 \times 10^{-15}$ |
| **`IC-G`** | Rotating $f$-plane Gaussian bump, geostrophic adjustment & potential vorticity conservation | $\le 6.2 \times 10^{-15}$ |
| **`C-SU`** | Wind-driven setup & log-law quadratic bottom stress equilibrium | $\le 4.9 \times 10^{-15}$ |
| **`T-FT`** | 4-sided Flather radiative OBCs & passive scalar advection–diffusion | $\le 7.4 \times 10^{-15}$ |

---

## 4.2.3 Shock-Capturing Dam Break (`fv_hll` + Audusse) & $\beta$-Plane Gyres

### Supercritical Dam Break & Wetting/Drying

Switching Mode 2 to `fv_hll` (Godunov Finite Volume with Audusse hydrostatic reconstruction, [Section 2.4.2](../ch02-numerics/time-and-fv.md#242-shock-capturing-godunov-finite-volume-fv_hll-fv_rusanov)) resolves discontinuous hydraulic jumps and wet/dry inundation fronts while maintaining **exact Lake-at-Rest preservation ($\le 10^{-15}\;\mathrm{m}$)** over steep submerged seamounts and dry islands.

<figure markdown="span">
  ![SHEL 2D Partial Dam Break Godunov HLL depth map and centerline Froude profile](../assets/figures/dambreak-fv-2d-map.png)
  <figcaption markdown="span"><strong>Fig. 4.3:</strong> <strong>2D Partial Dam Break</strong> solved with SHEL's Godunov Finite-Volume <code>fv_hll</code> Riemann solver ($H_L = 10\;\mathrm{m}$, $H_R = 1.5\;\mathrm{m}$, $46\;\mathrm{m}$ breach at $x = 90\;\mathrm{m}$, $t = 7.4\;\mathrm{s}$). <strong>(a)</strong> Isolated 2D water-depth map $H(x,y)$ with velocity quivers showing the circular shock bore advancing downstream and depression wave propagating upstream. <strong>(b)</strong> Centerline depth $H(x, y_c)$ and supercritical Froude transition ($\Fr > 1$ across the breach).</figcaption>
</figure>

### Stommel (1948) & Munk (1950) Western Boundary Intensification

Driving a closed mid-latitude $\beta$-plane basin ($f = f_0 + \beta y$) with zonal trade/westerly wind stress $\tau_x^w(y) = -\tau_0 \cos(\pi y / L_y)$ produces interior **Sverdrup balance** closed by an intense western boundary current (Gulf Stream / Kuroshio analog) of analytical width:

\begin{align}
\beta V_{\mathrm{int}} &= \frac{1}{\rho_0}\left(\pd{\tau_y^w}{x} - \pd{\tau_x^w}{y}\right) && \text{(Sverdrup interior)}, \label{eq:sverdrup} \\[4pt]
\delta_S &= \frac{r}{\beta} \quad (\text{Stommel}), \qquad
\delta_M = \left(\frac{\nu}{\beta}\right)^{1/3} \quad (\text{Munk}). \label{eq:wbc-width}
\end{align}

<figure markdown="span">
  ![Stommel 1948 and Munk 1950 beta-plane wind-driven gyre 2D streamfunction maps](../assets/figures/stommel-munk-gyre-2d-map.png)
  <figcaption markdown="span"><strong>Fig. 4.4:</strong> Isolated 2D $\beta$-plane wind-driven subtropical gyre maps ($4000\times 3000\;\mathrm{km}$ basin, shared Sv colorbar). <strong>(a)</strong> <strong>Stommel (1948)</strong> bottom-friction gyre showing monotonic westward intensification of thickness $\delta_S = r/\beta$. <strong>(b)</strong> <strong>Munk (1950)</strong> lateral-viscosity gyre showing a sharper no-slip western boundary current of thickness $\delta_M = (\nu/\beta)^{1/3}$ accompanied by its signature eastward recirculation overshoot.</figcaption>
</figure>

Use SHEL's live **6-Term Momentum RHS Force-Balance** diagnostics panel in the Live Lab to verify that $-\beta v$ balances bottom friction (Stommel) or lateral viscosity (Munk) inside the western boundary layer while pressure gradient balances Coriolis in the interior!
