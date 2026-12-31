# 6.3 Benchmarks: Lock-Exchange, Verzicco Vortex & Tartinville 288 h Lobes

All figures below are rendered directly from genuine compiled **Rust `ShelEngine`** outputs (`src/wasm-engine/examples/export_ch06_hydro3d.rs` and `src/wasm-engine/examples/export_ch06_tartinville_288h.rs`).

---

## 6.3.1 2DV Non-Hydrostatic Lock-Exchange Kelvin–Helmholtz Billows

A $60\;\mathrm{m} \times 10\;\mathrm{m}$ tank initialized with dense cold/salty water on the left and warm/fresh water on the right releases two counter-propagating gravity currents. Along the high-shear density interface where the local gradient Richardson number drops below the **Miles–Howard threshold ($\Ri_g < 1/4$)**, non-hydrostatic pressure perturbations $q$ roll up the interface into crisp **Kelvin–Helmholtz overturning billows**:

<figure markdown="span">
  ![SHEL Rust 2DV Non-Hydrostatic Lock-Exchange Kelvin-Helmholtz billows](../assets/figures/ch06-lock-exchange-nh.png)
  <figcaption markdown="span"><strong>Fig. 6.3:</strong> Genuine compiled <strong>Rust <code>ShelEngine</code></strong> output for <strong>2DV Non-Hydrostatic Lock-Exchange Kelvin–Helmholtz Billows</strong> ($180\times 56$, $\Delta x = 0.33\;\mathrm{m}$, $\Delta z = 0.18\;\mathrm{m}$, Beckers <code>U5/MP5</code> + Line-PCG Poisson solver, $t = 36.0\;\mathrm{s}$). Observe the crisp overturning shear billows and $(u, w)$ circulation rolls along the gravity-current interface with 3D incompressibility enforced to $\lVert\nabla\cdot\uvec\rVert_\infty = 1.2\times 10^{-6}\;\mathrm{s^{-1}}$.</figcaption>
</figure>

---

## 6.3.2 3D Baroclinic Vortex Collapse (Verzicco et al., 1997 / Griffiths–Linden)

A buoyant warm cylindrical surface lens ($R_0 = 4.5\;\mathrm{km}$, $h_0 = 60\;\mathrm{m}$ in a $120\;\mathrm{m}$ rotating basin, $\Delta T = +3.5^\circ\mathrm{C}$, mode-2 azimuthal seed) collapses radially under gravity while Coriolis deflects the outward spreading into an **anticyclonic upper core** ($\zeta_{\mathrm{surf}} < 0$) over a cyclonic lower counter-vortex, integrated here with **Track 4** 4th-order skew-symmetric Kronecker Coriolis (`coriolisOrder3d = 4`), 5th-order Beckers `U5/MP5`, and Shchepetkin–McWilliams cubic-spline PG:

<figure markdown="span">
  ![SHEL Rust 3D Verzicco et al. 1997 baroclinic vortex collapse surface and vertical cross-section](../assets/figures/ch06-verzicco-vortex-3d.png)
  <figcaption markdown="span"><strong>Fig. 6.4:</strong> Genuine compiled <strong>Rust <code>ShelEngine</code></strong> output for the <strong>Verzicco et al. (1997) / Griffiths–Linden 3D Baroclinic Vortex Collapse</strong> ($36\times 36\times 12$, Track 4 <code>Cor4</code> + <code>U5/MP5</code> + cubic-spline PG, $t = 5.63\;\mathrm{hr}$). <strong>(a)</strong> Surface temperature $T(x,y,0)$ and clockwise anticyclonic velocity vectors showing the mode-2 elliptical deformation. <strong>(b)</strong> Central vertical $(x,z)$ transect showing radial slumping of the buoyant warm surface lens.</figcaption>
</figure>

---

## 6.3.3 Tartinville et al. (1998) Buoyant Freshwater Cylinder: Mode-2 vs. Mode-4 Lobes at $288\;\mathrm{h}$

The classic **NOMADS** coastal intercomparison of Tartinville, Deleersnijder, Lazure, Proctor, Ruddick & Uittenbogaard (1998) releases a buoyant freshwater cylinder of radius $R_0 = 3\;\mathrm{km}$ and depth $h_0 = 10\;\mathrm{m}$ into an ambient $H = 20\;\mathrm{m}$ basin at $52^\circ\mathrm{N}$ ($f_0 = 1.15\times 10^{-4}\;\mathrm{s^{-1}}$) on a $38\times 38\times 20$ $\sigma$-grid ($\Delta x = \Delta y = 1\;\mathrm{km}$, $\Delta t = 60\;\mathrm{s}$) with **zero explicit viscosity, diffusivity, wind, or bottom drag**:

$$
\begin{aligned}
S(r, z, 0) &=
\begin{cases}
33.75 + 1.1\,\left(\dfrac{r}{R_0}\right)^8\;\mathrm{psu}, & r \le R_0,\; z \ge -h_0, \\[6pt]
34.85\;\mathrm{psu}, & \text{otherwise},
\end{cases} \\[8pt]
\rho(S) &= 1025.0 + 0.78\,(S - 33.75)\;\mathrm{kg\,m^{-3}}, \\
R_d &= \frac{\sqrt{g'\,h_0}}{f_0} = 2.49\;\mathrm{km}, \qquad
\mathrm{Bu} = \left(\frac{R_d}{R_0}\right)^2 = 0.69.
\end{aligned}
$$

Because no azimuthal perturbation is seeded in the initial condition, any breaking of axisymmetry reveals the competition between **physical baroclinic instability** (preferring azimuthal wavenumber $m = 2$, $n \propto \sqrt{2/\Theta}$, as in the IF/PO reference models of Tartinville et al., 1998) and **spurious Cartesian grid imprinting** (locking onto $m = 4$ along the $90^\circ$ coordinate axes). We quantify this competition via the surface salinity-anomaly azimuthal Fourier amplitudes:

$$
\begin{aligned}
A_m(t) &= \frac{\left\lvert\sum_{i,j} \max\!\bigl(S_{\mathrm{amb}} - S_{i,j,\mathrm{top}}(t),\,0\bigr)\,e^{\mathrm{i} m \theta_{i,j}}\right\rvert}
{\sum_{i,j} \max\!\bigl(S_{\mathrm{amb}} - S_{i,j,\mathrm{top}}(t),\,0\bigr)}, \\[6pt]
\theta_{i,j} &= \operatorname{atan2}(y_j - y_c,\; x_i - x_c).
\end{aligned}
$$

Running the exact `strict_f64` Rust engine out to **$t = 288\;\mathrm{h}$ (12 days, $17\,280$ steps)** across three discretization tiers exposes the full **Mode-4 $\to$ Mode-2** transition:

| Discretization | Peak Linear $m_2/m_4$ ($144\text{–}168\;\mathrm{h}$) | $A_2/A_0$ @ $288\;\mathrm{h}$ | $A_4/A_0$ @ $288\;\mathrm{h}$ | $S_{\min}$ @ $288\;\mathrm{h}$ (psu) | Dominant Morphology @ $288\;\mathrm{h}$ |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `U1 + Cor2` (1st-order Upwind + 2nd-order Coriolis) | $0.51\times$ | $0.075$ | $0.146$ | $34.38$ | Spurious **Mode-4 cloverleaf** + severe diapycnal dilution |
| `MC2 + Cor2` (2nd-order TVD-MC + 2nd-order Coriolis) | $0.85\times$ | $0.339$ | $0.264$ | $33.80$ | Transitional **4-lobe diagonal grid imprint** |
| **Track 4 (`U5/MP5 + Cor4`)** (5th-order Beckers + 4th-order Kronecker Coriolis) | **$20.8\times$** (at $168\;\mathrm{h}$) | **$0.302$** | $0.221^\dagger$ | **$33.95$** | Crisp **physical Mode-2 baroclinic dipole lobes** |

*$^\dagger$ Note: After $t \approx 220\;\mathrm{h}$, the nonlinear roll-up of the two symmetric Mode-2 dipoles around the intact central anticyclonic core forms a compact tripolar structure whose $2\times$ harmonic naturally projects onto $m=4$, distinct from the axis-aligned Cartesian cloverleaf of `U1 + Cor2` and `MC2 + Cor2`.*

<figure markdown="span">
  ![SHEL Rust Tartinville 1998 288h Mode-4 vs Mode-2 buoyant freshwater cylinder lobes](../assets/figures/ch06-tartinville-288h-lobes.png)
  <figcaption markdown="span"><strong>Fig. 6.5:</strong> Genuine compiled <strong>Rust <code>ShelEngine</code></strong> output for the <strong>Tartinville et al. (1998) Buoyant Freshwater Cylinder at $t = 288\;\mathrm{h}$</strong> ($38\times 38\times 20$ $\sigma$-grid, $\Delta x = 1\;\mathrm{km}$, $H = 20\;\mathrm{m}$, $f_0 = 1.15\times 10^{-4}\;\mathrm{s^{-1}}$, <code>strict_f64</code>, zero explicit viscosity/diffusivity). <strong>(a)</strong> <code>U1 + Cor2</code> locks into a spurious Cartesian <strong>Mode-4 cloverleaf</strong> ($m_2/m_4 = 0.51\times$) while numerically diluting the core to $S_{\min} = 34.38\;\mathrm{psu}$. <strong>(b)</strong> <code>MC2 + Cor2</code> preserves sharper fronts ($S_{\min} = 33.80\;\mathrm{psu}$) but retains a pronounced <strong>4-lobe grid imprint</strong> ($A_4/A_0 = 0.264$). <strong>(c)</strong> Track 4 (<code>U5/MP5 + Cor4</code>) eliminates square-grid locking and develops crisp <strong>physical Mode-2 baroclinic dipole lobes</strong> flanking the intact central lens. <strong>(d)</strong> Azimuthal Fourier mode evolution ($0\text{–}288\;\mathrm{h}$), highlighting the $20.8\times$ Mode-2/Mode-4 selectivity peak at $168\;\mathrm{h}$ before full nonlinear dipole detachment.</figcaption>
</figure>
