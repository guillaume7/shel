# 3.2 Benchmark Experiments: OWS Papa Annual Cycle & 3D Ekman Spiral

**Ocean Weather Station (OWS) Papa** ($50^\circ\mathrm{N}, 145^\circ\mathrm{W}$ in the subarctic Northeast Pacific) is the canonical 1D vertical-mixing benchmark of **GOTM** (Burchard et al., 1999) and **MOHID**, characterized by weak horizontal advection, a deep winter mixed layer ($\sim 110\;\mathrm{m}$), spring restratification into a sharp summer thermocline ($\sim 35\text{–}40\;\mathrm{m}$), and vigorous autumn storm erosion.

---

## 3.2.1 Side-by-Side 1-Year $z$–$t$ Temperature Hovmöller Validation (SHEL vs. Official GOTM OWS Papa 1961–1962)

Driven by the **exact official GOTM `ows_papa` 1961–1962 forcing files** (`gotm-model/cases/ows_papa`: 3-hourly `heatflux.dat`, `swr.dat`, `momentumflux.dat`, and initial `tprof.dat`/`sprof.dat` on `1961-03-25`) executed directly through SHEL's compiled **Rust `ShelEngine`** ($H = 150\;\mathrm{m}$, $N_z = 150$ uniform layers, $\Delta z = 1.0\;\mathrm{m}$), SHEL's `1d_column` solver reproduces the observed 365-day seasonal thermocline evolution with a full-field RMSE of **$0.96^\circ\mathrm{C}$** (SST RMSE $1.52^\circ\mathrm{C}$, bias $+0.19^\circ\mathrm{C}$):

<figure markdown="span">
  ![SHEL 1D OWS Papa 1961-1962 side-by-side comparison with official GOTM observations](../assets/figures/ows-papa-annual-zt.png)
  <figcaption markdown="span"><strong>Fig. 3.2:</strong> Side-by-side <strong>365-day Depth–Time ($z$–$t$) Hovmöller Validation</strong> at Ocean Weather Station Papa ($50^\circ\mathrm{N}, 145^\circ\mathrm{W}$, <code>1961-03-25</code> to <code>1962-03-25</code>, $H = 150\;\mathrm{m}$, $N_z = 150$) plotted on the <strong>identical shared temperature scale ($4\text{–}15^\circ\mathrm{C}$)</strong>. <strong>(a)</strong> Genuine compiled <strong>Rust <code>ShelEngine</code></strong> output (<code>export_docs_figures.rs</code>: Patankar GOTM $k$–$\varepsilon$ + Jerlov Type I + SPD Thomas TDMA) driven by the exact official GOTM forcing files (<code>heatflux.dat</code>, <code>swr.dat</code>, <code>momentumflux.dat</code>). <strong>(b)</strong> Official GOTM OWS Papa 1961–1962 field observations (<code>tprof.dat</code>). Both panels show the $\Delta T = 0.2^\circ\mathrm{C}$ Mixed-Layer Depth (white dashed curve).</figcaption>
</figure>

!!! tip "Live `z–t Map` Feature in the SHEL Web Lab UI"
    In **SHEL `v6.3.0`**, the Live Laboratory (`Map2DViewport` $\to$ **`z–t Map`** toolbar button, auto-opened for every `1d_column` preset) records the center-column vertical profile at every simulation step and renders an interactive live **$z$–$t$ Hovmöller Diagram** (`VerticalHovmollerPanel.tsx`) with selectable scalar ($T, S, \rho', \lvert \uvec \rvert$), live $\Delta T = 0.2^\circ\mathrm{C}$ Mixed-Layer Depth overlay, and one-click PNG export!

---

## 3.2.2 3D Ekman Spiral Verification on a $3 \times 3 \times N_z$ Water Column

For constant vertical eddy viscosity $\nu_v = 0.025\;\mathrm{m^2\,s^{-1}}$ and steady northward wind stress $\tau_y^w = 0.20\;\mathrm{Pa}$ at $50^\circ\mathrm{N}$ ($f_0 = 1.117\times 10^{-4}\;\mathrm{s^{-1}}$, Ekman depth $\delta_E = \sqrt{2\nu_v / f_0} = 21.2\;\mathrm{m}$), SHEL's rotating implicit Thomas TDMA solver reproduces the classical **Ekman (1905) 3D spiral**:

<figure markdown="span">
  ![SHEL 3D Ekman spiral on a 3x3xNz rotating water column and hodograph verification](../assets/figures/ekman-3d-spiral.png)
  <figcaption markdown="span"><strong>Fig. 3.3:</strong> <strong>(a)</strong> 3D Ekman spiral rendered inside a $3\times 3\times N_z$ rotating water column at $50^\circ\mathrm{N}$ under steady northward wind stress $\boldsymbol{\tau}^w$, illustrating clockwise veering and exponential decay $e^{z/\delta_E}$ with depth, plus the seabed hodograph projection. <strong>(b)</strong> Hodograph verification comparing SHEL's implicit TDMA solution against the analytical Ekman (1905) spiral, confirming the $45^\circ$ surface deflection to the right of the wind and the $90^\circ$-right depth-integrated net Ekman transport $M_E = \tau_y^w / (\rho_0 f_0)$.</figcaption>
</figure>

---

## 3.2.3 Reproducible Setup Contract (`papa-1d-vertical-mixing`)

| Parameter | Value | Physical Role |
| :--- | :--- | :--- |
| **Mode & Preset** | `1d_column` · `papa-1d-vertical-mixing` | Horizontally homogeneous 1D water column |
| **Vertical Grid** | $N_z = 50$ $\sigma$-layers, depth $d = 200\text{–}250\;\mathrm{m}$ | Resolves mixed-layer base & pycnocline entrainment |
| **Latitude / Coriolis** | $\phi_0 = 50^\circ\mathrm{N}$ ($f_0 = 1.117\times 10^{-4}\;\mathrm{s^{-1}}$) | Inertial period $T_i = 2\pi / f_0 \approx 15.6\;\mathrm{h}$ |
| **Turbulence Closure** | `gotm_keps` (Patankar implicit) | Dynamic $k$–$\varepsilon$ + Galperin stability functions |
| **Vertical Diffusion** | Implicit Thomas TDMA (`f64`) | Unconditionally stable for all $\Delta z_k$ |
| **Equation of State** | `unesco_1983` / linear EOS | Captures thermal & haline stratification $N^2(z)$ |
| **Solar Penetration** | Jerlov Type I ($0.35\;\mathrm{m}$ & $23.0\;\mathrm{m}$ bands) | Penetrative shortwave heating across upper ocean |

### Physical & Numerical Verification Checklist

1. **Seasonal Cycle & MLD Dynamics:** Observe winter convective deepening ($\mathrm{MLD} \approx 110\;\mathrm{m}$), spring restratification, summer shallow thermocline ($\sim 35\text{–}40\;\mathrm{m}$), and autumn storm erosion in the live **`z–t Map`** panel.
2. **Ekman Spiral & Inertial Oscillations:** Verify clockwise inertial oscillations of period $T_i \approx 15.6\;\mathrm{h}$, $45^\circ$ steady surface veering, and $90^\circ$ net Ekman transport.
3. **Positivity & Exact Heat Budget:** Confirm $k(z) \ge 10^{-6}\;\mathrm{m^2\,s^{-2}}$, $\varepsilon(z) \ge 10^{-9}\;\mathrm{m^2\,s^{-3}}$, and machine-precision vertical heat conservation:

    \begin{equation}
    \frac{\mathrm{d}}{\mathrm{d}t}\int_{-d}^{0} \rho_0 c_p T(z, t)\dd z = Q_{\mathrm{net}} + I_0.
    \label{eq:1d-heat-budget}
    \end{equation}
