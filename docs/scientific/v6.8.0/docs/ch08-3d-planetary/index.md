# Chapter 8 — Mode 6: 3D Planetary GCM & Global OGCM (`3d_planetary`)

Mode 6 extends SHEL's equiangular gnomonic cubed-sphere (`src/wasm-engine/src/planetary/baroclinic3d.rs`) into full **3D global baroclinic primitive equations** ($6 \times N_c \times N_c \times N_z$) in strict `f64`, supporting two dual global planetary regimes inside a unified solver:

1. **3D Atmospheric Hydrostatic $\sigma$-Coordinate GCM (`atmosphere_sigma`):** Dry Held–Suarez (1994) general circulation, moist Clausius–Clapeyron ITCZ precipitation, interactive sea-ice–albedo Snowball Earth hysteresis, and Showman & Polvani (2011) tidally locked exoplanet superrotation.
2. **3D Global Baroclinic Ocean OGCM (`ocean_boussinesq`):** Real Earth ETOPO1 bathymetry and impermeable continents (`earth.rs`), nonlinear equation of state, surface wind stress + Haney thermal restoring, convective overturning, and a **matrix-free semi-implicit barotropic Helmholtz PCG solver** that eliminates the external gravity-wave CFL barrier.

---

## 8.1 3D Atmospheric $\sigma$-Coordinate Primitive Equations

In terrain-following pressure coordinates $\sigma = p / p_s \in (0, 1)$, the atmosphere is discretized into $N_z$ layers of thickness $\Delta\sigma_k$ ($\sum_{k=0}^{N_z-1} \Delta\sigma_k = 1$). The prognostic state consists of surface pressure $p_s(\xi,\eta,t)$, layer covariant horizontal winds $(u_{1,k}, u_{2,k})$, and potential temperature $\theta_k = T_k / \Pi_k$ with Exner function $\Pi_k = (\sigma_k p_s / p_0)^\kappa$ ($\kappa = R_d / c_p = 2/7$):

$$
\begin{aligned}
\frac{\partial p_s}{\partial t}
&= -\sum_{k=0}^{N_z-1} \nabla_S\cdot\!\bigl(p_s\,\mathbf{u}_k\bigr)\,\Delta\sigma_k, \\[6pt]
\dot{\sigma}_{k+1/2}
&= -\frac{1}{p_s}\!\left[
\sigma_{k+1/2}\,\frac{\partial p_s}{\partial t}
+ \sum_{m=0}^{k} \nabla_S\cdot\!\bigl(p_s\,\mathbf{u}_m\bigr)\,\Delta\sigma_m
\right], \\[6pt]
\frac{\partial \Phi}{\partial \ln\sigma} &= -R_d\,T, \\[6pt]
\frac{\partial u_{1,k}}{\partial t}
&= +\sqrt{g}\,u^2_k\,(f + \zeta_k)
- \frac{\partial (\Phi_k + K_k)}{\partial \xi}
- R_d\,T_k\,\frac{\partial \ln p_s}{\partial \xi}
- \dot{\sigma}\,\frac{\partial u_1}{\partial \sigma}
- k_v(\sigma)\,u_{1,k}
- \nu_4\,\Delta^4 u_{1,k}, \\[6pt]
\frac{\partial \theta_k}{\partial t}
&= -\mathbf{u}_k\cdot\nabla_S \theta_k
- \dot{\sigma}\,\frac{\partial \theta}{\partial \sigma}
- k_T(\phi, \sigma)\,\bigl(\theta_k - \theta_{\mathrm{eq}}(\phi, \sigma)\bigr)
+ Q_{\mathrm{latent}} + Q_{\mathrm{conv}}.
\end{aligned}
$$

### Held & Suarez (1994) Forcing & Climate Feedbacks

- **Rayleigh boundary-layer drag ($\sigma > \sigma_b = 0.7$):** $k_v(\sigma) = k_f\,\max\!\bigl(0,\,(\sigma - \sigma_b)/(1 - \sigma_b)\bigr)$ with $k_f = 1\;\mathrm{day}^{-1}$.
- **Newtonian radiative relaxation:** Relaxes $T$ toward the analytical Held–Suarez equilibrium profile $T_{\mathrm{eq}}(\phi,\sigma) = \max\!\bigl(200\;\mathrm{K},\; [315 - \Delta T_y\sin^2\phi - \Delta\theta_z\ln(p/p_0)\cos^2\phi]\,(p/p_0)^\kappa\bigr)$ on a 40-day free-troposphere / 4-day tropical-PBL timescale, with dry convective adjustment removing any super-adiabatic lapse rate ($\partial\theta/\partial\sigma > 0$).
- **Moist ITCZ & Snowball Earth Extensions:** Enabling `enableMoisture` couples specific humidity $q_v$ with Clausius–Clapeyron saturation condensation and latent heating $Q_{\mathrm{latent}}$; enabling `enableSeaIce` couples surface albedo $\alpha(T)$ and solar multiplier $S/S_0$ to reproduce the classic **Budyko–Sellers Snowball Earth bifurcation and hysteresis loop** ($S/S_0 = 1.0 \to 0.80 \to 1.0$).

---

## 8.2 3D Global Ocean OGCM & Semi-Implicit Barotropic Helmholtz PCG

For the global ocean (`ocean_boussinesq`), the 3D hydrostatic Boussinesq primitive equations are integrated on $N_z$ depth layers over SHEL's embedded global ETOPO1 ocean bathymetry ($H_{\mathrm{oc}}(\lambda,\phi) > 0$ on wet cells, impermeable mask $= 0$ on continents). This formulation stands directly in the lineage of modern Ocean General Circulation Models inaugurated by **Bryan & Cox (1967)** and **Bryan (1969)** — and subsequently generalized by **Semtner (1974)** and **Cox (1984)** — which originally eliminated fast external gravity waves via a rigid-lid streamfunction approximation. Modern OGCMs replaced the rigid lid with prognostic free-surface formulations (**Killworth et al., 1991**) and implicit free-surface elliptic solvers (**Dukowicz & Smith, 1994**; **Griffies, 2004**), avoiding island-integral constraints around Antarctica and Australia while conserving ocean volume directly.

Because external barotropic gravity waves travel at $c_0 = \sqrt{g H_{\mathrm{oc}}} \approx 200\;\mathrm{m\,s^{-1}}$, an explicit integrator on a `C24` cubed-sphere ($\Delta x \approx 417\;\mathrm{km}$) would be restricted to $\Delta t \lesssim 350\;\mathrm{s}$. Following the implicit free-surface strategy of **Dukowicz & Smith (1994)** adapted to the 6-panel cubed-sphere, SHEL splits the barotropic free-surface mode semi-implicitly to achieve $4\text{–}6\times$ larger time steps ($\Delta t = 1200\text{–}1800\;\mathrm{s}$, barotropic $\mathrm{CFL} > 1.2$) with exact global mass conservation:

$$
\begin{aligned}
\mathbf{u}_k^* &= \mathbf{u}_k^n + \Delta t\,\mathcal{R}_{\mathrm{bc}}\!\bigl(\mathbf{u}^n, T^n, S^n, \boldsymbol{\tau}_{\mathrm{wind}}\bigr), \\[6pt]
\Bigl[I - \theta^2\,g\,\Delta t^2\,\nabla_S\cdot\!\bigl(H_{\mathrm{oc}}\,\nabla_S\bigr)\Bigr]\,\delta\eta
&= -\Delta t\,\nabla_S\cdot\!\Bigl(\sum_{k=0}^{N_z-1} \Delta z_k\,\mathbf{u}_k^*\Bigr)
+ \theta\,g\,\Delta t^2\,\nabla_S\cdot\!\bigl(H_{\mathrm{oc}}\,\nabla_S \eta^n\bigr), \\[6pt]
\eta^{n+1} &= \eta^n + \delta\eta, \qquad
\mathbf{u}_k^{n+1} = \mathbf{u}_k^* - \theta\,g\,\Delta t\,\nabla_S\,\delta\eta,
\end{aligned}
$$

where $\theta \in [0.5, 1.0]$ is the implicitness weight and the global cubed-sphere Helmholtz operator is solved **matrix-free via Preconditioned Conjugate Gradient (PCG)** across all 6 cube panels with exact 12-edge flux symmetrization and zero normal gradient across ETOPO1 coastlines.

<figure markdown="span">
  ![Mode 6 3D Planetary Dual GCM and Semi-Implicit OGCM Architecture](../assets/stencils/stencil-3d-planetary-helmholtz.svg)
  <figcaption markdown="span"><strong>Fig. 8.1:</strong> Master architecture of SHEL Mode 6 (<code>3d_planetary</code>). <strong>(A)</strong> 3D Atmospheric $\sigma$-coordinate column with upward hydrostatic geopotential integration, PBL Rayleigh drag ($\sigma > 0.7$), and optional moist ITCZ / sea-ice albedo feedbacks. <strong>(B)</strong> 3D Global Ocean OGCM fractional-step pipeline with matrix-free SPD barotropic Helmholtz PCG across all 6 cubed-sphere panels and ETOPO1 coastlines.</figcaption>
</figure>
