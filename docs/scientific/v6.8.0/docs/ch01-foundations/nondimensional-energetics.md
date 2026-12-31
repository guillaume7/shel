# 1.4 Nondimensional Numbers, Conservation & Energetics

## 1.4.1 Fundamental Nondimensional Parameters

Every SHEL experiment is classified quantitatively by its nondimensional dynamical numbers (computed automatically in the Experiment Setup Sheet contract `shel-experiment-contract/v1`):

| Symbol | Name | Definition | Physical Ratio & Regime |
| :--- | :--- | :--- | :--- |
| $\Ro$ | **Rossby number** | $\dfrac{U}{f L}$ | Inertia / Coriolis. $\Ro \ll 1$: geostrophic balance; $\Ro \sim 1$: mesoscale / submesoscale fronts. |
| $\Fr$ | **Froude number** | $\dfrac{U}{c} = \dfrac{U}{\sqrt{gH}}$ | Flow speed / gravity wave speed. $\Fr < 1$: subcritical; $\Fr > 1$: supercritical (hydraulic jumps). |
| $\Bu$ | **Burger number** | $\left(\dfrac{R_d}{L}\right)^2 = \dfrac{N^2 H^2}{f^2 L^2}$ | Stratification / rotation. $\Bu \sim 1$: baroclinic instability active (Phillips / Eady). |
| $\Ek$ | **Ekman number** | $\dfrac{\nu}{f L^2}$ (or $\dfrac{\nu_v}{f H^2}$) | Viscous friction / Coriolis. Controls Ekman boundary layer thickness $\delta_E = \sqrt{2\nu_v / f}$. |
| $\Re$ | **Reynolds number** | $\dfrac{U L}{\nu}$ | Inertia / viscous diffusion. $\Re \gtrsim 47$: Hopf bifurcation to Von Kármán vortex shedding. |
| $\mathrm{Pe}$, $\mathrm{Pe}_\Delta$ | **Péclet & grid Péclet** | $\dfrac{U L}{K_h}$, $\;\dfrac{\lvert u \rvert \Delta x}{K_h}$ | Advection / scalar diffusion. $\mathrm{Pe}_\Delta > 2$: centered differences (`CD2`) oscillate, motivating SHEL's `TVD-MC`, `U5/MP5`, and Beckers schemes. |
| $\Ri_g$ | **Gradient Richardson** | $\dfrac{N^2}{(\partial u/\partial z)^2 + (\partial v/\partial z)^2}$ | Buoyancy stabilization / vertical shear. $\Ri_g < 1/4$: Miles–Howard Kelvin–Helmholtz instability! |
| $\CFL$ | **Courant number** | $\dfrac{(\lvert \uvec \rvert + c)\,\Delta t}{\Delta x}$ | Numerical wave speed / grid speed. Governs explicit time-stepping stability. |

---

## 1.4.2 Mechanical Energy Conservation (SWE)

Multiplying the shallow-water momentum equations ([Section 1.3.1](reduced-models.md#depth-integrated-momentum-equations)) by $u$ and $v$, respectively, and the continuity equation ([Section 1.3.1](reduced-models.md#depth-integrated-continuity-equation)) by $g\eta - \frac{1}{2}|\uvec|^2$, then summing, the Coriolis terms cancel identically ($-fHuv + fHvu = 0$) because the Coriolis operator is **skew-symmetric**:

\begin{equation}
\begin{aligned}
\pd{}{t}\!\left(\underbrace{\frac{1}{2}H(u^2 + v^2)}_{\mathcal{K}} + \underbrace{\frac{1}{2}g\eta^2}_{\mathcal{P}}\right)
&+ \divh\!\left[H\uvec\left(\frac{1}{2}|\uvec|^2 + g\eta\right)\right] \\
&= \frac{1}{\rho_0}\uvec\cdot(\boldsymbol{\tau}^w - \boldsymbol{\tau}^b) + \mathcal{D}_{\mathrm{visc}}.
\end{aligned}
\label{eq:energy-local}
\end{equation}

Integrating over a closed, unforced, inviscid basin ($\uvec\cdot\nhat = 0$ on $\partial\Omega$, $\boldsymbol{\tau}^w = \boldsymbol{\tau}^b = 0$, $\nu = \nu_4 = 0$), the flux divergence vanishes by Gauss's theorem, yielding exact **Total Mechanical Energy conservation**:

\begin{equation}
\frac{\mathrm{d}}{\mathrm{d}t}\iint_{\Omega} \left(\frac{1}{2}\rho_0 H |\uvec|^2 + \frac{1}{2}\rho_0 g \eta^2\right)\dd A = 0.
\label{eq:energy-global}
\end{equation}

!!! tip "Numerical Audit Criterion"
    Preserving the exact discrete skew-symmetry of the Coriolis and advection operators guarantees that neither Coriolis nor advection spuriously injects kinetic energy. SHEL's **Track 4** 4th-order Kronecker Coriolis operator (Chapter 2 & Chapter 6) is explicitly constructed to satisfy $\langle \uvec, \mathcal{C}_4 \uvec \rangle = 0$ to IEEE-754 machine precision ($\sim 10^{-16}$).

---

## 1.4.3 Potential Vorticity (PV) & Geostrophic Adjustment

Taking the vertical curl $\zeta = \partial v/\partial x - \partial u/\partial y$ of the inviscid shallow-water momentum equations and combining with continuity ([Section 1.3.1](reduced-models.md#depth-integrated-continuity-equation)) yields material conservation of **Shallow-Water Potential Vorticity** $q$:

\begin{equation}
\DD{q} = 0, \qquad q \equiv \frac{\zeta + f}{H}.
\label{eq:pv-swe}
\end{equation}

In 3D stratified flow, the generalization is **Ertel Potential Vorticity**, $Q = \rho_0^{-1}(2\boldsymbol{\Omega} + \nabla\times\uvec)\cdot\nabla b$, which is materially conserved ($\mathrm{D}Q/\mathrm{D}t = 0$) in adiabatic, frictionless motion.

In 2D inviscid shallow water, conservation of $q$ implies conservation of **Potential Enstrophy**:

\begin{equation}
Z = \frac{1}{2}\iint_{\Omega} H q^2 \dd A = \frac{1}{2}\iint_{\Omega} \frac{(\zeta + f)^2}{H}\dd A, \qquad \frac{\mathrm{d}Z}{\mathrm{d}t} = 0.
\label{eq:enstrophy}
\end{equation}

### Rossby Geostrophic Adjustment

When an initial sea-surface bump $\eta_0(x,y)$ is released from rest on a rotating $f$-plane, fast inertia-gravity waves radiate energy away, leaving a steady **geostrophically balanced** vortex where Coriolis balances the pressure gradient:

\begin{align}
-f v_g &= -g\pd{\eta_g}{x}, \qquad f u_g = -g\pd{\eta_g}{y}, \label{eq:geostrophic-balance} \\
\nabla_h^2 \eta_g - \frac{1}{R_d^2}\eta_g &= -\frac{1}{R_d^2}\eta_0, \qquad R_d \equiv \frac{\sqrt{gH_0}}{|f|}. \label{eq:rossby-adjustment}
\end{align}

The **Rossby radius of deformation** $R_d$ is the fundamental length scale separating rotation-dominated eddies ($L \gg R_d$) from gravity-wave-dominated flows ($L \ll R_d$).

---

## 1.4.4 Winters et al. (1995) RPE / APE Framework for 3D Diapycnal Mixing

In 3D baroclinic ocean models (Mode 4), total potential energy $E_p = \frac{g}{V}\int_V \rho z \dd V$ oscillates reversibly during internal wave sloshing, making it impossible to distinguish true irreversible mixing from adiabatic wave motion. Following **Winters et al. (1995)**, SHEL decomposes $E_p$ into **Background (Reference) Potential Energy ($\RPE$)** and **Available Potential Energy ($\APE$)**:

\begin{align}
E_p &= \RPE + \APE, \qquad \APE(t) = E_p(t) - \RPE(t) \ge 0, \label{eq:winters-split} \\
\RPE(t) &= \frac{g}{V}\int_V \rho(\xvec, t)\,z_*(\rho(\xvec, t))\dd V, \label{eq:winters-rpe}
\end{align}

where $z_*(\rho)$ is the unique minimum-energy height obtained by **adiabatically sorting** all fluid parcels in the domain from densest (at the bottom) to lightest (at the top) while strictly preserving parcel volumes!

<figure markdown="span">
  ![Winters et al. (1995) adiabatic sorting for RPE and APE](../assets/diagrams/winters-rpe-sorting.svg)
  <figcaption markdown="span"><strong>Fig. 1.3:</strong> Winters et al. (1995) potential energy decomposition. Adiabatically sorting the density field $\rho(\xvec,t)$ into flat horizontal isopycnals $z_*(\rho)$ isolates the minimum-energy reference state ($\RPE$). In an inviscid, adiabatic simulation, $\mathrm{d}(\RPE)/\mathrm{d}t = 0$ identically; any growth $\Delta\RPE > 0$ directly quantifies spurious numerical diapycnal mixing.</figcaption>
</figure>

In an adiabatic, inviscid 3D ocean benchmark (such as SHEL's Iberian Margin HPGE test or Lock-Exchange), the exact physical change in $\RPE$ is zero (or strictly due to explicit physical diffusivity $\Phi_d$). Therefore, the normalized drift $\Delta\RPE(t)$ serves as SHEL's primary quantitative discriminator across vertical coordinates ($\sigma$, lopped-$z$, hybrid $\sigma$-top), horizontal advection schemes, and single-precision (`f32`) vs. double-precision (`f64`) arithmetic (**Tracks 1, 3, and 4**).
