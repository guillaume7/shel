# 1.2 From Rotating Navier–Stokes to the Primitive Equations

## 1.2.1 Conservation Laws in an Inertial Frame

Consider a continuum fluid parcel of density $\rho(\xvec, t)$, velocity $\uvec_{\mathrm{in}}(\xvec, t)$, and pressure $p(\xvec, t)$ moving in an inertial reference frame under a gravitational potential $\Phi_g$. Conservation of mass and linear momentum require:

\begin{equation}
\pd{\rho}{t} + \nabla \cdot (\rho \uvec_{\mathrm{in}}) = 0,
\label{eq:mass-inertial}
\end{equation}

\begin{equation}
\frac{\mathrm{D}_{\mathrm{in}} \uvec_{\mathrm{in}}}{\mathrm{D}t} = -\frac{1}{\rho}\nabla p - \nabla \Phi_g + \mathbf{F}_{\mathrm{visc}},
\label{eq:mom-inertial}
\end{equation}

where $\frac{\mathrm{D}}{\mathrm{D}t} \equiv \pd{}{t} + \uvec \cdot \nabla$ is the material derivative following a fluid parcel, and $\mathbf{F}_{\mathrm{visc}} = \frac{1}{\rho}\nabla \cdot \boldsymbol{\tau}$ denotes the divergence of the viscous/turbulent stress tensor.

---

## 1.2.2 Transformation to a Rotating Frame

Oceanic and atmospheric motions are observed on a planet rotating at constant angular velocity $\boldsymbol{\Omega}$ ($\Omega = 7.2921 \times 10^{-5}\;\mathrm{rad\,s^{-1}}$ for Earth).

!!! abstract "Derivation: Rotating-Frame Acceleration"
    For any vector $\mathbf{A}(t)$, its time rate of change in the inertial frame relates to its rate of change in the rotating frame by the kinematic operator identity:

    $$
    \left(\frac{\mathrm{d}\mathbf{A}}{\mathrm{d}t}\right)_{\mathrm{in}} = \left(\frac{\mathrm{d}\mathbf{A}}{\mathrm{d}t}\right)_{\mathrm{rot}} + \boldsymbol{\Omega} \times \mathbf{A}.
    $$

    Applying this identity first to the position vector $\mathbf{r}$ gives the inertial velocity $\uvec_{\mathrm{in}} = \uvec + \boldsymbol{\Omega} \times \mathbf{r}$, where $\uvec \equiv (\mathrm{d}\mathbf{r}/\mathrm{d}t)_{\mathrm{rot}}$ is the fluid velocity relative to the rotating Earth. Applying the operator a second time to $\uvec_{\mathrm{in}}$ yields:

    $$
    \begin{aligned}
    \left(\frac{\mathrm{d}\uvec_{\mathrm{in}}}{\mathrm{d}t}\right)_{\mathrm{in}}
    &= \left(\frac{\mathrm{d}}{\mathrm{d}t} + \boldsymbol{\Omega} \times \right)(\uvec + \boldsymbol{\Omega} \times \mathbf{r}) \\
    &= \DD{\uvec} + \underbrace{2\boldsymbol{\Omega} \times \uvec}_{\text{Coriolis}}
       + \underbrace{\boldsymbol{\Omega} \times (\boldsymbol{\Omega} \times \mathbf{r})}_{\text{Centrifugal}}.
    \end{aligned}
    $$

Since $\boldsymbol{\Omega} \times (\boldsymbol{\Omega} \times \mathbf{r}) = -\nabla\!\left(\frac{1}{2}|\boldsymbol{\Omega} \times \mathbf{r}|^2\right)$ is strictly conservative, it combines with Newtonian gravity $\Phi_g$ into the **effective geopotential** $\Phi = \Phi_g - \frac{1}{2}|\boldsymbol{\Omega} \times \mathbf{r}|^2$, whose equipotential surfaces define the local horizontal and local effective gravity $\mathbf{g} = -\nabla \Phi = -g\khat$ ($g \approx 9.81\;\mathrm{m\,s^{-2}}$). Substituting into $\eqref{eq:mom-inertial}$ gives the rotating-frame momentum equation:

\begin{equation}
\DD{\uvec} + 2\boldsymbol{\Omega} \times \uvec = -\frac{1}{\rho}\nabla p - g\khat + \mathbf{F}_{\mathrm{visc}}.
\label{eq:mom-rotating}
\end{equation}

<figure markdown="span">
  ![Rotating sphere tangent plane and hydrostatic fluid column](../assets/diagrams/rotating-frame-scales.svg)
  <figcaption markdown="span"><strong>Fig. 1.2:</strong> (a) Rotating sphere geometry at latitude $\phi$, decomposing $2\boldsymbol{\Omega}$ into vertical ($f = 2\Omega\sin\phi$) and meridional ($\tilde{f} = 2\Omega\cos\phi$) components on a local tangent plane. (b) Vertical ocean column of total depth $H = d + \eta$ and horizontal length scale $L$, illustrating the aspect ratio $\delta = H/L$ governing the hydrostatic approximation.</figcaption>
</figure>

---

## 1.2.3 Thin-Shell & Traditional Approximations

In local Cartesian tangent-plane coordinates $(x, y, z)$ pointing East, North, and radially Upward at latitude $\phi$, the rotation vector is $\boldsymbol{\Omega} = (0, \Omega\cos\phi, \Omega\sin\phi)$, so:

\begin{equation}
\begin{aligned}
2\boldsymbol{\Omega} \times \uvec &= \bigl(\tilde{f} w - f v,\; f u,\; -\tilde{f} u\bigr), \\
f &\equiv 2\Omega\sin\phi, \qquad \tilde{f} \equiv 2\Omega\cos\phi.
\end{aligned}
\label{eq:coriolis-full}
\end{equation}

For large-scale ocean and atmosphere flows, the fluid depth $H \sim 10^3\text{–}10^4\;\mathrm{m}$ is tiny compared to the planetary radius $a \approx 6.371 \times 10^6\;\mathrm{m}$ ($H/a \sim 10^{-3} \ll 1$), and the horizontal aspect ratio $\delta = H/L \ll 1$ implies $W \sim \delta U \ll U$. Consequently:

1. **Thin-shell approximation:** Replace radial distance $r = a + z$ with constant planetary radius $a$ in spherical metric terms.
2. **Traditional approximation:** Drop the $\tilde{f} w$ term in horizontal momentum (since $|\tilde{f}w| / |fv| \sim \delta \ll 1$) and $-\tilde{f} u$ in vertical momentum (tiny compared to $g$), preserving angular momentum conservation in the thin-shell limit.
3. **$f$-plane and $\beta$-plane expansions:** For regional domains centered at reference latitude $\phi_0$, expanding $f(\phi)$ in Taylor series around $y = a(\phi - \phi_0) = 0$ yields:

    \begin{equation}
    \begin{aligned}
    f(y) &= f_0 + \beta y, \\
    f_0 &= 2\Omega\sin\phi_0, \qquad \beta = \frac{2\Omega\cos\phi_0}{a}.
    \end{aligned}
    \label{eq:beta-plane}
    \end{equation}

    *(For global domains in Modes 5 and 6, SHEL uses the exact spherical Coriolis parameter $f(\phi) = 2\Omega\sin\phi$ on the cubed-sphere without tangent-plane approximation.)*

---

## 1.2.4 The Boussinesq Approximation (Oceanic Modes 1–4 & 6 OGCM)

In seawater, density variations across the entire global ocean satisfy $|\rho'|/\rho_0 \lesssim 3 \times 10^{-2}$ around the reference density $\rho_0 \approx 1025\text{–}1033\;\mathrm{kg\,m^{-3}}$. Decomposing density and pressure into a hydrostatic background plus perturbation:

\begin{equation}
\begin{aligned}
\rho(\xvec, t) &= \rho_0 + \rho'(\xvec, t), \\
p(\xvec, t) &= p_0(z) + p'(\xvec, t), \qquad \frac{\mathrm{d}p_0}{\mathrm{d}z} = -\rho_0 g,
\end{aligned}
\label{eq:boussinesq-decomp}
\end{equation}

and retaining $\rho'$ **only** where it multiplies gravity $g$ (producing the buoyancy acceleration $b \equiv -g\rho'/\rho_0$), while setting $\rho \to \rho_0$ in inertia and mass conservation, yields the **3D Rotating Boussinesq Equations**:

\begin{align}
\nabla \cdot \uvec &= \pd{u}{x} + \pd{v}{y} + \pd{w}{z} = 0, \label{eq:bouss-cont} \\
\DD{u} - f v &= -\frac{1}{\rho_0}\pd{p'}{x} + F_u, \label{eq:bouss-u} \\
\DD{v} + f u &= -\frac{1}{\rho_0}\pd{p'}{y} + F_v, \label{eq:bouss-v} \\
\DD{w} &= -\frac{1}{\rho_0}\pd{p'}{z} - \frac{g\rho'}{\rho_0} + F_w. \label{eq:bouss-w}
\end{align}

!!! tip "Physical Consequence: Acoustic Filtering"
    Setting $\nabla \cdot \uvec = 0$ eliminates fast acoustic waves ($c_s \approx 1500\;\mathrm{m\,s^{-1}}$), raising the explicit CFL time-step limit by an order of magnitude while retaining surface gravity waves, internal gravity waves, and Rossby waves with sub-percent accuracy.

---

## 1.2.5 Scale Analysis: Hydrostatic vs. Non-Hydrostatic Regimes

Let $U, W, L, H, T = L/U$ denote characteristic horizontal velocity, vertical velocity, horizontal length, vertical depth, and advective time scales. From continuity $\eqref{eq:bouss-cont}$, $W \sim (H/L)U = \delta U$. Comparing the vertical inertial acceleration to the buoyancy/pressure-gradient scale in $\eqref{eq:bouss-w}$:

\begin{equation}
\frac{|\mathrm{D}w/\mathrm{D}t|}{|\rho_0^{-1}\partial p'/\partial z|}
\sim \frac{U W / L}{\Delta p' / (\rho_0 H)}
\sim \frac{\delta U^2 / L}{U^2 / H}
= \delta^2 = \left(\frac{H}{L}\right)^2.
\label{eq:hydrostatic-scaling}
\end{equation}

- **Hydrostatic regime ($\delta^2 \ll 1$, e.g., mesoscale eddies, coastal shelves, global OGCMs):** Vertical acceleration is negligible to $\mathcal{O}(\delta^2)$, reducing $\eqref{eq:bouss-w}$ to the **hydrostatic balance**:

    \begin{equation}
    \begin{aligned}
    \pd{p'}{z} &= -\rho' g, \\
    p(x,y,z,t) &= p_{\mathrm{atm}}(x,y,t) + \rho_0 g(\eta - z) + g \int_z^{\eta} \rho'(x,y,z',t)\dd z'.
    \end{aligned}
    \label{eq:hydrostatic-pressure}
    \end{equation}

    Differentiating horizontally separates the pressure gradient into **barotropic** (depth-independent free-surface slope) and **baroclinic** (depth-integrated horizontal density gradient) components:

    \begin{equation}
    \begin{aligned}
    -\frac{1}{\rho_0}\gradh p &= \underbrace{-g\gradh\eta}_{\text{Barotropic PG}}
       \underbrace{-\frac{g}{\rho_0}\gradh \int_z^{\eta} \rho'\dd z'}_{\text{Baroclinic PG}} \\
    &\quad - \frac{1}{\rho_0}\gradh p_{\mathrm{atm}}.
    \end{aligned}
    \label{eq:pg-split}
    \end{equation}

- **Non-hydrostatic regime ($\delta \sim \mathcal{O}(1)$, e.g., Lock-Exchange Kelvin–Helmholtz billows, internal solitary waves, convective plumes):** Pressure is split as $p = p_{\mathrm{hyd}} + p_{\mathrm{nh}}$, where $p_{\mathrm{nh}}$ satisfies a 3D elliptic **Poisson equation** enforcing $\nabla \cdot \uvec = 0$ (solved in SHEL Mode 4 via a fractional-step Line-PCG solver; see Chapter 6).

---

## 1.2.6 Active Tracers & Equations of State

Oceanic density is closed by prognostic advection–diffusion equations for potential temperature $T$ and practical salinity $S$:

\begin{align}
\DD{T} &= \nabla_h \cdot (K_h \nabla_h T) + \pd{}{z}\!\left(K_v \pd{T}{z}\right) + Q_T, \label{eq:tracer-T} \\
\DD{S} &= \nabla_h \cdot (K_h \nabla_h S) + \pd{}{z}\!\left(K_v \pd{S}{z}\right) + Q_S, \label{eq:tracer-S}
\end{align}

coupled to either a **linear Boussinesq EOS** (for analytical benchmarks) or the nonlinear **UNESCO-1983 / TEOS-10** equation of state:

\begin{equation}
\rho(T, S) = \rho_0 \bigl[1 - \alpha_T (T - T_0) + \beta_S (S - S_0)\bigr] \qquad \text{(linear EOS)},
\label{eq:eos-linear}
\end{equation}

where $\alpha_T \approx 2.0 \times 10^{-4}\;\mathrm{K^{-1}}$ is the thermal expansion coefficient and $\beta_S \approx 7.6 \times 10^{-4}\;\mathrm{psu^{-1}}$ is the haline contraction coefficient. For atmospheric GCM runs in **Mode 6** (`3d_planetary`), SHEL solves the compressible hydrostatic primitive equations in terrain-following pressure coordinates $\sigma = p/p_s$ with ideal-gas closure $p = \rho R_d T$ and potential temperature $\theta = T(p_{\mathrm{ref}}/p)^\kappa$ ($\kappa = R_d/c_p$).
