# 1.3 Asymptotic Reductions: 2D SWE, 2.5D Isopycnal & 1D Column

Starting from the 3D hydrostatic Boussinesq primitive equations ([Section 1.2](primitive-equations.md#124-the-boussinesq-approximation-oceanic-modes-14-6-ogcm)), we now derive the exact governing equations for SHEL's three reduced-dimensional modes (`2d_barotropic`, `2.5d_isopycnal`, and `1d_column`).

---

## 1.3.1 Mode 2: 2D Barotropic Shallow-Water Equations (`2d_barotropic`)

Assume a homogeneous (barotropic) fluid with $\rho' = 0$ ($\rho = \rho_0$) and horizontal velocity independent of depth, $\uvec_h = (u(x,y,t), v(x,y,t))$. The fluid occupies the vertical interval $z \in [-d(x,y),\, \eta(x,y,t)]$ of total thickness $H(x,y,t) = d(x,y) + \eta(x,y,t)$.

### Exact Kinematic Boundary Conditions

A fluid parcel on the free surface $z = \eta$ or on the rigid seabed $z = -d$ must remain on that surface:

\begin{equation}
w\big|_{z=\eta} = \pd{\eta}{t} + \uvec_h \cdot \gradh \eta, \qquad
w\big|_{z=-d} = -\uvec_h \cdot \gradh d.
\label{eq:kinematic-bcs}
\end{equation}

### Depth-Integrated Continuity Equation

Integrating the 3D incompressibility condition $\partial u/\partial x + \partial v/\partial y + \partial w/\partial z = 0$ from $z = -d$ to $z = \eta$ and applying **Leibniz's integral rule**:

\begin{align}
0 &= \int_{-d}^{\eta} \left(\pd{u}{x} + \pd{v}{y}\right)\dd z + w(\eta) - w(-d) \nonumber \\
  &= \pd{}{x}\!\int_{-d}^{\eta} u\dd z + \pd{}{y}\!\int_{-d}^{\eta} v\dd z
     - \uvec_h(\eta)\cdot\gradh\eta - \uvec_h(-d)\cdot\gradh d \nonumber \\
  &\quad + \left(\pd{\eta}{t} + \uvec_h(\eta)\cdot\gradh\eta\right) + \uvec_h(-d)\cdot\gradh d.
\label{eq:leibniz-cont}
\end{align}

Every boundary advection term cancels identically! Since $\int_{-d}^{\eta} \uvec_h \dd z = H\uvec_h$, we obtain the **exact free-surface continuity equation**:

\begin{equation}
\pd{\eta}{t} + \pd{(Hu)}{x} + \pd{(Hv)}{y} = 0.
\label{eq:swe-cont}
\end{equation}

### Depth-Integrated Momentum Equations

Integrating the horizontal momentum equations ([Section 1.2.4](primitive-equations.md#124-the-boussinesq-approximation-oceanic-modes-14-6-ogcm)) from $-d$ to $\eta$, applying the dynamic vertical stress boundary conditions $\nu_v \partial \uvec_h/\partial z\big|_{\eta} = \boldsymbol{\tau}^w/\rho_0$ (surface wind stress) and $\nu_v \partial \uvec_h/\partial z\big|_{-d} = \boldsymbol{\tau}^b/\rho_0$ (bottom friction), and using $\eqref{eq:swe-cont}$ to cast the left-hand side in flux-conservative transport form yields SHEL's canonical **2D Barotropic Shallow-Water Equations**:

\begin{align}
\pd{(Hu)}{t} + \pd{(Hu^2)}{x} + \pd{(Huv)}{y} - fHv
&= -gH\pd{\eta}{x} + \nabla_h \cdot (\nu H \gradh u) \nonumber \\
&\quad - \nu_4 H \nabla_h^4 u + \frac{\tau_x^w - \tau_x^b}{\rho_0}, \label{eq:swe-u} \\[4pt]
\pd{(Hv)}{t} + \pd{(Hvu)}{x} + \pd{(Hv^2)}{y} + fHu
&= -gH\pd{\eta}{y} + \nabla_h \cdot (\nu H \gradh v) \nonumber \\
&\quad - \nu_4 H \nabla_h^4 v + \frac{\tau_y^w - \tau_y^b}{\rho_0}. \label{eq:swe-v}
\end{align}

!!! note "Dispersion & Shock-Capturing Extensions in Mode 2"
    - When **weak non-hydrostatic dispersion** is enabled ($\delta^2 \sim \mathcal{O}(0.1)$), SHEL adds the **Peregrine (1967) Boussinesq dispersive operator** $\frac{1}{2}d\gradh(\gradh\cdot(d\partial_t \uvec)) - \frac{1}{6}d^2\gradh(\gradh\cdot\partial_t \uvec)$ to the momentum equations.
    - For hydraulic jumps and dam-break shocks, SHEL's Godunov finite-volume branch solves the inviscid hyperbolic conservation law $\partial_t \mathbf{U} + \partial_x \mathbf{F}(\mathbf{U}) + \partial_y \mathbf{G}(\mathbf{U}) = \mathbf{S}_b(\mathbf{U})$ with $\mathbf{U} = (H, Hu, Hv)^T$ using well-balanced Audusse hydrostatic reconstruction (Chapter 4).

---

## 1.3.2 Mode 3: 2.5D Multi-Isopycnal Layer Equations (`2.5d_isopycnal`)

To capture baroclinic stratification without a full 3D mesh, partition the water column into $K$ immiscible layers of constant density $\rho_1 < \rho_2 < \dots < \rho_K$ bounded by material interfaces $z = \eta_0$ (free surface), $z = \eta_1, \dots, z = \eta_{K-1}$, and seabed $z = \eta_K \equiv -d(x,y)$, with layer thicknesses $h_k = \eta_{k-1} - \eta_k$.

### Hydrostatic Pressure & Montgomery Potential

Integrating $\partial p/\partial z = -\rho_k g$ downward from the free surface $z = \eta_0$ ($p = 0$) into layer $k$:

\begin{equation}
p_k(x,y,z,t) = \rho_1 g(\eta_0 - \eta_1) + \rho_2 g(\eta_1 - \eta_2) + \dots + \rho_k g(\eta_{k-1} - z).
\label{eq:layer-pressure}
\end{equation}

Because $\rho_k$ is constant inside layer $k$, the horizontal pressure gradient $\gradh p_k$ is independent of $z$ within layer $k$! Defining the **reduced gravity** across interface $m$ as $g'_{m+1/2} \equiv g(\rho_{m+1} - \rho_m)/\rho_0$, the horizontal pressure acceleration in layer $k$ simplifies to the gradient of the **Montgomery potential** $M_k$:

\begin{equation}
-\frac{1}{\rho_0}\gradh p_k = -\gradh M_k, \qquad
M_k = g\eta_0 + \sum_{m=1}^{k-1} g'_{m+1/2}\,\eta_m \quad \text{(Boussinesq limit)}.
\label{eq:montgomery}
\end{equation}

### Two-Layer Baroclinic System ($K = 2$) & Reduced-Gravity Limit

For two active layers $(h_1, \uvec_1)$ over $(h_2, \uvec_2)$ with $\eta_0 = h_1 + h_2 - d$ and $\eta_1 = h_2 - d$:

\begin{align}
\pd{h_1}{t} + \divh(h_1 \uvec_1) &= 0, \label{eq:2layer-h1} \\
\DD{\uvec_1} + f\khat\times\uvec_1 &= -g\gradh\eta_0 + \frac{\boldsymbol{\tau}^w - \boldsymbol{\tau}_{12}}{\rho_0 h_1} + \mathbf{D}_1, \label{eq:2layer-u1} \\
\pd{h_2}{t} + \divh(h_2 \uvec_2) &= 0, \label{eq:2layer-h2} \\
\DD{\uvec_2} + f\khat\times\uvec_2 &= -g\gradh\eta_0 - g'\gradh\eta_1 + \frac{\boldsymbol{\tau}_{12} - \boldsymbol{\tau}^b}{\rho_0 h_2} + \mathbf{D}_2. \label{eq:2layer-u2}
\end{align}

Linearizing around resting thicknesses $(H_1, H_2)$ yields two distinct gravity wave eigenspeeds:

\begin{align}
c_0 &\approx \sqrt{g(H_1 + H_2)} && \text{(external barotropic)}, \label{eq:c0-speed} \\
c_1 &\approx \sqrt{g'\,\frac{H_1 H_2}{H_1 + H_2}} && \text{(first internal baroclinic)}. \label{eq:c1-speed}
\end{align}

Since $g'/g \sim 10^{-3}$, the first internal wave speed $c_1 \sim 1\text{–}3\;\mathrm{m\,s^{-1}}$ is roughly $50\text{–}100\times$ slower than $c_0$, giving an internal Rossby radius of deformation $R_{d,1} = c_1 / |f| \sim 10\text{–}40\;\mathrm{km}$—the exact scale of oceanic mesoscale eddies!

---

## 1.3.3 Mode 1: 1D Vertical Water Column (`1d_column`)

In open-ocean regions away from lateral fronts (such as Ocean Weather Station Papa at $50^\circ\mathrm{N}, 145^\circ\mathrm{W}$), horizontal gradients vanish ($\partial_x = \partial_y = 0$, $w = 0$). Reynolds-averaging the Boussinesq momentum and tracer equations yields a coupled 1D vertical diffusion–rotation system:

\begin{align}
\pd{u}{t} - f v &= \pd{}{z}\!\left((\nu_{\mathrm{mol}} + \nu_t)\pd{u}{z}\right), \label{eq:1d-u} \\
\pd{v}{t} + f u &= \pd{}{z}\!\left((\nu_{\mathrm{mol}} + \nu_t)\pd{v}{z}\right), \label{eq:1d-v} \\
\pd{T}{t} &= \pd{}{z}\!\left((\kappa_{\mathrm{mol}} + \kappa_t)\pd{T}{z}\right) + \frac{1}{\rho_0 c_p}\pd{I(z)}{z}, \label{eq:1d-T} \\
\pd{S}{t} &= \pd{}{z}\!\left((\kappa_{\mathrm{mol}} + \kappa_t)\pd{S}{z}\right), \label{eq:1d-S}
\end{align}

where $I(z)$ is the downward penetrating solar shortwave irradiance (Jerlov two-band exponential), and the eddy viscosity $\nu_t$ and eddy diffusivity $\kappa_t$ are closed dynamically by the **GOTM $k$–$\varepsilon$** or **Mellor–Yamada 2.5** second-order turbulence closure (detailed in Chapter 3).
