# 6.2 Track 3 `f32` Cure, Track 4 `Coriolis4` & Non-Hydrostatic Line-PCG

<figure markdown="span">
  ![3D Non-Hydrostatic 7-point Poisson Line-PCG stencil and Track 3 pure-f32 precision cure pipeline](../assets/stencils/stencil-3d-nh-linepcg.svg)
  <figcaption markdown="span"><strong>Fig. 6.2:</strong> <strong>(a)</strong> 7-point 3D Non-Hydrostatic Poisson stencil on staggered $(u, v, w, q)$ cells with vertical Thomas-line preconditioning (Line-PCG) enforcing $\lVert\nabla\cdot\uvec^{n+1}\rVert_\infty \le 10^{-10}\;\mathrm{s^{-1}}$. <strong>(b)</strong> SHEL <strong>Track 3</strong> pure-<code>f32</code> precision cure combining 1D vertical background splitting with Knuth TwoSum + PCG32 stochastic rounding.</figcaption>
</figure>

---

## 6.2.1 Track 3: Pure-`f32` WebGPU Precision Cure (BG-Split + Stochastic Rounding)

Modern browser WebGPU (`WGSL`) executes natively in IEEE-754 single precision (`f32`, 24-bit significand, $\epsilon_{\mathrm{mach}} \approx 1.19 \times 10^{-7}$). In stratified 3D ocean simulations, naive `f32` suffers catastrophic **ULP stagnation**: whenever a tracer tendency satisfies $\lvert \Delta T \rvert < \frac{1}{2}\mathrm{ulp}(T)$, IEEE-754 round-to-nearest drops the increment identically to zero, distorting the Winters $\Delta\RPE$ mixing budget!

SHEL **Track 3** eliminates pure-`f32` drift completely via two complementary mechanisms:

1. **1D Vertical Background Splitting (Delta-Form):** Decompose $T, S, \rho'$ around a frozen 1D resting vertical profile:

    \begin{align}
    T(\xvec, z, t) &= T_{\mathrm{bg}}(z) + \delta T(\xvec, z, t), \label{eq:t3-bg-t} \\
    \rho'(\xvec, z, t) &= \rho_{\mathrm{bg}}(z) + \delta \rho'(\xvec, z, t), \label{eq:t3-bg-r}
    \end{align}

    so `f32` stores only the small dynamic anomaly $\delta T$, reclaiming $10\text{–}14$ bits of dynamic mantissa precision!

2. **Knuth TwoSum + PCG32 Stochastic Rounding (`from_f64_sr`):** When rounding a tendency update $s = \mathrm{fl}_{32}(\phi + \Delta\phi)$ with exact rounding error $e = (\phi + \Delta\phi) - s$ computed via Knuth's error-free **TwoSum** transform, SHEL rounds away from zero with probability $P = \lvert e \rvert / \mathrm{ulp}(s)$ using a deterministic counter-based **PCG32** hash:

    \begin{equation}
    \mathbb{E}\bigl[\mathrm{SR}_{32}(\phi + \Delta\phi)\bigr] = \phi + \Delta\phi \qquad \text{(strictly unbiased }\forall\,\Delta\phi\text{)}.
    \label{eq:t3-sr}
    \end{equation}

---

## 6.2.2 Track 4: 4th-Order Skew-Symmetric Kronecker Coriolis & Beckers Advection

On 3D CSR columns, SHEL **Track 4** couples the 16-point 4th-order skew-symmetric Kronecker Coriolis operator ($w^{(4)} = [-\frac{1}{16}, \frac{9}{16}, \frac{9}{16}, -\frac{1}{16}]$, [Section 2.3.1](../ch02-numerics/coriolis-viscosity.md#231-c-grid-coriolis-2nd-order-vs-track-4-4th-order-skew-symmetric-kronecker)) with 5th-order **Beckers Vandermonde `U5/MP5`** advection (`advectionOrder3d = 5`), suppressing short-wave Coriolis phase errors and diagonal anisotropy while conserving discrete kinetic energy $\langle \uvec, \mathcal{C}_4 \uvec \rangle = 0$ to $10^{-16}$.

---

## 6.2.3 Fractional-Step 2DV/3D Non-Hydrostatic Line-PCG Solver (`non_hydrostatic.rs`)

When the aspect ratio $\delta = H/L \sim \mathcal{O}(1)$ (overturning Kelvin–Helmholtz billows, deep convective plumes, steep sill lee waves), SHEL splits pressure as $p = p_{\mathrm{hyd}} + q$ (Marshall et al., 1997) and advances the full 3D velocity $\uvec = (u, v, w)$ in two steps:

1. **Provisional Predictor $\uvec^*$:** Advance $(u^*, v^*, w^*)$ with hydrostatic pressure gradient, 3D Beckers `U5/MP5` advection, Coriolis, and implicit vertical viscosity (omitting $\nabla q$).
2. **Elliptic Non-Hydrostatic Projection:** Enforce exact 3D incompressibility $\nabla \cdot \uvec^{n+1} = 0$ by solving the 7-point Poisson equation for $q$:

    \begin{align}
    \nabla^2 q &= \frac{\rho_0}{\Delta t}\,\nabla \cdot \uvec^*, \label{eq:nh-poisson} \\[4pt]
    \uvec^{n+1} &= \uvec^* - \frac{\Delta t}{\rho_0}\,\nabla q, \label{eq:nh-correct}
    \end{align}

    with homogeneous Neumann conditions $\partial q/\partial n = 0$ on solid walls/seabed and $q = 0$ at the free surface. Because vertical cell spacing $\Delta z \ll \Delta x$ makes the vertical Laplacian $(\Delta z)^{-2}$ stiff, SHEL preconditions the Conjugate Gradient solver with an **exact vertical Thomas tridiagonal solve per column** (**Line-PCG**), converging $10\times$ faster than Jacobi-PCG to $\lVert\nabla\cdot\uvec^{n+1}\rVert_\infty \le 10^{-10}\;\mathrm{s^{-1}}$!
