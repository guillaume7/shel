import { BOUNDARY_BIT, type LexiconCategory, type LexiconEntry } from '../../contracts';

/**
 * Canonical SHEL Geophysics & Numerical Methods Lexicon catalog.
 * Every equation, variable, algorithm, boundary condition, diagnostic, and SHEL secret recipe
 * matches the calibrated 2010 MATLAB / Python / Rust WASM solver to machine precision.
 */
export const LEXICON_ENTRIES: LexiconEntry[] = [
  // =========================================================================
  // 1. GOVERNING EQUATIONS (7)
  // =========================================================================
  {
    id: 'eq-continuity',
    title: 'Barotropic Volume Continuity Equation',
    category: 'equation',
    symbolLatex: String.raw`\frac{\partial \eta}{\partial t} + \nabla \cdot (H \mathbf{u}) = 0`,
    units: 'm/s',
    staggerLocation: 'T',
    summary:
      'Depth-integrated mass (volume) conservation for an incompressible Boussinesq ocean layer. Diverging horizontal volume transports lower the free surface; converging transports raise it.',
    equationsLatex: [
      String.raw`\frac{\partial \eta}{\partial t} + \frac{\partial (Hu)}{\partial x} + \frac{\partial (Hv)}{\partial y} = 0`,
      String.raw`\mathrm{RHS}_{\eta;i,j} = -\left[\frac{m_{i+1,j}\bar{H}_{i+\frac{1}{2},j}u_{i+\frac{1}{2},j} - m_{i-1,j}\bar{H}_{i-\frac{1}{2},j}u_{i-\frac{1}{2},j}}{\Delta x} + \frac{m_{i,j+1}\bar{H}_{i,j+\frac{1}{2}}v_{i,j+\frac{1}{2}} - m_{i,j-1}\bar{H}_{i,j-\frac{1}{2}}v_{i,j-\frac{1}{2}}}{\Delta y}\right]`,
    ],
    numericalNotes: [
      'Finite-volume flux divergence on the Arakawa C-grid conserves total water volume to floating-point precision in closed domains.',
      'In canonical SHEL (ComputeContinuity.m:18), RHSeta is evaluated strictly on interior cells (2:M-1, 2:N-1) and identically zeroed on open boundary T-strips.',
      'Updated first in every leapfrog substep: eta_new = eta_old + 2*dt*RHSeta .* mask, followed immediately by H_new = eta_new + d.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeContinuity.m',
      'src/python/shel/model/solvers/waterlevel/continuity.py',
      'src/wasm-engine/src/continuity.rs',
    ],
    relatedIds: [
      'var-eta',
      'var-h',
      'algo-cgrid',
      'algo-leapfrog-asselin',
      'recipe-rhseta-zero',
    ],
    stencilPreset: {
      property: 'waterlevel_continuity',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'eq-momentum-u',
    title: 'Conservative Zonal (x) Momentum Equation',
    category: 'equation',
    symbolLatex: String.raw`\frac{\partial (Hu)}{\partial t} = \mathrm{RHS}_u`,
    units: 'm^2/s^2',
    staggerLocation: 'U',
    summary:
      'Depth-integrated x-momentum balance in conservative transport (Hu) form, combining nonlinear flux advection, Coriolis deflection, hydrostatic barotropic pressure gradient, horizontal Laplacian eddy viscosity, surface wind stress, and quadratic bottom drag.',
    equationsLatex: [
      String.raw`\frac{\partial (Hu)}{\partial t} + \frac{\partial (Huu)}{\partial x} + \frac{\partial (Huv)}{\partial y} - fHv = -gH\frac{\partial \eta}{\partial x} + \nu\left[\frac{\partial}{\partial x}\!\left(H\frac{\partial u}{\partial x}\right) + \frac{\partial}{\partial y}\!\left(H\frac{\partial u}{\partial y}\right)\right] + \frac{\tau_{w,x} - \tau_{b,x}}{\rho_0}`,
      String.raw`u^{n+1}_{i+\frac{1}{2},j} = m_{u;i+\frac{1}{2},j}\,\frac{u^{n-1}_{i+\frac{1}{2},j}\left(H^{n-1}_{i,j} + H^{n-1}_{i+1,j}\right) + 4\Delta t\,\mathrm{RHS}_{u;i+\frac{1}{2},j}}{H^{n+1}_{i,j} + H^{n+1}_{i+1,j}}`,
    ],
    numericalNotes: [
      'Evaluated on U-faces (i+1/2, j) strictly in the interior (2:M, 2:N-1) before open-boundary passes run.',
      'Pressure gradient, advection, and Coriolis are evaluated at time level n; viscous Laplacian and bottom friction are evaluated at time level n-1 (u_old, H_old) for leapfrog stability.',
      'Because ComputeLeapfrog passes dt_arg = 2*dt into ComputeTimeU_FT, the factor 2*dt_arg = 4*dt cancels the un-halved sum (H_i + H_{i+1}) = 2*H_bar.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeSpaceU_CS.m',
      'src/matlab/model_handles/ComputeTimeU_FT.m',
      'src/python/shel/model/solvers/common/ministep.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: [
      'eq-momentum-v',
      'var-u',
      'algo-flux-advection',
      'algo-viscosity-hold',
      'algo-coriolis-4pt',
      'algo-bottom-limiter',
    ],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'eq-momentum-v',
    title: 'Conservative Meridional (y) Momentum Equation',
    category: 'equation',
    symbolLatex: String.raw`\frac{\partial (Hv)}{\partial t} = \mathrm{RHS}_v`,
    units: 'm^2/s^2',
    staggerLocation: 'V',
    summary:
      'Depth-integrated y-momentum balance in conservative transport (Hv) form. In SHEL, it is the exact transpose mirror of the zonal operator with Coriolis sign flipped (-fHu) and dx <-> dy swapped.',
    equationsLatex: [
      String.raw`\frac{\partial (Hv)}{\partial t} + \frac{\partial (Hvu)}{\partial x} + \frac{\partial (Hvv)}{\partial y} + fHu = -gH\frac{\partial \eta}{\partial y} + \nu\left[\frac{\partial}{\partial x}\!\left(H\frac{\partial v}{\partial x}\right) + \frac{\partial}{\partial y}\!\left(H\frac{\partial v}{\partial y}\right)\right] + \frac{\tau_{w,y} - \tau_{b,y}}{\rho_0}`,
      String.raw`v^{n+1}_{i,j+\frac{1}{2}} = m_{v;i,j+\frac{1}{2}}\,\frac{v^{n-1}_{i,j+\frac{1}{2}}\left(H^{n-1}_{i,j} + H^{n-1}_{i,j+1}\right) + 4\Delta t\,\mathrm{RHS}_{v;i,j+\frac{1}{2}}}{H^{n+1}_{i,j} + H^{n+1}_{i,j+1}}`,
    ],
    numericalNotes: [
      'Computed in MATLAB via RHSv = ComputeSpaceU_CS(H\', H_old\', eta\', v\', v_old\', u\', u_old\', mask_v\', dy, dx, -1.)\'.',
      'Coriolis carries the opposite sign (-fHu on RHS) compared to the zonal equation (+fHv on RHS).',
      'Evaluated on interior V-faces (2:M-1, 2:N) in MATLAB coordinates, or rows 1..ny-1, cols 1..nx-2 in Python/WASM.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeLeapfrog.m',
      'src/python/shel/model/solvers/common/ministep.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: ['eq-momentum-u', 'var-v', 'algo-cgrid', 'algo-coriolis-4pt'],
    stencilPreset: {
      property: 'momentum_v',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'eq-tracer',
    title: 'Passive Tracer Advection–Diffusion Equation',
    category: 'equation',
    symbolLatex: String.raw`\frac{\partial (HC)}{\partial t} + \nabla\cdot(H\mathbf{u}C) = K\nabla\cdot(H\nabla C)`,
    units: 'kg/(m^2·s)',
    staggerLocation: 'T',
    summary:
      'Conservative transport equation for a passive scalar concentration C (e.g., dye, temperature anomaly, or salinity proxy) advected by the barotropic velocity field and dispersed by isotropic horizontal diffusivity K.',
    equationsLatex: [
      String.raw`\frac{\partial (HC)}{\partial t} + \frac{\partial (HuC)}{\partial x} + \frac{\partial (HvC)}{\partial y} = K\left[\frac{\partial}{\partial x}\!\left(H\frac{\partial C}{\partial x}\right) + \frac{\partial}{\partial y}\!\left(H\frac{\partial C}{\partial y}\right)\right]`,
      String.raw`C^{n+1}_{i,j} = m_{i,j}\,\frac{H^n_{i,j} C^n_{i,j} + \Delta t_{\mathrm{tr}}\,\mathrm{RHS}_{C;i,j}}{H^{n+1}_{i,j}}`,
    ],
    numericalNotes: [
      'Discretized with first-order upwind face fluxes for advection and centered face gradients for diffusion (ComputeSpaceT_UP_U.m).',
      'Advances forward-in-time using running time-averaged velocities (u_a, v_a) and an adaptive positivity-preserving time step dttr.',
      'Default SHEL open boundary uses Dirichlet inflow (C_ext = 0) and zero-gradient outflow (nullgrad = false).',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeTracer_FT.m',
      'src/matlab/model_handles/ComputeSpaceT_UP_U.m',
      'src/python/shel/model/solvers/tracer/core.py',
      'src/wasm-engine/src/tracer.rs',
    ],
    relatedIds: ['var-tracer', 'var-k-diff', 'algo-tracer-upwind', 'eq-continuity'],
    stencilPreset: {
      property: 'tracer',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'eq-geostrophic',
    title: 'Geostrophic Balance',
    category: 'equation',
    symbolLatex: String.raw`f\,\hat{\mathbf{k}}\times\mathbf{u}_g = -g\nabla\eta`,
    units: 'm/s^2',
    staggerLocation: 'T',
    summary:
      'Leading-order large-scale steady balance in rotating geophysical flows where the horizontal Coriolis acceleration exactly balances the barotropic surface pressure gradient force.',
    equationsLatex: [
      String.raw`u_g = -\frac{g}{f}\frac{\partial \eta}{\partial y}, \qquad v_g = +\frac{g}{f}\frac{\partial \eta}{\partial x}`,
      String.raw`\mathrm{Ro} = \frac{U}{f L} \ll 1, \qquad L_R = \frac{\sqrt{gH}}{|f|}`,
    ],
    numericalNotes: [
      'In the Northern Hemisphere (f > 0), geostrophic flow circulates clockwise (anticyclonically) around a sea-surface high (eta > 0) and counterclockwise (cyclonically) around a low.',
      'During geostrophic adjustment of a Gaussian elevation bump in an open rotating basin, roughly 1/3 of initial total energy remains trapped in a balanced eddy while 2/3 radiates away as Poincaré/gravity waves.',
      'Used by SHEL geostrophic initial condition presets (IC-G / geostrophic_gyre) to initialize balanced vortices without strong initial gravity-wave shock.',
    ],
    codeRefs: [
      'src/python/shel/model/solvers/common/ministep.py',
      'src/wasm-engine/src/ic.rs',
    ],
    relatedIds: ['var-f-beta', 'eq-pv', 'algo-coriolis-4pt', 'diag-okubo-weiss'],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'eq-pv',
    title: 'Shallow-Water Potential Vorticity Conservation',
    category: 'equation',
    symbolLatex: String.raw`\frac{Dq}{Dt} = 0, \qquad q = \frac{\zeta + f}{H}`,
    units: '1/(m·s)',
    staggerLocation: 'W',
    summary:
      'In an inviscid, unforced shallow-water layer, Ertel barotropic potential vorticity q is materially conserved following fluid columns. Stretching a water column (increasing H) increases absolute vorticity (zeta + f).',
    equationsLatex: [
      String.raw`\frac{\partial q}{\partial t} + u\frac{\partial q}{\partial x} + v\frac{\partial q}{\partial y} = 0, \qquad q = \frac{\zeta + f}{H}`,
      String.raw`\zeta = \frac{\partial v}{\partial x} - \frac{\partial u}{\partial y}`,
    ],
    numericalNotes: [
      'Explains topographic steering over seamounts and ridges (Taylor columns) and Rossby wave propagation on a beta-plane.',
      'Because SHEL uses flux-form Kantha & Clayson advection (not Arakawa-Lamb potential-enstrophy conserving advection), PV drift over long runs provides a sensitive diagnostic of numerical dissipation.',
    ],
    codeRefs: [
      'src/matlab/model_handles/computePotentialVorticity_w.m',
      'src/wasm-engine/src/diagnostics.rs',
    ],
    relatedIds: ['diag-pv', 'diag-curl', 'var-f-beta', 'eq-geostrophic'],
  },
  {
    id: 'eq-energy',
    title: 'Mechanical Energy Budget (Ek, Ep, Et)',
    category: 'equation',
    symbolLatex: String.raw`E_t = E_k + E_p`,
    units: 'J',
    staggerLocation: 'scalar',
    summary:
      'Domain-integrated barotropic mechanical energy decomposed into Available Potential Energy (Ep) stored in free-surface displacement and Kinetic Energy (Ek) carried by depth-integrated horizontal currents.',
    equationsLatex: [
      String.raw`E_p = \frac{1}{2}\rho_0 g \iint_{\Omega} \eta^2\,dx\,dy, \qquad E_k = \frac{1}{2}\rho_0 \iint_{\Omega} H\left(u^2 + v^2\right)dx\,dy`,
      String.raw`\mathrm{APE}_0^{\text{Gauss}} = \frac{\rho_0 g}{4}\pi\sigma_x\sigma_y h_0^2, \qquad T_\sigma = \frac{\sigma^2}{\nu}`,
    ],
    numericalNotes: [
      'For the Gaussian bump benchmark, initial APE is analytically integrable, making E_t / E_t(0) a sharp verification test for conservation and viscous decay.',
      'In the physical-viscosity-dominated regime (Pe_num << 1), normalized total energy decays along the universal curve E_t/E_0(t/T_sigma) = 1 - t/T_sigma.',
      'Under open radiative boundaries, outward wave energy flux steadily drains E_t toward zero (non-rotating) or toward the balanced geostrophic residual (~1/3 E_0).',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeDiagnostics.m',
      'src/wasm-engine/src/diagnostics.rs',
    ],
    relatedIds: ['var-eta', 'var-nu', 'var-g-rho0', 'eq-geostrophic'],
  },

  // =========================================================================
  // 2. PHYSICAL & NUMERICAL VARIABLES (15)
  // =========================================================================
  {
    id: 'var-eta',
    title: 'Free-Surface Elevation Anomaly (η)',
    category: 'variable',
    symbolLatex: String.raw`\eta(x,y,t)`,
    units: 'm',
    staggerLocation: 'T',
    summary:
      'Vertical displacement of the sea surface relative to the undisturbed resting reference geopotential surface z = 0. Positive upward; governs barotropic pressure gradients.',
    equationsLatex: [
      String.raw`H(x,y,t) = d(x,y) + \eta(x,y,t), \qquad p(z) = \rho_0 g (\eta - z)`,
    ],
    numericalNotes: [
      'Located at T-cell centers (i, j) with array shape (ny, nx) in Python/WASM and (M, N) in MATLAB.',
      'Hydrostatic shallow-water validity requires small amplitude-to-depth ratio |eta| << d in canonical fixed-mask mode; wetting & drying relaxes this near shorelines.',
    ],
    codeRefs: [
      'src/web-lab/src/contracts/scenario.ts',
      'src/wasm-engine/src/continuity.rs',
    ],
    relatedIds: ['var-d', 'var-h', 'eq-continuity', 'obc-radiative'],
    stencilPreset: {
      property: 'waterlevel_continuity',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'var-d',
    title: 'Resting Bathymetry Depth (d)',
    category: 'variable',
    symbolLatex: String.raw`d(x,y)`,
    units: 'm',
    staggerLocation: 'T',
    summary:
      'Static depth of the seabed below the resting sea surface z = 0. Positive underwater (d > 0) and negative for elevated terrain / dry land (d < 0).',
    equationsLatex: [
      String.raw`z_{\text{bed}}(x,y) = -d(x,y), \qquad m_{i,j} = \mathbf{1}\!\left[d_{i,j} \ge 0\right]`,
    ],
    numericalNotes: [
      'Canonical SHEL uses d = -99 as a static land sentinel when wettingDrying.enabled == false.',
      'When wetting & drying is enabled, realistic negative d represents dry terrain elevation above z = 0 that can flood if neighboring eta > -d + hDry.',
    ],
    codeRefs: [
      'src/matlab/model_handles/fillfields.m',
      'src/wasm-engine/src/ic.rs',
    ],
    relatedIds: ['var-h', 'var-eta', 'algo-wetting-drying', 'bc-closed-noslip-freeslip'],
  },
  {
    id: 'var-h',
    title: 'Total Water-Column Depth (H)',
    category: 'variable',
    symbolLatex: String.raw`H(x,y,t) = d(x,y) + \eta(x,y,t)`,
    units: 'm',
    staggerLocation: 'T',
    summary:
      'Instantaneous thickness of the active water column from seabed z = -d to free surface z = eta. Controls gravity-wave celerity c = sqrt(gH) and conservative momentum transport Hu.',
    equationsLatex: [
      String.raw`H_{i,j}^{n+1} = d_{i,j} + \eta_{i,j}^{n+1}, \qquad \bar{H}_{i+\frac{1}{2},j} = \frac{H_{i,j} + H_{i+1,j}}{2}`,
    ],
    numericalNotes: [
      'H_new is computed without multiplying by mask_t so land cells retain H = -99 in canonical MATLAB parity mode.',
      'Crucially, H_old is cycled UNFILTERED (H_old = H) while eta_old is Robert–Asselin filtered!',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeLeapfrog.m',
      'src/wasm-engine/src/stepper.rs',
    ],
    relatedIds: ['var-d', 'var-eta', 'recipe-hold-unfiltered', 'recipe-obc-order'],
  },
  {
    id: 'var-u',
    title: 'Zonal Depth-Averaged Velocity (u)',
    category: 'variable',
    symbolLatex: String.raw`u(x,y,t)`,
    units: 'm/s',
    staggerLocation: 'U',
    summary:
      'Eastward (x-direction) depth-averaged horizontal velocity component defined on vertical cell interfaces (U-faces) halfway between adjacent T-cells.',
    equationsLatex: [
      String.raw`u_{i+\frac{1}{2},j} = \frac{1}{H}\int_{-d}^{\eta} \tilde{u}(x,y,z,t)\,dz`,
    ],
    numericalNotes: [
      'Array shape is (ny, nx + 1) in Python/WASM and (M + 1, N) in MATLAB under NVOE staggering.',
      'Faces u(:, 0) and u(:, nx) lie outside the West and East boundary T-cells respectively.',
    ],
    codeRefs: [
      'src/python/shel/model/solvers/common/ministep.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: ['var-v', 'eq-momentum-u', 'algo-cgrid', 'obc-flather'],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'var-v',
    title: 'Meridional Depth-Averaged Velocity (v)',
    category: 'variable',
    symbolLatex: String.raw`v(x,y,t)`,
    units: 'm/s',
    staggerLocation: 'V',
    summary:
      'Northward (y-direction) depth-averaged horizontal velocity component defined on horizontal cell interfaces (V-faces) halfway between South and North neighbor T-cells.',
    equationsLatex: [
      String.raw`v_{i,j+\frac{1}{2}} = \frac{1}{H}\int_{-d}^{\eta} \tilde{v}(x,y,z,t)\,dz`,
    ],
    numericalNotes: [
      'Array shape is (ny + 1, nx) in Python/WASM and (M, N + 1) in MATLAB under NVOE staggering.',
      'Faces v(0, :) and v(ny, :) lie outside the South and North boundary T-cells respectively.',
    ],
    codeRefs: [
      'src/python/shel/model/solvers/common/ministep.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: ['var-u', 'eq-momentum-v', 'algo-cgrid', 'obc-flather'],
    stencilPreset: {
      property: 'momentum_v',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'var-f-beta',
    title: 'Coriolis Parameter (f) & Planetary β-Plane',
    category: 'variable',
    symbolLatex: String.raw`f(y) = f_0 + \beta\,(y - y_0)`,
    units: '1/s',
    staggerLocation: 'T',
    summary:
      'Vertical component of planetary vorticity due to Earth rotation. Constant on an f-plane (geostrophic eddies, inertial oscillations) and linearly varying with latitude on a beta-plane (westward Rossby waves and western intensification).',
    equationsLatex: [
      String.raw`f_0 = 2\Omega\sin\phi_0, \qquad \beta = \frac{2\Omega\cos\phi_0}{R_E}`,
      String.raw`\Omega = 7.2921\times 10^{-5}\;\mathrm{s}^{-1}, \qquad R_E \approx 6.371\times 10^6\;\mathrm{m}`,
    ],
    numericalNotes: [
      'At mid-latitude 43.3°N (classic SHEL benchmark), f_0 ≈ 1.0e-4 s^-1 (inertial period ~17.5 h) and beta ≈ 1.67e-11 m^-1 s^-1.',
      'Interpolated from T-cells to U/V faces when spatially varying on a beta-plane.',
    ],
    codeRefs: [
      'src/python/shel/model/solvers/common/ministep.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: ['eq-geostrophic', 'eq-pv', 'algo-coriolis-4pt', 'diag-pv'],
  },
  {
    id: 'var-g-rho0',
    title: 'Gravity (g) & Reference Seawater Density (ρ₀)',
    category: 'variable',
    symbolLatex: String.raw`g = 9.81\;\mathrm{m/s}^2,\quad \rho_0 = 1033\;\mathrm{kg/m}^3`,
    units: 'm/s^2, kg/m^3',
    staggerLocation: 'scalar',
    summary:
      'Gravitational acceleration sets the restoring barotropic pressure force and gravity-wave speed c = sqrt(gH); Boussinesq reference seawater density rho_0 scales surface wind stress and domain mechanical energy.',
    equationsLatex: [
      String.raw`c = \sqrt{gH}, \qquad \frac{\boldsymbol{\tau}_w}{\rho_0} = C_a \frac{\rho_a}{\rho_0}|\mathbf{U}_w|\mathbf{U}_w`,
    ],
    numericalNotes: [
      'SHEL canonical defaults are g = 9.81 m/s^2 and rho_0 = 1033.0 kg/m^3 (standard coastal seawater).',
      'Increasing g raises wave celerity c = sqrt(gH) and tightens the gravity-wave CFL time-step limit.',
    ],
    codeRefs: ['src/web-lab/src/contracts/scenario.ts'],
    relatedIds: ['var-cfl', 'var-wind-stress', 'eq-energy', 'var-froude'],
  },
  {
    id: 'var-nu',
    title: 'Horizontal Eddy Viscosity (ν) & Grid Péclet Criterion',
    category: 'variable',
    symbolLatex: String.raw`\nu,\qquad \mathrm{Pe}_{\mathrm{num}} = \frac{U\,\Delta x}{2\nu}`,
    units: 'm^2/s',
    staggerLocation: 'scalar',
    summary:
      'Subgrid-scale horizontal turbulent momentum diffusivity damping grid-scale shear and controlling viscous boundary layers along no-slip walls.',
    equationsLatex: [
      String.raw`\mathrm{Pe}_{\mathrm{num}} = \frac{U\,\Delta x}{2\nu} \ll 1 \quad\text{(physical viscosity dominates numerical diffusion)}`,
      String.raw`\Delta t_{\mathrm{visc}} \le \frac{1}{4\nu\left(\Delta x^{-2} + \Delta y^{-2}\right)}`,
    ],
    numericalNotes: [
      'In the 2010 SHEL bump study, three regimes emerged: numerical-diffusion-dominated (nu < 200 m^2/s), transition (200–2000 m^2/s), and physical-viscosity-dominated (nu >= 2000 m^2/s).',
      'Evaluated at time level n-1 (Dufort–Frankel/lagged explicit style) because centered-in-time diffusion in leapfrog is unconditionally unstable.',
    ],
    codeRefs: [
      'src/python/shel/model/solvers/momentum/diffusion.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: ['algo-viscosity-hold', 'eq-energy', 'var-cfl', 'bc-closed-noslip-freeslip'],
  },
  {
    id: 'var-k-diff',
    title: 'Tracer Horizontal Diffusivity (K)',
    category: 'variable',
    symbolLatex: String.raw`K\;\;(\nu_T)`,
    units: 'm^2/s',
    staggerLocation: 'scalar',
    summary:
      'Isotropic horizontal eddy diffusivity for passive scalar mixing across T-cell interfaces. Acts alongside implicit numerical diffusion of first-order upwind advection.',
    equationsLatex: [
      String.raw`F^{\mathrm{diff}}_{i+\frac{1}{2},j} = -\frac{K}{\Delta x}\,\bar{H}_{i+\frac{1}{2},j}\left(C_{i+1,j} - C_{i,j}\right)`,
    ],
    numericalNotes: [
      'In ComputeFaceFluxT_UP, the diffusive flux enters directly as (K/dx)*(C_L - C_R) multiplied by interface depth H_m.',
      'Large K increases negative tracer tendencies and automatically reduces the adaptive tracer sub-step dttr to preserve positivity.',
    ],
    codeRefs: [
      'src/python/shel/model/solvers/tracer/core.py',
      'src/wasm-engine/src/tracer.rs',
    ],
    relatedIds: ['eq-tracer', 'var-tracer', 'algo-tracer-upwind'],
  },
  {
    id: 'var-tracer',
    title: 'Passive Scalar Tracer Concentration (C)',
    category: 'variable',
    symbolLatex: String.raw`C(x,y,t)`,
    units: 'kg/m^3',
    staggerLocation: 'T',
    summary:
      'Non-reactive scalar field carried by the barotropic circulation without feeding back on water density or pressure gradients. Ideal for visualizing Lagrangian stirring, plumes, and boundary exchange.',
    equationsLatex: [
      String.raw`M_C(t) = \iint_{\Omega} H(x,y,t)\,C(x,y,t)\,dx\,dy`,
    ],
    numericalNotes: [
      'Stored at T-cell centers (i, j) with shape (ny, nx).',
      'Total tracer inventory M_C is conserved to machine precision in closed domains because upwind/diffusive fluxes telescope across interior faces.',
    ],
    codeRefs: [
      'src/python/shel/model/solvers/tracer/core.py',
      'src/wasm-engine/src/tracer.rs',
    ],
    relatedIds: ['eq-tracer', 'var-k-diff', 'algo-tracer-upwind'],
    stencilPreset: {
      property: 'tracer',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'var-wind-stress',
    title: 'Surface Wind Stress (τ_w) & Piecewise Drag (C_a)',
    category: 'variable',
    symbolLatex: String.raw`\frac{\boldsymbol{\tau}_w}{\rho_0} = C_a(|\mathbf{U}_w|)\frac{\rho_a}{\rho_0}|\mathbf{U}_w|\mathbf{U}_w`,
    units: 'N/m^2',
    staggerLocation: 'U',
    summary:
      'Atmospheric momentum flux imparted to the ocean surface by 10-m wind velocity U_w, parameterized in SHEL with a piecewise-empirical drag coefficient changing slope at 6 m/s.',
    equationsLatex: [
      String.raw`C_a(W) = \begin{cases} 1.1\times 10^{-3}, & W < 6\;\mathrm{m/s} \\ (0.61 + 0.063\,W)\times 10^{-3}, & W \ge 6\;\mathrm{m/s} \end{cases}`,
    ],
    numericalNotes: [
      'Added directly to masked momentum RHS: RHSu += mask_u * tau_u / rho_0.',
      'Drives Ekman setup, coastal upwelling/downwelling tilt, and wind-driven basin gyres.',
    ],
    codeRefs: [
      'src/matlab/model_handles/windstress.m',
      'src/python/shel/model/forcings/surface.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: ['eq-momentum-u', 'eq-momentum-v', 'var-g-rho0', 'var-bottom-stress'],
  },
  {
    id: 'var-bottom-stress',
    title: 'Bottom Friction Stress (τ_b), Roughness (l_b) & Von Kármán (κ)',
    category: 'variable',
    symbolLatex: String.raw`\frac{\boldsymbol{\tau}_b}{\rho_0} = C_D |\mathbf{u}|\mathbf{u},\qquad C_D = \max\!\left[\left(\frac{\kappa}{\ln\!\frac{0.5H+l_b}{l_b}}\right)^2,\,0.0025\right]`,
    units: 'N/m^2',
    staggerLocation: 'U',
    summary:
      'Quadratic turbulent boundary-layer drag at the seabed computed from the logarithmic law of the wall using bottom roughness length l_b (default 0.01 m) and Von Kármán constant κ = 0.4.',
    equationsLatex: [
      String.raw`C_D(H) = \max\!\left[\left(\frac{\kappa}{\ln\big((0.5\,H + l_b)/l_b\big)}\right)^2,\; 0.0025\right], \qquad \kappa = 0.4`,
      String.raw`\frac{\tau_{b,x}}{\rho_0} = C_D(H^{n-1}_u)\sqrt{(u^{n-1})^2 + (\bar{v}^{n-1})^2}\;u^{n-1}`,
    ],
    numericalNotes: [
      'Evaluated at time level n-1 (u_old, v_old, H_old) for explicit leapfrog stability.',
      'Guarded by SHEL\'s non-reversal limiter so excessive shallow-water drag cannot flip velocity sign in a single step.',
      'SHEL also supports a legacy linear Rayleigh drag option (-r * u) for analytic Stommel gyre experiments.',
    ],
    codeRefs: [
      'src/matlab/model_handles/bottomstress.m',
      'src/python/shel/model/solvers/momentum/friction.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: ['algo-bottom-limiter', 'eq-momentum-u', 'algo-wetting-drying'],
  },
  {
    id: 'var-asselin-nu',
    title: 'Robert–Asselin Time Filter Coefficient (ν_A / γ)',
    category: 'variable',
    symbolLatex: String.raw`\nu_A \in [0, 0.25]\quad (\text{canonical } \gamma = 0.1)`,
    units: '1',
    staggerLocation: 'scalar',
    summary:
      'Weak three-level temporal smoother applied after every leapfrog step to suppress the spurious 2*dt computational mode that decouples odd and even time levels.',
    equationsLatex: [
      String.raw`\tilde{\phi}^n = \phi^n + \frac{\nu_A}{2}\left(\phi^{n-1} - 2\phi^n + \phi^{n+1}\right)`,
    ],
    numericalNotes: [
      'SHEL canonical value is nu_A = gamma = 0.1 (factor 0.05 multiplying the second temporal difference).',
      'Applied to full eta, u, and v arrays (including boundaries), but NEVER applied to total depth H.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeLeapfrog.m',
      'src/wasm-engine/src/stepper.rs',
    ],
    relatedIds: ['algo-leapfrog-asselin', 'recipe-hold-unfiltered', 'var-cfl'],
  },
  {
    id: 'var-cfl',
    title: 'Gravity-Wave CFL Number & Stability Guard',
    category: 'variable',
    symbolLatex: String.raw`\mathrm{CFL} = \Delta t\left(\sqrt{gH_{\max}} + |\mathbf{u}|_{\max}\right)\left(\frac{1}{\Delta x} + \frac{1}{\Delta y}\right) < 1`,
    units: '1',
    staggerLocation: 'scalar',
    summary:
      'Courant–Friedrichs–Lewy stability condition bounding the explicit time step dt so external surface gravity waves travel less than one grid cell per step.',
    equationsLatex: [
      String.raw`\mathrm{CFL}_{2\mathrm{D}} = \Delta t\left(\sqrt{g H_{\max}} + V_{\max}\right)\left(\frac{1}{\Delta x} + \frac{1}{\Delta y}\right) < 1.0`,
      String.raw`\Delta t_{\max} \approx \frac{0.7}{\left(\sqrt{g H_{\max}} + V_{\max}\right)\left(\Delta x^{-1} + \Delta y^{-1}\right)}`,
    ],
    numericalNotes: [
      'For leapfrog on a 2D square grid, theoretical neutral stability is CFL <= 1/sqrt(2) ≈ 0.707; Robert–Asselin filtering slightly lowers the limit.',
      'Deepening bathymetry H or shrinking dx/dy increases wave speed per cell and requires proportionally smaller dt.',
    ],
    codeRefs: [
      'src/wasm-engine/src/diagnostics.rs',
      'src/web-lab/src/contracts/worker.ts',
    ],
    relatedIds: ['var-g-rho0', 'var-froude', 'algo-leapfrog-asselin', 'var-nu'],
  },
  {
    id: 'var-froude',
    title: 'Barotropic Froude Number (Fr)',
    category: 'variable',
    symbolLatex: String.raw`\mathrm{Fr} = \frac{|\mathbf{u}|}{\sqrt{gH}}`,
    units: '1',
    staggerLocation: 'T',
    summary:
      'Dimensionless ratio of bulk fluid speed to shallow-water gravity-wave celerity. Subcritical (Fr < 1) flows transmit gravity waves upstream; supercritical (Fr > 1) flows sweep all waves downstream.',
    equationsLatex: [
      String.raw`\mathrm{Fr} = \frac{U}{c} = \frac{\sqrt{u^2 + v^2}}{\sqrt{gH}}, \qquad \mathrm{Fr}_{\text{bump}} \sim \frac{h_0}{2H}`,
    ],
    numericalNotes: [
      'In the Gaussian bump similitude analysis, wake velocity scales as U_0 ~ (h_0/2)*sqrt(g/H), yielding Fr ~ h_0 / (2H).',
      'Most coastal barotropic ocean flows are strongly subcritical (Fr << 1), ensuring Flather characteristic radiation remains well-posed.',
    ],
    codeRefs: ['src/wasm-engine/src/diagnostics.rs'],
    relatedIds: ['var-g-rho0', 'var-cfl', 'obc-flather'],
  },

  // =========================================================================
  // 3. NUMERICAL ALGORITHMS (8)
  // =========================================================================
  {
    id: 'algo-cgrid',
    title: 'Arakawa C-Grid Staggering & NVOE Topology',
    category: 'algorithm',
    symbolLatex: String.raw`T_{i,j},\;\; U_{i\pm\frac{1}{2},j},\;\; V_{i,j\pm\frac{1}{2}},\;\; W_{i\pm\frac{1}{2},j\pm\frac{1}{2}}`,
    staggerLocation: 'T',
    summary:
      'Horizontal spatial staggering placing elevations/depths/tracers at cell centers (T), normal velocities on cell edges (U, V), and vorticity/PV at cell corners (W). Eliminates checkerboard pressure modes and yields optimal gravity-wave dispersion.',
    equationsLatex: [
      String.raw`\text{Python / WASM: } T\in\mathbb{R}^{n_y\times n_x},\; U\in\mathbb{R}^{n_y\times(n_x+1)},\; V\in\mathbb{R}^{(n_y+1)\times n_x},\; W\in\mathbb{R}^{(n_y+1)\times(n_x+1)}`,
      String.raw`\text{MATLAB }\leftrightarrow\text{ Python mapping: } A_{\text{MATLAB}}(i,j) = A_{\text{Py}}[j-1,\, i-1]`,
    ],
    numericalNotes: [
      'SHEL uses Herzfeld (2008) NVOE (Normal Velocity Outside of Elevation node) with NO external ghost halo: u(0,:) lies outside West eta(0,:) and u(nx,:) lies outside East eta(nx-1,:).',
      'Pressure gradients d(eta)/dx fall naturally on U-faces and divergences d(Hu)/dx fall naturally on T-cells with compact 2-point stencils.',
      'Only Coriolis requires 4-point cross-averaging between U and V faces.',
    ],
    codeRefs: [
      'src/matlab/model_handles/makecoordinates.m',
      'src/python/shel/model/grid/core.py',
      'src/wasm-engine/src/grid.rs',
    ],
    relatedIds: [
      'eq-continuity',
      'algo-coriolis-4pt',
      'bc-closed-noslip-freeslip',
      'recipe-rhseta-zero',
    ],
    stencilPreset: {
      property: 'waterlevel_continuity',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'algo-leapfrog-asselin',
    title: 'CTCS Leapfrog + Robert–Asselin Filter',
    category: 'algorithm',
    symbolLatex: String.raw`\phi^{n+1} = \phi^{n-1} + 2\Delta t\,\mathrm{RHS}(\phi^n, \phi^{n-1})`,
    staggerLocation: 'T',
    summary:
      'Second-order Centered-in-Time, Centered-in-Space (CTCS) explicit time integration paired with a Robert–Asselin filter to damp the leapfrog computational mode while preserving nearly neutral gravity-wave phase accuracy.',
    equationsLatex: [
      String.raw`\eta^{n+1} = \eta^{n-1} + 2\Delta t\,\mathrm{RHS}_\eta(\mathbf{u}^n, H^n)\,\cdot m_T, \qquad H^{n+1} = \eta^{n+1} + d`,
      String.raw`u^{n+1} = m_u\,\frac{u^{n-1}(H^{n-1}_L + H^{n-1}_R) + 4\Delta t\,\mathrm{RHS}_u}{H^{n+1}_L + H^{n+1}_R}`,
      String.raw`\tilde{\phi}^n = \phi^n + \frac{\nu_A}{2}\left(\phi^{n-1} - 2\phi^n + \phi^{n+1}\right)`,
    ],
    numericalNotes: [
      'Startup step uses forward Euler (dt_arg = dt, *_old = *) to bootstrap level n=1 from level n=0; subsequent steps leapfrog with dt_arg = 2*dt.',
      'Factor-of-4 cancellation: passing dt_arg = 2*dt into 2*dt_arg*RHSu gives 4*dt*RHSu, which balances the un-halved sum (H_L + H_R) = 2*H_u in both numerator and denominator.',
      'CRITICAL: H_old is cycled unfiltered (H_old = H) while eta_old, u_old, v_old receive the Asselin-filtered state.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeLeapfrog.m',
      'src/matlab/model_handles/ComputeTimeU_FT.m',
      'src/wasm-engine/src/stepper.rs',
    ],
    relatedIds: [
      'var-asselin-nu',
      'recipe-hold-unfiltered',
      'recipe-obc-order',
      'var-cfl',
    ],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'algo-flux-advection',
    title: 'Masked Flux-Form Conservative Momentum Advection',
    category: 'algorithm',
    symbolLatex: String.raw`A_u = -\frac{\partial (Huu)}{\partial x} - \frac{\partial (Huv)}{\partial y}`,
    staggerLocation: 'U',
    summary:
      'Centered conservative momentum flux divergence (Kantha & Clayson 2000) discretized on U/V faces with explicit neighbor face-mask weighting so momentum fluxes vanish cleanly at coastal boundaries.',
    equationsLatex: [
      String.raw`A_{u,x} = -\frac{1}{4\Delta x}\left[m_{u;i+\frac{3}{2},j}\left(u_{i+\frac{3}{2},j}+u_{i+\frac{1}{2},j}\right)^2 H_{i+1,j} - m_{u;i-\frac{1}{2},j}\left(u_{i+\frac{1}{2},j}+u_{i-\frac{1}{2},j}\right)^2 H_{i,j}\right]`,
      String.raw`A_{u,y} = -\frac{1}{16\Delta y}\left[m_{u;i+\frac{1}{2},j+1}\,\Sigma H_N\,\Sigma v_N\,(u_{j+1}+u_j) - m_{u;i+\frac{1}{2},j-1}\,\Sigma H_S\,\Sigma v_S\,(u_j+u_{j-1})\right]`,
    ],
    numericalNotes: [
      'Uses Kantha & Clayson flux form (NOT Arakawa & Lamb 1981 enstrophy-conserving advection).',
      'In the cross-stream term A_{u,y}, the 1/16 factor arises from (1/4) for 4-cell H average × (1/2) for 2-face v average × (1/2) for 2-face u average.',
      'Neighbor mask factors m_u(i+1/2, j±1) automatically zero tangential advection against no-slip coastal walls.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeSpaceU_CS.m',
      'src/python/shel/model/solvers/common/ministep.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: ['eq-momentum-u', 'eq-momentum-v', 'bc-closed-noslip-freeslip'],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'algo-viscosity-hold',
    title: 'Un-Averaged Cross-Stream H_old Conservative Viscosity',
    category: 'algorithm',
    symbolLatex: String.raw`\mathcal{D}_u = \nu\nabla\cdot\!\left(H^{n-1}\nabla u^{n-1}\right)`,
    staggerLocation: 'U',
    summary:
      'Time-lagged (n-1) conservative horizontal Laplacian viscosity matching MATLAB ComputeSpaceU_CS.m:76-84, including SHEL\'s signature un-averaged H_old depth indexing in the cross-stream viscous flux.',
    equationsLatex: [
      String.raw`\mathcal{D}_{u,x} = \frac{\nu}{\Delta x^2}\left[m_{u;i+\frac{3}{2},j}H^{n-1}_{i+1,j}\!\left(u^{n-1}_{i+\frac{3}{2},j}-u^{n-1}_{i+\frac{1}{2},j}\right) - m_{u;i-\frac{1}{2},j}H^{n-1}_{i,j}\!\left(u^{n-1}_{i+\frac{1}{2},j}-u^{n-1}_{i-\frac{1}{2},j}\right)\right]`,
      String.raw`\mathcal{D}_{u,y} = \frac{\nu}{\Delta y^2}\left[m_{u;i+\frac{1}{2},j+1}H^{n-1}_{i+1,j}\!\left(u^{n-1}_{i+\frac{1}{2},j+1}-u^{n-1}_{i+\frac{1}{2},j}\right) - m_{u;i+\frac{1}{2},j-1}H^{n-1}_{i+1,j-1}\!\left(u^{n-1}_{i+\frac{1}{2},j}-u^{n-1}_{i+\frac{1}{2},j-1}\right)\right]`,
    ],
    numericalNotes: [
      'Evaluated strictly at time level n-1 (u_old, H_old) because centered-in-time explicit diffusion is unstable in leapfrog.',
      'Signature MATLAB detail: the cross-stream y-diffusion uses un-averaged H_old(i+1,j) and H_old(i+1,j-1) rather than 4-point corner-averaged H_w; replicating this is required for <= 1e-12 parity.',
      'Neighbor masks m_u zero diffusive flux across dry walls in no-slip mode.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeSpaceU_CS.m',
      'src/python/shel/model/solvers/momentum/diffusion.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: ['var-nu', 'eq-momentum-u', 'recipe-hold-unfiltered', 'bc-closed-noslip-freeslip'],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'closed',
      boundaryMask: BOUNDARY_BIT.NORTH,
      wallSlip: 'noslip',
    },
  },
  {
    id: 'algo-coriolis-4pt',
    title: 'Unmasked 4-Point Coriolis Averaging (fouraverage_u)',
    category: 'algorithm',
    symbolLatex: String.raw`\mathrm{Cor}_{u;i+\frac{1}{2},j} = +f_{u}\,\bar{H}_{i+\frac{1}{2},j}\,\bar{v}^{4\mathrm{pt}}_{i+\frac{1}{2},j}`,
    staggerLocation: 'U',
    summary:
      'Transfers cross-velocity components between staggered U and V faces via an unweighted 4-point arithmetic average of the four surrounding orthogonal faces.',
    equationsLatex: [
      String.raw`\bar{v}^{4\mathrm{pt}}_{i+\frac{1}{2},j} = \frac{1}{4}\left(v_{i,j-\frac{1}{2}} + v_{i,j+\frac{1}{2}} + v_{i+1,j-\frac{1}{2}} + v_{i+1,j+\frac{1}{2}}\right)`,
      String.raw`\bar{u}^{4\mathrm{pt}}_{i,j+\frac{1}{2}} = \frac{1}{4}\left(u_{i-\frac{1}{2},j} + u_{i+\frac{1}{2},j} + u_{i-\frac{1}{2},j+1} + u_{i+\frac{1}{2},j+1}\right)`,
    ],
    numericalNotes: [
      'Uses an UNMASKED arithmetic denominator of 4 (land-masked faces simply hold v = 0), matching MATLAB fouraverage_u.m:4-9.',
      'Thesis erratum: swe-report.tex:171 prints a mask-weighted denominator that is NOT implemented in MATLAB.',
      'Multiplied by face-averaged depth H_u = 0.5*(H_i + H_{i+1}) to remain in conservative Hu flux form.',
    ],
    codeRefs: [
      'src/matlab/model_handles/fouraverage_u.m',
      'src/python/shel/model/solvers/common/ministep.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: ['var-f-beta', 'eq-geostrophic', 'eq-momentum-u', 'eq-momentum-v'],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'algo-bottom-limiter',
    title: 'Log-Law Bottom Friction & Non-Reversal Limiter',
    category: 'algorithm',
    symbolLatex: String.raw`\mathrm{RHS}_u^{\ast} = \begin{cases} \mathrm{RHS}_u - m_u\tau_{b,x}/\rho_0, & \text{if } (\mathrm{RHS}_u - m_u\tau_{b,x}/\rho_0)/\mathrm{RHS}_u > 0 \\ 0, & \text{otherwise} \end{cases}`,
    staggerLocation: 'U',
    summary:
      'Explicit quadratic bottom friction protection that clamps the tendency to zero whenever bottom drag would overshoot and reverse the sign of the net momentum tendency in a single step.',
    equationsLatex: [
      String.raw`S_u = C_D(H^{n-1}_u)\sqrt{(u^{n-1})^2 + (\bar{v}^{n-1})^2}\;u^{n-1}`,
      String.raw`\frac{\mathrm{RHS}_u - m_u S_u}{\mathrm{RHS}_u} \le 0 \;\Longrightarrow\; \mathrm{RHS}_u \leftarrow 0`,
    ],
    numericalNotes: [
      'Prevents explosive sawtooth oscillations in very shallow regions where quadratic drag becomes stiff relative to 2*dt.',
      'Matches MATLAB ComputeSpaceU_CS.m:105-108 and Python apply_nonreversing_bottomstress_limiter exactly.',
      'Points with RHS_u == 0 before friction remain 0.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeSpaceU_CS.m',
      'src/python/shel/model/solvers/momentum/friction.py',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: ['var-bottom-stress', 'eq-momentum-u', 'algo-wetting-drying'],
  },
  {
    id: 'algo-tracer-upwind',
    title: 'Upwind Face-Flux Tracer, Adaptive dttr & Running (u_a, v_a)',
    category: 'algorithm',
    symbolLatex: String.raw`\Delta t_{\mathrm{tr}} = \min\!\left(\max\!\left(\left\lfloor\left|\frac{H C}{\min(\mathrm{RHS}_C)\,\Delta t}\right|\right\rfloor, 1\right), 1000\right)\Delta t`,
    staggerLocation: 'T',
    summary:
      'Positivity-preserving forward-in-time upwind advection + centered diffusion tracer solver that accumulates running time-averaged velocities (u_a, v_a) and fires an adaptive tracer step every dttr seconds.',
    equationsLatex: [
      String.raw`F_{i+\frac{1}{2},j} = \frac{\bar{H}_{i+\frac{1}{2},j}}{\Delta x}\left[u^+_{i+\frac{1}{2},j}C_{i,j} - u^-_{i+\frac{1}{2},j}C_{i+1,j} + \frac{K}{\Delta x}(C_{i,j} - C_{i+1,j})\right]`,
      String.raw`u^+ = \frac{|u| + u}{2} \ge 0, \qquad u^- = \frac{|u| - u}{2} \ge 0`,
      String.raw`\mathrm{RHS}_{C;i,j} = m_{i,j}\left(m_{u;i-\frac{1}{2},j}F_{i-\frac{1}{2},j} - m_{u;i+\frac{1}{2},j}F_{i+\frac{1}{2},j} + m_{v;i,j-\frac{1}{2}}G_{i,j-\frac{1}{2}} - m_{v;i,j+\frac{1}{2}}G_{i,j+\frac{1}{2}}\right)`,
    ],
    numericalNotes: [
      'Because tracer velocities are much slower than gravity waves (|u| << sqrt(gH)), sub-stepping with adaptive dttr = N*dt avoids unnecessary tracer work while strictly maintaining C >= 0.',
      'Between tracer updates, hydrodynamic velocities are averaged into running accumulators (u_a, v_a) so tracer transport stays mass-consistent with the leaping barotropic flow.',
      'At open boundaries with nullgrad = false (MATLAB default), inflow enters at C_ext = 0 while outflow advects interior C out.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeTracer_FT.m',
      'src/matlab/model_handles/ComputeSpaceT_UP_U.m',
      'src/python/shel/model/solvers/tracer/core.py',
      'src/wasm-engine/src/tracer.rs',
    ],
    relatedIds: ['eq-tracer', 'var-tracer', 'var-k-diff'],
    stencilPreset: {
      property: 'tracer',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'algo-wetting-drying',
    title: 'Mass-Conserving Wetting & Drying Face Gating',
    category: 'algorithm',
    symbolLatex: String.raw`\text{wet}_u = \mathbf{1}\!\left[(H_L > H_{\mathrm{dry}} \wedge H_R > H_{\mathrm{dry}}) \;\vee\; \text{flooding}\right]`,
    staggerLocation: 'U',
    summary:
      'ROMS/Warner-style thin-film face-gating extension enabling coastal inundation, beach run-up, and intertidal drying while strictly preserving global water volume and non-negative depth H >= H_min.',
    equationsLatex: [
      String.raw`\text{Left dry } (H_L \le H_{\mathrm{dry}}),\;\text{Right wet } (H_R > H_{\mathrm{dry}}):\quad \text{allow flux iff }\;\eta_R > -d_L + H_{\mathrm{dry}}\;\wedge\; u_{i-\frac{1}{2},j} < 0`,
      String.raw`\text{Right dry } (H_R \le H_{\mathrm{dry}}),\;\text{Left wet } (H_L > H_{\mathrm{dry}}):\quad \text{allow flux iff }\;\eta_L > -d_R + H_{\mathrm{dry}}\;\wedge\; u_{i+\frac{1}{2},j} > 0`,
      String.raw`H_{i,j} \leftarrow \max\!\left(H_{i,j},\; H_{\min}\right)`,
    ],
    numericalNotes: [
      'Opt-in extension (wettingDrying.enabled = true); canonical SHEL parity runs keep it disabled.',
      'Blocks outflow from dry cells (preventing negative depths) while permitting gravity-driven flooding whenever an adjacent wet cell\'s free surface rises above the dry neighbor\'s bed elevation -d_dry + H_dry.',
      'Optional thin-film bottom drag ramp for H < dragRampDepth suppresses spurious bore ringing at the moving shoreline.',
    ],
    codeRefs: [
      'docs/wasm-lab/ARCHITECTURE.md',
      'src/wasm-engine/src/wetdry.rs',
    ],
    relatedIds: ['var-d', 'var-h', 'var-bottom-stress', 'eq-continuity'],
    stencilPreset: {
      property: 'waterlevel_continuity',
      topology: 'dry_wet',
      boundaryMask: BOUNDARY_BIT.EAST,
    },
  },

  // =========================================================================
  // 4. BOUNDARY CONDITIONS (7)
  // =========================================================================
  {
    id: 'bc-closed-noslip-freeslip',
    title: 'Closed Coastal Walls: No-Slip vs. Free-Slip',
    category: 'boundary_condition',
    symbolLatex: String.raw`\mathbf{u}\cdot\hat{\mathbf{n}} = 0,\quad \text{No-Slip: } u_t = 0 \;\;|\;\; \text{Free-Slip: } \frac{\partial u_t}{\partial n} = 0`,
    staggerLocation: 'U',
    summary:
      'Impermeable coastline boundary conditions enforcing zero normal volume transport across land-water faces, differing in whether tangential flow parallel to the wall is zeroed (no-slip, generating wall vorticity) or permitted to slide freely without wall shear (free-slip).',
    equationsLatex: [
      String.raw`\text{Null-flux (both):}\quad m_{u;i+\frac{1}{2},j} = m_{T;i,j}\,m_{T;i+1,j} = 0 \text{ on wall-normal faces}`,
      String.raw`\text{SHEL No-Slip (fillfields.m):}\quad m_{u;i,j}^{\text{noslip}} = m_{i,j+1}\,m_{i,j-1}\,m_{i-1,j+1}\,m_{i-1,j-1}`,
      String.raw`\text{Free-Slip:}\quad m_{u}^{\text{tangential}} = 1,\quad \left.\frac{\partial u}{\partial n}\right|_{\text{wall}} = 0`,
    ],
    numericalNotes: [
      'Both modes guarantee zero normal flux across walls, conserving total water volume and tracer mass identically.',
      'No-slip zeroes tangential neighbor velocity masks adjacent to walls (creating viscous boundary layers and conserving global zero-curl via Kelvin–Stokes in closed symmetric basins).',
      'Free-slip preserves tangential faces along the wall and zeroes cross-wall viscous shear, eliminating artificial coastal drag on coarse grids.',
    ],
    codeRefs: [
      'src/matlab/model_handles/fillfields.m',
      'src/wasm-engine/src/grid.rs',
      'src/wasm-engine/src/momentum.rs',
    ],
    relatedIds: [
      'algo-cgrid',
      'algo-viscosity-hold',
      'algo-flux-advection',
      'diag-curl',
    ],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'closed',
      boundaryMask: BOUNDARY_BIT.NORTH | BOUNDARY_BIT.EAST,
      wallSlip: 'noslip',
    },
  },
  {
    id: 'obc-radiative',
    title: 'GWE Sommerfeld Water-Level Radiation (radiatelevel)',
    category: 'boundary_condition',
    symbolLatex: String.raw`\frac{\partial \eta}{\partial t} + \sqrt{gH}\,\frac{\partial \eta}{\partial n} = 0`,
    staggerLocation: 'T',
    summary:
      'Gravity-Wave Explicit (GWE) Sommerfeld radiation boundary condition allowing outgoing barotropic surface waves to exit the computational domain at the local shallow-water phase speed c = sqrt(gH) with minimal reflection.',
    equationsLatex: [
      String.raw`\eta^{n+1}_{\text{bnd}} = m_{\text{face}}\left[\eta^{n-1}_{\text{bnd}} - \frac{2\Delta t}{\Delta n}\sqrt{g H^{n-1}_{\text{bnd}}}\left(\eta^{n-1}_{\text{bnd}} - \eta^{n-1}_{\text{int}}\right)\right]`,
      String.raw`H^{n+1}_{\text{bnd}} = \eta^{n+1}_{\text{bnd}} + d_{\text{bnd}}\quad \text{(unmasked, executed immediately!)}`,
    ],
    numericalNotes: [
      'Uses fixed local shallow-water celerity c = sqrt(g*H_old) — SHEL does NOT use Orlanski (1976) adaptive phase speed.',
      'The outward-normal difference (eta_bnd - eta_int) gives the SAME minus sign on all four sides (West, East, South, North).',
      'Masked by the staggered normal velocity face mask (mask_u / mask_v), NOT mask_t, and immediately refreshes H_new before momentum OBCs read it.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeOB_U.m',
      'src/python/shel/model/boundary_conditions/waterlevel/strategies.py',
      'src/wasm-engine/src/obc.rs',
    ],
    relatedIds: [
      'obc-flather',
      'recipe-rhseta-zero',
      'recipe-obc-order',
      'recipe-matlab-override',
    ],
    stencilPreset: {
      property: 'waterlevel_continuity',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.EAST,
      openBcScheme: 'radiative',
    },
  },
  {
    id: 'obc-flather',
    title: 'Flather Characteristic Normal Velocity OBC (gwe_flather)',
    category: 'boundary_condition',
    symbolLatex: String.raw`u_n^{n+1} = \pm\,m_{\text{face}}\sqrt{\frac{g}{H^{n+1}_{\text{bnd}}}}\left(\eta^{n+1}_{\text{bnd}} - \eta_{\text{ext}}\right) + u_{\text{ext}}`,
    staggerLocation: 'U',
    summary:
      'Riemann-characteristic radiation condition (Flather 1976) coupling boundary normal velocity directly to the newly updated free-surface anomaly and water depth, dramatically reducing spurious reflections and supporting external tidal forcing.',
    equationsLatex: [
      String.raw`\text{East } (i=M+1):\; u^{n+1}_{M+1,j} = +\,m_{u;M+1,j}\sqrt{\frac{g}{H^{n+1}_{M,j}}}\,\eta^{n+1}_{M,j}`,
      String.raw`\text{West } (i=1):\; u^{n+1}_{1,j} = -\,m_{u;1,j}\sqrt{\frac{g}{H^{n+1}_{1,j}}}\,\eta^{n+1}_{1,j}`,
      String.raw`\text{North } (j=N+1):\; v^{n+1}_{i,N+1} = +\,m_{v;i,N+1}\sqrt{\frac{g}{H^{n+1}_{i,N}}}\,\eta^{n+1}_{i,N},\qquad \text{South } (j=1):\; v^{n+1}_{i,1} = -\,m_{v;i,1}\sqrt{\frac{g}{H^{n+1}_{i,1}}}\,\eta^{n+1}_{i,1}`,
    ],
    numericalNotes: [
      'Outward normal sign is strictly +1 on East & North and -1 on West & South (an outgoing positive elevation wave pushes fluid outward!).',
      'Must execute AFTER radiatelevel has updated eta_new and refreshed H_new = eta_new + d.',
      'Canonical 2010 MATLAB uses passive Flather (eta_ext = 0, u_ext = 0); SHEL WASM extends it with optional harmonic external forcing eta_ext(t).',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeOB_U.m',
      'src/python/shel/model/boundary_conditions/momentum/strategies.py',
      'src/wasm-engine/src/obc.rs',
    ],
    relatedIds: [
      'obc-radiative',
      'recipe-flather-sign',
      'recipe-obc-order',
      'obc-tidal-forcing',
    ],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.EAST,
      openBcScheme: 'flather',
    },
  },
  {
    id: 'obc-neumann',
    title: 'Zero-Gradient Neumann Normal Velocity OBC (gwe_neumann)',
    category: 'boundary_condition',
    symbolLatex: String.raw`\left.\frac{\partial u_n}{\partial n}\right|_{\text{bnd}} = 0`,
    staggerLocation: 'U',
    summary:
      'Clamped zero-normal-gradient outflow condition copying the freshly updated adjacent interior normal velocity directly onto the outer boundary face.',
    equationsLatex: [
      String.raw`\text{West: } u^{n+1}_{1,j} = m_{u;1,j}\,u^{n+1}_{2,j}, \qquad \text{East: } u^{n+1}_{M+1,j} = m_{u;M+1,j}\,u^{n+1}_{M,j}`,
      String.raw`\text{South: } v^{n+1}_{i,1} = m_{v;i,1}\,v^{n+1}_{i,2}, \qquad \text{North: } v^{n+1}_{i,N+1} = m_{v;i,N+1}\,v^{n+1}_{i,N}`,
    ],
    numericalNotes: [
      'Mutually exclusive (elseif) with Flather inside ComputeOB_U.m:40-43.',
      'Reads freshly computed interior u_new / v_new from ComputeTimeU_FT rather than u_old.',
      'Allows steady uniform jets to exit smoothly without generating artificial pressure jumps, though waves reflect slightly more strongly than under Flather.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeOB_U.m',
      'src/python/shel/model/boundary_conditions/momentum/strategies.py',
      'src/wasm-engine/src/obc.rs',
    ],
    relatedIds: ['obc-flather', 'obc-radiative', 'obc-radiatetan'],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.WEST,
      openBcScheme: 'neumann',
    },
  },
  {
    id: 'obc-radiatetan',
    title: 'Tangential Velocity GWE Radiation (radiatetan)',
    category: 'boundary_condition',
    symbolLatex: String.raw`\frac{\partial (Hv_t)}{\partial t} + Hc\,\frac{\partial v_t}{\partial n} = 0`,
    staggerLocation: 'V',
    summary:
      'Radiative open-boundary update for the velocity component tangential to an open boundary strip (e.g., v along West/East open edges and u along South/North open edges).',
    equationsLatex: [
      String.raw`v^{n+1}_{1,j} = m_{v;1,j}\,\frac{v^{n-1}_{1,j}\!\left(H^{n-1}_{1,j}+H^{n-1}_{1,j-1}\right) - \left(H^{n-1}_{1,j}+H^{n-1}_{1,j-1}\right)\frac{2\Delta t}{\Delta x}\sqrt{g\frac{H^{n-1}_{1,j}+H^{n-1}_{1,j-1}}{2}}\left(v^{n-1}_{1,j}-v^{n-1}_{2,j}\right)}{H^{n+1}_{1,j}+H^{n+1}_{1,j-1}}`,
    ],
    numericalNotes: [
      'Updates interior tangential indices only (v(1 & M, 2:N) in Pass 2; u(2:M, 1 & N) in Pass 1), leaving corner normal faces untouched.',
      'Consumes freshly updated H_new from radiatelevel in its denominator.',
      'The old face depth weights both terms in the numerator. For constant depth this gives a radiation speed of sqrt(gH).',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeOB_U.m',
      'src/wasm-engine/src/obc.rs',
    ],
    relatedIds: ['obc-radiative', 'recipe-matlab-override', 'recipe-obc-order'],
    stencilPreset: {
      property: 'momentum_v',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.EAST,
      openBcScheme: 'radiatetan',
    },
  },
  {
    id: 'obc-sponge',
    title: 'Multi-Cell Sponge Relaxation Layer',
    category: 'boundary_condition',
    symbolLatex: String.raw`\phi^{n+1} \leftarrow \phi^{n+1} - \lambda(r)\left(\phi^{n+1} - \phi_{\text{ref}}\right)`,
    staggerLocation: 'T',
    summary:
      'Graduated absorbing zone of configurable cell width near an open boundary that smoothly damps outgoing perturbations toward a reference state, eliminating residual oblique-angle reflections.',
    equationsLatex: [
      String.raw`\lambda(k) = \gamma \left(1 - \frac{k}{W}\right)^2, \qquad k \in \{0, 1, \dots, W-1\}`,
      String.raw`\eta_{i,j}^{n+1} \leftarrow \left(1 - \lambda\right)\eta_{i,j}^{n+1} + \lambda\,\eta_{\mathrm{ext}}(t), \qquad \mathbf{u}^{n+1} \leftarrow \left(1 - \lambda\right)\mathbf{u}^{n+1}`,
    ],
    numericalNotes: [
      'A quadratic ramp from 0 at the interior edge (k = W) to gamma at the outer edge (k = 0) avoids creating an abrupt impedance step that would itself reflect waves.',
      'Listed as future work in the 2010 SHEL thesis and implemented in the WASM Laboratory as an optional per-side OBC enhancement.',
      'At corner overlaps (e.g., North + East sponge), the maximum or combined damping coefficient applies smoothly across both axes.',
    ],
    codeRefs: [
      'src/web-lab/src/contracts/scenario.ts',
      'src/wasm-engine/src/obc.rs',
    ],
    relatedIds: ['obc-radiative', 'obc-flather', 'obc-tidal-forcing'],
    stencilPreset: {
      property: 'waterlevel_continuity',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.NORTH | BOUNDARY_BIT.EAST,
      openBcScheme: 'sponge',
    },
  },
  {
    id: 'obc-tidal-forcing',
    title: 'External Tidal / Harmonic Surface Forcing (η_ext)',
    category: 'boundary_condition',
    symbolLatex: String.raw`\eta_{\mathrm{ext}}(t) = A\sin\!\left(\frac{2\pi t}{T} + \varphi_0\right)`,
    staggerLocation: 'T',
    summary:
      'Time-varying harmonic sea-surface boundary forcing (such as an M2 semidiurnal tide with T = 44,714 s) injected into Flather or sponge open boundaries to drive coastal tides and resonant harbor seiches.',
    equationsLatex: [
      String.raw`\eta_{\mathrm{ext}}(t) = A\sin\!\left(\omega t + \varphi_0\right), \qquad \omega = \frac{2\pi}{T}`,
      String.raw`u_n^{n+1} = \pm\sqrt{\frac{g}{H^{n+1}}}\left(\eta^{n+1} - \eta_{\mathrm{ext}}(t^{n+1})\right)`,
    ],
    numericalNotes: [
      'When paired with Flather normal velocity, incoming tidal waves enter cleanly while internally scattered waves simultaneously radiate back out without trapping.',
      'Default period T = 44,714 s corresponds to the principal lunar semidiurnal M2 constituent (12.42 hours).',
    ],
    codeRefs: [
      'src/web-lab/src/contracts/scenario.ts',
      'src/wasm-engine/src/obc.rs',
    ],
    relatedIds: ['obc-flather', 'obc-sponge', 'var-eta'],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.WEST,
      openBcScheme: 'flather',
    },
  },

  // =========================================================================
  // 5. DIAGNOSTICS (6)
  // =========================================================================
  {
    id: 'diag-curl',
    title: 'Relative Vorticity / Corner Curl (ζ_w)',
    category: 'diagnostic',
    symbolLatex: String.raw`\zeta_w = \frac{\partial v}{\partial x} - \frac{\partial u}{\partial y}`,
    units: '1/s',
    staggerLocation: 'W',
    summary:
      'Vertical component of the velocity curl measuring local solid-body fluid rotation rate (twice the angular velocity). Naturally staggered at Arakawa C-grid vorticity corners (W-points).',
    equationsLatex: [
      String.raw`\zeta_{i+\frac{1}{2},j+\frac{1}{2}} = \frac{v_{i+1,j+\frac{1}{2}} - v_{i,j+\frac{1}{2}}}{\Delta x} - \frac{u_{i+\frac{1}{2},j+1} - u_{i+\frac{1}{2},j}}{\Delta y}`,
    ],
    numericalNotes: [
      'Positive zeta indicates counterclockwise (cyclonic in Northern Hemisphere) spin; negative zeta indicates clockwise (anticyclonic) spin.',
      'By Kelvin–Stokes theorem, domain-integrated curl vanishes identically in closed domains with no-slip walls.',
      'Averaged from 4 surrounding W-corners onto T-cells for 2D visualization maps.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeDiagnostics.m',
      'src/wasm-engine/src/diagnostics.rs',
    ],
    relatedIds: ['diag-pv', 'diag-okubo-weiss', 'diag-shearrate', 'bc-closed-noslip-freeslip'],
  },
  {
    id: 'diag-shearrate',
    title: 'Shear Strain Rate (s_s)',
    category: 'diagnostic',
    symbolLatex: String.raw`s_s = \frac{\partial v}{\partial x} + \frac{\partial u}{\partial y}`,
    units: '1/s',
    staggerLocation: 'W',
    summary:
      'Off-diagonal component of the 2D horizontal rate-of-strain tensor measuring angular shearing deformation of fluid parcels. Colocated with relative vorticity on W-corners.',
    equationsLatex: [
      String.raw`s_{s;i+\frac{1}{2},j+\frac{1}{2}} = \frac{v_{i+1,j+\frac{1}{2}} - v_{i,j+\frac{1}{2}}}{\Delta x} + \frac{u_{i+\frac{1}{2},j+1} - u_{i+\frac{1}{2},j}}{\Delta y}`,
    ],
    numericalNotes: [
      'Combines with normal stretch strain s_n to give total squared strain S^2 = s_n^2 + s_s^2 in the Okubo–Weiss parameter.',
      'Highlights filamentation fronts and hyperbolic saddle zones around coherent vortices.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeDiagnostics.m',
      'src/wasm-engine/src/diagnostics.rs',
    ],
    relatedIds: ['diag-strechrate', 'diag-okubo-weiss', 'diag-curl'],
  },
  {
    id: 'diag-strechrate',
    title: 'Normal / Stretch Strain Rate (s_n)',
    category: 'diagnostic',
    symbolLatex: String.raw`s_n = \frac{\partial u}{\partial x} - \frac{\partial v}{\partial y}`,
    units: '1/s',
    staggerLocation: 'T',
    summary:
      'Diagonal deviatoric rate-of-strain component measuring pure stretching along one coordinate axis accompanied by compression along the orthogonal axis. Naturally centered on T-cells.',
    equationsLatex: [
      String.raw`s_{n;i,j} = \frac{u_{i+\frac{1}{2},j} - u_{i-\frac{1}{2},j}}{\Delta x} - \frac{v_{i,j+\frac{1}{2}} - v_{i,j-\frac{1}{2}}}{\Delta y}`,
    ],
    numericalNotes: [
      'Computed directly on T-cells from the same 4 surrounding normal faces used by horizontal divergence.',
      'Invariant under rotation only when paired with shear strain as S^2 = s_n^2 + s_s^2.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeDiagnostics.m',
      'src/wasm-engine/src/diagnostics.rs',
    ],
    relatedIds: ['diag-shearrate', 'diag-divergence', 'diag-okubo-weiss'],
  },
  {
    id: 'diag-divergence',
    title: 'Horizontal Flow Divergence (∇·u)',
    category: 'diagnostic',
    symbolLatex: String.raw`\delta = \frac{\partial u}{\partial x} + \frac{\partial v}{\partial y}`,
    units: '1/s',
    staggerLocation: 'T',
    summary:
      'Rate of horizontal area expansion of a water column. Strongly excited by surface gravity waves and coastal shoaling; vanishes for purely non-divergent geostrophic flow on an f-plane.',
    equationsLatex: [
      String.raw`\delta_{i,j} = \frac{u_{i+\frac{1}{2},j} - u_{i-\frac{1}{2},j}}{\Delta x} + \frac{v_{i,j+\frac{1}{2}} - v_{i,j-\frac{1}{2}}}{\Delta y}`,
    ],
    numericalNotes: [
      'In flat-bottom linearised shallow water, d(eta)/dt = -H_0 * delta, directly linking divergence to vertical sea-surface velocity.',
      'Included in SHEL\'s generalized Okubo–Weiss diagnostic (Aires formulation) to separate wave divergence from vortex rotation.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeDiagnostics.m',
      'src/wasm-engine/src/diagnostics.rs',
    ],
    relatedIds: ['eq-continuity', 'diag-strechrate', 'diag-okubo-weiss'],
  },
  {
    id: 'diag-okubo-weiss',
    title: 'Okubo–Weiss Parameter (OW)',
    category: 'diagnostic',
    symbolLatex: String.raw`\mathrm{OW} = s_n^2 + s_s^2 - \zeta^2`,
    units: '1/s^2',
    staggerLocation: 'T',
    summary:
      'Kinematic flow-topology partition distinguishing rotation-dominated coherent eddy cores (OW < 0, elliptic) from strain-dominated deformation/filamentation rings (OW > 0, hyperbolic).',
    equationsLatex: [
      String.raw`\mathrm{OW} = s_n^2 + s_s^2 - \zeta^2 \quad\left(\text{SHEL Aires variant includes } -\delta^2\right)`,
      String.raw`\mathrm{OW} < 0:\;\text{vortex core (elliptic)}, \qquad \mathrm{OW} > 0:\;\text{strain/saddle (hyperbolic)}`,
    ],
    numericalNotes: [
      'Used in the 2010 SHEL thesis (Weiss 1981; Isern-Fontanet et al. 2004) to objectively detect spurious elliptic boundary layers and partial gravity-wave reflections at open boundaries.',
      'Shear strain s_s and vorticity zeta are averaged from W-corners onto T-cells before combining with T-centered s_n.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeDiagnostics.m',
      'src/wasm-engine/src/diagnostics.rs',
    ],
    relatedIds: ['diag-curl', 'diag-shearrate', 'diag-strechrate', 'diag-divergence'],
  },
  {
    id: 'diag-pv',
    title: 'Barotropic Potential Vorticity (q)',
    category: 'diagnostic',
    symbolLatex: String.raw`q = \frac{\zeta + f}{H}`,
    units: '1/(m·s)',
    staggerLocation: 'T',
    summary:
      'Ratio of absolute vorticity (relative curl plus planetary f) to total water-column thickness H. Acts as a dynamical tracer conserved along inviscid shallow-water trajectories.',
    equationsLatex: [
      String.raw`q_{i,j} = \frac{\bar{\zeta}_{i,j} + f_{i,j}}{H_{i,j}}`,
    ],
    numericalNotes: [
      'Steers barotropic currents along contours of f/H (geostrophic contours) over seamounts and continental slopes.',
      'Watch MATLAB computePotentialVorticity_w.m:36-47 which flips compass comments relative to makecoordinates.m.',
    ],
    codeRefs: [
      'src/matlab/model_handles/computePotentialVorticity_w.m',
      'src/wasm-engine/src/diagnostics.rs',
    ],
    relatedIds: ['eq-pv', 'diag-curl', 'var-f-beta', 'var-h'],
  },

  // =========================================================================
  // 6. SHEL SECRET RECIPES (5)
  // =========================================================================
  {
    id: 'recipe-rhseta-zero',
    title: 'Secret Recipe #1: RHSeta == 0 on Open Boundary T-Strips',
    category: 'secret_recipe',
    symbolLatex: String.raw`\mathrm{RHS}_{\eta}\big|_{\partial\Omega_{\mathrm{open}}} \equiv 0`,
    staggerLocation: 'T',
    summary:
      'In canonical SHEL, continuity divergence is NEVER evaluated on open-boundary T-cell strips (ComputeContinuity.m:18 updates only 2:M-1, 2:N-1). This silently couples to ring-1 momentum before OBCs execute!',
    equationsLatex: [
      String.raw`\eta^{n+1}_{\text{bnd},\text{pre-OB}} = \eta^{n-1}_{\text{bnd}} + 2\Delta t\cdot 0 = \eta^{n-1}_{\text{bnd}} \;\Longrightarrow\; H^{n+1}_{\text{bnd},\text{pre-OB}} = H^{n-1}_{\text{bnd}}`,
      String.raw`u^{n+1}_{\text{ring-1}} = \frac{u^{n-1}(H^{n-1}_{\text{bnd}} + H^{n-1}_{\text{int}}) + 4\Delta t\,\mathrm{RHS}_u}{H^{n-1}_{\text{bnd}} + H^{n+1}_{\text{int}}}`,
    ],
    numericalNotes: [
      'Because ComputeTimeU_FT updates interior velocities BEFORE ComputeOB_U updates boundary eta, ring-1 faces divide by pre-OB H_new(bnd) == H_old(bnd).',
      'If a port mistakenly computes continuity on the outer open T-ring, ring-1 velocities receive the wrong denominator depth and diverge from MATLAB even if radiatelevel overwrites boundary eta later!',
      'Closed all-water walls (no-slip / free-slip without land cells) still compute continuity so closed domains conserve volume.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeContinuity.m',
      'src/python/shel/model/solvers/waterlevel/continuity.py',
      'src/wasm-engine/src/continuity.rs',
    ],
    relatedIds: ['eq-continuity', 'obc-radiative', 'recipe-obc-order'],
    stencilPreset: {
      property: 'waterlevel_continuity',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.NORTH | BOUNDARY_BIT.EAST,
      openBcScheme: 'radiative',
    },
  },
  {
    id: 'recipe-obc-order',
    title: 'Secret Recipe #2: Mandatory η → refresh H_new → Momentum OBC Order & Corner Pass',
    category: 'secret_recipe',
    symbolLatex: String.raw`\eta_{\text{bnd}}^{n+1} \;\longrightarrow\; H_{\text{bnd}}^{n+1} = \eta_{\text{bnd}}^{n+1} + d \;\longrightarrow\; u_{n,\text{bnd}}^{n+1},\; v_{t,\text{bnd}}^{n+1}`,
    staggerLocation: 'T',
    summary:
      'Every open-boundary pass MUST execute water-level radiation first, immediately refresh H_new = eta_new + d (unmasked!), and only then evaluate Flather/Neumann normal velocity and radiatetan tangential velocity.',
    equationsLatex: [
      String.raw`\text{Pass 1 (South/North):}\; \mathrm{ComputeOB\_U}(\text{transposed},\,2\Delta t,\,\Delta y) \;\to\; \text{updates S/N + 4 corners}`,
      String.raw`\text{Pass 2 (West/East):}\; \mathrm{ComputeOB\_U}(\text{normal},\,2\Delta t,\,\Delta x) \;\to\; \text{OVERWRITES 4 corners from }\eta^{n-1}, H^{n-1}`,
    ],
    numericalNotes: [
      'Splitting momentum BCs and elevation BCs into independent strategies with momentum running first breaks Flather and radiatetan because they read stale pre-OB eta_new and H_new.',
      'In multi-side open corners (e.g., N+E or all 4 sides), Pass 2 (West/East) overwrites the 4 corner T-cells using un-mutated eta_old and H_old, never Pass 1\'s intermediate eta_new.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeLeapfrog.m',
      'src/matlab/model_handles/ComputeOB_U.m',
      'src/wasm-engine/src/obc.rs',
    ],
    relatedIds: ['obc-radiative', 'obc-flather', 'obc-radiatetan', 'recipe-rhseta-zero'],
    stencilPreset: {
      property: 'waterlevel_continuity',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.NORTH | BOUNDARY_BIT.EAST | BOUNDARY_BIT.SOUTH | BOUNDARY_BIT.WEST,
      openBcScheme: 'radiative',
    },
  },
  {
    id: 'recipe-flather-sign',
    title: 'Secret Recipe #3: Eastern Flather Sign Convention (+√(g/H)) & 2010 Thesis Erratum',
    category: 'secret_recipe',
    symbolLatex: String.raw`u^{n+1}_{\text{East}} = +\sqrt{\frac{g}{H^{n+1}}}\,\eta^{n+1},\qquad u^{n+1}_{\text{West}} = -\sqrt{\frac{g}{H^{n+1}}}\,\eta^{n+1}`,
    staggerLocation: 'U',
    summary:
      'Outward-propagating positive sea-surface waves carry fluid OUT of the domain: +x on East, -x on West, +y on North, -y on South. The 2010 thesis text (swe-report.tex:279) contains a famous typo printing a minus sign on the East boundary!',
    equationsLatex: [
      String.raw`\text{Canonical SHEL sign vector:}\quad s_{\text{West}} = -1,\;\; s_{\text{East}} = +1,\;\; s_{\text{South}} = -1,\;\; s_{\text{North}} = +1`,
      String.raw`\text{Check: } \eta > 0 \text{ at East } \implies u_{\text{East}} > 0 \text{ (outward flux +x)};\quad \eta > 0 \text{ at West } \implies u_{\text{West}} < 0 \text{ (outward flux -x)}`,
    ],
    numericalNotes: [
      'MATLAB ComputeOB_U.m:37 uses [-1*ones(1,N); ones(1,N)] — row 1 (West, i=1) gets -1 and row M+1 (East, i=M+1) gets +1.',
      'Beware: ComputeOB_U.m:26 also has a misleading comment calling row 1 "Eastern" and row M "Western" (swapped!). Always verify against outward unit normal n_hat.',
      'Reversing the East sign turns a radiative outflow boundary into a runaway energy-injecting instability!',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeOB_U.m',
      'src/wasm-engine/src/obc.rs',
    ],
    relatedIds: ['obc-flather', 'recipe-obc-order', 'recipe-matlab-override'],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.EAST,
      openBcScheme: 'flather',
    },
  },
  {
    id: 'recipe-hold-unfiltered',
    title: 'Secret Recipe #4: Why H_old Is Unfiltered While η_old Is Asselin-Filtered',
    category: 'secret_recipe',
    symbolLatex: String.raw`\eta_{\text{old}} \leftarrow \tilde{\eta}^n,\qquad H_{\text{old}} \leftarrow H^n = d + \eta^n \neq d + \tilde{\eta}^n`,
    staggerLocation: 'T',
    summary:
      'At the end of every leapfrog step (ComputeLeapfrog.m:78-93), the Robert–Asselin filter smooths eta, u, and v before shifting them to *_old, whereas H_old receives the raw UNFILTERED H from time level n.',
    equationsLatex: [
      String.raw`\eta_{\text{old}} = \eta^n + \frac{\gamma}{2}(\eta^{n-1} - 2\eta^n + \eta^{n+1}), \qquad H_{\text{old}} = H^n\;\text{(no filter!)}`,
      String.raw`\eta \leftarrow \eta^{n+1}, \qquad H \leftarrow H^{n+1} = d + \eta^{n+1}`,
    ],
    numericalNotes: [
      'Filtering H alongside eta (or recomputing H_old = eta_old + d after filtering) introduces an O(gamma * dt^2) discrepancy in momentum time-stepping, viscosity, bottom stress, and radiatelevel phase speed.',
      'Exact machine-precision parity (L2_rel <= 1e-12) against MATLAB/Octave golden snapshots strictly requires keeping H_old unfiltered.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeLeapfrog.m',
      'src/wasm-engine/src/stepper.rs',
    ],
    relatedIds: ['var-asselin-nu', 'algo-leapfrog-asselin', 'var-h', 'algo-viscosity-hold'],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'recipe-matlab-override',
    title: 'Secret Recipe #5: MATLAB ComputeOB_U Override & radiatetan Quirk',
    category: 'secret_recipe',
    symbolLatex: String.raw`\text{flather}=0,\;\; \text{neumann}=0,\;\; \text{radiatetan}=0,\;\; \text{radiatelevel}=1`,
    staggerLocation: 'U',
    summary:
      'Two hidden quirks in canonical 2010 MATLAB ComputeOB_U.m: hardcoded lines 19–22 override all OBC flags to radiatelevel-only on every step, and radiatetan omits a 2*H_bar factor in its numerator radiation flux.',
    equationsLatex: [
      String.raw`\text{ComputeOB\_U.m:48-52:}\quad v^{n+1} = m_v\,\frac{v^{n-1}(2\bar{H}^{n-1}) - \frac{2\Delta t}{\Delta x}\sqrt{g\bar{H}^{n-1}}(v^{n-1}_{\text{bnd}} - v^{n-1}_{\text{int}})}{2\bar{H}^{n+1}}`,
    ],
    numericalNotes: [
      'In canonical MATLAB parity benchmarks (IC-B, IC-G), ONLY radiatelevel runs while boundary normal/tangential velocities remain frozen at u0/v0 (or 0 on closed walls).',
      'In the SHEL WASM Numerical Laboratory, you can toggle freely between canonical MATLAB mode and interactive per-side Flather / Neumann / radiatetan / Sponge schemes.',
      'The live WASM solver restores the old face depth in the radiation term when tangential radiation is enabled.',
    ],
    codeRefs: [
      'src/matlab/model_handles/ComputeOB_U.m',
      'src/wasm-engine/src/obc.rs',
    ],
    relatedIds: ['obc-radiative', 'obc-radiatetan', 'obc-flather', 'recipe-flather-sign'],
    stencilPreset: {
      property: 'momentum_v',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.EAST,
      openBcScheme: 'radiatetan',
    },
  },

  // =========================================================================
  // 7. 2026 NUMERICAL EXTENSIONS & SECRET RECIPES (10)
  // =========================================================================
  {
    id: 'eq-two-layer-baroclinic',
    title: 'Two-Layer (2.5D) Baroclinic Shallow-Water Equations',
    category: 'equation',
    symbolLatex: String.raw`g' = g\frac{\rho_2 - \rho_1}{\rho_2},\quad c_1 = \sqrt{g'\frac{H_1 H_2}{H_1 + H_2}}`,
    units: 'm/s^2',
    staggerLocation: 'T',
    summary:
      'Two immiscible hydrostatic layers of densities rho_1 < rho_2 coupled through free-surface elevation eta_1 and upward-positive pycnocline displacement eta_2. Captures internal Kelvin/gravity waves, vertical shear, and barotropic/baroclinic energy partitioning.',
    equationsLatex: [
      String.raw`H_1 = H_{1,0} + \eta_1 - \eta_2, \qquad H_2 = H_{2,0} + \eta_2, \qquad \frac{\partial H_k}{\partial t} + \nabla\cdot(H_k \mathbf{u}_k) = 0`,
      String.raw`\frac{\partial \mathbf{u}_1}{\partial t} + (\mathbf{u}_1\cdot\nabla)\mathbf{u}_1 + f\hat{\mathbf{k}}\times\mathbf{u}_1 = -g\nabla\eta_1 + \nu\nabla^2\mathbf{u}_1 + \frac{\boldsymbol{\tau}_w}{\rho_1 H_1} - r_i\frac{\mathbf{u}_1 - \mathbf{u}_2}{H_1}`,
      String.raw`\frac{\partial \mathbf{u}_2}{\partial t} + (\mathbf{u}_2\cdot\nabla)\mathbf{u}_2 + f\hat{\mathbf{k}}\times\mathbf{u}_2 = -g\frac{\rho_1}{\rho_2}\nabla\eta_1 - g'\nabla\eta_2 + \nu\nabla^2\mathbf{u}_2 + r_i\frac{\mathbf{u}_1 - \mathbf{u}_2}{H_2} - r_b\frac{\mathbf{u}_2}{H_2}`,
      String.raw`L_{R1} = \frac{c_1}{|f_0|}, \qquad \mathrm{APE}_{\text{BT}} = \frac{1}{2}\rho_1 g \iint \eta_1^2\,dA, \qquad \mathrm{APE}_{\text{BC}} = \frac{1}{2}\rho_2 g' \iint \eta_2^2\,dA`,
    ],
    numericalNotes: [
      'Integrated with RK2 (Heun) to prevent two-layer Leapfrog computational-mode coupling between eta_1 and eta_2.',
      'Explicit CFL stability is still constrained by the fast barotropic mode c_0 = sqrt(g(H_1 + H_2)), even though internal waves travel 30-50x slower at c_1.',
      'Open boundaries radiate layer 1 and layer 2 independently using characteristic speeds c_0 and c_1.',
    ],
    codeRefs: ['src/wasm-engine/src/two_layer.rs', 'docs/markdown/swe-part4-extensions.md'],
    relatedIds: ['eq-continuity', 'eq-momentum-u', 'eq-energy', 'var-f-beta', 'obc-flather'],
  },
  {
    id: 'algo-biharmonic-viscosity',
    title: 'Biharmonic Hyperviscosity (−ν₄ H ∇⁴ u)',
    category: 'algorithm',
    symbolLatex: String.raw`-\nu_4 H \nabla_h^4 \mathbf{u},\quad \nu_4 = \frac{1}{4}\nu\,\Delta x\,\Delta y`,
    units: 'm^4/s',
    staggerLocation: 'U',
    summary:
      'Fourth-order scale-selective horizontal friction that damps Fourier modes as k^4 instead of Laplacian k^2, removing grid-scale 2*dx noise while keeping resolved mesoscale and island-wake vortices sharp.',
    equationsLatex: [
      String.raw`\left.\frac{\partial (Hu)}{\partial t}\right|_{\text{biharm}} = -\nu_4 H_u \nabla_h^2\!\left(\nabla_h^2 u^{n-1}\right), \qquad \nu_4 = \frac{1}{4}\,\nu\,\Delta x\,\Delta y`,
      String.raw`\frac{\tau_{\text{biharm}}(k)}{\tau_{\text{lap}}(k)} = \frac{4}{(k\Delta x)^2} \implies 4\times \text{less damping at } 4\Delta x,\; 16\times \text{less at } 8\Delta x`,
    ],
    numericalNotes: [
      'Scaling nu_4 = 0.25 * nu * dx * dy matches Laplacian damping at the Nyquist wavenumber k = pi/dx so a single viscosity slider controls grid-scale stability.',
      'Evaluated at time level n-1 (u_old, H_old) in Leapfrog for unconditional diffusive stability below the viscous limit.',
      'Pair with noslipWallStress = true in island-wake runs so solid boundaries still inject boundary-layer vorticity sheets.',
    ],
    codeRefs: ['src/wasm-engine/src/momentum.rs', 'docs/markdown/swe-part4-extensions.md'],
    relatedIds: ['var-nu', 'algo-viscosity-hold', 'recipe-noslip-wall-shear', 'eq-momentum-u'],
  },
  {
    id: 'algo-tvd-mc-tracer',
    title: '2nd-Order MUSCL-TVD Passive Tracer Advection (MC + SSP-RK2)',
    category: 'algorithm',
    symbolLatex: String.raw`C_{i+\frac{1}{2}} = C_i + \frac{1}{2}\psi_{\text{MC}}(\Delta_-, \Delta_+)`,
    units: 'conc',
    staggerLocation: 'T',
    summary:
      'Total-Variation-Diminishing 2nd-order finite-volume tracer transport using van Leer Monotonized Central (MC) slope limiting and SSP-RK2 time stepping. Cuts numerical diffusion ~10x relative to 1st-order upwind while remaining strictly non-negative and mass-conserving.',
    equationsLatex: [
      String.raw`\psi_{\text{MC}}(\Delta_-, \Delta_+) = \begin{cases} \operatorname{sgn}(\Delta_+)\min\!\left(2|\Delta_-|,\; 2|\Delta_+|,\; \dfrac{|\Delta_-|+|\Delta_+|}{2}\right), & \Delta_-\Delta_+ > 0 \\ 0, & \Delta_-\Delta_+ \le 0 \end{cases}`,
      String.raw`C^* = C^n + \frac{\Delta t_s}{H}\mathcal{L}(C^n), \qquad C^{n+1} = \frac{1}{2}C^n + \frac{1}{2}\!\left(C^* + \frac{\Delta t_s}{H}\mathcal{L}(C^*)\right)`,
      String.raw`K_{\text{num}}^{\text{upwind}} = \frac{1}{2}|u|\Delta x\,(1 - \mathrm{CFL}_u) \gg K_{\text{num}}^{\text{TVD-MC}}`,
    ],
    numericalNotes: [
      'Drops gracefully to 1st-order upwind wherever the far-upwind stencil cell is land or out of bounds, preventing coastline overshoot.',
      'Automatically sub-steps whenever (|u|/dx + |v|/dy + 2K(dx^-2 + dy^-2)) * dt > 0.35 for strict positivity (0 <= C <= C_max).',
      'Default for all interactive runs; switch to adaptiveDttr = true + upwind_first only for 2010 MATLAB T-FT parity.',
    ],
    codeRefs: ['src/wasm-engine/src/tracer.rs', 'docs/markdown/swe-part4-extensions.md'],
    relatedIds: ['eq-tracer', 'var-tracer', 'var-k-diff', 'algo-tracer-upwind'],
    stencilPreset: {
      property: 'tracer',
      topology: 'inner',
      boundaryMask: BOUNDARY_BIT.NONE,
    },
  },
  {
    id: 'algo-fv-godunov-hll',
    title: 'Finite-Volume Godunov SWE (MUSCL–Audusse–HLL / Rusanov)',
    category: 'algorithm',
    symbolLatex: String.raw`\frac{\partial \mathbf{U}}{\partial t} + \frac{\partial \mathbf{F}(\mathbf{U})}{\partial x} + \frac{\partial \mathbf{G}(\mathbf{U})}{\partial y} = \mathbf{S}`,
    units: 'm^2/s^2',
    staggerLocation: 'T',
    summary:
      'Collocated shock-capturing finite-volume solver for dam breaks, bores, and dry-bed run-up (Fr >= 0.5). Combines MUSCL-minmod reconstruction, Audusse hydrostatic well-balancing over variable topography, HLL or Rusanov Riemann fluxes, and SSP-RK2.',
    equationsLatex: [
      String.raw`z_b^* = \max(z_{b,L}, z_{b,R}), \qquad H_L^* = \max(0,\, \eta_L - z_b^*), \qquad H_R^* = \max(0,\, \eta_R - z_b^*)`,
      String.raw`\mathbf{F}_{\text{HLL}} = \frac{s_R \mathbf{F}_L - s_L \mathbf{F}_R + s_L s_R (\mathbf{U}_R^* - \mathbf{U}_L^*)}{s_R - s_L} \quad (s_L < 0 < s_R)`,
    ],
    numericalNotes: [
      'Audusse hydrostatic reconstruction preserves a lake at rest over arbitrary bathymetry to <= 1e-14 while guaranteeing H* >= 0.',
      'HLL resolves contact/bore fronts more sharply than Rusanov (Local Lax-Friedrichs) at similar cost.',
      'See Secret Recipe #7: avoid HLL for low-Froude (Fr << 0.1) vortical wakes where wave-speed dissipation c >> U_0 over-damps eddies.',
    ],
    codeRefs: ['src/wasm-engine/src/fv_riemann.rs', 'docs/markdown/swe-part4-extensions.md'],
    relatedIds: ['var-froude', 'algo-wetting-drying', 'recipe-low-froude-hll', 'eq-continuity'],
  },
  {
    id: 'algo-spectral-dispersion',
    title: 'Arakawa A/B/C/D Dispersion & von Neumann Amplification',
    category: 'algorithm',
    symbolLatex: String.raw`\omega_C^2(k) = f^2\cos^2\!\left(\frac{k\Delta x}{2}\right) + \frac{4gH_0}{\Delta x^2}\sin^2\!\left(\frac{k\Delta x}{2}\right)`,
    units: 'rad/s',
    staggerLocation: 'scalar',
    summary:
      'Analytical Fourier-mode dispersion and stability diagnostics comparing unstaggered (A) and staggered (B, C, D) grids alongside Leapfrog/Asselin and RK2 amplification factors |G(k*dx)|.',
    equationsLatex: [
      String.raw`\omega_C^2(k) = f^2\cos^2\!\left(\frac{k\Delta x}{2}\right) + \frac{4gH_0}{\Delta x^2}\sin^2\!\left(\frac{k\Delta x}{2}\right)`,
      String.raw`G^2 + (2i\sigma - \nu_A)G - (1 - \nu_A) = 0, \qquad \sigma = \omega\Delta t`,
    ],
    numericalNotes: [
      'The C-grid avoids the A-grid 2*dx stationary checkerboard mode (sin(k*dx) = 0 at k*dx = pi) whenever the Rossby radius is resolved (L_R / dx > 2).',
      'When L_R / dx < 1 (coarse deep-ocean grids), the B-grid represents geostrophic adjustment more accurately than the C-grid.',
      'Interactive curves are plotted live in the Dispersion Lab workspace.',
    ],
    codeRefs: [
      'src/web-lab/src/features/dispersion-lab/spectralMath.ts',
      'docs/markdown/swe-part4-extensions.md',
    ],
    relatedIds: ['algo-cgrid', 'algo-leapfrog-asselin', 'var-cfl', 'var-asselin-nu'],
  },
  {
    id: 'algo-rk4-drifters',
    title: 'Staggered C-Grid Bilinear RK4 Lagrangian Drifters',
    category: 'algorithm',
    symbolLatex: String.raw`\frac{d\mathbf{x}_p}{dt} = \mathbf{u}(\mathbf{x}_p, t)`,
    units: 'm',
    staggerLocation: 'scalar',
    summary:
      '4th-order Runge-Kutta particle advection directly on staggered C-grid velocity arrays u[ny, nx+1] and v[ny+1, nx], sampling local Okubo-Weiss W to distinguish coherent elliptic vortex trapping from hyperbolic filament stretching.',
    equationsLatex: [
      String.raw`\mathbf{x}^{n+1} = \mathbf{x}^n + \frac{\Delta t}{6}\left(\mathbf{k}_1 + 2\mathbf{k}_2 + 2\mathbf{k}_3 + \mathbf{k}_4\right)`,
      String.raw`u(x,y) = \mathrm{bilinear}\!\left(u_{j,i+\frac{1}{2}}\right), \qquad v(x,y) = \mathrm{bilinear}\!\left(v_{j+\frac{1}{2},i}\right)`,
    ],
    numericalNotes: [
      'Interpolating directly on U-faces and V-faces preserves sharp sub-cell shear and avoids the extra smoothing introduced by pre-averaging to T-cells.',
      'Drifters crossing masked land cells are clamped back to the last valid wet coordinate.',
    ],
    codeRefs: ['src/wasm-engine/src/drifters.rs', 'docs/markdown/swe-part4-extensions.md'],
    relatedIds: ['diag-okubo-weiss', 'algo-cgrid', 'var-u', 'var-v'],
  },
  {
    id: 'obc-inflow-geostrophic',
    title: 'Active Geostrophic Inflow / Outflow OBC & Periodic E/W Wrap',
    category: 'boundary_condition',
    symbolLatex: String.raw`u_{\text{E/W}} = U_0 \pm \sqrt{\frac{g}{H}}\,(\eta_{\text{int}} - \eta_{\text{geo}}(y))`,
    units: 'm/s',
    staggerLocation: 'U',
    summary:
      'Active characteristic Flather boundary condition relaxing toward a steady background jet (U_0, V_0) in cross-channel geostrophic balance eta_geo(y), sustaining island wakes indefinitely while radiating outgoing gravity waves cleanly.',
    equationsLatex: [
      String.raw`u_{\text{west}} = U_0 - \sqrt{\frac{g}{H}}\left(\eta_{\text{int}} - \eta_{\text{geo}}(y)\right), \qquad u_{\text{east}} = U_0 + \sqrt{\frac{g}{H}}\left(\eta_{\text{int}} - \eta_{\text{geo}}(y)\right)`,
      String.raw`\eta_{\text{geo}}(y) = -\frac{U_0}{g}\left(f_0 (y - y_c) + \frac{1}{2}\beta (y - y_c)^2\right)`,
    ],
    numericalNotes: [
      'Passive Flather relaxes toward (u_ext, eta_ext) = (0, 0), causing steady channel jets to decay within one gravity-wave transit.',
      'Optional cosine sponge layers w(s) = 0.5 * gamma * (1 + cos(pi * s)) relax toward (U_0, eta_geo(y)) near inflow/outflow strips.',
      'Periodic E/W channels copy eta, u, and v wrap-around strips directly for equatorial and coastal Kelvin waveguide benchmarks.',
    ],
    codeRefs: ['src/wasm-engine/src/forcing_presets.rs', 'docs/markdown/swe-part4-extensions.md'],
    relatedIds: ['obc-flather', 'obc-sponge', 'eq-geostrophic', 'recipe-flather-sign'],
  },
  {
    id: 'diag-rhs-force-balance',
    title: 'Exact 6-Term Momentum RHS Force-Balance Decomposition',
    category: 'diagnostic',
    symbolLatex: String.raw`\sum_{k=1}^{6}\mathrm{RHS}_k \equiv \mathrm{RHS}_{\text{total}},\quad \varepsilon_{\text{geo}} = \frac{\|\mathbf{a}_{\text{pg}}+\mathbf{a}_{\text{cor}}\|}{\|\mathbf{a}_{\text{pg}}\|+\|\mathbf{a}_{\text{cor}}\|}`,
    units: 'm/s^2',
    staggerLocation: 'T',
    summary:
      'Exact algebraic decomposition of the discrete C-grid momentum tendency into pressure gradient, advection, viscosity, Coriolis, wind stress, and bottom drag (to <= 1e-14), plus geostrophic residual and local Rossby number maps.',
    equationsLatex: [
      String.raw`\mathrm{RHS}_{\text{pg}} + \mathrm{RHS}_{\text{adv}} + \mathrm{RHS}_{\text{visc}} + \mathrm{RHS}_{\text{cor}} + \mathrm{RHS}_{\text{wind}} + \mathrm{RHS}_{\text{bot}} \equiv \mathrm{RHS}_{\text{total}}`,
      String.raw`\varepsilon_{\text{geo}} = \frac{\|\mathbf{a}_{\text{pg}} + \mathbf{a}_{\text{cor}}\|}{\|\mathbf{a}_{\text{pg}}\| + \|\mathbf{a}_{\text{cor}}\| + \epsilon}, \qquad \mathrm{Ro}_{\text{loc}} = \frac{\|\mathbf{a}_{\text{adv}}\|}{\|\mathbf{a}_{\text{cor}}\| + \epsilon}`,
    ],
    numericalNotes: [
      'Zero allocation and zero runtime overhead when disabled in Live Lab.',
      'Because log-law bottom drag uses a nonlinear non-reversing limiter, RHS_bot is captured as the exact post-limiter delta (RHS_after - RHS_before).',
    ],
    codeRefs: ['src/wasm-engine/src/rhs_diagnostics.rs', 'docs/markdown/swe-part4-extensions.md'],
    relatedIds: ['eq-momentum-u', 'eq-geostrophic', 'algo-bottom-limiter', 'diag-curl'],
  },
  {
    id: 'recipe-noslip-wall-shear',
    title: 'Secret Recipe #6: True No-Slip Wall Shear Stress vs. Legacy Masked Stencil',
    category: 'secret_recipe',
    symbolLatex: String.raw`\left.\frac{\partial(Hu)}{\partial t}\right|_{\text{wall}} = -\frac{\nu H_{u,\text{wet}}}{\Delta y^2} u^{n-1}_{j,i}`,
    staggerLocation: 'U',
    summary:
      'Legacy MATLAB ComputeSpaceU_CS.m multiplies cross-stream diffusive fluxes by neighbor mask mu[j+-1,i], which zeroes wall shear stress next to islands (turning no-slip into free-slip) to avoid reading land depth d = -99 m. Enabling noslipWallStress applies true Dirichlet u_wall = 0 drag using positive wet depth H_{u,wet}.',
    equationsLatex: [
      String.raw`\text{Legacy: } \tau_{y,\text{wall}} = \nu\,\underbrace{m_{u;j-1,i}}_{=0}\,H^{n-1}_{j-1,i}\,\frac{u_{j,i}-u_{j-1,i}}{\Delta y} \equiv 0`,
      String.raw`\text{True No-Slip: } \left.\frac{\partial(Hu)}{\partial t}\right|_{\text{wall}} = -\frac{\nu\,H_{u,\text{wet}}}{\Delta y^2}\,u^{n-1}_{j,i}, \qquad H_{u,\text{wet}} = \max\!\left(0,\frac{H^{n-1}_{j,i}+H^{n-1}_{j,i-1}}{2}\right)`,
    ],
    numericalNotes: [
      'Never multiply by the land cell H_old = -99 m: that reverses the sign of friction and triggers immediate instability.',
      'Essential for authentic Von Karman boundary-layer separation behind islands and headlands; paired with biharmonic viscosity at Re ~ 300-400.',
      'For non-rotating (f_0 = 0) centered islands, offset y_0 by 0.5*dy so float64 symmetry does not trap the flow in the unstable symmetric twin-bubble state.',
    ],
    codeRefs: ['src/wasm-engine/src/momentum.rs', 'docs/markdown/swe-part4-extensions.md'],
    relatedIds: ['algo-viscosity-hold', 'algo-biharmonic-viscosity', 'bc-closed-noslip-freeslip'],
    stencilPreset: {
      property: 'momentum_u',
      topology: 'closed',
      boundaryMask: BOUNDARY_BIT.SOUTH,
      wallSlip: 'noslip',
    },
  },
  {
    id: 'recipe-low-froude-hll',
    title: 'Secret Recipe #7: Low-Froude HLL Over-Dissipation & Dual-Level Pulse Injection',
    category: 'secret_recipe',
    symbolLatex: String.raw`\nu_{\text{HLL}} \sim \frac{1}{2}c\Delta x \gg \frac{1}{2}U_0\Delta x \;\;(\mathrm{Fr} \ll 0.1)`,
    staggerLocation: 'T',
    summary:
      'Two practical solver traps: (1) HLL/Rusanov numerical viscosity scales with fast gravity-wave speed c = sqrt(gH), wiping out vortices at Fr << 0.1; (2) injecting a live elevation pulse only at Leapfrog level n excites a persistent 2*dt computational split.',
    equationsLatex: [
      String.raw`\mathrm{Fr} = \frac{U_0}{\sqrt{gH}} \ll 0.1 \implies c \gg U_0 \implies \text{use C-grid centered + biharmonic, not HLL}`,
      String.raw`\eta^n \leftarrow \eta^n + \Delta\eta, \qquad \eta^{n-1} \leftarrow \eta^{n-1} + \Delta\eta \quad (\text{zero } 2\Delta t \text{ split})`,
    ],
    numericalNotes: [
      'Use fv_hll / fv_rusanov for dam breaks, hydraulic jumps, and bores (Fr >= 0.5); use Arakawa C-grid centered momentum + biharmonic hyperviscosity for low-Froude wakes and gyres.',
      'Live mid-run perturbations in SHEL always update both (eta, H) and (eta_old, H_old) identically so Leapfrog stays smooth without resetting.',
    ],
    codeRefs: [
      'src/wasm-engine/src/fv_riemann.rs',
      'src/wasm-engine/src/live_perturb.rs',
      'docs/markdown/swe-part4-extensions.md',
    ],
    relatedIds: ['algo-fv-godunov-hll', 'algo-biharmonic-viscosity', 'algo-leapfrog-asselin', 'var-froude'],
  },
  {
    id: 'algo-cohesive-sediments',
    category: 'algorithm',
    title: 'Cohesive Sediments (Krone–Partheniades) & Benthic Coupling',
    symbolLatex: String.raw`C,\ M_b,\ \tau_b`,
    staggerLocation: 'T',
    units: String.raw`\text{kg/m}^3,\ \text{kg/m}^2,\ \text{Pa}`,
    summary:
      'Conservative 2D Suspended Particulate Matter (SPM) transport coupled to an active bed reservoir via Krone (1962) analytical exponential deposition, supply-limited Partheniades (1965) erosion, Beer–Lambert turbidity feedback, and benthic SOD/nutrient fluxes.',
    equationsLatex: [
      String.raw`\tau_b = \rho_0 C_d |\mathbf{u}|^2, \qquad \Delta M_{\mathrm{dep}} = H C\left(1 - e^{-w_s p_d \Delta t / H}\right), \quad p_d = \max\!\left(0,\, 1 - \frac{\tau_b}{\tau_{cd}}\right)`,
      String.raw`\Delta M_{\mathrm{ero}} = \min\!\left(M_b,\ M_E\,\max\!\left(0,\,\frac{\tau_b}{\tau_{ce}} - 1\right)\Delta t\right), \qquad \frac{\partial M_b}{\partial t} = D - E`,
      String.raw`\mathrm{SOD} = \mathrm{SOD}_{20}\,\theta^{T-20}\,\frac{\mathrm{DO}}{\mathrm{DO} + K_{s,\mathrm{O}_2}}, \qquad F_{\mathrm{PO}_4} = F_{\mathrm{PO}_4,20}\,\theta^{T-20}\left(1 + (m_{\mathrm{anox}} - 1)(1 - f_{\mathrm{oxic}})\right)`,
    ],
    numericalNotes: [
      'Integrating Krone deposition analytically via (1 - exp(-ws * pd * dt / H)) guarantees C >= 0 even in thin wetting/drying cells and preserves exact water + bed mass closure to <= 1e-15.',
      'Local SPM concentration (mg/L = 1000 * kg/m^3) feeds directly into WaterQualityState Beer–Lambert light attenuation k_e.',
      'Packed WebGL fields 80..=84 expose spm, bed_mass, tau_bed, erosion_flux, and benthic_sod.',
    ],
    codeRefs: [
      'src/wasm-engine/src/sediments.rs',
      'src/wasm-engine/src/water_quality.rs',
      'docs/markdown/swe-part4-extensions.md',
    ],
    relatedIds: ['algo-tvd-mc-tracer', 'algo-wetting-drying', 'bc-closed-noslip-freeslip'],
  },
  {
    id: 'algo-lagrangian-oil',
    category: 'algorithm',
    title: '3D Lagrangian Random Walk, Beaching & Oil Weathering',
    symbolLatex: String.raw`K_h,\ K_v,\ T_{90},\ Y_w`,
    staggerLocation: 'scalar',
    units: String.raw`\text{m}^2/\text{s},\ \text{s},\ \text{dimensionless}`,
    summary:
      'MOHID-Lagrangian & ModuleOil_0D parity on top of staggered C-grid RK4: deterministic SplitMix64 + Box–Muller 3D turbulent dispersion, windage leeway, coastline beaching/resuspension, first-order T90 decay, and Fingas/Mackay oil evaporation, emulsification, and wind-wave dispersion.',
    equationsLatex: [
      String.raw`\Delta x = \sqrt{2 K_h \Delta t}\,\xi_x, \qquad \Delta z = w_b \Delta t + \sqrt{2 K_v \Delta t}\,\xi_z, \qquad z \in [-H, 0]\ (\text{reflective})`,
      String.raw`m^{n+1} = m^n \exp\!\left(-\frac{\ln 10}{T_{90}}\,\Delta t\right), \qquad \frac{\mathrm{d}Y_w}{\mathrm{d}t} = K_e (U_w + 1)^2 \left(1 - \frac{Y_w}{Y_{\max}}\right)`,
    ],
    numericalNotes: [
      'Uses zero-dependency deterministic SplitMix64 + Box–Muller Gaussian draws so native Rust and compiled WASM produce reproducible dispersion statistics converging to <dx^2> = 2 Kh t.',
      'Exact exponential integration of T90 mass decay and Mackay emulsification prevents overshoots at large semi-implicit ADI time steps.',
      'Beached particles remain immobilized along land cells until local depth and tidal/wave energy exceed resuspension thresholds.',
    ],
    codeRefs: [
      'src/wasm-engine/src/drifters.rs',
      'src/wasm-engine/src/lib.rs',
      'docs/markdown/swe-part4-extensions.md',
    ],
    relatedIds: ['algo-rk4-drifters', 'algo-cohesive-sediments', 'algo-wetting-drying'],
  },
  {
    id: 'algo-hydro3d-csr',
    category: 'algorithm',
    title: '3D Hydrostatic CSR Packing & Mixed-Precision Core3D<B>',
    symbolLatex: String.raw`\rho' = \rho(T,S) - \rho_0,\ \Delta z_k`,
    staggerLocation: 'T',
    units: String.raw`\text{kg/m}^3,\ \text{m}`,
    summary:
      'Mode-split 3D hydrostatic primitive equations on a column-first CSR active-water mesh (sigma, Cartesian, sigma_top) monomorphized over f32 (mixed_f64_f32) and f64 (strict_f64) with exact f64 free-surface, Thomas vertical solves, and conservation integrals.',
    equationsLatex: [
      String.raw`\frac{\partial \mathbf{u}}{\partial t} + f\hat{\mathbf{k}}\times\mathbf{u} = -g\nabla_H\eta - \frac{g}{\rho_0}\nabla_H\!\int_z^{\eta}\rho'(T,S)\,dz' + \frac{\partial}{\partial z}\!\left(\nu_V\frac{\partial \mathbf{u}}{\partial z}\right)`,
      String.raw`\frac{\partial w}{\partial z} = -\left(\frac{\partial u}{\partial x} + \frac{\partial v}{\partial y}\right), \qquad \frac{1}{H}\sum_{k=0}^{n_z-1} u_k\,\Delta z_k = U_{\mathrm{2D}}`,
    ],
    numericalNotes: [
      'Column-first CSR indexing (col_offset, col_nz, col_k_bot) skips land columns and below-seabed Cartesian rock layers so a 512x512x30 coastal shelf fits inside ~180 MB of wasm32 linear memory.',
      'Storing density anomaly rho\' = rho - rho0 in f32 preserves ~3 extra digits compared to absolute density ~1025 kg/m^3, keeping mixed_f64_f32 within L2_rel ~ 1e-6 of strict_f64.',
      'Packed WebGL fields 90..=97 expose surface/bottom velocity, mid-depth w, surface T/S, and surface rho\'.',
    ],
    codeRefs: [
      'src/wasm-engine/src/csr3d.rs',
      'src/wasm-engine/src/hydro3d.rs',
      'docs/markdown/swe-part4-extensions.md',
    ],
    relatedIds: ['eq-two-layer-baroclinic', 'algo-ekman-vertical-mixing'],
  },
  {
    id: 'algo-ekman-vertical-mixing',
    category: 'algorithm',
    title: 'Ekman Spiral, 1D Implicit Thomas Diffusion & Vertical Closures',
    symbolLatex: String.raw`D_E,\ \nu_V,\ K_V,\ \mathrm{Ri}`,
    staggerLocation: 'T',
    units: String.raw`\text{m},\ \text{m}^2/\text{s}`,
    summary:
      'Unconditionally stable SPD finite-volume 1D implicit Thomas vertical diffusion in f64 coupled with symplectic Forward–Backward Coriolis and Pacanowski–Philander (1981) or GOTM k-epsilon / MY2.5 turbulent closures.',
    equationsLatex: [
      String.raw`u(z) + i v(z) = \frac{\tau_x / \rho_0}{\sqrt{i f \nu_V}}\,\exp\!\left((1 + i)\frac{z}{D_E}\right), \qquad D_E = \sqrt{\frac{2\nu_V}{|f|}}`,
      String.raw`\nu_V = \nu_{V,0} + \frac{\nu_{V,\max}}{(1 + 5\,\mathrm{Ri})^2}, \qquad \mathrm{Ri} = \frac{N^2}{S^2 + \epsilon} = \frac{-(g/\rho_0)\,\partial\rho'/\partial z}{(\partial u/\partial z)^2 + (\partial v/\partial z)^2 + \epsilon}`,
    ],
    numericalNotes: [
      'Finite-volume SPD tridiagonal assembly (dz_k * (phi^{n+1} - phi^n) = dt * (F_{k+1/2} - F_{k-1/2})) is unconditionally stable for arbitrary dt and conserves column integrals to machine epsilon.',
      'Symplectic Forward–Backward Coriolis cancels dt identically at steady state, recovering the exact -45 deg Northern Hemisphere Ekman surface deflection and V_E = -tau_x / (rho0 * f) transport.',
    ],
    codeRefs: [
      'src/wasm-engine/src/hydro3d.rs',
      'docs/markdown/swe-part4-extensions.md',
    ],
    relatedIds: ['algo-hydro3d-csr', 'var-f-beta'],
  },
  {
    id: 'diag-rpe-ape',
    title: '3D Reference & Available Potential Energy (RPE / APE) & Bessel Cylinder Adjustment',
    category: 'diagnostic',
    symbolLatex: String.raw`\mathrm{PE} = \mathrm{RPE} + \mathrm{APE}, \qquad \mathcal{M}_{\mathrm{num}} = \frac{\mathrm{d}(\mathrm{RPE})}{\mathrm{d}t}`,
    staggerLocation: 'scalar',
    summary:
      'Winters et al. (1995) and Ilicak et al. (2012) adiabatic 3D parcel sorting into exact basin hypsometry z*(rho), quantifying available baroclinic energy, irreversible numerical + explicit diapycnal mixing power M_num, and exact 1.5-layer PV-conserving Bessel adjusted-state energetics for buoyant cylinder releases.',
    equationsLatex: [
      String.raw`\mathrm{PE} = \iiint_V g\,\rho\,z\,dV, \qquad \mathrm{RPE} = \iiint_V g\,\rho\,z^*(\rho)\,dV, \qquad \mathrm{APE} = \mathrm{PE} - \mathrm{RPE} \ge 0`,
      String.raw`\mathrm{APE}_0 = \frac{1}{2}\pi R_0^2 H_0^2 g\,\Delta\rho\left(1 - \frac{\pi R_0^2}{A}\right) \xrightarrow{A \gg \pi R_0^2} \frac{1}{2}\rho_0 g' V_{\mathrm{cyl}} H_0`,
      String.raw`h(r) = H_0\!\left[1 - \frac{I_0(r/R_d)}{I_0(R_f/R_d)}\right], \qquad v_\theta(r) = -\sqrt{g' H_0}\,\frac{I_1(r/R_d)}{I_0(R_f/R_d)}, \qquad \xi_f^2 - 2\xi_f\frac{I_1(\xi_f)}{I_0(\xi_f)} = \xi_0^2`,
      String.raw`\frac{\mathrm{APE}_\infty}{\mathrm{APE}_{0,\mathrm{wide}}} = \left(\frac{R_f}{R_0}\right)^2\!\left[2 - \frac{4}{\xi_f}\frac{I_1(\xi_f)}{I_0(\xi_f)} - \left(\frac{I_1(\xi_f)}{I_0(\xi_f)}\right)^2\right], \qquad \Delta E_{\mathrm{wave}} = \mathrm{APE}_{0,\mathrm{wide}} - (\mathrm{APE}_\infty + \mathrm{KE}_\infty)`,
    ],
    numericalNotes: [
      'Evaluated strictly in f64 on centered density anomalies rho\' = rho - rho_ref to eliminate 3-5 digits of floating-point cancellation from the ~1025 kg/m^3 ambient offset.',
      'Uses exact O(N log N) sorting + piecewise-constant seabed hypsometry for N <= 200,000 cells and a <32 KB 2048-bin histogram sort for giant 512x512x30 grids.',
      'In rigid-lid Verzicco (1997) cylinder collapse, a 2D Red-Black SOR barotropic divergence projection enforces w_top = 0 while preserving 100% of barotropic swirl vorticity, ensuring exact global heat conservation and strictly positive diapycnal mixing d(RPE)/dt > 0.',
    ],
    codeRefs: [
      'src/wasm-engine/src/rpe_ape.rs',
      'src/wasm-engine/src/hydro3d.rs',
      'src/wasm-engine/tests/hydro3d_stage2_tests.rs',
    ],
    relatedIds: ['algo-hydro3d-csr', 'algo-ekman-vertical-mixing', 'eq-geostrophic', 'eq-two-layer-baroclinic'],
  },
  {
    id: 'algo-beckers-vandermonde',
    title: 'Beckers n-th Order Vandermonde Advection (U3/U5, Koren & MP5) + SSP-RK3',
    category: 'algorithm',
    symbolLatex: String.raw`\hat{c}^{U5}_{i+\frac{1}{2}} = \frac{2c_{i-2}-13c_{i-1}+47c_i+27c_{i+1}-3c_{i+2}}{60}`,
    staggerLocation: 'U',
    summary:
      'Unified arbitrary-order finite-volume face reconstruction (Cushman-Roisin & Beckers 2011) driving 2D passive tracers (koren_u3, mp5), 2.5D two-layer baroclinic layers (beckers_u5), and full 3D hydrostatic momentum & T/S transport (advectionOrder3d = 1 | 2 | 3 | 5) under unsplit Shu–Osher SSP-RK3.',
    equationsLatex: [
      String.raw`\sum_{m \in \mathcal{S}_n(s)} w_m^{(n)}\left[\frac{(\xi_m + \frac{1}{2})^{q+1} - (\xi_m - \frac{1}{2})^{q+1}}{q+1}\right] = \delta_{q,0}, \qquad q = 0,\dots,n-1`,
      String.raw`\hat{c}^{U3}_{i+\frac{1}{2}} = -\frac{1}{6}c_{i-1} + \frac{5}{6}c_i + \frac{1}{3}c_{i+1} = \underbrace{\hat{c}^{C4}}_{\text{4th-order centered}} - \underbrace{\frac{s}{12}\Delta^3 c}_{\text{biharmonic}}`,
      String.raw`\hat{c}^{U5}_{i+\frac{1}{2}} = \frac{2c_{i-2}-13c_{i-1}+47c_i+27c_{i+1}-3c_{i+2}}{60} = \underbrace{\hat{c}^{C6}}_{\text{6th-order centered}} + \underbrace{\frac{s}{60}\Delta^5 c}_{\text{6th-order hyper-diff}}`,
      String.raw`\mathbf{C}^{(1)} = \mathbf{C}^n - \Delta t\mathcal{L}(\mathbf{C}^n),\quad \mathbf{C}^{(2)} = \frac{3}{4}\mathbf{C}^n + \frac{1}{4}\!\left(\mathbf{C}^{(1)} - \Delta t\mathcal{L}(\mathbf{C}^{(1)})\right),\quad \mathbf{C}^{n+1} = \frac{1}{3}\mathbf{C}^n + \frac{2}{3}\!\left(\mathbf{C}^{(2)} - \Delta t\mathcal{L}(\mathbf{C}^{(2)})\right)`,
    ],
    numericalNotes: [
      'Physics-split limiting: momentum uses unlimited odd-order U3/U5 (zero eddy peak-clipping, intrinsic scale-selective hyper-dissipation), while tracers and layer thicknesses use Koren/DST3FL (n=3) or Suresh & Huynh (1997) MP5 (n=5, preserving 5th-order accuracy even at smooth crests).',
      'Unsplit 3-stage Shu–Osher SSP-RK3 is linearly stable along the imaginary axis up to |omega*dt| <= sqrt(3) ~ 1.732, preventing 3D directional-splitting distortion.',
      'Reused from a single Rust source of truth (hydro3d.rs::beckers_face_reconstruct) across 2D tracer.rs, 2.5D two_layer.rs, and 3D hydro3d.rs with machine-precision telescopic mass/volume conservation (<= 1e-13).',
    ],
    codeRefs: [
      'src/wasm-engine/src/hydro3d.rs',
      'src/wasm-engine/src/two_layer.rs',
      'src/wasm-engine/src/tracer.rs',
      'docs/markdown/swe-part4-extensions.md',
    ],
    relatedIds: ['algo-kronecker-coriolis4', 'recipe-divfree-uv-cv', 'algo-hydro3d-csr', 'diag-rpe-ape', 'algo-tvd-mc-tracer'],
  },
  {
    id: 'algo-kronecker-coriolis4',
    title: '4th-Order Skew-Symmetric Kronecker C-Grid Coriolis',
    category: 'algorithm',
    symbolLatex: String.raw`\bar{v}^{(4)}_U = \big(\mathcal{I}_x^{(4)} \otimes \mathcal{I}_y^{(4)}\big)\,v`,
    staggerLocation: 'U',
    summary:
      'Tensor-product 16-point staggered C-grid Coriolis interpolation built from palindromic 1D Lagrange weights [-1/16, 9/16, 9/16, -1/16], guaranteeing exact discrete energy neutrality and 2.4x suppression of Cartesian m=4 square-grid anisotropy.',
    equationsLatex: [
      String.raw`\mathbf{w}^{(4)} = \left[-\frac{1}{16},\;\frac{9}{16},\;\frac{9}{16},\;-\frac{1}{16}\right], \qquad \mathcal{I}_y^{(4)} \otimes \mathcal{I}_x^{(4)} = \left(\mathcal{I}_x^{(4)} \otimes \mathcal{I}_y^{(4)}\right)^{\!\top}`,
      String.raw`\sum_{i,j}\left(u_{i+\frac{1}{2},j}\,f\,\bar{v}^{(4)}_{i+\frac{1}{2},j} - v_{i,j+\frac{1}{2}}\,f\,\bar{u}^{(4)}_{i,j+\frac{1}{2}}\right) \equiv 0`,
      String.raw`\text{Phase-speed dispersion error:}\quad \mathcal{O}\!\big((k\Delta x)^4\big)\ \text{vs.}\ \mathcal{O}\!\big((k\Delta x)^2\big)\ \text{(4-pt bilinear)}`,
    ],
    numericalNotes: [
      'Because the 1D stencil is symmetric (palindromic), the U-to-V operator is the exact algebraic transpose of the V-to-U operator, ensuring zero spurious kinetic-energy production or damping on an f-plane.',
      'Near coastal walls and land masks, the stencil tapers smoothly back to the 2nd-order 4-point average without out-of-bounds leakage.',
      'On the 144h Tartinville (1998) freshwater cylinder benchmark, upgrading Cor2 -> Cor4 on top of U5/MP5 cuts m4/m0 from 0.130 to 0.054 (pure Mode-2 dominance m2/m4 = 3.04x) and lowers irreversible Delta-RPE by 27%.',
    ],
    codeRefs: [
      'src/wasm-engine/src/hydro3d.rs',
      'src/wasm-engine/src/two_layer.rs',
      'src/web-lab/src/features/stencil-lab/Hydro3DStencilPanel.tsx',
    ],
    relatedIds: ['algo-beckers-vandermonde', 'algo-coriolis-4pt', 'algo-hydro3d-csr', 'diag-rpe-ape'],
  },
  {
    id: 'recipe-divfree-uv-cv',
    title: 'Secret Recipe #7: Divergence-Free 2-Point Advecting Velocities on U/V Control Volumes',
    category: 'secret_recipe',
    symbolLatex: String.raw`\nabla_{3D}\cdot\tilde{\mathbf{u}}\Big|_U = \frac{1}{2}\!\left(\nabla_{3D}\cdot\mathbf{u}\big|_{T_L} + \nabla_{3D}\cdot\mathbf{u}\big|_{T_R}\right) \equiv 0`,
    staggerLocation: 'U',
    summary:
      'High-order momentum advection on a staggered C-grid must reconstruct ONLY the advected momentum component at order n, while keeping the advecting face velocities at exact 2-point symmetric averages so the shifted U/V control volume inherits exact discrete incompressibility.',
    equationsLatex: [
      String.raw`\tilde{u}_W = \frac{u_{i-1}+u_i}{2},\qquad \tilde{v}_N = \frac{v_{i-1,j+1}+v_{i,j+1}}{2},\qquad \tilde{w}_{\text{top}} = \frac{w_{i-1}+w_i}{2}`,
      String.raw`\left.\frac{\partial u}{\partial t}\right|_{\text{adv}} = -\left(\frac{\tilde{u}_E\hat{u}^{(n)}_E - \tilde{u}_W\hat{u}^{(n)}_W}{\Delta x} + \frac{\tilde{v}_N\hat{u}^{(n)}_N - \tilde{v}_S\hat{u}^{(n)}_S}{\Delta y} + \frac{\tilde{w}_T\hat{u}^{(n)}_T - \tilde{w}_B\hat{u}^{(n)}_B}{\Delta z}\right)`,
      String.raw`\text{2.5D compressible layer correction:}\quad -\big[\nabla_H\cdot(\tilde{\mathbf{u}}\hat{u}^{(5)}) - u_c(\nabla_H\cdot\tilde{\mathbf{u}})\big] \equiv 0\ \text{for } u = \text{const}`,
    ],
    numericalNotes: [
      'Anti-pattern avoided: applying 4th- or 5th-order interpolation to the advecting face velocities (u_tilde, v_tilde, w_tilde) breaks the telescopic cancellation of T-cell continuity, injecting spurious divergence into uniform flow.',
      'In 2.5D shallow-water layers (two_layer.rs) where horizontal divergence dh/dt != 0, subtracting u_c * div_H(u_tilde) restores exact constant-flow preservation at 5th-order accuracy.',
      'Interactive schematic and algebraic proof are inspectable in 3. C-Grid Stencil Lab -> 3D Baroclinic (Beckers & CSR) -> Div-Free U/V Control Volume.',
    ],
    codeRefs: [
      'src/wasm-engine/src/hydro3d.rs',
      'src/wasm-engine/src/two_layer.rs',
      'src/web-lab/src/features/stencil-lab/Hydro3DStencilPanel.tsx',
    ],
    relatedIds: ['algo-beckers-vandermonde', 'algo-hydro3d-csr', 'eq-two-layer-baroclinic', 'algo-cgrid'],
  },
  {
    id: 'algo-boussinesq-dispersion',
    title: 'Peregrine (1967) Weakly Non-Hydrostatic Boussinesq Dispersion & KdV Solitons',
    category: 'algorithm',
    symbolLatex: String.raw`\left(1 - \frac{H^2}{3}\partial_{xx}\right)\frac{\partial u}{\partial t}`,
    staggerLocation: 'U',
    summary:
      'Adds weakly non-hydrostatic vertical-acceleration dispersion to the 2D shallow-water momentum equations via a strictly diagonally dominant 1D Thomas tridiagonal operator along x and y, balancing nonlinear steepening to sustain coherent KdV solitary waves.',
    equationsLatex: [
      String.raw`\left(1 - \frac{H_u^2}{3}\frac{\partial^2}{\partial x^2}\right)\frac{\partial u}{\partial t} = \mathrm{RHS}_u^{\text{SWE}}, \qquad \left(1 - \frac{H_v^2}{3}\frac{\partial^2}{\partial y^2}\right)\frac{\partial v}{\partial t} = \mathrm{RHS}_v^{\text{SWE}}`,
      String.raw`\eta_{\text{KdV}}(x,t) = A\,\operatorname{sech}^2\!\left[\sqrt{\frac{3A}{4H_0^3}}\,(x - x_0 - c_s t)\right], \qquad c_s = \sqrt{g(H_0 + A)}`,
      String.raw`\omega^2 = \frac{g H_0 k^2}{1 + \tfrac{1}{3}(k H_0)^2} \approx g H_0 k^2\!\left(1 - \frac{1}{3}(k H_0)^2\right)`,
    ],
    numericalNotes: [
      'Discretizing (1 - (H^2/3) d_xx) yields a symmetric positive-definite (SPD) tridiagonal system with main diagonal 1 + 2*(H^2)/(3*dx^2) and off-diagonals -(H^2)/(3*dx^2), solved in O(nx*ny) via the Thomas algorithm with zero pivoting.',
      'Enabled opt-in via physics.boussinesqDispersion = true inside leapfrog_asselin and both stages of rk2_heun (zero cost when disabled).',
      'Toggle Boussinesq Dispersion off on the KdV Solitary Wave preset to contrast coherent soliton propagation against classical hydrostatic shock steepening.',
    ],
    codeRefs: [
      'src/wasm-engine/src/stepper.rs',
      'src/wasm-engine/src/ic.rs',
      'src/web-lab/src/features/presets-gfd/gfdAtlasPresets.ts',
    ],
    relatedIds: ['eq-momentum-u', 'algo-fv-godunov-hll', 'algo-spectral-dispersion'],
  },
  {
    id: 'eq-rossby-waves',
    title: 'Planetary & Topographic Rossby Waves, β-Drift & Matsuno–Gill Split',
    category: 'equation',
    symbolLatex: String.raw`\omega = -\frac{\beta k_x}{k_x^2 + k_y^2 + R_d^{-2}}`,
    staggerLocation: 'T',
    summary:
      'Sub-inertial westward-propagating waves restored by ambient potential-vorticity gradients — either planetary β = df/dy or topographic β_T = (f₀/H) ∂H/∂y — plus their equatorial Matsuno–Gill counterpart.',
    equationsLatex: [
      String.raw`\frac{D}{Dt}\!\left(\frac{\zeta + f_0 + \beta y}{H}\right) = 0 \implies \omega = -\frac{\beta k_x}{k_x^2 + k_y^2 + R_d^{-2}}, \qquad c_{p,x}^{\max} = -\beta R_d^2`,
      String.raw`\beta_T = \frac{f_0}{H}\frac{\partial H}{\partial y} \quad (\text{topographic Rossby / shelf wave propagates with shallow water on right in NH})`,
      String.raw`\text{Equatorial } \beta\text{-plane:}\quad c_{\text{Kelvin}} = +c, \qquad c_{\text{Rossby},n} = -\frac{c}{2n+1} \quad (n=1 \Rightarrow -c/3)`,
    ],
    numericalNotes: [
      'Planetary Rossby β-drift causes isolated mid-latitude eddies to translate westward while shedding a dispersive Rossby wake behind them.',
      'Topographic Rossby waves exist even with β = 0 on an f-plane whenever the seabed slopes linearly (bathymetry.preset = sloping_beach with along_y = 1).',
      'The Matsuno–Gill equatorial preset isolates the exact +c eastward Kelvin tongue and twin symmetric −c/3 westward n = 1 Rossby gyres.',
    ],
    codeRefs: [
      'src/web-lab/src/features/presets-gfd/gfdAtlasPresets.ts',
      'src/wasm-engine/src/ic.rs',
    ],
    relatedIds: ['var-f-beta', 'diag-pv', 'eq-continuity'],
  },
  {
    id: 'eq-coastal-upwelling-ekman',
    title: 'Coastal Wind-Driven Upwelling, Ekman Pumping & Buoyant River Plumes',
    category: 'equation',
    symbolLatex: String.raw`w_E = \frac{1}{\rho_0}\nabla\times\!\left(\frac{\boldsymbol{\tau}}{f}\right)`,
    staggerLocation: 'T',
    summary:
      '3D rotating coastal and shelf regimes coupling wind-stress Ekman transport (U_E = τ/(ρ₀ f)), interior Ekman suction/pumping, and surface-advected buoyant river plumes turning right under Coriolis.',
    equationsLatex: [
      String.raw`\mathbf{M}_E = \frac{\boldsymbol{\tau}\times\hat{\mathbf{k}}}{\rho_0 f}, \qquad w_E = \frac{1}{\rho_0 f}\left(\frac{\partial \tau_y}{\partial x} - \frac{\partial \tau_x}{\partial y}\right)`,
      String.raw`R_{d,1} = \frac{\sqrt{g' h_0}}{|f_0|}, \qquad L_b \approx \frac{\sqrt{2 g' h_0}}{f_0} \quad (\text{Yankovsky–Chapman bulge scale})`,
      String.raw`\text{Estuarine exchange (SIPS):}\quad \frac{\partial}{\partial t}\!\left(\frac{\partial \rho}{\partial z}\right) \sim -\frac{\partial u}{\partial z}\frac{\partial \rho}{\partial x}`,
    ],
    numericalNotes: [
      'In 3D CSR mode (hydro3d.rs), upwelling-favorable winds drive offshore surface Ekman transport that shoals cold deep isopycnals within one internal Rossby radius R_d1 of the coast.',
      'River discharges inject conservative freshwater volume and buoyancy into the top 1/3 sigma layers, forming an anticyclonic recirculating bulge and a coast-trapped buoyant current.',
      'Combining a head river discharge with an eastern M2 Flather ocean tide reproduces estuarine salt-wedge gravitational circulation and ebb/flood tidal straining (SIPS).',
    ],
    codeRefs: [
      'src/wasm-engine/src/hydro3d.rs',
      'src/web-lab/src/features/presets-gfd/gfdAtlasPresets.ts',
    ],
    relatedIds: ['algo-ekman-vertical-mixing', 'algo-hydro3d-csr', 'diag-rpe-ape'],
  },
  {
    id: 'eq-internal-tides-overflows',
    title: 'Internal Tides Over Ridges, Gravity Currents & DOME Overflows',
    category: 'equation',
    symbolLatex: String.raw`\omega^2 = f^2 + N^2\frac{k_h^2}{m^2}, \qquad U_f \approx \frac{1}{2}\sqrt{g' H}`,
    staggerLocation: 'T',
    summary:
      'Stratified 3D baroclinic benchmarks isolating lock-exchange gravity-current front speed and spurious mixing (ΔRPE), rotating dense-water cascading overflows (Nof balance), and internal-tide beam generation over submarine ridges.',
    equationsLatex: [
      String.raw`\text{Lock-exchange front:}\quad U_f \approx \frac{1}{2}\sqrt{g' H}, \qquad \mathcal{M}_{\text{num}} = \frac{\mathrm{d}\,\mathrm{RPE}}{\mathrm{d}t}`,
      String.raw`\text{DOME Nof along-isobath speed:}\quad c_{\text{Nof}} = \frac{g' s}{f_0}, \qquad s = \left|\frac{\partial H}{\partial y}\right|`,
      String.raw`\text{Internal tide ray slope:}\quad \frac{\mathrm{d}z}{\mathrm{d}x} = \pm\sqrt{\frac{\omega^2 - f^2}{N^2 - \omega^2}}`,
    ],
    numericalNotes: [
      'The 3D Lock-Exchange preset uses rigid-lid projection and zero explicit diffusivity so users can directly benchmark Winters ΔRPE across Beckers orders n = 1, 2, 3, and 5.',
      'The 3D Internal Tide Ridge preset enables barotropicCoupling = true so an M2 barotropic tide oscillating across a 240 m submarine ridge pumps vertical velocity w and radiates internal wave beams.',
      'DOME dense-water overflow pairs a sloping northern shelf with Pacanowski–Philander shear mixing and linear bottom drag to model rotating downslope entrainment.',
    ],
    codeRefs: [
      'src/wasm-engine/src/hydro3d.rs',
      'src/wasm-engine/src/rpe_ape.rs',
      'src/web-lab/src/features/presets-gfd/gfdAtlasPresets.ts',
    ],
    relatedIds: ['diag-rpe-ape', 'algo-beckers-vandermonde', 'algo-hydro3d-csr'],
  },
  {
    id: 'algo-nonhydrostatic-line-pcg',
    title: 'Full 3D/2DV Non-Hydrostatic Fractional-Step Solver (Marshall 1997 Line-PCG)',
    category: 'algorithm',
    symbolLatex: String.raw`\nabla_H^2 q + \frac{\partial^2 q}{\partial z^2} = \frac{\rho_0}{\Delta t}\nabla_{3D}\cdot\mathbf{u}^*`,
    staggerLocation: 'T',
    summary:
      'Opt-in full non-hydrostatic pressure-split Boussinesq Navier–Stokes solver (p = p_h + q): advances prognostic vertical momentum w* with Beckers SSP-RK3 and solves an exact symmetric finite-volume 3D Poisson equation via vertical-line-preconditioned Conjugate Gradient (Line-PCG) to resolve overturning Kelvin–Helmholtz billows and breaking internal waves.',
    equationsLatex: [
      String.raw`\frac{Dw}{Dt} = -\frac{1}{\rho_0}\frac{\partial q}{\partial z} + \nu_H\nabla_H^2 w + \frac{\partial}{\partial z}\!\left(\nu_V\frac{\partial w}{\partial z}\right)`,
      String.raw`\nabla_H\cdot\!\left(\Delta z\,\nabla_H \phi\right) + \frac{\partial}{\partial z}\!\left(\frac{\partial \phi}{\partial z}\right) = -\nabla_{3D}\cdot\mathbf{u}^*, \qquad \phi = \frac{\Delta t}{\rho_0}q`,
      String.raw`\mathbf{u}^{n+1} = \mathbf{u}^* - \nabla_{3D}\phi \implies \nabla_{3D}\cdot\mathbf{u}^{n+1} = 0`,
    ],
    numericalNotes: [
      'Because hydrostatic pressure p_h(z) = g int_z^eta rho\' dz\' already cancels -g*rho\' identically in z (Marshall et al. 1997 pressure split), the prognostic w* equation carries zero stiff vertical buoyancy forcing while remaining algebraically exact.',
      'Pre-factoring the exact vertical tridiagonal part of the symmetric 3D finite-volume Poisson operator into a cache-local NhCellStencil struct eliminates vertical dz << dx aspect-ratio stiffness in one Thomas sweep per PCG iteration (zero per-step allocations, div_inf < 1e-5 s^-1, global salt error ~5e-10).',
      'Toggle Hydrostatic vs. Full Non-Hydrostatic in 1. Model Builder on the 288×1×88 2DV Lock-Exchange preset to contrast multi-turn Kelvin–Helmholtz billows against hydrostatic 2Δx chimneys.',
    ],
    codeRefs: [
      'src/wasm-engine/src/hydro3d.rs',
      'src/web-lab/src/features/presets-gfd/gfdAtlasPresets.ts',
      'src/web-lab/src/features/telemetry/VerticalSlice2DPanel.tsx',
    ],
    relatedIds: ['algo-hydro3d-csr', 'algo-beckers-vandermonde', 'diag-rpe-ape', 'eq-internal-tides-overflows'],
  },
  // =========================================================================
  // 7. SIMILITUDE THEORY, VASCHY–BUCKINGHAM Π-THEOREM & DIMENSIONLESS NUMBERS
  // =========================================================================
  {
    id: 'theory-vaschy-buckingham',
    title: 'Vaschy–Buckingham Π-Theorem & Similitude Theory',
    category: 'equation',
    symbolLatex: String.raw`\Phi(\Pi_1, \Pi_2, \dots, \Pi_{n-r}) = 0, \qquad k = n - r`,
    units: 'dimensionless',
    staggerLocation: 'scalar',
    summary:
      'Foundational theorem of dimensional analysis (Aimé Vaschy, 1892; Edgar Buckingham, 1914): any dimensionally homogeneous physical law involving n variables spanning r independent fundamental dimensions (M, L, T, Θ) collapses to k = n − r independent dimensionless Π-groups. Two flows at vastly different scales (e.g., a 1 m rotating laboratory tank vs. a 100 km ocean eddy) are dynamically similar if and only if they share geometric, kinematic, and dynamic similitude.',
    equationsLatex: [
      String.raw`f(q_1, q_2, \dots, q_n) = 0 \iff \Phi(\Pi_1, \Pi_2, \dots, \Pi_k) = 0, \qquad k = n - \operatorname{rank}(\mathbf{D})`,
      String.raw`\Pi_j = q_{r+j}\,\prod_{i=1}^{r} q_i^{-\alpha_{ij}}, \qquad \text{with } [\Pi_j] = M^0 L^0 T^0 \Theta^0 = 1`,
      String.raw`\text{GFD Navier–Stokes Scaling:}\quad \mathrm{Ro}\,\frac{D\mathbf{u}^*}{Dt^*} + \hat{\mathbf{k}}\times\mathbf{u}^* = -\nabla^*\! p^* + \mathrm{Ek}\,\nabla^{*2}\mathbf{u}^*`,
      String.raw`\text{Dynamic Similitude:}\quad (\mathrm{Re}, \mathrm{Ro}, \mathrm{Bu}, \mathrm{Fr}, \mathrm{Ek}, \mathrm{Ri}, \mathrm{Pe}, \delta)_{\text{model}} = (\mathrm{Re}, \mathrm{Ro}, \mathrm{Bu}, \mathrm{Fr}, \mathrm{Ek}, \mathrm{Ri}, \mathrm{Pe}, \delta)_{\text{prototype}}`,
    ],
    numericalNotes: [
      'Three nested levels of similitude govern laboratory-to-ocean and numerical scaling: (1) Geometric similitude (matching aspect ratio δ = H/L and boundary shapes), (2) Kinematic similitude (matching streamline geometry and velocity/time ratios such as Strouhal number St = fL/U), and (3) Dynamic similitude (matching all governing force ratios: Re, Ro, Bu, Fr, Ek, Ri).',
      'In coastal and geophysical modeling, exact simultaneous matching of Re and Fr (or Re and Ro) is rarely possible in physical tanks; numerical models like SHEL allow independent sweeps of each Π-group via the Critical GFD Controls sliders in Model Builder.',
      'For rotating stratified Boussinesq flow with n = 8 variables (U, L, H, f₀, N, ν, K, g) and r = 2 mechanical dimensions (L, T), the Vaschy–Buckingham theorem guarantees exactly k = 6 independent Π-groups (e.g., Ro, Bu, Re, Fr, Pe, δ).',
    ],
    codeRefs: [
      'src/web-lab/src/features/presets-gfd/gfdPresets.ts',
      'src/web-lab/src/features/presets-gfd/GfdTheoryBadge.tsx',
      'src/web-lab/src/features/builder/criticalParamSliders.ts',
    ],
    relatedIds: [
      'dim-reynolds',
      'dim-rossby',
      'dim-burger',
      'dim-mach-froude',
      'dim-ekman',
      'dim-richardson',
      'dim-peclet-aspect',
    ],
  },
  {
    id: 'dim-reynolds',
    title: 'Reynolds Number (Re)',
    category: 'diagnostic',
    symbolLatex: String.raw`\mathrm{Re} = \frac{U L}{\nu}`,
    units: 'dimensionless',
    staggerLocation: 'scalar',
    summary:
      'Ratio of inertial advection to viscous momentum diffusion. Controls the transition from steady laminar wakes (Re < 47) to periodic Von Kármán vortex streets (47 ≤ Re ≲ 250) and fully turbulent eddy cascades (Re ≫ 10³).',
    equationsLatex: [
      String.raw`\mathrm{Re} = \frac{|\mathbf{u}\cdot\nabla\mathbf{u}|}{|\nu\nabla^2\mathbf{u}|} \sim \frac{U L}{\nu}, \qquad \mathrm{Re}_\Delta = \frac{U \Delta x}{\nu}`,
      String.raw`\text{Island Wake Shedding:}\quad \mathrm{Re}_D = \frac{U_0 D}{\nu}, \qquad \mathrm{St} = \frac{f_{\text{shed}} D}{U_0} \approx 0.165 \text{–} 0.21`,
    ],
    numericalNotes: [
      'In SHEL, the Von Kármán Island Wake preset exposes a direct Re slider in Model Builder that solves ν = U₀ D / Re automatically while preserving exact D = 2R.',
      'Grid Reynolds number Re_Δ = U Δx / ν > 2 causes spurious 2Δx dispersion wiggles under centered advection; SHEL overcomes this using Beckers 5th-order U5/MP5 + biharmonic scale-selective damping.',
    ],
    codeRefs: [
      'src/web-lab/src/features/presets-gfd/gfdPresets.ts',
      'src/web-lab/src/features/builder/criticalParamSliders.ts',
    ],
    relatedIds: ['theory-vaschy-buckingham', 'var-nu', 'algo-biharmonic-viscosity', 'dim-peclet-aspect'],
  },
  {
    id: 'dim-burger',
    title: 'Burger Number (Bu)',
    category: 'diagnostic',
    symbolLatex: String.raw`\mathrm{Bu} = \left(\frac{R_d}{L}\right)^2 = \left(\frac{N H}{f_0 L}\right)^2 = \frac{\mathrm{Ro}^2}{\mathrm{Fr}_i^2}`,
    units: 'dimensionless',
    staggerLocation: 'scalar',
    summary:
      'Ratio of buoyancy stratification to planetary rotation effects in a rotating stratified fluid. Governs whether eddies remain coherent (Bu ≪ 1, rotation-dominated), split via baroclinic instability (Bu ~ O(1)), or radiate away as gravity waves (Bu ≫ 1, stratification-dominated).',
    equationsLatex: [
      String.raw`\mathrm{Bu} = \left(\frac{R_{d1}}{L}\right)^2 = \frac{g' h_0}{f_0^2 L^2} = \left(\frac{N H}{f_0 L}\right)^2`,
      String.raw`\text{Griffiths–Linden / Tartinville Instability Parameter:}\quad \Theta = \frac{1}{\mathrm{Bu}} = \left(\frac{R_0}{R_{d1}}\right)^2, \qquad m_{\max} \approx \sqrt{\frac{2}{\Theta}}`,
    ],
    numericalNotes: [
      'In Tartinville et al. (1998), the 3 km freshwater cylinder has R_d1 = 2.49 km and Bu = (2.49/3.0)² = 0.69, placing it squarely in the azimuthal mode-2 baroclinic splitting window.',
      'When Bu → 0 (L ≫ R_d), vortex adjustment is confined to a narrow rim of width R_d; when Bu ≫ 1 (L ≪ R_d), stratification dominates and rotational trapping weakens.',
    ],
    codeRefs: [
      'src/web-lab/src/features/presets-gfd/gfdPresets.ts',
      'src/web-lab/src/features/presets-gfd/hydro3dPresets.ts',
    ],
    relatedIds: ['theory-vaschy-buckingham', 'dim-rossby', 'dim-mach-froude', 'diag-rpe-ape', 'eq-two-layer-baroclinic'],
  },
  {
    id: 'dim-mach-froude',
    title: 'Mach Number (Ma) & Shallow-Water / Internal Froude Number (Fr, Fr_i)',
    category: 'diagnostic',
    symbolLatex: String.raw`\mathrm{Ma} = \frac{U}{c_s}, \qquad \mathrm{Fr} = \frac{U}{\sqrt{gH}}, \qquad \mathrm{Fr}_t = \frac{U}{N h_m}`,
    units: 'dimensionless',
    staggerLocation: 'scalar',
    summary:
      'Acoustic Mach number Ma = U/c_s (c_s ≈ 1500 m/s in seawater) measures fluid compressibility; ocean flows satisfy Ma ~ 10⁻⁴ ≪ 0.3, proving the incompressible Boussinesq approximation holds to O(Ma²). The barotropic Froude number Fr = U/√(gH) is the exact shallow-water analogue of Mach number (Ma_sw), while internal/topographic Froude Fr_t = U/(N h_m) controls stratified lee waves and hydraulic jumps.',
    equationsLatex: [
      String.raw`\mathrm{Ma} = \frac{U}{c_s} \ll 1 \implies \frac{\delta \rho_{\text{acoustic}}}{\rho_0} \sim \mathrm{Ma}^2 \sim 10^{-8} \quad (\text{Incompressible Boussinesq})`,
      String.raw`\mathrm{Fr} \equiv \mathrm{Ma}_{\text{sw}} = \frac{U}{\sqrt{g H}} \begin{cases} < 1 & \text{subcritical (upstream wave propagation)} \\ = 1 & \text{critical hydraulic control} \\ > 1 & \text{supercritical shooting flow / hydraulic jump} \end{cases}`,
      String.raw`\mathrm{Fr}_i = \frac{U}{c_1} = \frac{\pi U}{N H}, \qquad \mathrm{Fr}_t = \frac{U}{N h_m} \quad (\text{sill height } h_m)`,
    ],
    numericalNotes: [
      'Because the 2D shallow-water equations are mathematically isomorphic to 2D isentropic gas dynamics with γ = 2, subcritical (Fr < 1) vs. supercritical (Fr > 1) flows mirror subsonic vs. supersonic shocks (hydraulic jumps / tidal bores).',
      'In SHEL’s 2DV Sill Lee Waves preset (w10-sill-lee-waves-jump), sweeping the U₀ slider moves Fr_t = U₀/(N h_m) from upstream blocking (Fr_t < 0.4) through lee-wave radiation and hydraulic jump (Fr_t ≈ 0.62) into supercritical flow (Fr_t > 1).',
    ],
    codeRefs: [
      'src/web-lab/src/features/presets-gfd/gfdPresets.ts',
      'src/web-lab/src/features/presets-gfd/gfdAtlasPresets.ts',
    ],
    relatedIds: ['theory-vaschy-buckingham', 'var-froude', 'dim-burger', 'algo-fv-godunov-hll', 'recipe-low-froude-hll'],
  },
  {
    id: 'dim-rossby',
    title: 'Rossby Number (Ro) & Deformation Radius (R_d, R_d1)',
    category: 'diagnostic',
    symbolLatex: String.raw`\mathrm{Ro} = \frac{U}{|f_0| L}, \qquad R_d = \frac{\sqrt{gH}}{|f_0|}, \qquad R_{d1} = \frac{c_1}{|f_0|}`,
    units: 'dimensionless',
    staggerLocation: 'scalar',
    summary:
      'Ratio of inertial acceleration to Coriolis deflection. When Ro ≪ 1, pressure gradients balance Coriolis in geostrophic equilibrium; when Ro ~ O(1), centrifugal and ageostrophic instabilities emerge (e.g. mesoscale fronts and submesoscale filaments).',
    equationsLatex: [
      String.raw`\mathrm{Ro} = \frac{|\mathbf{u}\cdot\nabla\mathbf{u}|}{|f_0 \hat{\mathbf{k}}\times\mathbf{u}|} \sim \frac{U}{|f_0| L}, \qquad \mathrm{Ro}_t = \frac{1}{|f_0| T}`,
      String.raw`R_d = \frac{\sqrt{g H}}{|f_0|}, \qquad R_{d1} = \frac{N H}{\pi |f_0|}, \qquad L_{\text{eq}} = \sqrt{\frac{c}{\beta}}, \qquad L_\beta = \sqrt{\frac{U}{\beta}}`,
    ],
    numericalNotes: [
      'A grid must resolve R_d (or R_d1 in stratified 3D runs) with at least 3–5 grid cells (R_d / Δx ≥ 3) to capture geostrophic adjustment, coastal Kelvin trapping, and baroclinic eddies accurately.',
      'The Rhines scale L_β = √(U/β) marks the crossover where inverse-cascade 2D turbulence arrests into alternating zonal jets (see w10-rhines-turbulence-jets).',
    ],
    codeRefs: [
      'src/web-lab/src/features/presets-gfd/gfdPresets.ts',
      'src/web-lab/src/features/presets-gfd/GfdTheoryBadge.tsx',
    ],
    relatedIds: ['theory-vaschy-buckingham', 'eq-geostrophic', 'eq-rossby-waves', 'var-f-beta', 'dim-burger'],
  },
  {
    id: 'dim-ekman',
    title: 'Ekman Number (Ek) & Boundary Layer Thickness (δ_E)',
    category: 'diagnostic',
    symbolLatex: String.raw`\mathrm{Ek}_V = \frac{\nu_V}{|f_0| H^2}, \qquad \delta_E = \sqrt{\frac{2\nu_V}{|f_0|}}`,
    units: 'dimensionless',
    staggerLocation: 'scalar',
    summary:
      'Ratio of viscous friction to Coriolis force. In the ocean interior Ek ≪ 1 so flow is nearly inviscid and geostrophic; viscous stresses concentrate inside thin surface and bottom Ekman spirals of thickness δ_E = H √(2 Ek_V).',
    equationsLatex: [
      String.raw`\mathrm{Ek}_V = \frac{\nu_V}{|f_0| H^2}, \qquad \mathrm{Ek}_H = \frac{\nu_H}{|f_0| L^2}, \qquad \delta_E = \sqrt{\frac{2\nu_V}{|f_0|}} = H\sqrt{2\,\mathrm{Ek}_V}`,
      String.raw`\text{Ekman Spin-Down Timescale:}\quad \tau_E = \frac{H}{\sqrt{\nu_V |f_0| / 2}} = \frac{1}{|f_0|\sqrt{\mathrm{Ek}_V / 2}}`,
    ],
    numericalNotes: [
      'In Verzicco et al. (1997), bottom Ekman friction selectively damps the lower-layer cyclone on timescale τ_E, driving baroclinic-to-barotropic mode conversion of the upper anticyclone.',
      'In 3D Coastal Upwelling and Ekman Pumping presets, vertical mixing (GOTM k–ε or constant ν_V) sets δ_E and redirects surface wind stress 90° to the right (NH) of the wind.',
    ],
    codeRefs: [
      'src/web-lab/src/features/presets-gfd/gfdPresets.ts',
      'src/wasm-engine/src/hydro3d/baroclinic.rs',
    ],
    relatedIds: ['theory-vaschy-buckingham', 'algo-ekman-vertical-mixing', 'eq-coastal-upwelling-ekman', 'dim-rossby'],
  },
  {
    id: 'dim-richardson',
    title: 'Gradient & Bulk Richardson Number (Ri)',
    category: 'diagnostic',
    symbolLatex: String.raw`\mathrm{Ri}_g = \frac{N^2}{(\partial u/\partial z)^2}, \qquad \mathrm{Ri}_b = \frac{g' \Delta z}{(\Delta U)^2}`,
    units: 'dimensionless',
    staggerLocation: 'T',
    summary:
      'Ratio of stabilizing buoyancy stratification to destabilizing vertical velocity shear. By the Miles–Howard theorem, Ri_g < 1/4 somewhere in a parallel stratified shear flow is a necessary condition for Kelvin–Helmholtz shear instability.',
    equationsLatex: [
      String.raw`\mathrm{Ri}_g = \frac{N^2}{(\partial u/\partial z)^2 + (\partial v/\partial z)^2}, \qquad N^2 = -\frac{g}{\rho_0}\frac{\partial \rho}{\partial z}`,
      String.raw`\text{Miles–Howard Criterion:}\quad \min_z \mathrm{Ri}_g < \frac{1}{4} \implies \text{Kelvin–Helmholtz billows possible}`,
      String.raw`\text{Pacanowski–Philander Closure:}\quad \nu_V = \nu_{\text{bg}} + \frac{\nu_0}{(1 + 5\,\mathrm{Ri}_g)^2}, \qquad K_V = K_{\text{bg}} + \frac{\nu_V}{1 + 5\,\mathrm{Ri}_g}`,
    ],
    numericalNotes: [
      'When the density interface is much thinner than the shear layer (δ_ρ ≪ δ_u) and Ri_b ≳ 0.25, Kelvin–Helmholtz billows give way to counter-propagating Holmboe cusps (see w10-holmboe-instability).',
      'In rotating fronts with lateral buoyancy gradient M² = |∇_H b|, Symmetric Instability triggers whenever Ertel PV turns negative (f q < 0, equivalent to Ri_b < 1; see w10-symmetric-instability).',
    ],
    codeRefs: [
      'src/wasm-engine/src/hydro3d/baroclinic.rs',
      'src/web-lab/src/features/presets-gfd/gfdPresets.ts',
    ],
    relatedIds: ['theory-vaschy-buckingham', 'algo-ekman-vertical-mixing', 'algo-nonhydrostatic-line-pcg', 'dim-burger'],
  },
  {
    id: 'dim-peclet-aspect',
    title: 'Péclet Number (Pe) & Aspect Ratio (δ = H/L)',
    category: 'diagnostic',
    symbolLatex: String.raw`\mathrm{Pe} = \frac{U L}{K}, \qquad \mathrm{Pe}_\Delta = \frac{U \Delta x}{K}, \qquad \delta = \frac{H}{L}`,
    units: 'dimensionless',
    staggerLocation: 'scalar',
    summary:
      'Péclet number Pe = UL/K compares advective tracer transport to molecular/eddy diffusion; grid Péclet Pe_Δ = UΔx/K governs numerical dispersion. Aspect ratio δ = H/L quantifies vertical-to-horizontal slenderness: hydrostatic pressure holds to O(δ²), whereas δ ~ O(0.1–1) demands full non-hydrostatic pressure projection.',
    equationsLatex: [
      String.raw`\mathrm{Pe} = \frac{U L}{K} = \mathrm{Re}\,\mathrm{Pr}, \qquad \mathrm{Pe}_\Delta = \frac{U \Delta x}{K}`,
      String.raw`\delta = \frac{H}{L}, \qquad \frac{|Dw/Dt|}{|g\,\rho'/\rho_0|} \sim \delta^2 \begin{cases} \ll 1 & \text{hydrostatic } (\partial p_h/\partial z = -\rho g) \\ O(1) & \text{non-hydrostatic Line-PCG } (p = p_h + q) \end{cases}`,
    ],
    numericalNotes: [
      'Second-order centered advection exhibits dispersive over/undershoots whenever Pe_Δ > 2. SHEL’s TVD-MC, Koren U3, and Suresh–Huynh MP5 limiters remain monotonicity-preserving even at Pe = ∞ (K = 0).',
      'Compare a 100 km ocean eddy (H = 200 m, δ = 0.002 → δ² = 4×10⁻⁶, strictly hydrostatic) against a 2DV lock-exchange tank or submarine sill (H = 100 m, L = 150 m, δ = 0.67 → non-hydrostatic Line-PCG essential).',
    ],
    codeRefs: [
      'src/web-lab/src/features/presets-gfd/gfdPresets.ts',
      'src/wasm-engine/src/hydro3d/non_hydrostatic.rs',
    ],
    relatedIds: ['theory-vaschy-buckingham', 'var-k-diff', 'algo-beckers-vandermonde', 'algo-nonhydrostatic-line-pcg', 'dim-reynolds'],
  },

  // =========================================================================
  // 7. PLANETARY CUBED-SPHERE GFD & INVERSE DATA ASSIMILATION (v5.0 & v5.1)
  // =========================================================================
  {
    id: 'geom-cubed-sphere',
    title: 'Equiangular Gnomonic Cubed-Sphere Mesh (C_N × 6)',
    category: 'algorithm',
    symbolLatex: String.raw`\sqrt{g}(\alpha,\beta) = \frac{R^2 \sec^2\!\alpha\,\sec^2\!\beta}{\left(1 + \tan^2\!\alpha + \tan^2\!\beta\right)^{3/2}}`,
    units: 'm^2/rad^2',
    staggerLocation: 'T',
    summary:
      'Quasi-uniform 6-panel spherical tiling formed by projecting the 6 faces of a cube onto the sphere using equiangular central angles (α, β ∈ [-π/4, π/4]). Eliminates the lat-lon polar CFL singularity while preserving exact finite-volume mass conservation across all 12 cube edges.',
    equationsLatex: [
      String.raw`X = \tan\alpha, \quad Y = \tan\beta, \quad \delta = \sqrt{1 + X^2 + Y^2}, \qquad \alpha,\beta \in \left[-\frac{\pi}{4}, \frac{\pi}{4}\right]`,
      String.raw`g_{ij} = \frac{R^2}{\delta^4 \cos^2\!\alpha \cos^2\!\beta}\begin{pmatrix} 1+X^2 & -XY \\ -XY & 1+Y^2 \end{pmatrix}, \qquad \sqrt{g} = \frac{R^2\left(1+X^2\right)\left(1+Y^2\right)}{\delta^3}`,
      String.raw`\Delta V_{f,i,j} = \sqrt{g}_{f,i,j}\,\Delta\alpha\,\Delta\beta, \qquad \sum_{f=0}^{5}\sum_{i,j} \Delta V_{f,i,j} = 4\pi R^2`,
    ],
    numericalNotes: [
      'Maximum-to-minimum cell area ratio across the entire globe is only ~√2 ≈ 1.414 (compared to ∞ at the poles of a lat-lon grid), allowing ~10× larger explicit time steps.',
      'SHEL stores 3D Cartesian unit-vector velocity components or contravariant fluxes with exact 12-edge ghost-halo rotation (90°/180°/270° panel orientation maps) so cross-panel flux exchange is strictly conservative.',
      'Supports C24 (3,456 cells) and C36 (7,776 cells) in real-time browser WASM with 3D Three.js + orthographic Canvas2D globe rendering.',
    ],
    codeRefs: [
      'src/wasm-engine/src/planetary/grid.rs',
      'src/wasm-engine/src/planetary/solver.rs',
      'docs/wasm-lab/PLANETARY_V5_SPEC.md',
    ],
    relatedIds: ['algo-cgrid', 'eq-continuity', 'eq-spherical-swe', 'theory-rhines-rossby-haurwitz', 'model-held-suarez-gcm'],
  },
  {
    id: 'eq-spherical-swe',
    title: 'Spherical Shallow-Water Equations: (λ, φ) & Vector-Invariant Covariant Form',
    category: 'equation',
    symbolLatex: String.raw`\frac{\partial u_1}{\partial t} = -\frac{\partial E}{\partial\xi} + \sqrt{g}\,u^2(f+\zeta), \qquad \frac{\partial u_2}{\partial t} = -\frac{\partial E}{\partial\eta} - \sqrt{g}\,u^1(f+\zeta)`,
    units: 'm^2/s^2 (covariant)',
    staggerLocation: 'T',
    summary:
      'Rotating shallow-water equations on the sphere of radius R: shown both in classical geographic spherical coordinates (λ, φ) with curvature/metric terms (u tan φ / R) and in SHEL’s Christoffel-free vector-invariant covariant cubed-sphere formulation (u₁, u₂, u¹, u²).',
    equationsLatex: [
      String.raw`\text{Spherical }(\lambda,\phi)\text{ Continuity:}\quad \frac{\partial h}{\partial t} + \frac{1}{R\cos\phi}\left[\frac{\partial(hu)}{\partial\lambda} + \frac{\partial(hv\cos\phi)}{\partial\phi}\right] = 0`,
      String.raw`\text{Spherical }(\lambda,\phi)\text{ Momentum:}\quad \frac{Du}{Dt} - \left(f + \frac{u\tan\phi}{R}\right)v = -\frac{g}{R\cos\phi}\frac{\partial(h+h_s)}{\partial\lambda}, \qquad \frac{Dv}{Dt} + \left(f + \frac{u\tan\phi}{R}\right)u = -\frac{g}{R}\frac{\partial(h+h_s)}{\partial\phi}`,
      String.raw`\text{Spherical Vorticity:}\quad \zeta = \frac{1}{R\cos\phi}\left[\frac{\partial v}{\partial\lambda} - \frac{\partial(u\cos\phi)}{\partial\phi}\right], \qquad f(\phi) = 2\Omega\sin\phi`,
      String.raw`\text{Covariant Cubed-Sphere Continuity \& Vorticity:}\quad \frac{\partial h}{\partial t} = -\frac{1}{\sqrt{g}}\left[\frac{\partial(\sqrt{g}\,h\,u^1)}{\partial\xi} + \frac{\partial(\sqrt{g}\,h\,u^2)}{\partial\eta}\right], \qquad \zeta = \frac{1}{\sqrt{g}}\left(\frac{\partial u_2}{\partial\xi} - \frac{\partial u_1}{\partial\eta}\right)`,
      String.raw`\text{Covariant Momentum \& Bernoulli Head:}\quad E = g(h+h_s) + \Phi_{\mathrm{tide}} + \frac{1}{2}(u_1 u^1 + u_2 u^2), \qquad u^i = g^{ij}u_j`,
    ],
    numericalNotes: [
      'In classical (λ, φ) coordinates, both the grid spacing Δx = R cos φ Δλ → 0 and the metric curvature factor tan φ → ∞ blow up at the poles.',
      'By evolving covariant velocity components u_i = v·a_i in vector-invariant form, ALL Christoffel symbols Γ^k_{ij} cancel identically while preserving exact Bernoulli energy and relative vorticity on all 6 cubed-sphere panels.',
      'Across the 12 cube panel seams, SHEL interpolates 3D Cartesian velocity v = u¹a₁ + u²a₂ via cubic Lagrange stencils in the 2-cell ghost ring (NG=2) and enforces exact telescopic mass-flux equality via EdgeFluxPair.',
    ],
    codeRefs: [
      'src/wasm-engine/src/planetary/grid.rs',
      'src/wasm-engine/src/planetary/solver.rs',
      'docs/wasm-lab/PLANETARY_V5_SPEC.md',
    ],
    relatedIds: ['geom-cubed-sphere', 'eq-spherical-ogcm-3d', 'eq-continuity', 'eq-momentum-u', 'theory-rhines-rossby-haurwitz', 'model-held-suarez-gcm'],
  },
  {
    id: 'eq-spherical-ogcm-3d',
    title: '3D Spherical Primitive Equations: Boussinesq OGCM (λ, φ, z) & Atmospheric GCM (λ, φ, σ)',
    category: 'equation',
    symbolLatex: String.raw`\frac{D\mathbf{u}_h}{Dt} + \left(f + \frac{u\tan\phi}{R}\right)\hat{\mathbf{k}}\times\mathbf{u}_h = -\frac{1}{\rho_0}\nabla_S p + \mathcal{F}, \qquad \frac{\partial p}{\partial z} = -\rho g`,
    units: 'm/s^2, Sv',
    staggerLocation: 'T',
    summary:
      'Complete 3D hydrostatic primitive equations on the rotating sphere for both the Boussinesq Global Ocean General Circulation Model (OGCM in geographic (λ, φ, z) and covariant cubed-sphere coordinates) and the 3D σ-coordinate Atmospheric GCM.',
    equationsLatex: [
      String.raw`\text{OGCM }(\lambda,\phi,z)\text{ Momentum:}\quad \frac{Du}{Dt} - \left(f + \frac{u\tan\phi}{R}\right)v = -\frac{1}{\rho_0 R\cos\phi}\frac{\partial p}{\partial\lambda} + \frac{\partial}{\partial z}\!\left(K_v\frac{\partial u}{\partial z}\right) - \nu_4\nabla_h^4 u`,
      String.raw`\frac{Dv}{Dt} + \left(f + \frac{u\tan\phi}{R}\right)u = -\frac{1}{\rho_0 R}\frac{\partial p}{\partial\phi} + \frac{\partial}{\partial z}\!\left(K_v\frac{\partial v}{\partial z}\right) - \nu_4\nabla_h^4 v, \qquad \frac{D}{Dt} = \frac{\partial}{\partial t} + \frac{u}{R\cos\phi}\frac{\partial}{\partial\lambda} + \frac{v}{R}\frac{\partial}{\partial\phi} + w\frac{\partial}{\partial z}`,
      String.raw`\text{3D Continuity \& Free Surface:}\quad \frac{1}{R\cos\phi}\left[\frac{\partial u}{\partial\lambda} + \frac{\partial(v\cos\phi)}{\partial\phi}\right] + \frac{\partial w}{\partial z} = 0, \qquad \frac{\partial\eta}{\partial t} = -\nabla_S\cdot\!\int_{-H}^{0}\mathbf{u}_h\,dz`,
      String.raw`\text{Hydrostatic Baroclinic Pressure \& EOS:}\quad \frac{p(z)}{\rho_0} = g\eta + g\int_z^0 \frac{\rho - \rho_0}{\rho_0}\,dz', \qquad \frac{\rho - \rho_0}{\rho_0} = -\alpha_T(T - T_{\mathrm{ref}})`,
      String.raw`\text{OGCM Heat \& Global MOC:}\quad \frac{DT}{Dt} = \frac{\partial}{\partial z}\!\left(\kappa_v\frac{\partial T}{\partial z}\right) + \frac{T^*(\phi)-T}{\tau_T}\Big|_{k=0} + \mathcal{C}_{\mathrm{conv}}, \qquad \Psi_{\mathrm{MOC}}(\phi,z) = \iint v\,R\cos\phi\,dz'\,d\lambda`,
      String.raw`\text{Cubed-Sphere Covariant 3D Form:}\quad \frac{\partial u_{1,k}}{\partial t} = -\frac{\partial E_k}{\partial\xi} + \sqrt{g}\,u_k^2(f+\zeta_k) - w\frac{\partial u_1}{\partial z} + \mathcal{F}_1, \qquad E_k = \frac{p_k}{\rho_0} + \frac{1}{2}(u_{1,k}u_k^1 + u_{2,k}u_k^2)`,
    ],
    numericalNotes: [
      'In SHEL (baroclinic3d.rs), the 3D Earth Global Ocean OGCM integrates hydrostatic baroclinic pressure top-to-bottom from free surface gη using thermal expansion α_T = 2×10⁻⁴ K⁻¹, applies zonal wind stress (Trades, Westerlies, Roaring 50s ACC through Drake Passage) and Haney surface restoring T*(φ), and enforces convective adjustment when ∂T/∂z < 0.',
      'The 3D Atmospheric GCM shares the exact same Christoffel-free covariant cubed-sphere engine with σ = p/p_s, Exner function Π = (p/p₀)^κ, bottom-to-top hydrostatic geopotential Φ, surface pressure tendency ∂_t p_s, and vertical σ-dot advection.',
    ],
    codeRefs: [
      'src/wasm-engine/src/planetary/baroclinic3d.rs',
      'src/wasm-engine/src/planetary/earth.rs',
      'docs/wasm-lab/PLANETARY_V5_SPEC.md',
    ],
    relatedIds: ['eq-spherical-swe', 'geom-cubed-sphere', 'model-held-suarez-gcm', 'climate-snowball-earth', 'algo-hydro3d-csr'],
  },
  {
    id: 'theory-rhines-rossby-haurwitz',
    title: 'Rossby–Haurwitz Planetary Waves & Rhines Scale (L_β)',
    category: 'equation',
    symbolLatex: String.raw`\omega = \Omega_0 m - \frac{2(\Omega + \Omega_0)m}{n(n+1)}, \qquad L_\beta = \sqrt{\frac{U}{\beta}}`,
    units: 'rad/s, m',
    staggerLocation: 'scalar',
    summary:
      'Exact spherical harmonic planetary wave modes (Williamson Test 6, wavenumber m=4) and the Rhines arrest scale L_β = √(U/β) where inverse 2D turbulent energy cascade transitions into alternating zonal jets (Jupiter/Saturn banded dynamics).',
    equationsLatex: [
      String.raw`\psi(\lambda,\phi) = -R^2\omega\sin\phi + R^2 K \cos^m\!\phi\sin\phi\cos(m\lambda), \qquad \beta(\phi) = \frac{2\Omega\cos\phi}{R}`,
      String.raw`c_p = \frac{\omega}{k} = \bar{u} - \frac{\beta}{k^2 + l^2 + R_d^{-2}}, \qquad N_{\text{jets}} \approx \frac{\pi R}{2\pi L_\beta} = \frac{R}{2}\sqrt{\frac{\beta}{U}}`,
    ],
    numericalNotes: [
      'In SHEL’s Planetary Observatory, Williamson Test 6 (m=4 Rossby–Haurwitz wave) tests long-time phase-speed fidelity across all 12 cube panel seams.',
      'Fast-rotating gas-giant presets (Jupiter Banded Jets) have large Ω → large β → small L_β, spontaneously carving multiple alternating eastward/westward zonal jets.',
    ],
    codeRefs: [
      'src/wasm-engine/src/planetary/presets.rs',
      'src/web-lab/src/features/planetary/planetaryPresets.ts',
    ],
    relatedIds: ['eq-rossby-waves', 'var-f-beta', 'diag-pv', 'geom-cubed-sphere'],
  },
  {
    id: 'model-held-suarez-gcm',
    title: '3D σ-Coordinate Primitive Equations, Held–Suarez GCM & Global MOC',
    category: 'equation',
    symbolLatex: String.raw`\sigma = \frac{p}{p_s} \in (0, 1], \qquad \frac{DT}{Dt} = \frac{\kappa T \omega}{p} - k_T(\phi,\sigma)\left(T - T_{\mathrm{eq}}(\phi,\sigma)\right)`,
    units: 'K/s, Sv',
    staggerLocation: 'T',
    summary:
      'Hydrostatic 3D spherical General Circulation Model (GCM) in terrain-following pressure σ-coordinates with Held & Suarez (1994) Newtonian thermal relaxation and Rayleigh boundary-layer friction, producing spontaneous baroclinic eddies, mid-latitude jet streams, and Hadley/Ferrel overturning cells.',
    equationsLatex: [
      String.raw`\frac{\partial \mathbf{v}_h}{\partial t} + (\mathbf{v}_h\cdot\nabla)\mathbf{v}_h + \dot{\sigma}\frac{\partial \mathbf{v}_h}{\partial \sigma} + f\hat{\mathbf{k}}\times\mathbf{v}_h = -\nabla\Phi - R_d T\,\nabla\ln p_s - k_v(\sigma)\mathbf{v}_h`,
      String.raw`\frac{\partial \Phi}{\partial \ln\sigma} = -R_d T, \qquad \Psi(\phi,\sigma) = \frac{2\pi R\cos\phi}{g}\int_0^{\sigma} [\bar{v}](\phi,\sigma')\,\bar{p}_s\,d\sigma'`,
      String.raw`T_{\mathrm{eq}}(\phi,\sigma) = \max\!\left\{200\,\mathrm{K},\;\left[315 - 60\sin^2\!\phi - 10\ln\sigma\cos^2\!\phi\right]\sigma^{\kappa}\right\}`,
    ],
    numericalNotes: [
      'SHEL runs a 6-level σ-coordinate global atmosphere (Held–Suarez, Tidally Locked Exoplanet, Moist ITCZ, Snowball Earth) and a 6-level Boussinesq Earth Global Ocean (OGCM) with continental mask, wind stress, and Atlantic/Pacific meridional overturning.',
      'The Meridional Slice Panel plots zonal-mean [u], [T], [q] and overturning streamfunction Ψ(φ, σ) interactively with clickable altitude/depth level selection.',
    ],
    codeRefs: [
      'src/wasm-engine/src/planetary/baroclinic3d.rs',
      'src/web-lab/src/features/planetary/MeridionalSlicePanel.tsx',
    ],
    relatedIds: ['geom-cubed-sphere', 'algo-hydro3d-csr', 'climate-snowball-earth', 'dim-rossby'],
  },
  {
    id: 'climate-snowball-earth',
    title: 'Budyko–Sellers Ice–Albedo Bifurcation & Clausius–Clapeyron Moisture',
    category: 'equation',
    symbolLatex: String.raw`\frac{S}{4}\bigl(1 - \alpha(T)\bigr) = A + B\,T, \qquad q_s(T,p) = \frac{\varepsilon\,e_s(T)}{p}`,
    units: 'W/m^2, kg/kg',
    staggerLocation: 'T',
    summary:
      'Nonlinear planetary climate feedbacks: positive ice–albedo feedback creates bistable Warm-Earth and Snowball-Earth equilibria separated by a saddle-node tipping point (hysteresis loop in S/S₀), while Clausius–Clapeyron latent heat release drives tropical ITCZ convection.',
    equationsLatex: [
      String.raw`\alpha(T) = \alpha_{\mathrm{ocean}} + \left(\alpha_{\mathrm{ice}} - \alpha_{\mathrm{ocean}}\right)\,\frac{1}{2}\left[1 - \tanh\!\left(\frac{T - T_{\mathrm{freeze}}}{\Delta T_{\mathrm{ice}}}\right)\right]`,
      String.raw`e_s(T) = e_{s0}\exp\!\left[\frac{L_v}{R_v}\left(\frac{1}{T_0} - \frac{1}{T}\right)\right], \qquad \Delta T_{\mathrm{latent}} = \frac{L_v}{c_p}\max(0,\, q - q_s)`,
    ],
    numericalNotes: [
      'Lowering the live Solar Constant slider S/S₀ below ~0.92 triggers runaway sea-ice advance to the equator (Snowball Earth, white ice cap on the 3D globe).',
      'Because ice reflects ~62% of sunlight (vs. ~25% for open ocean), raising S/S₀ back to 1.00 does NOT melt the planet — demonstrating true climate hysteresis until S/S₀ exceeds ~1.18–1.25.',
    ],
    codeRefs: [
      'src/wasm-engine/src/planetary/baroclinic3d.rs',
      'src/web-lab/src/features/planetary/Globe3DViewport.tsx',
      'src/web-lab/src/features/planetary/MeridionalSlicePanel.tsx',
    ],
    relatedIds: ['model-held-suarez-gcm', 'geom-cubed-sphere'],
  },
  {
    id: 'algo-enkf-assimilation',
    title: 'Ensemble Kalman Filter (EnKF) & Gaspari–Cohn Localization',
    category: 'algorithm',
    symbolLatex: String.raw`\mathbf{K} = \bigl(\boldsymbol{\rho}_{\mathrm{GC}} \circ \mathbf{P}^f\bigr)\mathbf{H}^T \left(\mathbf{H}\bigl(\boldsymbol{\rho}_{\mathrm{GC}} \circ \mathbf{P}^f\bigr)\mathbf{H}^T + \mathbf{R}\right)^{-1}`,
    units: 'state / obs',
    staggerLocation: 'T',
    summary:
      'Monte Carlo sequential data assimilation (Evensen 1994; Burgers et al. 1998) that evolves N parallel model forecasts, estimates flow-dependent error covariance P^f directly from ensemble spread, and blends sparse noisy observations into both observed (η) and unobserved (u, v, C) state variables.',
    equationsLatex: [
      String.raw`\mathbf{P}^f = \frac{1}{N-1}\sum_{k=1}^{N}\left(\mathbf{x}_k^f - \bar{\mathbf{x}}^f\right)\left(\mathbf{x}_k^f - \bar{\mathbf{x}}^f\right)^T, \qquad \mathbf{x}_k^f \leftarrow \bar{\mathbf{x}}^f + \sqrt{1+\alpha_{\mathrm{infl}}}\left(\mathbf{x}_k^f - \bar{\mathbf{x}}^f\right)`,
      String.raw`\mathbf{x}_k^a = \mathbf{x}_k^f + \mathbf{K}\left(\mathbf{y} + \boldsymbol{\epsilon}_k - \mathbf{H}\mathbf{x}_k^f\right), \qquad \boldsymbol{\epsilon}_k \sim \mathcal{N}(\mathbf{0}, \mathbf{R})`,
      String.raw`\rho_{\mathrm{GC}}(z) = \begin{cases} 1 - \frac{5}{3}z^2 + \frac{5}{8}z^3 + \frac{1}{2}z^4 - \frac{1}{4}z^5 & 0 \le z \le 1 \\ -\frac{2}{3}z^{-1} + 4 - 5z + \frac{5}{3}z^2 + \frac{5}{8}z^3 - \frac{1}{2}z^4 + \frac{1}{12}z^5 & 1 < z \le 2 \\ 0 & z > 2 \end{cases}, \quad z = \frac{r}{L_{\mathrm{loc}}}`,
    ],
    numericalNotes: [
      'Cross-variate covariance P^f_{u\eta} couples sea-surface height observations η directly to unobserved velocity components (u, v) via geostrophic and wave-phase correlations.',
      'Gaspari–Cohn (1999) compact-support localization zeroes spurious long-range sampling correlations beyond r = 2 L_loc, preventing filter divergence when N ≪ state dimension.',
      'Multiplicative covariance inflation (α_infl > 0) counteracts finite-ensemble under-dispersion so the filter never stops trusting new observations.',
    ],
    codeRefs: [
      'src/wasm-engine/src/assimilation/enkf.rs',
      'src/web-lab/src/features/assimilation/AssimilationWorkspace.tsx',
      'docs/ENKF_ADJOINT_GUIDE.md',
    ],
    relatedIds: ['algo-discrete-adjoint', 'eq-continuity', 'eq-momentum-u', 'var-eta'],
  },
  {
    id: 'algo-discrete-adjoint',
    title: 'Exact Discrete Adjoint (Mᵀ) & Backward Source Inversion',
    category: 'algorithm',
    symbolLatex: String.raw`\left\langle \mathcal{M}\,\delta\mathbf{x},\, \mathbf{y}\right\rangle = \left\langle \delta\mathbf{x},\, \mathcal{M}^T \mathbf{y}\right\rangle, \qquad \nabla_{\mathbf{x}_0} J = \mathcal{M}^T \nabla_{\mathbf{x}_T} J`,
    units: 'dJ / dx_0',
    staggerLocation: 'T',
    summary:
      'Reverse-mode exact transpose of the discrete forward PDE operator M. Computes the sensitivity of a target forecast metric J(x_T) with respect to EVERY initial grid point (η_0, u_0, v_0, C_0) in a single backward integration — enabling coastal surge attribution and backward pollutant source inversion.',
    equationsLatex: [
      String.raw`\delta\mathbf{x}_T = \mathcal{M}_{T-1}\cdots\mathcal{M}_1\mathcal{M}_0\,\delta\mathbf{x}_0 \;\Longrightarrow\; \boldsymbol{\lambda}_0 = \mathcal{M}_0^T\mathcal{M}_1^T\cdots\mathcal{M}_{T-1}^T\,\boldsymbol{\lambda}_T`,
      String.raw`\text{Dot-Product Identity:}\quad \epsilon_{\mathrm{adj}} = \frac{\left|\langle \mathcal{M}\delta\mathbf{x}_0,\, \boldsymbol{\lambda}_T\rangle - \langle \delta\mathbf{x}_0,\, \mathcal{M}^T\boldsymbol{\lambda}_T\rangle\right|}{\left|\langle \mathcal{M}\delta\mathbf{x}_0,\, \boldsymbol{\lambda}_T\rangle\right|} \sim 10^{-14}`,
      String.raw`\text{Source Inversion:}\quad \hat{\mathbf{s}}_0 = \arg\max_{i,j}\, \lambda_{C;0}(i,j) \quad \text{given sensor alert at } (x^*, y^*, T)`,
    ],
    numericalNotes: [
      'Whereas finite-difference sensitivity requires N_grid ≈ 1,000+ forward runs (one per initial grid cell), the discrete adjoint computes the exact gradient across the entire map in ONE backward sweep.',
      'SHEL verifies its hand-coded Rust C-grid SWE and upwind advection–diffusion adjoints live via the inner-product identity to machine precision (~10⁻¹⁴ – 10⁻¹⁵).',
    ],
    codeRefs: [
      'src/wasm-engine/src/assimilation/adjoint.rs',
      'src/wasm-engine/src/assimilation/tests.rs',
      'docs/ENKF_ADJOINT_GUIDE.md',
    ],
    relatedIds: ['algo-enkf-assimilation', 'eq-continuity', 'eq-momentum-u', 'algo-flux-advection'],
  },
  {
    id: 'grid-vertical-coordinates-3d',
    title: '3D Vertical Coordinates: σ (Terrain-Following) vs. z-Level & Hybrid',
    category: 'algorithm',
    symbolLatex: String.raw`\sigma = \frac{z - \eta}{H + \eta} \in [-1, 0], \qquad \nabla_z p = \nabla_\sigma p - \frac{\partial p}{\partial \sigma}\nabla_\sigma z`,
    units: 'dimensionless σ or m (z)',
    staggerLocation: 'T',
    summary:
      'Trade-off between terrain-following σ-coordinates (smooth bottom boundary layers, prone to steep-slope pressure-gradient error & thin-layer shallow wind amplification) and geopotential z-level coordinates (exact zero PG error, uniform surface layer, true 3D seabed masking with MITgcm hFacMin = 0.25 partial bottom cells), plus MOHID-style sigma_top hybrid & ALE coordinates.',
    equationsLatex: [
      String.raw`\sigma = \frac{z - \eta(x,y,t)}{H(x,y) + \eta(x,y,t)}, \qquad \text{Haney slope parameter } r = \frac{|\Delta H|}{2\bar{H}}`,
      String.raw`\nabla_z p = \nabla_\sigma p - \frac{\partial p}{\partial \sigma}\nabla_\sigma z \quad (\text{zero cancellation error on horizontal } z\text{-levels})`,
      String.raw`\Delta z_{k_{\mathrm{bot}}} \ge h_{\mathrm{FacMin}}\,\Delta z_{\mathrm{nom}} \quad (h_{\mathrm{FacMin}} = 0.25 \text{ MITgcm lopped bottom cell})`,
    ],
    numericalNotes: [
      'σ-coordinates shine on shallow shelves, idealized salt wedges, and smooth bottom overflows (H_max/H_min < 10), especially paired with Shchepetkin & McWilliams (2003) 4th-order cubic-spline PG.',
      'Stretched z-levels (cartesian) have exact zero horizontal PG error, uniform top-layer thickness for wind stress τ/(ρ₀ Δz), and natural 3D seabed masking — making them superior for steep shelf-to-abyssal domains (Tagus → Lisbon Shelf, Strait of Gibraltar, Nazaré Canyon).',
      'Hybrid coordinates (MOHID sigma_top, HYCOM/MOM6 ALE) combine σ-layers near the surface/shelf with z-level or isopycnal layers in the deep stratified interior.',
    ],
    codeRefs: [
      'src/wasm-engine/src/csr3d.rs',
      'src/wasm-engine/src/hydro3d/step.rs',
      'src/web-lab/src/features/bathy-import/liveOceanCoupler.ts',
      'docs/aibrain/vertical-coordinates-sigma-vs-zlevel.md',
    ],
    relatedIds: ['eq-spherical-ogcm-3d', 'eq-continuity', 'eq-momentum-u'],
  },
  {
    id: 'algo-multidim-fv-2d-3d',
    title: 'Full 2D & 3D Multidimensional Finite-Volume Advection (CTU, MUSCL-2D, U3-2D, U5-2D/3D)',
    category: 'algorithm',
    symbolLatex: String.raw`\bar{F}_{i+\frac{1}{2},j} = \sum_{g=1}^{N_g} w_g\, (Hu)(\xi_g)\, q(\xi_g)`,
    staggerLocation: 'U',
    summary:
      'Genuine multidimensional finite-volume face quadrature integrating (H u q) pointwise at Gauss–Legendre transverse nodes using exact rational cell-average deconvolution, eliminating the O(Δx²) sub-face covariance error of 1D dimension-by-dimension stencils on sheared and vortical flows.',
    equationsLatex: [
      String.raw`q_{i+\frac{1}{2},j}^{\mathrm{CTU}} = q_{i,j} - \frac{\Delta t}{2\Delta y}\!\left[v^+(q_{i,j}-q_{i,j-1}) + v^-(q_{i,j+1}-q_{i,j})\right] \quad (\text{U1-2D / CTU})`,
      String.raw`q(x_{i+\frac{1}{2}}, y_j \pm \tfrac{\Delta y}{2\sqrt{3}}) = \hat{q}_j \pm \frac{1}{4\sqrt{3}}\!\left(\hat{q}_{j+1}-\hat{q}_{j-1}\right) \quad (\text{U3-2D / GL2})`,
      String.raw`q(0) = \frac{3}{640}\hat{q}_{-2} - \frac{29}{480}\hat{q}_{-1} + \frac{1067}{960}\hat{q}_0 - \frac{29}{480}\hat{q}_{+1} + \frac{3}{640}\hat{q}_{+2} \quad (\text{U5-2D / GL3})`,
      String.raw`q\!\left(\pm\sqrt{\tfrac{3}{20}}\right) = \left(-\tfrac{3}{800}\hat{q}_{-2} + \tfrac{29}{600}\hat{q}_{-1} + \tfrac{1093}{1200}\hat{q}_0 + \tfrac{29}{600}\hat{q}_{+1} - \tfrac{3}{800}\hat{q}_{+2}\right) \pm \sqrt{\tfrac{3}{20}}\!\left(\tfrac{11}{120}\hat{q}_{-2} - \tfrac{41}{60}\hat{q}_{-1} + \tfrac{41}{60}\hat{q}_{+1} - \tfrac{11}{120}\hat{q}_{+2}\right)`,
    ],
    numericalNotes: [
      'Stencil sizes: U1-2D (3 upwind / 6 bidir; 3D: 9/18), MUSCL-2D & U3-2D (9/12, 2 GL2 pts; 3D: 27/36, 4 GL2 pts), U5-2D (5x5 = 25 upwind / 30 bidir, 3 GL3 pts; 3D: 5x5x5 = 125 upwind / 150 bidir, 9 GL3 pts).',
      'Sheared 2D vortex benchmark (f=0, N=128): U5-1D saturates at O(Δx²) (2.01e-4) while U5-2D hits exact O(Δx⁵) (7.22e-9, 27,800x lower error). Coarse N=32 U5-2D beats N=128 U5-1D by 27x in accuracy and ~10x in runtime.',
      'U1-2D (CTU) strictly dominates U1-1D on 45° oblique flows: lower error, lower anisotropy (1.44x vs 1.53x), and 34% faster thanks to relaxed CFL max(CFL_x, CFL_y) <= 1.',
    ],
    codeRefs: [
      'src/wasm-engine/src/advection_2d.rs',
      'src/wasm-engine/examples/bench_2d_stencils.rs',
      'docs/scientific/v6.3.0/docs/ch02-numerics/advection.md',
    ],
    relatedIds: ['algo-beckers-vandermonde', 'algo-ho2d-swe-rk4', 'algo-kronecker-coriolis6', 'recipe-dryland-order-cascade'],
  },
  {
    id: 'algo-ho2d-swe-rk4',
    title: 'Full 5th/6th-Order 2D Barotropic SWE Solver (ho_2d_rk4)',
    category: 'algorithm',
    symbolLatex: String.raw`\mathrm{PGF}_u^{\mathrm{S6}} = -g\sum_{g=1}^3 w_g\, H(\xi_g)\left(\frac{-9\eta_{-2}+125\eta_{-1}-2250\eta_0+2250\eta_1-125\eta_2+9\eta_3}{1920\Delta x}\right)_{\!\xi_g}`,
    staggerLocation: 'U',
    summary:
      'Simultaneously upgrades ALL 2D barotropic SWE terms—6th-order GL3 continuity, 6th-order GL3 staggered pressure gradient, 6th-order 36-point skew-symmetric Kronecker Coriolis, 5th-order U5-2D momentum advection, and classical RK4—eliminating the O(Δx²) weakest-link ceiling of standard C-grid ocean models.',
    equationsLatex: [
      String.raw`H_{i+\frac{1}{2}}^{\mathrm{C6}} = \frac{H_{-2} - 8H_{-1} + 37H_0 + 37H_1 - 8H_2 + H_3}{60}, \qquad \bar{M}^x = \sum_{g=1}^3 w_g H(\xi_g) u(\xi_g)`,
      String.raw`\left.\frac{\partial\eta}{\partial x}\right|_{i+\frac{1}{2}}^{\mathrm{S6}} = \frac{-9\eta_{-2} + 125\eta_{-1} - 2250\eta_0 + 2250\eta_1 - 125\eta_2 + 9\eta_3}{1920\,\Delta x} + \mathcal{O}(\Delta x^6)`,
      String.raw`|-gH\nabla_6\eta + fH\mathcal{C}_6\mathbf{u}|_{N=128} = 1.95\times 10^{-13}\;\text{m}^2\text{s}^{-2} \quad (3.96\times 10^6\times\text{ tighter than O(2)})`,
    ],
    numericalNotes: [
      'Breaks the weakest-link ceiling: upgrading advection alone inside an O(2) C-grid solver yields negligible gain in geostrophic balance, whereas upgrading PGF, Coriolis, continuity, advection, and RK4 together recovers exact p = 5.99 convergence.',
      'Even at coarse N=16 resolution, O(6) HO-2D achieves a 16x tighter geostrophic balance residual than O(2) C-grid at N=128—unlocking mesoscale eddies and sharp filaments on coarse grids.',
      'Selectable directly in Model Builder and Method Recipe Builder as Integrator: High-Order 2D SWE (O6 + U5-2D + RK4).',
    ],
    codeRefs: [
      'src/wasm-engine/src/high_order_2d.rs',
      'src/wasm-engine/src/stepper.rs',
      'src/wasm-engine/examples/export_2d_maps.rs',
    ],
    relatedIds: ['algo-multidim-fv-2d-3d', 'algo-kronecker-coriolis6', 'recipe-dryland-order-cascade', 'eq-geostrophic'],
  },
  {
    id: 'algo-kronecker-coriolis6',
    title: '6th-Order Skew-Symmetric Kronecker C-Grid Coriolis (36-Point Stencil)',
    category: 'algorithm',
    symbolLatex: String.raw`\bar{v}^{(6)}_U = \big(\mathcal{I}_x^{(6)} \otimes \mathcal{I}_y^{(6)}\big)\,v, \qquad \mathbf{w}^{(6)} = \frac{1}{256}\big[3,\,-25,\,150,\,150,\,-25,\,3\big]`,
    staggerLocation: 'U',
    summary:
      'Palindromic 6x6 tensor-product C-grid Coriolis operator achieving O((kΔx)⁶) inertial dispersion accuracy while conserving discrete kinetic energy identically to machine precision.',
    equationsLatex: [
      String.raw`\mathbf{w}^{(6)} = \left[\frac{3}{256},\;-\frac{25}{256},\;\frac{150}{256},\;\frac{150}{256},\;-\frac{25}{256},\;\frac{3}{256}\right], \qquad \sum_{m=1}^6 w_m^{(6)} = 1`,
      String.raw`\left\langle \mathbf{u},\, \mathcal{C}_6\mathbf{u} \right\rangle = \sum_{i,j} f\left(u\,\mathcal{C}_6 v - v\,\mathcal{C}_6^{\!\top} u\right) \equiv 0`,
    ],
    numericalNotes: [
      'Extends Track 4 Cor4 (16-pt) to 36 points in the open ocean while cascading smoothly 6x6 -> 4x4 -> 2x2 near dry coastlines and islands.',
      'Pairs with S6 staggered pressure gradient to achieve p = 5.99 geostrophic balance convergence.',
    ],
    codeRefs: [
      'src/wasm-engine/src/high_order_2d.rs',
      'src/web-lab/src/features/stencil-lab/Hydro3DStencilPanel.tsx',
    ],
    relatedIds: ['algo-kronecker-coriolis4', 'algo-ho2d-swe-rk4', 'recipe-dryland-order-cascade'],
  },
  {
    id: 'recipe-dryland-order-cascade',
    title: 'Secret Recipe #8: Order-Adaptive Dry-Land & Wet/Dry Coastline Cascade',
    category: 'secret_recipe',
    symbolLatex: String.raw`\mathcal{O}(6)\,[6{\times}5] \;\longrightarrow\; \mathcal{O}(4)\,[4{\times}3] \;\longrightarrow\; \mathcal{O}(2)\,[2{\times}1] \;\longrightarrow\; 0\ \text{(dry)}`,
    staggerLocation: 'T',
    summary:
      'Mask-aware stencil downgrading that runs full 5th/6th-order 2D/3D operators across open-ocean interiors while automatically stepping down to 4th-order, 2nd-order, and zero-flux around jagged islands, peninsulas, shoals, and dynamic wetting/drying shorelines.',
    equationsLatex: [
      String.raw`\sum_k w_k^{(6)} = \sum_k w_k^{(4)} = \sum_k w_k^{(2)} = 0 \implies \eta \equiv \eta_0 \Rightarrow \mathrm{PGF} \equiv 0\ \forall\,\text{masks}`,
      String.raw`F_{\text{face}} = 0 \iff m_{\text{face}} = 0 \implies \sum_{i,j} m_{T,ij}\,\Delta\eta_{ij} \equiv 0`,
    ],
    numericalNotes: [
      'Verified to machine precision (< 1e-14) on Lake-at-Rest with variable bathymetry, jagged islands, peninsulas, and isolated 1-cell dry shoals.',
      'Eliminates out-of-bounds ghost leakage and dry-cell NaNs without sacrificing 6th-order accuracy in the ocean interior.',
    ],
    codeRefs: [
      'src/wasm-engine/src/high_order_2d.rs',
      'src/wasm-engine/examples/export_2d_maps.rs',
      'docs/scientific/v6.3.0/docs/ch02-numerics/advection.md',
    ],
    relatedIds: ['algo-ho2d-swe-rk4', 'algo-multidim-fv-2d-3d', 'algo-beckers-vandermonde'],
  },
  {
    id: 'algo-wbb-obc-identity',
    title: 'Generalized Weiss–Bourguignon–Brezis (WBB) 4-Rate C-Grid OBC Identity',
    category: 'algorithm',
    symbolLatex: String.raw`\iint_\Omega \frac{1}{2}\!\left(\sigma_n^2 - \delta^2 + \sigma_s^2 - \zeta^2\right)dA = \oint_{\partial\Omega} (u\,\partial_s v - v\,\partial_s u)\,ds \equiv \mathcal{B}(\partial\Omega)`,
    staggerLocation: 'T',
    summary:
      'Exact reference-free kinematic identity (Track 5 JCP) relating the four orthogonal C-grid velocity-gradient rates (stretch, growth/divergence, shear, spin/vorticity) to a zero-corner discrete boundary 1-form closing to IEEE-754 machine precision (< 1e-13).',
    equationsLatex: [
      String.raw`\sigma_n = \partial_x u - \partial_y v,\quad \delta = \partial_x u + \partial_y v,\quad \sigma_s = \partial_x v + \partial_y u,\quad \zeta = \partial_x v - \partial_y u`,
      String.raw`\Delta\mathcal{B}_{2,6} = \big|\mathcal{B}(\partial\Omega_{k=2}) - \mathcal{B}(\partial\Omega_{k=6})\big|,\qquad R_{2,6} = \frac{\Delta\mathcal{B}_{2,6}}{|\mathcal{B}(\partial\Omega_{k=6})| + \epsilon}`,
    ],
    numericalNotes: [
      'Closes identically to < 1e-13 on any rectangular Arakawa C-grid sub-box with zero corner residuals, enabling live reference-free OBC reflection detection without a large twin domain.',
      'Nested active-collar jumps ΔB_{2,6} and per-edge mismatches (East/West/North/South) localize exactly which open boundary is reflecting outgoing waves or grazing eddies.',
    ],
    codeRefs: [
      'src/wasm-engine/src/diagnostics.rs',
      'src/wasm-engine/examples/track5_wbb_obc_bench.rs',
      'docs/scientific/v6.3.0/docs/ch02-numerics/wbb-obc-tool.md',
    ],
    relatedIds: ['algo-wbb-nonflat-drywet', 'algo-wbb-sponge-tuner', 'obc-flather'],
  },
  {
    id: 'algo-wbb-nonflat-drywet',
    title: 'Extended WBB Theorems: Non-Flat Bathymetry, Green-Law Shoaling & Dry/Wet Land Masks',
    category: 'algorithm',
    symbolLatex: String.raw`\mathrm{LHS}_{\text{wet}}(\Omega_{\text{wet}}) \equiv \mathcal{B}_{\text{OBC}} + \mathcal{B}_{\text{coast}}, \qquad \Delta\mathcal{B}_{2,6}^{\text{topo}} = \big|S_{2,6}\,\mathcal{B}_{k=2}^{\text{wet}} - \mathcal{B}_{k=6}^{\text{wet}}\big|`,
    staggerLocation: 'T',
    summary:
      'Generalizes the Track 5 WBB identity to realistic coastal basins with sloping shelves, canyons, islands, and dynamic wetting/drying cells by separating coastal curvature B_coast from open-edge B_OBC and removing Green-law shoaling bias via S_{2,6} = (H_2/H_6)^(3/2).',
    equationsLatex: [
      String.raw`S_{2,6} = \left(\frac{\bar{H}_{k=2}}{\bar{H}_{k=6}}\right)^{\!3/2}, \qquad \alpha_{\text{topo}} = \frac{|\nabla d|_{\text{OBC}}\cdot W_{\text{collar}}}{\bar{H}_{\text{OBC}}}`,
      String.raw`\mathcal{B}_H(\partial\Omega) = \oint_{\partial\Omega} \big(U\,\partial_s V - V\,\partial_s U\big)\,ds, \qquad \mathbf{U} = H\mathbf{u}`,
    ],
    numericalNotes: [
      'Strict dry-face gating (u=0, v=0 on dry/land faces) preserves exact < 1e-13 WBB closure on arbitrary island and wet/dry topologies while isolating B_coast.',
      'Green-law normalization S_{2,6} collapses identically to 1.0 on flat bottoms and prevents natural topographic wave shoaling from triggering false OBC reflection alarms.',
    ],
    codeRefs: [
      'src/wasm-engine/src/diagnostics.rs',
      'src/web-lab/src/features/wbb-obc-tuner/wbbPrognostic.ts',
      'docs/scientific/v6.3.0/docs/ch02-numerics/wbb-obc-tool.md',
    ],
    relatedIds: ['algo-wbb-obc-identity', 'algo-wbb-sponge-tuner', 'recipe-dryland-order-cascade'],
  },
  {
    id: 'algo-wbb-sponge-tuner',
    title: 'Prognostic WBB Regime Gate & Impedance-Matched Sponge γ* Tuner (2D/2.5D/3D)',
    category: 'algorithm',
    symbolLatex: String.raw`\gamma^* = \frac{\tau^*\,\mathrm{CFL}_{\text{OBC}}}{W\,(1 + 0.5\,\alpha_{\text{topo}})}, \qquad \tau_{\text{sponge}} = \frac{\gamma\,W}{\mathrm{CFL}_{\text{OBC}}},\quad \tau^* \approx 0.45`,
    staggerLocation: 'U',
    summary:
      'A-priori prognostic OBC selector and raised-cosine sponge damping tuner for 2D barotropic, 2.5D two-layer, and 3D baroclinic non-planetary models, preventing both under-damped reflection (τ < 0.15) and steep virtual-wall impedance reflection (τ > 2.0).',
    equationsLatex: [
      String.raw`\mathrm{CFL}_{\text{OBC}} = \frac{c_{\text{eff}}\,\Delta t}{\Delta s}, \qquad \Lambda_f = \frac{|f_0|\,L}{c_{\text{eff}}}`,
      String.raw`w(k) = \frac{\gamma}{2}\!\left(1 + \cos\!\frac{\pi k}{W}\right) \implies \tau_{\text{sponge}} = \frac{\gamma W}{\mathrm{CFL}_{\text{OBC}}}`,
    ],
    numericalNotes: [
      'Reproduces Track 5 Suite C optimal sponge γ* = 0.005 (W=8, H=50m, dt=4s, dx=1000m -> τ* = 0.45) and flags steep sponges (γ=0.08 -> τ = 5.42 > 2.0) as virtual walls.',
      'Available interactively in Model Builder -> Open Boundaries and programmatically via AI handles scenario.diagnoseWbbObc and scenario.applyWbbObcRecommendation.',
    ],
    codeRefs: [
      'src/web-lab/src/features/wbb-obc-tuner/wbbPrognostic.ts',
      'src/web-lab/src/features/wbb-obc-tuner/WbbObcTunerPanel.tsx',
      'src/web-lab/src/features/ai-handles/handleRegistry.ts',
    ],
    relatedIds: ['algo-wbb-obc-identity', 'algo-wbb-nonflat-drywet', 'obc-flather'],
  },
];

export const LEXICON_BY_ID: ReadonlyMap<string, LexiconEntry> = new Map(
  LEXICON_ENTRIES.map((entry) => [entry.id, entry]),
);

export const LEXICON_CATEGORY_META: Record<
  LexiconCategory,
  { label: string; shortLabel: string; badgeClass: string; dotClass: string }
> = {
  equation: {
    label: 'Governing Equations',
    shortLabel: 'Equation',
    badgeClass: 'bg-cyan-500/15 text-cyan-300 border-cyan-500/30',
    dotClass: 'bg-cyan-400',
  },
  variable: {
    label: 'Physical Variables',
    shortLabel: 'Variable',
    badgeClass: 'bg-emerald-500/15 text-emerald-300 border-emerald-500/30',
    dotClass: 'bg-emerald-400',
  },
  algorithm: {
    label: 'Numerical Algorithms',
    shortLabel: 'Algorithm',
    badgeClass: 'bg-violet-500/15 text-violet-300 border-violet-500/30',
    dotClass: 'bg-violet-400',
  },
  boundary_condition: {
    label: 'Boundary Conditions',
    shortLabel: 'BC / OBC',
    badgeClass: 'bg-sky-500/15 text-sky-300 border-sky-500/30',
    dotClass: 'bg-sky-400',
  },
  diagnostic: {
    label: 'Field Diagnostics',
    shortLabel: 'Diagnostic',
    badgeClass: 'bg-rose-500/15 text-rose-300 border-rose-500/30',
    dotClass: 'bg-rose-400',
  },
  secret_recipe: {
    label: 'SHEL Secret Recipes',
    shortLabel: 'Secret Recipe',
    badgeClass: 'bg-amber-500/15 text-amber-300 border-amber-500/30',
    dotClass: 'bg-amber-400',
  },
};

export const STAGGER_BADGE_META: Record<
  NonNullable<LexiconEntry['staggerLocation']>,
  { label: string; badgeClass: string }
> = {
  T: { label: 'T-cell', badgeClass: 'bg-cyan-500/20 text-cyan-200 border-cyan-400/40' },
  U: { label: 'U-face', badgeClass: 'bg-violet-500/20 text-violet-200 border-violet-400/40' },
  V: { label: 'V-face', badgeClass: 'bg-amber-500/20 text-amber-200 border-amber-400/40' },
  W: { label: 'W-corner', badgeClass: 'bg-rose-500/20 text-rose-200 border-rose-400/40' },
  scalar: { label: 'Scalar', badgeClass: 'bg-slate-700/70 text-slate-200 border-slate-500/40' },
};

/** Cross-module alias table so '?' buttons in Builder & Telemetry resolve cleanly. */
export const LEXICON_ALIASES: Record<string, string> = {
  'algo-asselin': 'algo-leapfrog-asselin',
  'algo-wetdry': 'algo-wetting-drying',
  'var-f': 'var-f-beta',
  'var-h': 'var-h',
  'var-H': 'var-h',
  'eq-momentum': 'eq-momentum-u',
  'secret-obc-order': 'recipe-obc-order',
  'obc-closed': 'bc-closed-noslip-freeslip',
  'diag-enstrophy': 'diag-curl',
  'biharmonic': 'algo-biharmonic-viscosity',
  'tvd-mc': 'algo-tvd-mc-tracer',
  'fv-hll': 'algo-fv-godunov-hll',
  'fv-rusanov': 'algo-fv-godunov-hll',
  'two-layer': 'eq-two-layer-baroclinic',
  'rhs-balance': 'diag-rhs-force-balance',
  'inflow-geostrophic': 'obc-inflow-geostrophic',
  'noslip-wall-stress': 'recipe-noslip-wall-shear',
  'rk4-drifters': 'algo-rk4-drifters',
  'dispersion': 'algo-spectral-dispersion',
  'cohesive-sediments': 'algo-cohesive-sediments',
  'krone-partheniades': 'algo-cohesive-sediments',
  'benthic-sod': 'algo-cohesive-sediments',
  'lagrangian-oil': 'algo-lagrangian-oil',
  'oil-weathering': 'algo-lagrangian-oil',
  'hydro3d': 'algo-hydro3d-csr',
  'csr3d': 'algo-hydro3d-csr',
  'ekman': 'algo-ekman-vertical-mixing',
  'pacanowski-philander': 'algo-ekman-vertical-mixing',
  'rpe': 'diag-rpe-ape',
  'ape': 'diag-rpe-ape',
  'rpe-ape': 'diag-rpe-ape',
  'beckers': 'algo-beckers-vandermonde',
  'beckers-vandermonde': 'algo-beckers-vandermonde',
  'mp5': 'algo-beckers-vandermonde',
  'koren': 'algo-beckers-vandermonde',
  'kronecker-coriolis': 'algo-kronecker-coriolis4',
  'coriolis4': 'algo-kronecker-coriolis4',
  'divfree-uv': 'recipe-divfree-uv-cv',
  'boussinesq': 'algo-boussinesq-dispersion',
  'kdv': 'algo-boussinesq-dispersion',
  'soliton': 'algo-boussinesq-dispersion',
  'rossby': 'eq-rossby-waves',
  'upwelling': 'eq-coastal-upwelling-ekman',
  'river-plume': 'eq-coastal-upwelling-ekman',
  'salt-wedge': 'eq-coastal-upwelling-ekman',
  'internal-tide': 'eq-internal-tides-overflows',
  'lock-exchange': 'eq-internal-tides-overflows',
  'dome-overflow': 'eq-internal-tides-overflows',
  'non-hydrostatic': 'algo-nonhydrostatic-line-pcg',
  'nonhydrostatic': 'algo-nonhydrostatic-line-pcg',
  'line-pcg': 'algo-nonhydrostatic-line-pcg',
  'vaschy-buckingham': 'theory-vaschy-buckingham',
  'buckingham': 'theory-vaschy-buckingham',
  'pi-theorem': 'theory-vaschy-buckingham',
  'similitude': 'theory-vaschy-buckingham',
  'reynolds': 'dim-reynolds',
  'burger': 'dim-burger',
  'mach': 'dim-mach-froude',
  'froude': 'dim-mach-froude',
  'rossby-number': 'dim-rossby',
  'var-rossby-radius': 'dim-rossby',
  'ekman-number': 'dim-ekman',
  'richardson': 'dim-richardson',
  'peclet': 'dim-peclet-aspect',
  'aspect-ratio': 'dim-peclet-aspect',
  'eq-wind-stress': 'var-wind-stress',
  'cubed-sphere': 'geom-cubed-sphere',
  'gnomonic': 'geom-cubed-sphere',
  'spherical-swe': 'eq-spherical-swe',
  'spherical-coordinates': 'eq-spherical-swe',
  'covariant-swe': 'eq-spherical-swe',
  'vector-invariant': 'eq-spherical-swe',
  'metric-terms': 'eq-spherical-swe',
  'ogcm': 'eq-spherical-ogcm-3d',
  'spherical-ogcm': 'eq-spherical-ogcm-3d',
  'primitive-equations': 'eq-spherical-ogcm-3d',
  'moc': 'eq-spherical-ogcm-3d',
  'boussinesq-sphere': 'eq-spherical-ogcm-3d',
  'spherical-3d': 'eq-spherical-ogcm-3d',
  'rhines': 'theory-rhines-rossby-haurwitz',
  'rossby-haurwitz': 'theory-rhines-rossby-haurwitz',
  'held-suarez': 'model-held-suarez-gcm',
  'gcm': 'model-held-suarez-gcm',
  'snowball-earth': 'climate-snowball-earth',
  'ice-albedo': 'climate-snowball-earth',
  'clausius-clapeyron': 'climate-snowball-earth',
  'enkf': 'algo-enkf-assimilation',
  'data-assimilation': 'algo-enkf-assimilation',
  'gaspari-cohn': 'algo-enkf-assimilation',
  'kalman': 'algo-enkf-assimilation',
  'adjoint': 'algo-discrete-adjoint',
  'source-inversion': 'algo-discrete-adjoint',
  'dot-product-test': 'algo-discrete-adjoint',
  'vertical-coordinates': 'grid-vertical-coordinates-3d',
  'sigma-coordinates': 'grid-vertical-coordinates-3d',
  'z-level': 'grid-vertical-coordinates-3d',
  'z-coordinates': 'grid-vertical-coordinates-3d',
  'shaved-cells': 'grid-vertical-coordinates-3d',
  'hpge': 'grid-vertical-coordinates-3d',
  'sigma-top': 'grid-vertical-coordinates-3d',
  'u5-2d': 'algo-multidim-fv-2d-3d',
  'u3-2d': 'algo-multidim-fv-2d-3d',
  'muscl-2d': 'algo-multidim-fv-2d-3d',
  'ctu': 'algo-multidim-fv-2d-3d',
  'ho-2d': 'algo-ho2d-swe-rk4',
  'ho_2d_rk4': 'algo-ho2d-swe-rk4',
  'coriolis-6': 'algo-kronecker-coriolis6',
  'cor6': 'algo-kronecker-coriolis6',
  'dryland-cascade': 'recipe-dryland-order-cascade',
  'wbb': 'algo-wbb-obc-identity',
  'wbb-obc': 'algo-wbb-obc-identity',
  'obc-tuner': 'algo-wbb-sponge-tuner',
  'sponge-gamma': 'algo-wbb-sponge-tuner',
  'virtual-wall': 'algo-wbb-sponge-tuner',
  'green-law-wbb': 'algo-wbb-nonflat-drywet',
};

/** Resolve an entry by exact ID, canonical alias, or case-insensitive partial match. */
export function resolveLexiconEntry(id: string | null | undefined): LexiconEntry | null {
  if (!id) return null;
  const exact = LEXICON_BY_ID.get(id);
  if (exact) return exact;
  const aliased = LEXICON_ALIASES[id] ?? LEXICON_ALIASES[id.trim().toLowerCase()];
  if (aliased) {
    const target = LEXICON_BY_ID.get(aliased);
    if (target) return target;
  }
  const needle = id.trim().toLowerCase();
  return (
    LEXICON_ENTRIES.find(
      (e) =>
        e.id.toLowerCase().includes(needle) || e.title.toLowerCase().includes(needle),
    ) ?? null
  );
}
