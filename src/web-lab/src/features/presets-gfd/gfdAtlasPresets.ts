import { createDefaultSide, type ScenarioConfig } from '../../contracts';

/**
 * Wave 9 GFD Atlas Curated Presets — 14 Peer-Reviewed Barotropic, Non-Hydrostatic & 3D Stratified Experiments:
 *
 * Pack A (`w9-gfd-waves-vortices`, 7 presets):
 *  1. `w9-planetary-rossby`     — Planetary Rossby Waves & β-Drift (2D β-plane vortex)
 *  2. `w9-matsuno-gill`         — Matsuno–Gill Equatorial Response (Kelvin + Twin Rossby Split)
 *  3. `w9-taylor-amphidrome`    — Taylor's Problem: Rotating Gulf & Amphidromic Point
 *  4. `w9-topographic-rossby`   — Topographic Rossby / Continental Shelf Waves (β = 0, ∂H/∂y ≠ 0)
 *  5. `w9-bickley-kh-jet`       — Barotropic Kelvin–Helmholtz Bickley Jet (MP5 dye filaments)
 *  6. `w9-vortex-merger`        — Co-Rotating Vortex Merger (Fujiwhara Effect & Inverse Cascade)
 *  7. `w9-boussinesq-soliton`   — Weakly Non-Hydrostatic KdV Solitary Wave (Peregrine Boussinesq)
 *
 * Pack B (`w9-gfd-3d-stratified`, 7 presets):
 *  8. `w9-coastal-upwelling`    — 3D Coastal Wind-Driven Upwelling & Filaments (GOTM k–ε)
 *  9. `w9-lock-exchange-ilicak` — 3D Lock-Exchange Gravity Current (Ilıcak et al. 2012 RPE Benchmark)
 * 10. `w9-ekman-pumping`        — 3D Ekman Spiral, Pumping & Pycnocline Doming
 * 11. `w9-dome-overflow`        — DOME Dense-Water Cascading Overflow (Legg et al. 2006)
 * 12. `w9-river-plume-yankovsky`— 3D Coastal Buoyant River Plume (Yankovsky & Chapman 1997)
 * 13. `w9-estuarine-salt-wedge` — 3D Estuarine Salt Wedge & Tidal Straining (SIPS)
 * 14. `w9-internal-tide-ridge`  — 3D Internal Tide Generation Over a Submarine Ridge
 */

export const GFD_WAVES_VORTICES_PACK_ID = 'w9-gfd-waves-vortices';
export const GFD_STRATIFIED_3D_PACK_ID = 'w9-gfd-3d-stratified';

export function createPlanetaryRossbyPreset(): ScenarioConfig {
  const openEastWest = {
    ...createDefaultSide('flather'),
    sponge: { enabled: true, widthCells: 4, gamma: 0.08 },
  };
  const openNS = createDefaultSide('flather');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-planetary-rossby',
    name: 'Planetary Rossby Waves & β-Drift',
    description:
      'A geostrophically balanced anticyclonic eddy on a mid-latitude β-plane (H = 200 m, f₀ = 8×10⁻⁵ s⁻¹, β = 4×10⁻¹¹ m⁻¹s⁻¹, R_d ≈ 554 km) released east of center drifts steadily westward at c_R ≈ −β/(k² + R_d⁻²) due to planetary potential-vorticity conservation (q = (ζ + f)/H), radiating a trailing planetary Rossby wave wake.',
    teaches:
      'Planetary β-effect and Rossby wave propagation (Rossby 1939; Cushman-Roisin Ch. 9): why oceanic eddies migrate strictly westward with dispersive Rossby wave tails behind them—sweep β → 0 in Builder to watch the vortex stall on an f-plane.',
    grid: { nx: 96, ny: 64, dx: 40000, dy: 40000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 200, numSteps: 2400, asselinNu: 0.08, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'beta_plane', f0: 8.0e-5, beta: 4.0e-11, latitudeDeg: 33.4 },
      viscosity: { enabled: true, nu: 600.0, scheme: 'biharmonic' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: openNS, south: openNS, east: openEastWest, west: openEastWest },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 200.0 } },
    initialElevation: {
      preset: 'gaussian',
      params: { amp: 0.65, sigma: 280000, x0: 2600000, y0: 1280000 },
    },
    initialVelocity: { preset: 'geostrophic_gyre', params: { sigma: 280000 } },
    tracer: {
      enabled: true,
      diffusivityK: 15.0,
      initPreset: 'cylinder',
      advectionScheme: 'mp5',
      params: { c0: 1.0, radius: 300000, x_offset: 680000, y_offset: 0 },
    },
    drifters: { enabled: true, maxCount: 36, trailLength: 80, initPattern: 'eddy_ring' },
  };
}

export function createMatsunoGillPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const openFlather = {
    ...createDefaultSide('flather'),
    sponge: { enabled: true, widthCells: 4, gamma: 0.08 },
  };
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-matsuno-gill',
    name: 'Matsuno–Gill Equatorial Split (Kelvin + Rossby)',
    description:
      'An equatorial β-plane basin (f₀ = 0, β = 2.29×10⁻¹¹ m⁻¹s⁻¹, equivalent depth H = 5 m, c = 7 m/s, L_eq = √(c/β) ≈ 553 km) initialized with a localized equatorial anomaly splits cleanly into a fast eastward-propagating equatorial Kelvin pulse (+c) and twin symmetric westward-propagating n = 1 Rossby gyres (−c/3).',
    teaches:
      'Equatorial waveguide dynamics (Matsuno 1966; Gill 1980): exact eastward/westward asymmetry of tropical waves—the foundation of El Niño–Southern Oscillation (ENSO) ocean–atmosphere adjustment.',
    grid: { nx: 128, ny: 64, dx: 40000, dy: 40000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 750, numSteps: 1200, asselinNu: 0.08, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'beta_plane', f0: 0.0, beta: 2.29e-11, latitudeDeg: 0.0 },
      viscosity: { enabled: true, nu: 800.0, scheme: 'biharmonic' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 5.0e-7, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: openFlather, west: openFlather },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 5.0 } },
    initialElevation: {
      preset: 'gaussian',
      params: { amp: 0.35, sigma: 320000, x0: 2560000, y0: 1280000 },
    },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: true,
      diffusivityK: 20.0,
      initPreset: 'cylinder',
      advectionScheme: 'mp5',
      params: { c0: 1.0, radius: 320000, x_offset: 0, y_offset: 0 },
    },
  };
}

export function createTaylorAmphidromePreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const westTide = {
    ...createDefaultSide('flather'),
    externalEta: { enabled: true, amplitude: 0.8, periodSec: 44714, phaseRad: 0 },
  };
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-taylor-amphidrome',
    name: "Taylor's Problem: Rotating Gulf & Amphidromic Point",
    description:
      'G. I. Taylor (1921) rotating semi-enclosed rectangular gulf (400 × 240 km, H = 40 m, f₀ = 1.2×10⁻⁴ s⁻¹ at 55°N, North Sea scale) forced by an M₂ Flather tide (T = 12.42 h) at the western mouth. Incident and reflected Kelvin waves superpose to create a cyclonic (counter-clockwise) rotary tide around a central zero-amplitude amphidromic point.',
    teaches:
      'Rotating tidal wave reflection (Taylor 1921): how opposing coast-trapped Kelvin waves plus Poincaré evanescent modes at the closed head form a rotary amphidromic system, and how bottom friction shifts the node toward the reflected coast.',
    grid: { nx: 80, ny: 48, dx: 5000, dy: 5000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 45, numSteps: 3600, asselinNu: 0.08, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.2e-4, beta: 0.0, latitudeDeg: 55.3 },
      viscosity: { enabled: true, nu: 20.0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 1.2e-4, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: closed, west: westTide },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 40.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
  };
}

export function createTopographicRossbyPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const periodic = createDefaultSide('periodic');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-topographic-rossby',
    name: 'Topographic Rossby & Continental Shelf Waves',
    description:
      'Pure f-plane continental slope (β = 0, f₀ = 10⁻⁴ s⁻¹) shoaling linearly from 180 m offshore (south) to 26 m at the northern coast. Conservation of potential vorticity q = (ζ + f₀)/H produces an effective topographic β_T = (f₀/H) ∂H/∂y that propagates shelf waves strictly westward with shallow water to the right.',
    teaches:
      'Topographic potential vorticity gradients (β_T = f₀ s / H): how sloping bathymetry mimics Earth’s planetary β-effect on a flat f-plane, steering sub-inertial shelf waves along isobaths with shallow water on the right (NH).',
    grid: { nx: 96, ny: 48, dx: 4000, dy: 4000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 20, numSteps: 3000, asselinNu: 0.08, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0.0, latitudeDeg: 43.3 },
      viscosity: { enabled: true, nu: 15.0, scheme: 'biharmonic' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: periodic, west: periodic },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: {
      preset: 'sloping_beach',
      params: { depth0: 180.0, slope: 0.0008, along_y: 1, min_depth: 20.0 },
    },
    initialElevation: {
      preset: 'gaussian',
      params: { amp: 0.35, sigma: 24000, x0: 270000, y0: 120000 },
    },
    initialVelocity: { preset: 'geostrophic_gyre', params: { sigma: 24000 } },
    tracer: {
      enabled: true,
      diffusivityK: 2.0,
      initPreset: 'cylinder',
      advectionScheme: 'mp5',
      params: { c0: 1.0, radius: 24000, x_offset: -78000, y_offset: -24000 },
    },
  };
}

export function createBickleyKhJetPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const periodic = createDefaultSide('periodic');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-bickley-kh-jet',
    name: 'Barotropic Kelvin–Helmholtz Bickley Jet (MP5 Dye)',
    description:
      'Classic inflectional Bickley shear jet u(y) = U₀ sech²((y − y_c)/L) (U₀ = 1.2 m/s, L = 2.8 km) in a 64 × 32 km zonally periodic channel seeded with a mode-3 sinusoidal cross-jet perturbation and a sharp horizontal MP5 dye stripe. Satisfies Rayleigh’s inflection-point criterion, rolling up into crisp Kelvin–Helmholtz cat’s-eye vortices.',
    teaches:
      'Barotropic shear instability (Rayleigh inflection-point criterion) and enstrophy cascade: how a symmetric sech² jet destabilizes into alternating vorticity billows, rendered without smearing by 5th-order Beckers MP5 dye + biharmonic hyperviscosity.',
    grid: { nx: 128, ny: 64, dx: 500, dy: 500, xOrigin: 0, yOrigin: 0 },
    time: { dt: 5, numSteps: 4000, asselinNu: 0.06, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0.0, beta: 0.0, latitudeDeg: 0.0 },
      viscosity: { enabled: true, nu: 2.5, scheme: 'biharmonic' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: periodic, west: periodic },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 40.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: {
      preset: 'bickley_jet',
      params: { u0: 1.2, jet_width: 2800, pert_amp: 0.12, pert_mode: 3 },
    },
    tracer: {
      enabled: true,
      diffusivityK: 0.2,
      initPreset: 'stripe',
      advectionScheme: 'mp5',
      params: { c0: 1.0, width: 3200, horizontal: 1 },
    },
  };
}

export function createVortexMergerPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-vortex-merger',
    name: 'Co-Rotating Vortex Merger (Fujiwhara Effect)',
    description:
      'Two like-sign geostrophic anticyclones separated by d/σ = 2.36 (below the critical merger threshold d/R ≈ 3.3) mutually advect in a Fujiwhara orbit, exchange vorticity bridges, eject spiral arms into the forward enstrophy cascade, and coalesce into a single larger vortex (2D inverse energy cascade). One core is tagged with MP5 dye to reveal the yin-yang braiding.',
    teaches:
      '2D geostrophic turbulence and the inverse energy cascade: how co-rotating eddies below critical separation merge into larger scales while shedding thin vorticity filaments to dissipation scales (watch KE vs. Enstrophy).',
    grid: { nx: 80, ny: 80, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 12, numSteps: 3600, asselinNu: 0.06, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0.0, latitudeDeg: 43.3 },
      viscosity: { enabled: true, nu: 15.0, scheme: 'biharmonic' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: closed, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 100.0 } },
    initialElevation: {
      preset: 'vortex_merger',
      params: { amp: 0.55, sigma: 11000, sep: 26000 },
    },
    initialVelocity: { preset: 'geostrophic_gyre', params: { sigma: 11000 } },
    tracer: {
      enabled: true,
      diffusivityK: 1.0,
      initPreset: 'cylinder',
      advectionScheme: 'mp5',
      params: { c0: 1.0, radius: 13000, x_offset: 13000, y_offset: 0 },
    },
    drifters: { enabled: true, maxCount: 32, trailLength: 80, initPattern: 'eddy_ring' },
  };
}

export function createBoussinesqSolitonPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const open = createDefaultSide('flather');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-boussinesq-soliton',
    name: 'KdV Solitary Wave (Peregrine Boussinesq Dispersion)',
    description:
      'A 90 m wave flume (H = 1.0 m) initialized with an exact Korteweg–de Vries solitary wave η(x) = A sech²(κ(x − x₀)) (A/H = 0.22) integrated with Peregrine’s (1967) weakly non-hydrostatic SPD tridiagonal dispersion operator (1 − (H²/3)∂_xx)∂_t u. Nonlinear steepening balances frequency dispersion so the soliton holds its shape—uncheck Boussinesq Dispersion in Builder to watch the same wave steepen into a hydrostatic bore.',
    teaches:
      'Non-hydrostatic frequency dispersion vs. nonlinear steepening (KdV / Peregrine Boussinesq): how inverting the SPD elliptic operator (1 − (H²/3)∇²) sustains coherent solitary waves instead of hydrostatic shock breaking.',
    grid: { nx: 180, ny: 8, dx: 0.5, dy: 0.5, xOrigin: 0, yOrigin: 0 },
    time: { dt: 0.03, numSteps: 1200, asselinNu: 0.05, integrator: 'rk2_heun' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0.0, beta: 0.0, latitudeDeg: 0.0 },
      viscosity: { enabled: true, nu: 0.002, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
      boussinesqDispersion: true,
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: open, west: open },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 1.0 } },
    initialElevation: { preset: 'solitary_wave', params: { amp: 0.22, x0: 18.0 } },
    initialVelocity: { preset: 'solitary_wave', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
  };
}

// ---------------------------------------------------------------------------
// Pack B: 3D Stratified Shelf, Overflows, Plumes & Internal Tides (7 presets)
// ---------------------------------------------------------------------------

export function createCoastalUpwellingPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const periodic = createDefaultSide('periodic');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-coastal-upwelling',
    name: '3D Coastal Wind-Driven Upwelling & Downwelling (ROMS Channel)',
    description:
      'Canonical ROMS/Allen (1980) periodic-channel 3D coastal upwelling benchmark (32×32×16 Cartesian z-levels, Δx = Δy = 800 m, 25.6 × 25.6 km, H = 80 m shoaling to 32 m at the northern coast, thermocline at z = −15 m) forced by eastward along-shore winds (+11.5 m/s, NH f₀ = 10⁻⁴ s⁻¹). Southward Ekman transport (90° right of wind) outcrops cold deep water along the northern coast (upwelling) while piling warm 18 °C surface water along the southern wall (downwelling), driving opposing thermal-wind coastal jets under GOTM k–ε mixing.',
    teaches:
      'Coastal Ekman upwelling vs. downwelling (Ekman 1905; Allen 1980; ROMS Upwelling benchmark): how along-shore wind drives southward offshore Ekman transport (90° right in NH), outcropping cold deep water at the northern coast and depressing the thermocline at the southern wall.',
    grid: { nx: 32, ny: 32, dx: 800, dy: 800, xOrigin: 0, yOrigin: 0 },
    time: { dt: 30, numSteps: 2880, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1026.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0.0, latitudeDeg: 43.3 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 0.002, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: true, scheme: 'matlab_piecewise', uWind: 11.5, vWind: 0.0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: periodic, west: periodic },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: {
      preset: 'sloping_beach',
      params: { depth0: 80.0, depth_shallow: 32.0, along_y: 1 },
    },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      horizontalViscosityNu: 12.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 4,
      verticalGrid: {
        kind: 'cartesian',
        domainDepthM: 80.0,
        layers: [],
        nz: 16,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'gotm_keps',
        nuV0: 1.0e-4,
        nuVMax: 2.0e-2,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'coastal_upwelling',
        initialTempC: 18.0,
        initialSaltPsu: 35.0,
        tempStratDeltaC: 8.0,
        pycnoclineDepthM: 15.0,
        pycnoclineWidthM: 6.0,
        horizontalDiffusivityK: 2.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createLockExchangeIlicakPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-lock-exchange-ilicak',
    name: '3D Lock-Exchange Gravity Current (Ilıcak 2012 RPE)',
    description:
      'Canonical Ilıcak et al. (2012, Ocean Modelling 45–46) spurious-diapycnal-mixing benchmark: a 3.2 km × 20 m closed tank (16 sigma layers, zero explicit diffusivity) separates salty dense water (34 psu, west) from fresher buoyant water (30 psu, east). Two opposing gravity-current heads surge along the bed and surface at U_f ≈ ½√(g′H), converting APE → KE while Winters ΔRPE directly measures numerical mixing—switch Advection Order n=1 vs. n=5 in Builder to see ΔRPE drop dramatically.',
    teaches:
      'Baroclinic gravity-current propagation (U_f ≈ ½√(g′H)) and Winters (1995) / Ilıcak (2012) spurious numerical mixing: use the live 3D APE/RPE energy chart to compare irreversible ΔRPE across Beckers orders n = 1, 2, 3, and 5.',
    grid: { nx: 64, ny: 8, dx: 50, dy: 50, xOrigin: 0, yOrigin: 0 },
    time: { dt: 3.0, numSteps: 800, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0.0, beta: 0.0, latitudeDeg: 0.0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: closed, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 20.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      horizontalViscosityNu: 0.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 2,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 20.0,
        layers: [],
        nz: 16,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'constant',
        nuV0: 1.0e-4,
        nuVMax: 1.0e-4,
        kvBg: 0.0,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'lock_exchange',
        initialTempC: 12.0,
        initialSaltPsu: 30.0,
        saltStratDeltaPsu: 4.0,
        horizontalDiffusivityK: 0.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createEkmanPumpingPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-ekman-pumping',
    name: '3D Ekman Spiral, Pumping & Pycnocline Doming',
    description:
      'A 128 × 128 km stratified rotating basin (H = 160 m, 16 sigma layers, f₀ = 10⁻⁴ s⁻¹) forced by a spatially varying cyclonic wind-stress curl. Surface currents veer 45° to the right of the wind (3D Ekman spiral with GOTM k–ε), creating horizontal Ekman divergence that drives upward Ekman suction w_E = curl(τ)/(ρ₀ f₀) and domes the cold deep pycnocline toward the surface.',
    teaches:
      '3D Ekman boundary-layer spiral and interior Ekman pumping (w_E = (1/ρ₀) ∇ × (τ/f)): how wind-stress curl links the turbulent surface layer to deep pycnocline displacement and geostrophic gyre spin-up.',
    grid: { nx: 32, ny: 32, dx: 4000, dy: 4000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 90, numSteps: 1200, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1026.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0.0, latitudeDeg: 43.3 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 0.002, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: true, scheme: 'constant_cd', uWind: 10.0, vWind: 0.0, rhoAir: 1.225 },
    },
    windPattern: { kind: 'single_gyre_cosine', tau0: 0.14 },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: closed, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 160.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      horizontalViscosityNu: 10.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 4,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 160.0,
        layers: [],
        nz: 16,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'gotm_keps',
        nuV0: 1.0e-4,
        nuVMax: 3.0e-2,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'ekman_pumping',
        initialTempC: 18.0,
        initialSaltPsu: 35.0,
        tempStratDeltaC: 8.0,
        pycnoclineDepthM: 45.0,
        pycnoclineWidthM: 15.0,
        horizontalDiffusivityK: 4.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createDomeOverflowPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const open = createDefaultSide('flather');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-dome-overflow',
    name: 'DOME Dense-Water Cascading Overflow (Legg 2006)',
    description:
      'Idealized DOME (Dynamics of Overflow Mixing and Entrainment, Legg et al. 2006) benchmark: a dense cold/salty reservoir (+3.0 psu) perched on the shallow northern continental shelf (40 m) cascades down a 1:300 continental slope toward the 250 m southern abyss. Coriolis deflects the plume westward along isobaths at the Nof speed g′ s / f₀ while bottom drag and Pacanowski–Philander shear mixing drive downslope descent and ambient entrainment.',
    teaches:
      'Rotating bottom gravity currents and overflow entrainment (Denmark Strait / Mediterranean Outflow): how buoyancy, slope, Coriolis deflection (Nof balance), and bottom Ekman friction govern deep-water formation.',
    grid: { nx: 44, ny: 32, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 60, numSteps: 1200, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1027.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0.0, latitudeDeg: 43.3 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 0.003, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: open, east: open, west: open },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: {
      preset: 'sloping_beach',
      params: { depth0: 250.0, slope: 0.0032, along_y: 1, min_depth: 40.0 },
    },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      horizontalViscosityNu: 5.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 4,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 250.0,
        layers: [],
        nz: 14,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'pacanowski_philander',
        nuV0: 2.0e-4,
        nuVMax: 1.5e-2,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'dome_overflow',
        initialTempC: 10.0,
        initialSaltPsu: 34.5,
        saltStratDeltaPsu: 3.0,
        horizontalDiffusivityK: 2.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createRiverPlumeYankovskyPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_noslip');
  const open = createDefaultSide('flather');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-river-plume-yankovsky',
    name: '3D Coastal Buoyant River Plume (Yankovsky–Chapman)',
    description:
      'Continuous 1,800 m³/s freshwater discharge enters a rotating 25 m deep coastal shelf (10 sigma layers, S_amb = 34 psu, f₀ = 10⁻⁴ s⁻¹) from a western river mouth. Buoyant surface water spreads into an anticyclonic recirculating bulge before turning right (southward, coast on the right) into a sharp coast-trapped buoyant coastal current.',
    teaches:
      'Coastal river-plume dynamics (Yankovsky & Chapman 1997): surface-advected vs. bottom-advected plume regimes, anticyclonic bulge retention near the estuary mouth, and geostrophic right-turning coastal currents.',
    grid: { nx: 36, ny: 36, dx: 1200, dy: 1200, xOrigin: 0, yOrigin: 0 },
    time: { dt: 60, numSteps: 1440, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0.0, latitudeDeg: 43.3 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 0.002, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: true,
      sides: { north: open, south: open, east: open, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 25.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    riverDischarges: [
      {
        id: 'river-mouth-west',
        name: 'Freshwater River Mouth',
        ix: 1,
        iy: 18,
        slowStartSec: 1800,
        isOutflow: false,
        timesSec: [0, 200000],
        flowM3S: [1800, 1800],
        tracerConc: [0, 0],
      },
    ],
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      horizontalViscosityNu: 4.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 4,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 25.0,
        layers: [],
        nz: 10,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'pacanowski_philander',
        nuV0: 1.5e-4,
        nuVMax: 1.0e-2,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'river_plume',
        initialTempC: 14.0,
        initialSaltPsu: 34.0,
        saltStratDeltaPsu: 10.0,
        vortexRadiusM: 3200.0,
        vortexThicknessM: 7.5,
        horizontalDiffusivityK: 1.5,
        advectionEnabled: true,
      },
    },
  };
}

export function createEstuarineSaltWedgePreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const openEast = createDefaultSide('flather');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-estuarine-salt-wedge',
    name: '3D Estuarine Salt Wedge & Tidal Straining (SIPS)',
    description:
      'A 19.2 km × 15 m estuarine channel (12 sigma layers, GOTM k–ε vertical turbulence) driven simultaneously by freshwater river inflow at the western head (450 m³/s, 0 psu) and an M₂ ocean tide (0.7 m amplitude, 34 psu) at the eastern mouth. Displays two-layer estuarine gravitational circulation (fresh surface outflow over a dense saline bottom wedge) modulated by Strain-Induced Periodic Stratification (SIPS) across ebb and flood.',
    teaches:
      'Estuarine gravitational exchange flow (Hansen–Rattray) and tidal straining (Simpson SIPS): how baroclinic pressure gradients drive landward bottom salt intrusion while tidal shear stratifies on ebb and mixes on flood.',
    grid: { nx: 48, ny: 8, dx: 400, dy: 400, xOrigin: 0, yOrigin: 0 },
    time: { dt: 20, numSteps: 2400, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0.0, beta: 0.0, latitudeDeg: 0.0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 0.0025, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: openEast, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 15.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    tidalForcing: {
      mode: 'harmonics',
      refLevelM: 0.0,
      constituents: [{ name: 'M2', amplitudeM: 0.7, phaseDeg: 0.0, omegaRadS: 0.0001405189 }],
      edges: ['east'],
    },
    riverDischarges: [
      {
        id: 'estuary-head-river',
        name: 'Estuary Head River',
        ix: 1,
        iy: 4,
        slowStartSec: 600,
        isOutflow: false,
        timesSec: [0, 200000],
        flowM3S: [450, 450],
        tracerConc: [0, 0],
      },
    ],
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: true,
      horizontalViscosityNu: 2.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 2,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 15.0,
        layers: [],
        nz: 12,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'gotm_keps',
        nuV0: 1.0e-4,
        nuVMax: 2.0e-2,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'salt_wedge',
        initialTempC: 15.0,
        initialSaltPsu: 34.0,
        saltStratDeltaPsu: 18.0,
        horizontalDiffusivityK: 1.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createInternalTideRidgePreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const open = createDefaultSide('flather');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-internal-tide-ridge',
    name: '3D Internal Tide Generation Over a Submarine Ridge',
    description:
      'An M₂ barotropic tide (0.75 m amplitude) oscillates across a continuously stratified 400 m deep ocean channel (14 sigma layers, ΔT = 8 °C) containing a 240 m tall Gaussian submarine ridge. Barotropic-to-baroclinic coupling pumps stratified water up and down the flanks, radiating propagating internal-tide beams and strong vertical velocities w.',
    teaches:
      'Barotropic-to-baroclinic tidal energy conversion over abyssal topography: how tidal flow over submarine ridges generates internal gravity waves (ω² = f² + N² k_h²/m²) that fuel deep-ocean diapycnal mixing.',
    grid: { nx: 56, ny: 8, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 45, numSteps: 1600, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1026.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 7.0e-5, beta: 0.0, latitudeDeg: 28.7 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 0.001, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: open, west: open },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: {
      preset: 'bump',
      params: { depth0: 400.0, amp: 240.0, sigma: 8000.0 },
    },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    tidalForcing: {
      mode: 'harmonics',
      refLevelM: 0.0,
      constituents: [{ name: 'M2', amplitudeM: 0.75, phaseDeg: 0.0, omegaRadS: 0.0001405189 }],
      edges: ['west'],
    },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: true,
      horizontalViscosityNu: 4.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 2,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 400.0,
        layers: [],
        nz: 14,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'pacanowski_philander',
        nuV0: 1.0e-4,
        nuVMax: 1.0e-2,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'internal_tide_ridge',
        initialTempC: 16.0,
        initialSaltPsu: 35.0,
        tempStratDeltaC: 8.0,
        horizontalDiffusivityK: 2.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createLockExchangeNonHydrostaticKHPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w9-lock-exchange-kh-nonhydrostatic',
    name: '2DV Non-Hydrostatic Lock-Exchange (288×88 K–H Billows)',
    description:
      'Ultra-high-resolution 2DV vertical-tank benchmark (nx = 288, ny = 1, nz = 88 sigma layers, 72 m × 10 m tank, Δx = 0.25 m, Δz = 0.114 m — 25,344 cells) powered by SHEL’s opt-in Full Non-Hydrostatic Marshall et al. (1997) fractional-step solver (prognostic w* with Beckers U5 + cache-local Line-PCG 3D Poisson pressure projection q). Cold salty water (10 °C, 34 psu) and warm buoyant water (18 °C, 30 psu) surge into opposing gravity-current heads trailing razor-sharp overturning Kelvin–Helmholtz billows—toggle Hydrostatic vs. Non-Hydrostatic in Model Builder to contrast rolling billows against hydrostatic 2Δx chimneys!',
    teaches:
      'Non-hydrostatic vertical acceleration (Dw/Dt = −(1/ρ₀)∂q/∂z) and high-Re Kelvin–Helmholtz billow roll-up (Ri_g < 1/4): why resolving breaking internal fronts and secondary braids at Δx = 0.25 m, Δz = 0.11 m requires a full 3D Poisson pressure projection q rather than the hydrostatic approximation.',
    grid: { nx: 288, ny: 1, dx: 0.25, dy: 0.25, xOrigin: 0, yOrigin: 0 },
    time: { dt: 0.08, numSteps: 2600, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0.0, beta: 0.0, latitudeDeg: 0.0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: closed, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 10.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      nonHydrostatic: true,
      horizontalViscosityNu: 3.0e-4,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 2,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 10.0,
        layers: [],
        nz: 88,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'constant',
        nuV0: 2.0e-4,
        nuVMax: 2.0e-4,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'lock_exchange',
        initialTempC: 18.0,
        tempStratDeltaC: 8.0,
        initialSaltPsu: 30.0,
        saltStratDeltaPsu: 4.0,
        horizontalDiffusivityK: 0.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createDeepConvectionPlumesPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w10-deep-convection-plumes',
    name: '2DV Deep Ocean Convection Plumes (Marshall–Schott)',
    description:
      'High-resolution 2DV non-hydrostatic open-ocean convection tank (288×1×88, 1.44 km × 400 m, Δx = 5 m, Δz = 4.5 m) driven by localized polar/Mistral winter surface cooling (−1200 W/m² over the central chimney). Dense surface parcels become gravitationally unstable and plunge downward as non-hydrostatic convective plumes and mushroom heads, eroding the weakly stratified interior.',
    teaches:
      'Open-ocean deep convection (Marshall & Schott 1999): why hydrostatic models cannot resolve gravitational overturning plumes (requiring convective adjustment hacks), whereas Marshall et al.’s (1997) non-hydrostatic Line-PCG solver resolves sinking buoyant plumes, return upwelling, and mixed-layer deepening explicitly.',
    grid: { nx: 288, ny: 1, dx: 5.0, dy: 5.0, xOrigin: 0, yOrigin: 0 },
    time: { dt: 1.5, numSteps: 2400, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0.0, beta: 0.0, latitudeDeg: 0.0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: closed, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 400.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      nonHydrostatic: true,
      horizontalViscosityNu: 0.03,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 2,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 400.0,
        layers: [],
        nz: 88,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'constant',
        nuV0: 0.015,
        nuVMax: 0.015,
        kvBg: 3.0e-3,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'deep_convection',
        initialTempC: 12.0,
        tempStratDeltaC: 1.2,
        initialSaltPsu: 35.0,
        surfaceHeatFluxWM2: -1200.0,
        horizontalDiffusivityK: 0.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createInternalSolitonFissionPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w10-internal-soliton-fission',
    name: '2DV Internal Solitary Wave Fission & Shoaling Bolus',
    description:
      'Non-hydrostatic 2DV stratified tank (288×1×88 Cartesian z-levels, 1.44 km × 80 m shoaling onto a 24 m eastern continental shelf) initialized with a 24 m western pycnocline depression. Nonlinear steepening balances non-hydrostatic dispersion to fission the depression into a rank-ordered train of Mode-1 internal solitary waves (solibores) that shoal and break into an upslope bolus on the shelf.',
    teaches:
      'Nonlinear internal solitary waves (Helfrich & Melville 2006; South China Sea / Strait of Gibraltar): how non-hydrostatic dispersion arrests internal shock steepening into rank-ordered Mode-1 depression solitons, and how shoaling across the turning point triggers polarity reversal and breaking boluses.',
    grid: { nx: 288, ny: 1, dx: 5.0, dy: 5.0, xOrigin: 0, yOrigin: 0 },
    time: { dt: 0.8, numSteps: 2600, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0.0, beta: 0.0, latitudeDeg: 0.0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: closed, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: {
      preset: 'shelf_slope',
      params: { depth_deep: 80.0, depth_shallow: 24.0, x_toe_frac: 0.62, x_shelf_frac: 0.92 },
    },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      nonHydrostatic: true,
      horizontalViscosityNu: 0.015,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 2,
      verticalGrid: {
        kind: 'cartesian',
        domainDepthM: 80.0,
        layers: [],
        nz: 88,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'constant',
        nuV0: 1.5e-3,
        nuVMax: 1.5e-3,
        kvBg: 1.0e-4,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'internal_soliton',
        initialTempC: 20.0,
        tempStratDeltaC: 8.0,
        initialSaltPsu: 35.0,
        saltStratDeltaPsu: 1.5,
        pycnoclineDepthM: 18.0,
        pycnoclineWidthM: 4.0,
        vortexThicknessM: 24.0,
        horizontalDiffusivityK: 0.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createSillLeeWavesJumpPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w10-sill-lee-waves-jump',
    name: '2DV Stratified Lee Waves, Hydraulic Jump & Sill Rotor',
    description:
      'Non-hydrostatic 2DV Cartesian z-level channel (288×1×88, 1.44 km × 100 m) driving linearly stratified inflow (U₀ = 0.42 m/s, ΔT = 10 °C, Fr = U₀/(N h_m) ≈ 0.62) over a 45 m Gaussian submarine sill. Flow accelerates supercritically down the lee flank, plunges into a dramatic internal hydraulic jump with a trapped lee rotor, and radiates a non-hydrostatic lee-wave train downstream.',
    teaches:
      'Stratified flow over topography (Long 1953; Farmer & Armi 1999, Knight Inlet): how topographic Froude number Fr = U₀/(N h_m) controls lee-wave radiation, supercritical downslope shooting flow, hydraulic jumps, wave drag, and intense benthic lee-side mixing.',
    grid: { nx: 288, ny: 1, dx: 5.0, dy: 5.0, xOrigin: 0, yOrigin: 0 },
    time: { dt: 0.35, numSteps: 3200, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0.0, beta: 0.0, latitudeDeg: 0.0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: closed, west: closed },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: {
      preset: 'bump',
      params: { depth0: 100.0, amp: 45.0, sigma: 75.0, x0: 500.0 },
    },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      nonHydrostatic: true,
      horizontalViscosityNu: 0.06,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 2,
      verticalGrid: {
        kind: 'cartesian',
        domainDepthM: 100.0,
        layers: [],
        nz: 88,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'constant',
        nuV0: 8.0e-3,
        nuVMax: 8.0e-3,
        kvBg: 8.0e-4,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'lee_waves_sill',
        initialTempC: 14.0,
        tempStratDeltaC: 10.0,
        initialSaltPsu: 35.0,
        vortexPeakSpeedMs: 0.42,
        horizontalDiffusivityK: 0.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createHolmboeInstabilityPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const periodic = createDefaultSide('periodic');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w10-holmboe-instability',
    name: '2DV Holmboe Shear Instability (Smyth–Winters)',
    description:
      'Periodic E–W 2DV non-hydrostatic shear tank (288×1×88, 72 m × 10 m, Δx = 0.25 m, Δz = 0.114 m) with a thick velocity shear layer (δ_u = 1.4 m) straddling a razor-sharp pycnocline (δ_ρ = 0.28 m, scale ratio R = δ_u/δ_ρ = 5.0). Rather than stationary K–H spirals, two counter-propagating cusped Holmboe wave trains grow above and below the interface and scour wisps of fluid off the sharp density step.',
    teaches:
      'Holmboe vs. Kelvin–Helmholtz instability (Smyth & Winters 2003): when the density interface is much thinner than the shear layer (R = δ_u/δ_ρ > 2), gravity waves phase-lock with vorticity waves to produce propagating cusped waves and asymmetric entrainment wisps instead of central overturning billows.',
    grid: { nx: 288, ny: 1, dx: 0.25, dy: 0.25, xOrigin: 0, yOrigin: 0 },
    time: { dt: 0.06, numSteps: 3000, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0.0, beta: 0.0, latitudeDeg: 0.0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: periodic, west: periodic },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 10.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      nonHydrostatic: true,
      horizontalViscosityNu: 3.0e-4,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 2,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 10.0,
        layers: [],
        nz: 88,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'constant',
        nuV0: 1.5e-4,
        nuVMax: 1.5e-4,
        kvBg: 1.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'holmboe_shear',
        initialTempC: 18.0,
        tempStratDeltaC: 6.0,
        initialSaltPsu: 30.0,
        saltStratDeltaPsu: 3.0,
        pycnoclineWidthM: 0.28,
        vortexThicknessM: 2.8,
        vortexPeakSpeedMs: 0.48,
        horizontalDiffusivityK: 0.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createSymmetricInstabilityPreset(): ScenarioConfig {
  const periodic = createDefaultSide('periodic');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w10-symmetric-instability',
    name: '2DV Symmetric Instability & Slantwise Convection',
    description:
      'Rotating 2DV non-hydrostatic cross-front section (288×1×88, 2.88 km × 120 m, f₀ = 10⁻⁴ s⁻¹) with out-of-plane thermal-wind jet v(x, z), down-front wind forcing (10 m/s), and negative Ertel potential vorticity (f q = f² N² − M⁴ < 0, Ri < 1) across a periodic warm-core frontal filament. Unstable parcels erupt into parallel slantwise convective rolls aligned along tilted isopycnals.',
    teaches:
      'Submesoscale Symmetric Instability (Hoskins 1974; Taylor & Ferrari 2009; Thomas et al. 2013): when down-front winds or strong lateral buoyancy gradients drive Ertel PV opposite in sign to f (Ri < 1), energy extracts directly from the thermal-wind shear into slantwise overturning cells that restratify the surface mixed layer.',
    grid: { nx: 288, ny: 1, dx: 10.0, dy: 10.0, xOrigin: 0, yOrigin: 0 },
    time: { dt: 4.0, numSteps: 2400, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0.0, latitudeDeg: 43.3 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: true, scheme: 'constant_cd', uWind: 0, vWind: 10.0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: periodic, south: periodic, east: periodic, west: periodic },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 120.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      nonHydrostatic: true,
      horizontalViscosityNu: 0.04,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 2,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 120.0,
        layers: [],
        nz: 88,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'constant',
        nuV0: 2.0e-3,
        nuVMax: 2.0e-3,
        kvBg: 2.0e-4,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'symmetric_instability',
        initialTempC: 14.0,
        tempStratDeltaC: 0.12,
        vortexDeltaTC: 0.9,
        initialSaltPsu: 35.0,
        horizontalDiffusivityK: 0.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createTaylorProudmanColumnPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const inflow = {
    ...createDefaultSide('inflow_geostrophic'),
    sponge: { enabled: true, widthCells: 5, gamma: 0.12 },
  };
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w10-taylor-proudman-column',
    name: '3D Taylor–Proudman Column Over a Seamount',
    description:
      'Rotating 3D stratified channel (64×40×10, 128 km × 80 km, H₀ = 1000 m, f₀ = 10⁻⁴ s⁻¹) with steady low-Rossby eastward inflow (U₀ = 0.08 m/s, Ro ≈ 0.08) impinging on a 450 m isolated Gaussian seamount. Potential vorticity conservation forces fluid to steer asymmetrically around the seamount, trapping a stationary anticyclonic Taylor cap over the summit while shedding a cyclonic wake eddy downstream.',
    teaches:
      'Taylor–Proudman theorem & topographic PV conservation (Taylor 1923; Hogg 1973; Chapman & Haidvogel 1992): in rapidly rotating flow (Ro ≪ 1), water columns resist vertical squashing over a seamount—generating a trapped anticyclonic Taylor cap (ζ < 0), doming isopycnals, and downstream cyclonic eddy shedding.',
    grid: { nx: 64, ny: 40, dx: 2000.0, dy: 2000.0, xOrigin: 0, yOrigin: 0 },
    time: { dt: 60.0, numSteps: 1440, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0.0, latitudeDeg: 43.3 },
      viscosity: { enabled: true, nu: 20.0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 1.0e-4, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: inflow, west: inflow },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: {
      preset: 'seamount',
      params: { depth0: 1000.0, amp: 450.0, sigma: 10000.0, x0: 52000.0, y0: 40000.0 },
    },
    initialElevation: { preset: 'geostrophic_from_u', params: {} },
    initialVelocity: { preset: 'uniform_jet', params: { u0: 0.08, v0: 0.0 } },
    backgroundInflow: { enabled: true, u0: 0.08, v0: 0.0, geostrophicEta: true },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: true,
      nonHydrostatic: false,
      horizontalViscosityNu: 15.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 4,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 1000.0,
        layers: [],
        nz: 10,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'constant',
        nuV0: 1.0e-3,
        nuVMax: 1.0e-3,
        kvBg: 1.0e-4,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'taylor_column',
        initialTempC: 10.0,
        tempStratDeltaC: 3.0,
        initialSaltPsu: 35.0,
        horizontalDiffusivityK: 2.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createEadyBaroclinicChannelPreset(): ScenarioConfig {
  const closed = createDefaultSide('closed_freeslip');
  const periodic = createDefaultSide('periodic');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w10-eady-baroclinic-channel',
    name: '3D Eady Baroclinic Instability Channel (Frontal Eddies)',
    description:
      'Re-entrant periodic E–W 3D rotating channel (64×36×12, 320 km × 180 km, H = 500 m, f₀ = 10⁻⁴ s⁻¹) initialized with a meridional warm-south / cold-north density front in exact thermal-wind shear balance u(y, z) = Λ(y)(z + H/2) plus a mode-3 frontal meander. Available potential energy (APE) converts spontaneously into mesoscale cyclones, anticyclones, and sharp submesoscale frontal filaments.',
    teaches:
      'Eady (1949) & Boccaletti et al. (2007) 3D baroclinic instability: the primary engine of mid-latitude weather systems and ocean mesoscale eddies—showing thermal-wind balance, fastest growth near the deformation scale k L_d ≈ 1.6, APE → eddy KE release, and frontogenesis.',
    grid: { nx: 64, ny: 36, dx: 5000.0, dy: 5000.0, xOrigin: 0, yOrigin: 0 },
    time: { dt: 600.0, numSteps: 1440, asselinNu: 0.1, integrator: 'semi_implicit_adi' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0.0, latitudeDeg: 43.3 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: false, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 1.0e-5, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: closed, south: closed, east: periodic, west: periodic },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 500.0 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: false, diffusivityK: 0, initPreset: 'cylinder', params: {} },
    stage2: {
      enabled: true,
      precisionMode: 'mixed_f64_f32',
      csrActiveWaterPacking: true,
      barotropicCoupling: false,
      nonHydrostatic: false,
      horizontalViscosityNu: 15.0,
      momentumAdvection3d: true,
      advectionOrder3d: 5,
      coriolisOrder3d: 4,
      verticalGrid: {
        kind: 'sigma',
        domainDepthM: 500.0,
        layers: [],
        nz: 12,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'constant',
        nuV0: 5.0e-4,
        nuVMax: 5.0e-4,
        kvBg: 5.0e-5,
        implicitThomasVertical: true,
      },
      baroclinic3D: {
        enabled: true,
        eos: 'unesco_1983',
        initial3dPreset: 'eady_channel',
        initialTempC: 14.0,
        tempStratDeltaC: 4.0,
        vortexDeltaTC: 4.5,
        initialSaltPsu: 35.0,
        vortexRadiusM: 22000.0,
        perturbMode: 3,
        perturbAmp: 0.12,
        horizontalDiffusivityK: 5.0,
        advectionEnabled: true,
      },
    },
  };
}

export function createRhinesTurbulenceJetsPreset(): ScenarioConfig {
  const periodic = createDefaultSide('periodic');
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'w10-rhines-turbulence-jets',
    name: '2D Turbulence, Inverse Cascade & Rhines Zonal Jets',
    description:
      'Doubly periodic 2D β-plane turbulence box (128×128, 2560 km × 2560 km, H = 1000 m, β = 2×10⁻¹¹ m⁻¹s⁻¹) seeded with a random-phase mesoscale eddy sea (k ∈ [5, 10]) and biharmonic enstrophy dissipation. Small eddies merge upscale via the 2D inverse energy cascade until Rossby wave dispersion arrests growth at the Rhines scale L_β = √(U/β), self-organizing into alternating East–West zonal jets (Jupiter’s bands / Southern Ocean striations)—set β = 0 in Builder to compare with isotropic f-plane vortex condensation!',
    teaches:
      '2D geostrophic turbulence & β-zonostrophy (Kraichnan 1967; Rhines 1975; Vallis & Maltrud 1993): dual cascade (upscale kinetic energy, downscale enstrophy filaments) and anisotropic arrest into banded zonal jets at the Rhines scale L_β = √(U/β).',
    grid: { nx: 128, ny: 128, dx: 20000.0, dy: 20000.0, xOrigin: 0, yOrigin: 0 },
    time: { dt: 45.0, numSteps: 6000, asselinNu: 0.08, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: true, mode: 'beta_plane', f0: 1.0e-4, beta: 2.0e-11, latitudeDeg: 43.3 },
      viscosity: { enabled: true, nu: 200.0, scheme: 'biharmonic' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: { north: periodic, south: periodic, east: periodic, west: periodic },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 1000.0 } },
    initialElevation: {
      preset: 'turbulent_eddies',
      params: { amp: 0.35, k_min: 5.0, k_max: 10.0, seed: 42.0 },
    },
    initialVelocity: { preset: 'geostrophic_gyre', params: {} },
    tracer: {
      enabled: true,
      diffusivityK: 0.0,
      initPreset: 'stripe',
      advectionScheme: 'mp5',
      params: { c0: 1.0, width: 420000.0, horizontal: 1.0 },
    },
  };
}

export const GFD_WAVES_VORTICES_PRESETS: ScenarioConfig[] = [
  createPlanetaryRossbyPreset(),
  createMatsunoGillPreset(),
  createTaylorAmphidromePreset(),
  createTopographicRossbyPreset(),
  createBickleyKhJetPreset(),
  createVortexMergerPreset(),
  createRhinesTurbulenceJetsPreset(),
  createBoussinesqSolitonPreset(),
];

export const GFD_STRATIFIED_3D_PRESETS: ScenarioConfig[] = [
  createLockExchangeNonHydrostaticKHPreset(),
  createDeepConvectionPlumesPreset(),
  createInternalSolitonFissionPreset(),
  createSillLeeWavesJumpPreset(),
  createHolmboeInstabilityPreset(),
  createSymmetricInstabilityPreset(),
  createTaylorProudmanColumnPreset(),
  createEadyBaroclinicChannelPreset(),
  createCoastalUpwellingPreset(),
  createLockExchangeIlicakPreset(),
  createEkmanPumpingPreset(),
  createDomeOverflowPreset(),
  createRiverPlumeYankovskyPreset(),
  createEstuarineSaltWedgePreset(),
  createInternalTideRidgePreset(),
];
