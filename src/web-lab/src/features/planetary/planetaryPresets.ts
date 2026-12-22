import { createDefaultScenario, type PlanetaryConfigV4, type ScenarioConfig } from '../../contracts';
import type { LabExtensionRegistry } from '../../app/labExtensionRegistry';

const EARTH_R = 6.37122e6;
const EARTH_OMEGA = 7.29212e-5;
const EARTH_G = 9.80616;

function makePlanetaryScenario(opts: {
  id: string;
  name: string;
  description: string;
  teaches: string;
  dt: number;
  numSteps: number;
  planetary: PlanetaryConfigV4;
}): ScenarioConfig {
  const base = createDefaultScenario();
  return {
    ...base,
    id: opts.id,
    name: opts.name,
    description: opts.description,
    teaches: opts.teaches,
    // 2D Equirectangular projection grid size for synced Map2DViewport (`lon [-180,180] x lat [-90,90]`)
    grid: {
      nx: 120,
      ny: 60,
      dx: (2 * Math.PI * opts.planetary.radiusM) / 120,
      dy: (Math.PI * opts.planetary.radiusM) / 60,
      xOrigin: -180,
      yOrigin: -90,
    },
    time: {
      dt: opts.dt,
      numSteps: opts.numSteps,
      asselinNu: 0,
      integrator: 'rk2_heun',
    },
    physics: {
      ...base.physics,
      gravity: opts.planetary.gravityMs2,
      coriolis: {
        enabled: true,
        mode: 'beta_plane',
        f0: 2 * opts.planetary.omegaRadS,
        beta: (2 * opts.planetary.omegaRadS) / opts.planetary.radiusM,
        latitudeDeg: 0,
      },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    bathymetry: {
      preset: 'flat',
      params: { depth0: opts.planetary.meanDepthM },
    },
    initialElevation: { preset: 'flat', params: {} },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: true,
      diffusivityK: 0,
      initPreset: 'stripe',
      params: {},
    },
    planetary: opts.planetary,
  };
}

export const PLANETARY_FLAGSHIP_PRESETS: ScenarioConfig[] = [
  makePlanetaryScenario({
    id: 'p5-williamson-2',
    name: 'Williamson #2: Tilted Global Geostrophic Flow (α = 45°)',
    description:
      'Exact analytical nonlinear geostrophic solid-body flow tilted at α = 45° across four cubed-sphere panel corners (Williamson et al. 1992, Test Case 2). Verifies metric tensors, 6-face vector halo exchange, and machine-precision global mass conservation.',
    teaches:
      'Spherical geostrophic balance and cubed-sphere accuracy: a steady planetary jet tilted 45° crosses 4 panel corners with L₂ height error ~1.5×10⁻⁴ after 5 days and relative mass drift <10⁻¹³.',
    dt: 300,
    numSteps: 1440, // 5 Earth days
    planetary: {
      enabled: true,
      nc: 24,
      preset: 'williamson_2',
      radiusM: EARTH_R,
      omegaRadS: EARTH_OMEGA,
      gravityMs2: EARTH_G,
      meanDepthM: 2998.1,
      tiltAlphaDeg: 45,
      hyperdiffCoeff: 0.02,
    },
  }),

  makePlanetaryScenario({
    id: 'p5-williamson-5',
    name: 'Williamson #5: Zonal Flow over Isolated Mountain',
    description:
      '20 m/s planetary zonal flow impinging on a 2000 m conical mid-latitude mountain at (90°W, 30°N) (Williamson et al. 1992, Test Case 5), exciting a globe-encircling topographic Rossby wave train.',
    teaches:
      'Planetary topographic Rossby waves: conservation of potential vorticity (f + ζ)/h over a mid-latitude mountain generates lee-side troughs and ridges that propagate around the entire sphere over 15 days.',
    dt: 300,
    numSteps: 4320, // 15 Earth days
    planetary: {
      enabled: true,
      nc: 24,
      preset: 'williamson_5',
      radiusM: EARTH_R,
      omegaRadS: EARTH_OMEGA,
      gravityMs2: EARTH_G,
      meanDepthM: 5960,
      hyperdiffCoeff: 0.03,
    },
  }),

  makePlanetaryScenario({
    id: 'p5-williamson-6',
    name: 'Williamson #6: Rossby–Haurwitz Planetary Wave (m = 4)',
    description:
      'Classic wavenumber-4 Rossby–Haurwitz planetary wave on a rotating sphere (Williamson et al. 1992, Test Case 6), propagating steadily eastward as four global troughs and ridges.',
    teaches:
      'Spherical Rossby–Haurwitz dispersion: nonlinear planetary vorticity waves preserve their 4-lobed hemispheric structure and eastward super-rotational phase speed across the cubed-sphere mesh.',
    dt: 240,
    numSteps: 3600, // 10 Earth days
    planetary: {
      enabled: true,
      nc: 24,
      preset: 'williamson_6',
      radiusM: EARTH_R,
      omegaRadS: EARTH_OMEGA,
      gravityMs2: EARTH_G,
      meanDepthM: 8000,
      hyperdiffCoeff: 0.03,
    },
  }),

  makePlanetaryScenario({
    id: 'p5-galewsky-jet',
    name: 'Galewsky (2004): Barotropic Mid-Latitude Jet Instability',
    description:
      'Balanced 80 m/s mid-latitude zonal jet perturbed by a localized 120 m bump (Galewsky, Scott & Polvani 2004), spontaneously rolling up into crisp mid-latitude PV vortices and filaments by Day 6.',
    teaches:
      'Barotropic instability on the sphere: sharp meridional PV gradients trigger exponential shear roll-up, vortex shedding, and forward enstrophy cascades across mid-latitudes.',
    dt: 180,
    numSteps: 2880, // 6 Earth days
    planetary: {
      enabled: true,
      nc: 28,
      preset: 'galewsky_jet',
      radiusM: EARTH_R,
      omegaRadS: EARTH_OMEGA,
      gravityMs2: EARTH_G,
      meanDepthM: 10000,
      hyperdiffCoeff: 0.03,
    },
  }),

  makePlanetaryScenario({
    id: 'p5-earth-m2-tides',
    name: 'Earth Global M₂ Lunar Tides & Amphidromic Points',
    description:
      'Global barotropic ocean on real Earth continents and mid-ocean ridges forced by the exact astronomical M₂ lunar equilibrium tidal potential (T = 12.42 h), forming rotating oceanic amphidromic systems.',
    teaches:
      'Planetary ocean tides: lunar tidal forcing trapped by continental basins and Earth rotation spins up Kelvin-like cotidal waves rotating counterclockwise (NH) and clockwise (SH) around zero-amplitude amphidromic nodes.',
    dt: 180,
    numSteps: 1920, // 4 Earth days (~8 M2 cycles)
    planetary: {
      enabled: true,
      nc: 36,
      preset: 'earth_m2_tides',
      radiusM: EARTH_R,
      omegaRadS: EARTH_OMEGA,
      gravityMs2: EARTH_G,
      meanDepthM: 4000,
      rayleighDragS1: 1.5e-5,
      quadraticDragCd: 0.0025,
      hyperdiffCoeff: 0.03,
      useEarthContinents: true,
      enableM2Tides: true,
    },
  }),

  makePlanetaryScenario({
    id: 'p5-jupiter-jets',
    name: 'Jupiter: Rhines-Scale Banded Jets & Great Red Spot',
    description:
      'Rapidly rotating gas giant (R = 69,911 km, 9.9 h day) where inverse turbulent energy cascades arrest at the Rhines scale L_β = √(U/β), sustaining alternating prograde/retrograde zonal bands and a Great Red Spot anticyclone.',
    teaches:
      'Zonostrophic giant-planet turbulence: rapid rotation shrinks the deformation and Rhines scales far below the planetary radius, organizing eddies into multiple crisp alternating zonal jets and persistent ovals.',
    dt: 600,
    numSteps: 2000,
    planetary: {
      enabled: true,
      nc: 36,
      preset: 'jupiter_jets',
      radiusM: 6.9911e7,
      omegaRadS: 1.7585e-4,
      gravityMs2: 24.79,
      meanDepthM: 8000,
      hyperdiffCoeff: 0.04,
    },
  }),

  makePlanetaryScenario({
    id: 'p5-tidally-locked',
    name: 'Tidally Locked Exoplanet: Matsuno–Gill Superrotation',
    description:
      'Synchronously rotating exoplanet with permanent substellar day-side radiative heating at (0°, 0°) and night-side cooling (Showman & Polvani 2011 1-layer model), driving equatorial Kelvin–Rossby waves and an eastward-shifted hot spot.',
    teaches:
      'Exoplanet atmospheric dynamics: permanent day–night radiative contrast excites global equatorial Kelvin and off-equatorial Rossby waves whose chevron tilt pumps momentum into an eastward equatorial jet, shifting the thermal maximum east of the substellar point.',
    dt: 300,
    numSteps: 2000, // ~7 Earth days
    planetary: {
      enabled: true,
      nc: 24,
      preset: 'tidally_locked',
      radiusM: EARTH_R,
      omegaRadS: 3.2e-5,
      gravityMs2: 10.0,
      meanDepthM: 4000,
      rayleighDragS1: 1 / (4 * 86400),
      radRelaxTauS: 0.5 * 86400,
      dayNightDeltaHM: 2400,
      hyperdiffCoeff: 0.03,
    },
  }),

  // ---- Phase 2 (v5.1): 3D Baroclinic Planetary Primitive Equations (`6 x nc x nc x nz`) ----
  makePlanetaryScenario({
    id: 'p5-held-suarez-3d',
    name: 'Held–Suarez (1994): 3D Baroclinic Atmospheric GCM',
    description:
      'Full 3D dry hydrostatic σ-coordinate atmospheric primitive equations on the cubed-sphere (C16×6) with Held & Suarez (1994) radiative equilibrium relaxation and Rayleigh surface drag — spontaneously spinning up Hadley/Ferrel cells, subtropical jet streams, and mid-latitude baroclinic storm tracks.',
    teaches:
      '3D planetary general circulation: differential equator-to-pole solar heating creates vertical thermal-wind shear, baroclinic instability, twin 35–40 m/s upper-tropospheric jet streams, and three-cell meridional overturning (Hadley & Ferrel cells).',
    dt: 240,
    numSteps: 7200, // 20 Earth days
    planetary: {
      enabled: true,
      nc: 24,
      nz: 6,
      baroclinicMode: 'atmosphere_sigma',
      preset: 'held_suarez_3d',
      radiusM: EARTH_R,
      omegaRadS: EARTH_OMEGA,
      gravityMs2: EARTH_G,
      meanDepthM: 10000,
      refPressurePa: 1e5,
      gasConstantRd: 287.05,
      specificHeatCp: 1004.5,
      deltaTempYK: 60,
      deltaThetaZK: 10,
      hyperdiffCoeff: 0.04,
    },
  }),

  makePlanetaryScenario({
    id: 'p5-tidally-locked-3d',
    name: 'Showman–Polvani (2011): 3D Tidally Locked Exoplanet GCM',
    description:
      '3D baroclinic σ-coordinate atmospheric GCM of a synchronously rotating hot-Jupiter / super-Earth (C16×6) with permanent substellar dayside heating at (0°, 0°), driving a deep 3D equatorial superrotating jet and eastward-shifted thermal hot spot.',
    teaches:
      '3D exoplanet climate dynamics: vertically varying day-to-night radiative timescales pump planetary Kelvin and Rossby waves that transport angular momentum into a fast upper-level equatorial superrotating jet.',
    dt: 240,
    numSteps: 3600, // 10 Earth days
    planetary: {
      enabled: true,
      nc: 24,
      nz: 6,
      baroclinicMode: 'atmosphere_sigma',
      preset: 'tidally_locked_3d',
      radiusM: EARTH_R,
      omegaRadS: 3.0e-5,
      gravityMs2: EARTH_G,
      meanDepthM: 10000,
      refPressurePa: 1e5,
      gasConstantRd: 287.05,
      specificHeatCp: 1004.5,
      radRelaxTauS: 86400,
      deltaTempYK: 90,
      hyperdiffCoeff: 0.04,
    },
  }),

  makePlanetaryScenario({
    id: 'p5-earth-3d-ocean',
    name: 'Earth 3D Global Baroclinic Ocean OGCM (Gyres, ACC & MOC)',
    description:
      '3D hydrostatic Boussinesq global ocean model with real NOAA ETOPO1 bathymetry & coastlines (C24×6), semi-implicit free-surface barotropic Helmholtz PCG (4× timestep), exact rotational Coriolis, global wind stress curl (Trades, Westerlies, Roaring 50s ACC), and Haney thermal restoring.',
    teaches:
      'Global ocean circulation over real Earth topography: semi-implicit barotropic gravity-wave stepping, f/H topographic steering over the Mid-Atlantic Ridge and Drake Passage, wind-driven subtropical gyres, ACC, and Meridional Overturning Circulation (MOC).',
    dt: 1200,
    numSteps: 1440, // 20 Earth days at 4x semi-implicit timestep
    planetary: {
      enabled: true,
      nc: 24,
      nz: 6,
      baroclinicMode: 'ocean_boussinesq',
      preset: 'earth_3d_ocean',
      radiusM: EARTH_R,
      omegaRadS: EARTH_OMEGA,
      gravityMs2: EARTH_G,
      meanDepthM: 4000,
      deltaTempYK: 28,
      windStressPa: 0.14,
      hyperdiffCoeff: 0.04,
      useEarthContinents: true,
      semiImplicitBarotropic: true,
    },
  }),

  // ---- Phase 3 (v5.2): Planetary Climate Feedbacks (Moist Thermodynamics & Snowball Earth) ----
  makePlanetaryScenario({
    id: 'p5-moist-itcz-3d',
    name: 'Moist 3D Atmospheric GCM: Tropical ITCZ & Atmospheric Rivers',
    description:
      'High-resolution 3D moist σ-coordinate GCM (C24×6, 20,736 cells) coupling prognostic 3D specific humidity q, bulk surface evaporation, and Clausius–Clapeyron condensation with latent heat release — forming a tropical ITCZ rain belt and moist mid-latitude cyclones.',
    teaches:
      'Moist planetary thermodynamics: Clausius–Clapeyron saturation focuses evaporation and latent heat release into an intense equatorial Intertropical Convergence Zone (ITCZ) and mid-latitude atmospheric rivers.',
    dt: 240,
    numSteps: 3600, // 10 Earth days
    planetary: {
      enabled: true,
      nc: 24,
      nz: 6,
      baroclinicMode: 'atmosphere_sigma',
      preset: 'moist_itcz_3d',
      radiusM: EARTH_R,
      omegaRadS: EARTH_OMEGA,
      gravityMs2: EARTH_G,
      meanDepthM: 10000,
      refPressurePa: 1e5,
      gasConstantRd: 287.05,
      specificHeatCp: 1004.5,
      deltaTempYK: 60,
      deltaThetaZK: 10,
      hyperdiffCoeff: 0.04,
      enableMoisture: true,
    },
  }),

  makePlanetaryScenario({
    id: 'p5-snowball-earth-3d',
    name: 'Snowball Earth 3D GCM: Ice–Albedo Bifurcation & Hysteresis',
    description:
      'Coupled 3D atmospheric GCM + thermodynamic sea ice with Budyko–Sellers ice–albedo radiative feedback (C24×6, 20,736 cells). Slide the live Solar Constant S/S₀ down to 0.80× to trigger runaway Snowball Earth freeze-over, then raise it back to 1.00× to observe planetary climate hysteresis.',
    teaches:
      'Planetary tipping points & hysteresis: bright sea ice (α = 0.64 vs. ocean α = 0.28) amplifies cooling into a runaway equator-ward freeze; once frozen, Earth stays locked in a Snowball state even at modern solar luminosity.',
    dt: 240,
    numSteps: 7200, // 20 Earth days
    planetary: {
      enabled: true,
      nc: 24,
      nz: 6,
      baroclinicMode: 'atmosphere_sigma',
      preset: 'snowball_earth_3d',
      radiusM: EARTH_R,
      omegaRadS: EARTH_OMEGA,
      gravityMs2: EARTH_G,
      meanDepthM: 10000,
      refPressurePa: 1e5,
      gasConstantRd: 287.05,
      specificHeatCp: 1004.5,
      deltaTempYK: 60,
      deltaThetaZK: 10,
      hyperdiffCoeff: 0.04,
      enableSeaIce: true,
      solarMultiplier: 1.0,
    },
  }),
];

export const PLANETARY_PRESET_IDS = PLANETARY_FLAGSHIP_PRESETS.map((p) => p.id);

export function registerPlanetaryPresets(registry: LabExtensionRegistry): void {
  registry.registerPresetPack({
    id: 'planetary-v5',
    label: 'Planetary Spherical GFD (v5.0)',
    presets: PLANETARY_FLAGSHIP_PRESETS,
  });
}
