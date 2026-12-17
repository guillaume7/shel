import { createDefaultSide, type ScenarioConfig } from '../../contracts';

/**
 * Calibrated Wave 4 Stream B1 Geophysical Fluid Dynamics (GFD) Preset Pack:
 *
 * 1. `b1-stommel-gyre`        — Single-gyre beta-plane Stommel Western Boundary Intensification
 * 2. `b1-munk-double-gyre`    — Double-gyre Munk viscous WBC & separating mid-basin jet
 * 3. `b1-coastal-kelvin`      — Coast-trapped Kelvin wave along Southern coast (f > 0, eastward)
 * 4. `b1-equatorial-kelvin`   — Equatorial beta-plane eastward Kelvin waveguide (f0 = 0, beta > 0)
 * 5. `b1-von-karman-sustained`— Sustained island wake Von Karman vortex street (Re = 100, D/dx = 24, U0 = 0.5 m/s)
 *
 * All 5 presets are calibrated well inside the 2D C-grid Leapfrog + Robert-Asselin
 * stability limit (`cfl1d <= 0.28`, `2 * cfl2d < 0.89`).
 */

export interface GfdAnalyticalScales {
  /** Characteristic water depth H (m) */
  depthMeanM: number;
  /** Characteristic horizontal length scale L (m) */
  lengthScaleM: number;
  /** Short label explaining what L represents (e.g. 'D (island)', 'R₀ (vortex)', 'L (basin)') */
  lengthScaleLabel: string;
  /** Characteristic flow velocity scale U (m/s) */
  velocityScaleMs: number;
  /** Short label explaining how U was estimated (e.g. 'U₀ inflow', 'c₁/2 baroclinic') */
  velocityScaleLabel: string;
  /** Shallow-water gravity wave speed c = sqrt(g * H) (m/s) */
  gravityWaveSpeedMs: number;
  /** Reduced gravity g' = g * Δρ / ρ0 (m/s²), or null if barotropic */
  reducedGravityMs2: number | null;
  /** Brunt–Väisälä buoyancy frequency N = sqrt(g'/H) (s⁻¹), or null if barotropic */
  buoyancyFreqS1: number | null;
  /** Mode-1 internal gravity wave speed c_1 (m/s), or null if barotropic */
  internalWaveSpeedMs: number | null;
  /** Barotropic Rossby deformation radius Rd = c / |f0| (m), or null if f0 ~ 0 */
  rossbyRadiusM: number | null;
  /** Baroclinic (mode-1) Rossby deformation radius Rd1 = c1 / |f0| (m), or null if unstratified or f0 ~ 0 */
  internalRossbyRadiusM: number | null;
  /** Grid cells per Rossby radius Rd / min(dx, dy) */
  cellsPerRossby: number | null;
  /** Equatorial Rossby deformation radius L_eq = sqrt(c / |beta|) (m), or null if beta ~ 0 */
  equatorialRadiusM: number | null;
  /** Grid cells per equatorial radius L_eq / dy */
  cellsPerEquatorialRadius: number | null;
  /** Rhines scale L_beta = sqrt(U / |beta|) (m), or null if beta ~ 0 */
  rhinesScaleM: number | null;
  /** Stommel western boundary layer width delta_S = r / (|beta| * H) (m), or null if not active */
  stommelWidthM: number | null;
  /** Grid cells per Stommel width delta_S / dx */
  cellsPerStommelWidth: number | null;
  /** Munk western boundary layer width delta_M = (nu / |beta|)^(1/3) (m), or null if not active */
  munkWidthM: number | null;
  /** Grid cells per Munk width delta_M / dx */
  cellsPerMunkWidth: number | null;
  /** Reynolds number Re = U * L / nu_eff (exact U0*D/nu for island wakes), or null if inviscid */
  reynoldsNumber: number | null;
  /** Rossby number Ro = U / (|f0| * L), or null if f0 ~ 0 */
  rossbyNumber: number | null;
  /** Burger number Bu = (Rd_eff / L)^2 (uses Rd1 for baroclinic, Rd for barotropic), or null if f0 ~ 0 */
  burgerNumber: number | null;
  /** Barotropic Froude / shallow-water Mach number Fr = U / sqrt(g * H) */
  froudeNumber: number;
  /** Internal or topographic Froude number (U / c1 or U / (N * h_m)), or null if unstratified */
  internalFroudeNumber: number | null;
  /** Label distinguishing topographic vs internal Froude */
  internalFroudeLabel: string;
  /** Acoustic Mach number in seawater Ma = U / 1500 (confirms Ma << 1 Boussinesq incompressibility) */
  machNumber: number;
  /** Ekman number Ek = nu_V / (|f0| * H^2) or nu_H / (|f0| * L^2), or null if f0 ~ 0 or inviscid */
  ekmanNumber: number | null;
  /** Bulk Richardson number Ri = N^2 * H_shear^2 / U^2, or null if unstratified */
  richardsonNumber: number | null;
  /** Péclet number Pe = U * L / K_eff, or null if K_eff == 0 */
  pecletNumber: number | null;
  /** Grid Péclet number Pe_Δ = U * dx / K_eff, or null if K_eff == 0 */
  gridPecletNumber: number | null;
  /** Geometric aspect ratio δ = H / L (hydrostatic δ^2 << 1 vs non-hydrostatic δ ~ O(1)) */
  aspectRatio: number;
  /** Estimated Von Karman shedding period T = D / (0.165 * U0) (s) */
  strouhalPeriodSec: number | null;
  /** 1D gravity-wave CFL: c * dt / min(dx, dy) */
  cfl1d: number;
  /** 2D gravity-wave CFL: c * dt * sqrt(1/dx^2 + 1/dy^2) */
  cfl2d: number;
  /** Exact 2D C-grid Leapfrog stability number: 2 * cfl2d (stable < sqrt(1 - 2*alpha) ~ 0.894) */
  leapfrogStabilityRatio: number;
  /** Short classification label for the active GFD regime */
  dominantRegimeLabel: string;
}

/**
 * Compute live analytical geophysical fluid dynamics scales and Vaschy–Buckingham
 * dimensionless groups for ANY `ScenarioConfig` (1D, 2D, 2DV, 2.5D, or 3D).
 */
export function computeGfdAnalyticalScales(scenario: ScenarioConfig): GfdAnalyticalScales {
  const { nx, ny, dx, dy } = scenario.grid;
  const { dt } = scenario.time;
  const { gravity, rho0, coriolis, viscosity, bottomFriction, wind } = scenario.physics;

  const p = scenario.bathymetry.params;
  const isStage2 = Boolean(scenario.stage2?.enabled);
  const isTwoLayer = Boolean(scenario.twoLayer?.enabled);
  const bc3d = isStage2 && scenario.stage2?.baroclinic3D?.enabled ? scenario.stage2.baroclinic3D : null;
  const is2DV = ny <= 3 && isStage2;
  const is1DColumn = isStage2 && bc3d?.initial3dPreset === 'ows_papa';

  const depthMeanM = Math.max(
    1e-3,
    (isStage2 && scenario.stage2?.verticalGrid?.domainDepthM && scenario.stage2.verticalGrid.domainDepthM > 0
      ? scenario.stage2.verticalGrid.domainDepthM
      : undefined) ??
      p.depth0 ??
      p.depth ??
      p.depthDeep ??
      p.depth_deep ??
      100.0,
  );
  const g = gravity > 0 ? gravity : 9.81;
  const rhoRef = rho0 > 0 ? rho0 : 1025.0;
  const gravityWaveSpeedMs = Math.sqrt(g * depthMeanM);

  const minGrid = Math.max(1e-6, Math.min(dx, dy));
  const cfl1d = (gravityWaveSpeedMs * dt) / minGrid;
  const cfl2d = gravityWaveSpeedMs * dt * Math.sqrt(1 / (dx * dx) + 1 / (dy * dy));
  const leapfrogStabilityRatio = 2 * cfl2d;

  const domainLx = Math.max(dx, nx * dx);
  const domainLy = Math.max(dy, ny * dy);

  const absF0 = coriolis.enabled ? Math.abs(coriolis.f0) : 0;
  const absBeta =
    coriolis.enabled && coriolis.mode === 'beta_plane' ? Math.abs(coriolis.beta) : 0;

  const rossbyRadiusM = absF0 > 1e-12 ? gravityWaveSpeedMs / absF0 : null;
  const cellsPerRossby = rossbyRadiusM !== null ? rossbyRadiusM / minGrid : null;

  const equatorialRadiusM =
    absBeta > 1e-18 ? Math.sqrt(gravityWaveSpeedMs / absBeta) : null;
  const cellsPerEquatorialRadius =
    equatorialRadiusM !== null ? equatorialRadiusM / Math.max(1e-6, dy) : null;

  const linearR =
    bottomFriction.scheme === 'linear' && bottomFriction.linearDragR > 0
      ? bottomFriction.linearDragR
      : 0;
  const stommelWidthM =
    absBeta > 1e-18 && linearR > 0 ? linearR / (absBeta * depthMeanM) : null;
  const cellsPerStommelWidth =
    stommelWidthM !== null ? stommelWidthM / Math.max(1e-6, dx) : null;

  const nu2d = viscosity.enabled && viscosity.nu > 0 ? viscosity.nu : 0;
  const nu3d =
    isStage2 && (scenario.stage2?.horizontalViscosityNu ?? 0) > 0
      ? (scenario.stage2?.horizontalViscosityNu ?? 0)
      : 0;
  const nuEff = isStage2 ? (nu3d > 0 ? nu3d : nu2d) : nu2d;
  const nuVert = isStage2 ? Math.max(0, scenario.stage2?.verticalMixing?.nuV0 ?? 0) : 0;

  const munkWidthM =
    absBeta > 1e-18 && nuEff > 0 ? Math.cbrt(nuEff / absBeta) : null;
  const cellsPerMunkWidth =
    munkWidthM !== null ? munkWidthM / Math.max(1e-6, dx) : null;

  // --- Stratification, g', N, c1, Rd1 ---
  let reducedGravityMs2: number | null = null;
  let buoyancyFreqS1: number | null = null;
  let internalWaveSpeedMs: number | null = null;

  if (isTwoLayer && scenario.twoLayer) {
    const tl = scenario.twoLayer;
    const dRho = Math.max(0, tl.rho2 - tl.rho1);
    if (dRho > 1e-6) {
      reducedGravityMs2 = (g * dRho) / Math.max(100, tl.rho2);
      const h1 = Math.max(1e-3, Math.min(tl.upperLayerRestDepth, depthMeanM * 0.9));
      const h2 = Math.max(1e-3, depthMeanM - h1);
      internalWaveSpeedMs = Math.sqrt((reducedGravityMs2 * h1 * h2) / (h1 + h2));
      buoyancyFreqS1 = Math.sqrt(reducedGravityMs2 / depthMeanM);
    }
  } else if (bc3d) {
    const alphaT = 2.05e-4; // seawater thermal expansion at ~14°C (K^-1)
    const betaS = bc3d.eos === 'tartinville_linear' ? 0.78 / rhoRef : 7.6e-4;
    const dT = Math.max(
      Math.abs(bc3d.tempStratDeltaC ?? 0),
      Math.abs(bc3d.vortexDeltaTC ?? 0),
      Math.abs(bc3d.tempXGradCPerM ?? 0) * domainLx,
    );
    const dS = Math.max(
      Math.abs(bc3d.saltStratDeltaPsu ?? 0),
      Math.abs(bc3d.saltXGradPsuPerM ?? 0) * domainLx,
    );
    let fracRho = alphaT * dT + betaS * dS;
    if (fracRho < 1e-8) {
      // Fallback representative stratification for presets whose Δρ lives inside Rust init
      const preset = bc3d.initial3dPreset;
      if (preset === 'tartinville_cylinder') fracRho = (0.78 * 1.1) / rhoRef;
      else if (preset === 'verzicco_cylinder') fracRho = alphaT * 3.5;
      else if (
        preset === 'lock_exchange' ||
        preset === 'dome_overflow' ||
        preset === 'river_plume' ||
        preset === 'salt_wedge'
      ) {
        fracRho = 2.0e-3;
      }
    }
    if (fracRho > 1e-8) {
      reducedGravityMs2 = g * fracRho;
      const lensH = bc3d.vortexThicknessM && bc3d.vortexThicknessM > 0 ? bc3d.vortexThicknessM : null;
      if (
        lensH &&
        (bc3d.initial3dPreset === 'tartinville_cylinder' || bc3d.initial3dPreset === 'verzicco_cylinder')
      ) {
        // Two-mass buoyant lens internal wave speed c1 = sqrt(g' * h0) (Griffiths-Linden / Tartinville 1998)
        internalWaveSpeedMs = Math.sqrt(reducedGravityMs2 * lensH);
        buoyancyFreqS1 = Math.sqrt(reducedGravityMs2 / depthMeanM);
      } else {
        buoyancyFreqS1 = Math.sqrt(reducedGravityMs2 / depthMeanM);
        internalWaveSpeedMs = (buoyancyFreqS1 * depthMeanM) / Math.PI;
      }
    }
  }

  const internalRossbyRadiusM =
    internalWaveSpeedMs !== null && absF0 > 1e-12 ? internalWaveSpeedMs / absF0 : null;

  // --- Characteristic Horizontal Length Scale L ---
  const islandRadius = scenario.bathymetry.preset === 'island' ? (p.radius ?? 0) : 0;
  const islandDiameter = 2 * islandRadius;
  let lengthScaleM = is2DV ? domainLx * 0.25 : Math.min(domainLx, domainLy);
  let lengthScaleLabel = is2DV ? 'L_x/4 (channel)' : 'L (basin)';

  if (islandDiameter > 0) {
    lengthScaleM = islandDiameter;
    lengthScaleLabel = 'D (island)';
  } else if (bc3d?.vortexRadiusM && bc3d.vortexRadiusM > 0) {
    lengthScaleM = bc3d.vortexRadiusM;
    lengthScaleLabel = 'R₀ (vortex)';
  } else if (scenario.bathymetry.preset === 'bump' || scenario.bathymetry.preset === 'seamount') {
    const topoSigma = p.sigma ?? p.radius ?? 0;
    if (topoSigma > 0) {
      lengthScaleM = 2 * topoSigma;
      lengthScaleLabel = '2σ (topography)';
    }
  } else if (isTwoLayer && scenario.twoLayer && scenario.twoLayer.interfaceSigma > 0) {
    lengthScaleM = scenario.twoLayer.interfaceSigma;
    lengthScaleLabel = 'σ (pycnocline)';
  } else if (is1DColumn) {
    lengthScaleM = depthMeanM;
    lengthScaleLabel = 'H (water column)';
  } else {
    const icSigma =
      scenario.initialElevation.params.sigma ??
      scenario.initialElevation.params.width ??
      scenario.initialVelocity.params.sigma ??
      0;
    if (icSigma > 0 && icSigma < domainLx * 0.5) {
      lengthScaleM = 2 * icSigma;
      lengthScaleLabel = '2σ (feature)';
    }
  }
  lengthScaleM = Math.max(minGrid, lengthScaleM);

  // --- Characteristic Velocity Scale U ---
  const uInflow = scenario.backgroundInflow?.enabled
    ? Math.hypot(scenario.backgroundInflow.u0, scenario.backgroundInflow.v0 ?? 0)
    : 0;
  const uInit = Math.max(
    Math.hypot(scenario.initialVelocity.params.u0 ?? 0, scenario.initialVelocity.params.v0 ?? 0),
    Math.abs(scenario.initialVelocity.params.speed ?? 0),
    Math.abs(scenario.initialVelocity.params.amp ?? 0),
    Math.abs(scenario.initialVelocity.params.uJet ?? 0),
  );
  const uVortex = bc3d?.vortexPeakSpeedMs ? Math.abs(bc3d.vortexPeakSpeedMs) : 0;

  // Estimate wind-driven speed when wind forcing is active
  let uWindEst = 0;
  const windTau = scenario.windPattern?.tau0 ?? 0;
  const windSpd = wind.enabled ? Math.hypot(wind.uWind, wind.vWind) : 0;
  const hasAtmoSeries = Boolean(scenario.atmosphereSeries && scenario.atmosphereSeries.uWindMs.length > 0);
  if (windTau > 0 || windSpd > 0 || hasAtmoSeries) {
    let tau = windTau;
    if (tau <= 0) {
      const wMs =
        windSpd > 0
          ? windSpd
          : Math.hypot(
              scenario.atmosphereSeries?.uWindMs[0] ?? 0,
              scenario.atmosphereSeries?.vWindMs[0] ?? 0,
            );
      tau = (wind.rhoAir || 1.225) * 1.3e-3 * wMs * wMs;
    }
    const uStar = Math.sqrt(Math.max(0, tau) / rhoRef);
    if (absBeta > 1e-18 && stommelWidthM !== null) {
      // Western boundary current scale U_wbc ~ (pi * tau / (rho0 * beta * H * L)) * (L / delta)
      const uSv = (Math.PI * tau) / (rhoRef * absBeta * depthMeanM * domainLy);
      const deltaWbc = Math.max(minGrid, Math.max(stommelWidthM, munkWidthM ?? 0));
      uWindEst = Math.min(2.0, Math.max(uStar * 3, uSv * (domainLx / deltaWbc)));
    } else if (absF0 > 1e-12) {
      const hEk = Math.min(depthMeanM, 40.0);
      uWindEst = Math.min(2.0, Math.max(uStar * 2, tau / (rhoRef * absF0 * hEk)));
    } else {
      uWindEst = Math.min(2.0, uStar * 12);
    }
  }

  const etaAmp = Math.max(
    Math.abs(scenario.initialElevation.params.amp ?? 0),
    Math.abs(scenario.initialElevation.params.amplitude ?? 0),
    Math.abs(scenario.initialElevation.params.etaLeft ?? 0),
    Math.abs(scenario.initialElevation.params.eta0 ?? 0),
    (scenario.tidalForcing?.constituents ?? []).reduce((s, c) => s + Math.abs(c.amplitudeM), 0),
  );
  const uWave = etaAmp > 1e-6 ? gravityWaveSpeedMs * Math.min(0.6, etaAmp / depthMeanM) : 0;
  const uBaroclinic = internalWaveSpeedMs !== null ? 0.5 * internalWaveSpeedMs : 0;

  let velocityScaleMs = 0.1;
  let velocityScaleLabel = 'nominal (0.1 m/s)';
  if (uInflow > 1e-6) {
    velocityScaleMs = uInflow;
    velocityScaleLabel = 'U₀ (inflow)';
  } else if (uVortex > 1e-6) {
    velocityScaleMs = uVortex;
    velocityScaleLabel = 'U₀ (3D peak)';
  } else if (uInit > 1e-6) {
    velocityScaleMs = uInit;
    velocityScaleLabel = 'u₀ (initial)';
  } else if (uWindEst > 1e-5) {
    velocityScaleMs = uWindEst;
    velocityScaleLabel = 'U_w (wind)';
  } else if (uBaroclinic > 1e-5) {
    velocityScaleMs = uBaroclinic;
    velocityScaleLabel = 'c₁/2 (baroclinic)';
  } else if (uWave > 1e-5) {
    velocityScaleMs = uWave;
    velocityScaleLabel = 'c·η/H (wave)';
  }

  // --- Dimensionless Numbers (Vaschy–Buckingham Π-groups) ---
  // Exact backwards-compatible Reynolds for island wake (U0 * D / nu), universal for all viscous models
  let reynoldsNumber: number | null = null;
  if (islandDiameter > 0 && uInflow > 0 && nuEff > 0) {
    reynoldsNumber = (uInflow * islandDiameter) / nuEff;
  } else if (is1DColumn && nuVert > 0) {
    reynoldsNumber = (velocityScaleMs * depthMeanM) / nuVert;
  } else if (nuEff > 0) {
    reynoldsNumber = (velocityScaleMs * lengthScaleM) / nuEff;
  }

  const strouhalPeriodSec =
    islandDiameter > 0 && uInflow > 0 ? islandDiameter / (0.165 * uInflow) : null;

  const rossbyNumber = absF0 > 1e-12 ? velocityScaleMs / (absF0 * lengthScaleM) : null;

  const rdEff = internalRossbyRadiusM ?? rossbyRadiusM;
  const burgerNumber = rdEff !== null ? (rdEff / lengthScaleM) ** 2 : null;

  const froudeNumber = velocityScaleMs / gravityWaveSpeedMs;

  // Topographic Froude Fr_t = U / (N * h_m) for sill/ridge/seamount stratified flows; else Fr_i = U / c1
  const topoHeightM = Math.max(
    Math.abs(p.amp ?? 0),
    Math.abs(p.height ?? 0),
    Math.abs(p.bumpHeight ?? 0),
  );
  const isTopoStratified =
    buoyancyFreqS1 !== null &&
    topoHeightM > 1e-3 &&
    (scenario.bathymetry.preset === 'bump' ||
      scenario.bathymetry.preset === 'seamount' ||
      scenario.bathymetry.preset === 'step');
  const internalFroudeNumber = isTopoStratified
    ? velocityScaleMs / (buoyancyFreqS1! * topoHeightM)
    : internalWaveSpeedMs !== null && internalWaveSpeedMs > 1e-6
      ? velocityScaleMs / internalWaveSpeedMs
      : null;
  const internalFroudeLabel = isTopoStratified ? 'Fr_t = U/(Nh_m)' : 'Fr_i = U/c₁';

  const machNumber = velocityScaleMs / 1500.0;

  let ekmanNumber: number | null = null;
  if (absF0 > 1e-12) {
    if (nuVert > 0) {
      ekmanNumber = nuVert / (absF0 * depthMeanM * depthMeanM);
    } else if (nuEff > 0) {
      ekmanNumber = nuEff / (absF0 * lengthScaleM * lengthScaleM);
    }
  }

  let richardsonNumber: number | null = null;
  if (buoyancyFreqS1 !== null && velocityScaleMs > 1e-6) {
    const shearThickness =
      bc3d?.pycnoclineWidthM && bc3d.pycnoclineWidthM > 0
        ? bc3d.pycnoclineWidthM
        : bc3d?.vortexThicknessM && bc3d.vortexThicknessM > 0
          ? bc3d.vortexThicknessM
          : depthMeanM * 0.25;
    richardsonNumber = (buoyancyFreqS1 * shearThickness / velocityScaleMs) ** 2;
  }

  const kEff = isStage2
    ? (bc3d?.horizontalDiffusivityK ?? 0)
    : scenario.tracer.enabled
      ? Math.max(0, scenario.tracer.diffusivityK)
      : 0;
  const pecletNumber = kEff > 0 ? (velocityScaleMs * lengthScaleM) / kEff : null;
  const gridPecletNumber = kEff > 0 ? (velocityScaleMs * dx) / kEff : null;

  const aspectRatio = depthMeanM / lengthScaleM;
  const rhinesScaleM = absBeta > 1e-18 ? Math.sqrt(velocityScaleMs / absBeta) : null;

  let dominantRegimeLabel = 'Barotropic Shallow-Water';
  if (scenario.initialElevation.preset === 'equatorial_kelvin' || (absBeta > 1e-18 && absF0 < 1e-12)) {
    dominantRegimeLabel = 'Equatorial β-Plane Waveguide';
  } else if (scenario.initialElevation.preset === 'coastal_kelvin_pulse') {
    dominantRegimeLabel = 'Coastal Kelvin Wave';
  } else if (islandDiameter > 0 && reynoldsNumber !== null) {
    dominantRegimeLabel = `Island Wake (Re ≈ ${Math.round(reynoldsNumber)})`;
  } else if (scenario.stage2?.nonHydrostatic) {
    dominantRegimeLabel = isTopoStratified && internalFroudeNumber !== null
      ? `Non-Hydrostatic Stratified (Fr_t ≈ ${internalFroudeNumber.toFixed(2)})`
      : `Non-Hydrostatic 2DV (δ ≈ ${aspectRatio.toFixed(2)})`;
  } else if (is1DColumn) {
    dominantRegimeLabel = '1D Vertical Mixing (GOTM k–ε)';
  } else if (bc3d && burgerNumber !== null) {
    dominantRegimeLabel = `3D Baroclinic (Bu ≈ ${burgerNumber.toFixed(2)})`;
  } else if (bc3d) {
    dominantRegimeLabel = '3D Stratified Gravity Flow';
  } else if (isTwoLayer) {
    dominantRegimeLabel = burgerNumber !== null
      ? `2.5D Two-Layer (Bu ≈ ${burgerNumber.toFixed(2)})`
      : '2.5D Two-Layer Baroclinic';
  } else if (stommelWidthM !== null && (munkWidthM === null || stommelWidthM >= munkWidthM)) {
    dominantRegimeLabel = 'Stommel Western Boundary Layer';
  } else if (munkWidthM !== null) {
    dominantRegimeLabel = 'Munk Viscous Western Boundary Layer';
  } else if (rossbyRadiusM !== null) {
    dominantRegimeLabel = 'Rotating f-Plane';
  }

  return {
    depthMeanM,
    lengthScaleM,
    lengthScaleLabel,
    velocityScaleMs,
    velocityScaleLabel,
    gravityWaveSpeedMs,
    reducedGravityMs2,
    buoyancyFreqS1,
    internalWaveSpeedMs,
    rossbyRadiusM,
    internalRossbyRadiusM,
    cellsPerRossby,
    equatorialRadiusM,
    cellsPerEquatorialRadius,
    rhinesScaleM,
    stommelWidthM,
    cellsPerStommelWidth,
    munkWidthM,
    cellsPerMunkWidth,
    reynoldsNumber,
    rossbyNumber,
    burgerNumber,
    froudeNumber,
    internalFroudeNumber,
    internalFroudeLabel,
    machNumber,
    ekmanNumber,
    richardsonNumber,
    pecletNumber,
    gridPecletNumber,
    aspectRatio,
    strouhalPeriodSec,
    cfl1d,
    cfl2d,
    leapfrogStabilityRatio,
    dominantRegimeLabel,
  };
}

export function createStommelGyrePreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b1-stommel-gyre',
    name: 'B1-Stommel: Western Boundary Intensification (Single Gyre)',
    description:
      'Classic Stommel (1948) single subtropical gyre on a β-plane (f0 = 7×10⁻⁵ s⁻¹, β = 2×10⁻¹¹ m⁻¹s⁻¹) forced by τ_x(y) = −τ0 cos(πy/Ly) with linear bottom drag (δ_S = r/(βH) = 200 km). Toggle β = 0 to compare symmetric f-plane vs. Gulf Stream western intensification.',
    teaches:
      'Stommel (1948) planetary β-effect physics: how Sverdrup interior return flow balances wind-stress curl while linear bottom drag closes vorticity in a narrow intensified western boundary current (δ_S = r/(βH)).',
    grid: { nx: 64, ny: 64, dx: 50000, dy: 50000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 180, numSteps: 3200, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: true, mode: 'beta_plane', f0: 7.0e-5, beta: 2.0e-11, latitudeDeg: 28.7 },
      viscosity: { enabled: true, nu: 4000.0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 2.0e-3, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: true, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    windPattern: {
      kind: 'single_gyre_cosine',
      tau0: 0.12,
      gyreLobes: 1,
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: {
        north: createDefaultSide('closed_freeslip'),
        south: createDefaultSide('closed_freeslip'),
        east: createDefaultSide('closed_freeslip'),
        west: createDefaultSide('closed_freeslip'),
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 500 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: true,
      diffusivityK: 1500.0,
      initPreset: 'stripe',
      advectionScheme: 'mp5',
      params: { c0: 1.0, width: 600000, x_offset: 0, y_offset: 0, horizontal: 1 },
    },
  };
}

export function createMunkDoubleGyrePreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b1-munk-double-gyre',
    name: 'B1-Munk-DoubleGyre: Viscous Double-Gyre & Separating Jet',
    description:
      'Munk (1950) subtropical + subpolar double-gyre ocean forced by τ_x(y) = −τ0 cos(2πy/Ly) with lateral viscosity ν = 5×10⁴ m²/s (δ_M = (ν/β)^(1/3) ≈ 136 km) and no-slip walls, driving colliding western boundary currents that separate eastward into a free mid-basin jet.',
    teaches:
      'Munk (1950) viscous western boundary currents (δ_M = (ν/β)^(1/3)), no-slip lateral vorticity production, and mid-basin jet separation where subtropical and subpolar gyres collide—traced via 5th-order MP5 dye.',
    grid: { nx: 64, ny: 64, dx: 50000, dy: 50000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 180, numSteps: 4000, asselinNu: 0.1, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: true, mode: 'beta_plane', f0: 7.0e-5, beta: 2.0e-11, latitudeDeg: 28.7 },
      viscosity: { enabled: true, nu: 50000.0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'linear', linearDragR: 3.0e-4, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: true, scheme: 'constant_cd', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    windPattern: {
      kind: 'double_gyre_sinusoidal',
      tau0: 0.16,
      gyreLobes: 2,
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: true,
      sides: {
        north: createDefaultSide('closed_noslip'),
        south: createDefaultSide('closed_noslip'),
        east: createDefaultSide('closed_noslip'),
        west: createDefaultSide('closed_noslip'),
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 500 } },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: true,
      diffusivityK: 1500.0,
      initPreset: 'stripe',
      advectionScheme: 'mp5',
      params: { c0: 1.0, width: 500000, x_offset: 0, y_offset: 0, horizontal: 1 },
    },
  };
}

export function createCoastalKelvinPreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b1-coastal-kelvin',
    name: 'B1-Coastal-Kelvin: Coast-Trapped Kelvin Wave (Southern Coast)',
    description:
      'Northern-Hemisphere coast-trapped Kelvin wave hugging the Southern wall with offshore exponential decay exp(−y/Rd) (Rd ≈ 99 km, c = √(gH) ≈ 9.9 m/s) and open East/West Flather boundaries. Flip f0 → −f0 to reverse propagation direction.',
    teaches:
      'Nondispersive coast-trapped Kelvin wave dynamics: pure gravity-wave speed c = √(gH) with geostrophic offshore decay exp(−y/Rd), strict one-way propagation (coast on the right in NH), and low-damping Asselin filtering (ν_A = 0.04).',
    grid: { nx: 160, ny: 64, dx: 10000, dy: 10000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 250, numSteps: 800, asselinNu: 0.04, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: true, mode: 'f_plane', f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: {
        north: createDefaultSide('flather'),
        south: createDefaultSide('closed_freeslip'),
        east: createDefaultSide('flather'),
        west: createDefaultSide('flather'),
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 10 } },
    initialElevation: {
      preset: 'coastal_kelvin_pulse',
      params: { amp: 0.15, x0: 250000, sigma_x: 90000 },
    },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: false,
      diffusivityK: 0,
      initPreset: 'cylinder',
      params: { c0: 1.0, radius: 60000 },
    },
  };
}

export function createEquatorialKelvinPreset(): ScenarioConfig {
  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b1-equatorial-kelvin',
    name: 'B1-Equatorial-Kelvin: Equatorial β-Plane Eastward Waveguide',
    description:
      'Equatorial β-plane Kelvin wave (f0 = 0, β = 2.28×10⁻¹¹ m⁻¹s⁻¹, L_eq = √(c/β) ≈ 659 km) trapped symmetrically around the equator with Gaussian meridional decay exp(−β(y−y_c)²/(2c)), propagating strictly Eastward at c = √(gH).',
    teaches:
      'Equatorial waveguide trapping (exp(−βy²/2c) at scale L_eq = √(c/β)) where f = βy changes sign, driving strictly eastward ENSO-like barotropic Kelvin pulses along the equator.',
    grid: { nx: 160, ny: 64, dx: 80000, dy: 80000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 2000, numSteps: 700, asselinNu: 0.04, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: true, mode: 'beta_plane', f0: 0, beta: 2.28e-11, latitudeDeg: 0 },
      viscosity: { enabled: false, nu: 0, scheme: 'laplacian_matlab' },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: false,
      sides: {
        north: createDefaultSide('closed_freeslip'),
        south: createDefaultSide('closed_freeslip'),
        east: createDefaultSide('flather'),
        west: createDefaultSide('flather'),
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'flat', params: { depth0: 10 } },
    initialElevation: {
      preset: 'equatorial_kelvin',
      params: { amp: 0.2, x0: 2400000, sigma_x: 720000 },
    },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: {
      enabled: false,
      diffusivityK: 0,
      initPreset: 'cylinder',
      params: { c0: 1.0, radius: 400000 },
    },
  };
}

export function createVonKarmanSustainedPreset(): ScenarioConfig {
  const westSide = createDefaultSide('inflow_geostrophic');
  westSide.sponge = { enabled: true, widthCells: 6, gamma: 0.08 };
  const eastSide = createDefaultSide('inflow_geostrophic');
  eastSide.sponge = { enabled: true, widthCells: 8, gamma: 0.08 };

  return {
    schemaVersion: 'shel-scenario/v1',
    id: 'b1-von-karman-sustained',
    name: 'B1-VonKarman-Sustained: Island Wake Vortex Street (256×96, Re ≈ 300)',
    description:
      'Max-width 256×96 calibrated sustained Von Kármán vortex street behind a circular no-slip island (D = 96 m, D/Δx = 24, 8.5D wake length, H = 2.5 m, Fr = 0.10, U0 = 0.5 m/s, ν = 0.16 m²/s biharmonic + true no-slip wall shear → Re = 300, St ≈ 0.19, 0.5Δy symmetry seed) using active inflow_geostrophic OBCs + 6-needle wind-tunnel smoke rake advected by 5th-order Beckers MP5 + SSP-RK3.',
    teaches:
      'Bluff-body boundary-layer separation and Strouhal vortex shedding (St ≈ 0.19 at Re = 300), demonstrating the numerical synergy of scale-selective biharmonic viscosity, true no-slip wall stress, active geostrophic inflow OBCs, and 5th-order MP5 + SSP-RK3 filament advection.',
    grid: { nx: 256, ny: 96, dx: 4.0, dy: 4.0, xOrigin: 0, yOrigin: 0 },
    time: { dt: 0.18, numSteps: 28000, asselinNu: 0.06, integrator: 'leapfrog_asselin' },
    physics: {
      gravity: 9.81,
      rho0: 1033.0,
      coriolis: { enabled: false, mode: 'f_plane', f0: 0, beta: 0, latitudeDeg: 0 },
      viscosity: { enabled: true, nu: 0.16, scheme: 'biharmonic', noslipWallStress: true },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: 'none', linearDragR: 0, roughnessLb: 0.01, karman: 0.4 },
      wind: { enabled: false, scheme: 'matlab_piecewise', uWind: 0, vWind: 0, rhoAir: 1.225 },
    },
    backgroundInflow: {
      enabled: true,
      u0: 0.5,
      v0: 0.0,
      geostrophicEta: true,
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: true,
      sides: {
        north: createDefaultSide('closed_freeslip'),
        south: createDefaultSide('closed_freeslip'),
        east: eastSide,
        west: westSide,
      },
    },
    wettingDrying: { enabled: false, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: {
      preset: 'island',
      params: { depth0: 2.5, radius: 48.0, x0: 200.0, y0: 196.0, land_value: -99 },
    },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'uniform_jet', params: { u0: 0.5, v0: 0.0 } },
    tracer: {
      enabled: true,
      diffusivityK: 0.002,
      initPreset: 'stripe',
      advectionScheme: 'mp5',
      params: { c0: 0.0, width: 8.0, x_offset: -392.0, y_offset: 0.0 },
    },
    dyeEmitters: [
      // 6-needle non-stagnating wind-tunnel dye rake (Taneda / Van Dyke style):
      // 1 & 2. Twin fast-flow separation-shoulder ports (+-1.17 R, zero nose stagnation hotspot)
      {
        enabled: true,
        kind: 'point',
        xMeters: 196.0,
        yMeters: 252.0,
        radiusM: 3.4,
        concentration: 1.0,
      },
      {
        enabled: true,
        kind: 'point',
        xMeters: 196.0,
        yMeters: 140.0,
        radiusM: 3.4,
        concentration: 1.0,
      },
      // 3 & 4. Upper/lower front-quadrant needles (+-0.46 R) -> wrap tightly into inner vortex spirals
      {
        enabled: true,
        kind: 'point',
        xMeters: 132.0,
        yMeters: 218.0,
        radiusM: 3.0,
        concentration: 0.85,
      },
      {
        enabled: true,
        kind: 'point',
        xMeters: 132.0,
        yMeters: 174.0,
        radiusM: 3.0,
        concentration: 0.85,
      },
      // 5 & 6. Outer meandering-envelope needles (+-1.83 R) -> frame smooth wake undulations
      {
        enabled: true,
        kind: 'point',
        xMeters: 132.0,
        yMeters: 284.0,
        radiusM: 2.6,
        concentration: 0.55,
      },
      {
        enabled: true,
        kind: 'point',
        xMeters: 132.0,
        yMeters: 108.0,
        radiusM: 2.6,
        concentration: 0.55,
      },
    ],
    rhsDiagnostics: {
      enabled: false,
      wakeBox: { ixMin: 60, ixMax: 240, iyMin: 10, iyMax: 86 },
      sectionFluxIndices: [24, 120, 210],
    },
  };
}

export const GFD_PRESETS: ScenarioConfig[] = [
  createStommelGyrePreset(),
  createMunkDoubleGyrePreset(),
  createCoastalKelvinPreset(),
  createEquatorialKelvinPreset(),
  createVonKarmanSustainedPreset(),
];

export const GFD_PRESET_PACK_ID = 'b1-gfd-gyres-kelvin-pack';
