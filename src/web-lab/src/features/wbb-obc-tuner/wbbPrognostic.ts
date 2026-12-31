/**
 * Track 5 Extended WBB (Weiss-Bourguignon-Brezis) OBC Diagnostic & Prognostic Tuner.
 *
 * Works across 2D barotropic, 2.5D two-layer, and 3D baroclinic non-planetary modes,
 * extending the Track 5 JCP flat-bottom theorems to:
 *   1. Non-flat bathymetry (topographic steepness alpha_topo + Green-law shoaling S_{2,6})
 *   2. Dry/wet cells & coastal land masks (openWetFraction + B_coast separation)
 *   3. Impedance-matched raised-cosine sponge damping gamma* = tau* * CFL_OBC / (W * (1 + 0.5*alpha_topo))
 */
import type { BoundaryKind, ScenarioConfig } from '../../contracts';

export type WbbModelMode = '2d_barotropic' | '2.5d_two_layer' | '3d_baroclinic' | 'planetary_unsupported';

export type WbbRegimeLabel =
  | 'gravity_wave'
  | 'mesoscale_rotating'
  | 'geostrophic_baroclinic'
  | 'closed_basin'
  | 'planetary_unsupported';

export type ObcSideKey = 'north' | 'south' | 'east' | 'west';

/** Extended Track 5 WBB telemetry returned by WASM `ShelEngine.wbb_obc_telemetry_json()`. */
export interface WbbObcTelemetry {
  halfStretch2: number;
  halfGrowth2: number;
  halfShear2: number;
  halfSpin2: number;
  bOuter: number;
  bEast: number;
  bNorth: number;
  bWest: number;
  bSouth: number;
  bK2: number;
  bK4: number;
  bK6: number;
  wbbRelClosure: number;
  collarJump26: number;
  collarR26: number;
  oneMinusT26: number;
  collarMismatch4: number;
  collarMismatchEast4: number;
  collarMismatchWest4: number;
  collarMismatchNorth4: number;
  collarMismatchSouth4: number;
  collarSpinFrac4: number;
  is3dSurface: boolean;
  // Extended non-flat / dry-wet / prognostic fields
  bCoast?: number;
  openWetFraction?: number;
  dryCellCount?: number;
  hObcMean?: number;
  hObcMin?: number;
  hObcMax?: number;
  alphaTopo?: number;
  shoalingFactor26?: number;
  collarJump26Topo?: number;
  collarR26Topo?: number;
  transportBOuter?: number;
  transportRelClosure?: number;
  cEffMs?: number;
  cflObc?: number;
  lambdaF?: number;
  spongeOpticalDepth?: number;
  recommendedSpongeGamma?: number;
  recommendedSpongeWidth?: number;
  recommendedObcKind?: string;
  recommendedTangentialRad?: boolean;
  regimeLabel?: string;
  virtualWallWarning?: boolean;
  modeTag?: string;
}

export interface WbbPrognosticReport {
  supported: boolean;
  mode: WbbModelMode;
  regime: WbbRegimeLabel;
  openSides: ObcSideKey[];
  hObcMean: number;
  hObcMin: number;
  hObcMax: number;
  alphaTopo: number;
  openWetFraction: number;
  dryCellCount: number;
  wetDryActive: boolean;
  c0Ms: number;
  c1Ms: number | null;
  cEffMs: number;
  cflObc: number;
  rossbyRadiusKm: number | null;
  lambdaF: number;
  currentSpongeGamma: number;
  currentSpongeWidth: number;
  currentOpticalDepth: number;
  recommendedObcKind: BoundaryKind;
  recommendedTangentialRad: boolean;
  recommendedSpongeEnabled: boolean;
  recommendedSpongeWidth: number;
  recommendedSpongeGamma: number;
  recommendedOpticalDepth: number;
  virtualWallWarning: boolean;
  underDampedWarning: boolean;
  summary: string;
  findings: string[];
  liveWbb: WbbObcTelemetry | null;
}

export function detectWbbModelMode(scenario: ScenarioConfig): WbbModelMode {
  if (scenario.planetary?.enabled) return 'planetary_unsupported';
  if (scenario.stage2?.enabled) return '3d_baroclinic';
  if (scenario.twoLayer?.enabled) return '2.5d_two_layer';
  return '2d_barotropic';
}

function isOpenBoundaryKind(kind: BoundaryKind): boolean {
  return kind === 'radiative' || kind === 'flather' || kind === 'neumann';
}

function estimateBathymetryAndMask(scenario: ScenarioConfig): {
  hObcMean: number;
  hObcMin: number;
  hObcMax: number;
  alphaTopo: number;
  openWetFraction: number;
  dryCellCount: number;
} {
  const { nx, ny, dx, dy } = scenario.grid;
  const ds = 0.5 * (dx + dy);
  const custom = scenario.bathymetry.customDepth;
  const hDry = scenario.wettingDrying.enabled ? scenario.wettingDrying.hDry : 0.0;

  if (custom && custom.length === nx * ny) {
    let dryCount = 0;
    let obcSum = 0;
    let obcMin = Infinity;
    let obcMax = 0;
    let obcWet = 0;
    let obcTot = 0;
    let gradSum = 0;
    let gradCnt = 0;

    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        const dVal = custom[j * nx + i];
        const isWet = dVal > hDry;
        if (!isWet) dryCount++;
        const isOuter = i === 0 || i === nx - 1 || j === 0 || j === ny - 1;
        if (isOuter) {
          obcTot++;
          if (isWet) {
            obcWet++;
            obcSum += dVal;
            if (dVal < obcMin) obcMin = dVal;
            if (dVal > obcMax) obcMax = dVal;
          }
        }
        const nearEdge = i >= 1 && i < nx - 1 && j >= 1 && j < ny - 1 && (i <= 6 || i + 6 >= nx || j <= 6 || j + 6 >= ny);
        if (nearEdge && isWet) {
          const ddx = (custom[j * nx + (i + 1)] - custom[j * nx + (i - 1)]) / (2 * dx);
          const ddy = (custom[(j + 1) * nx + i] - custom[(j - 1) * nx + i]) / (2 * dy);
          gradSum += Math.hypot(ddx, ddy);
          gradCnt++;
        }
      }
    }
    const hMean = obcWet > 0 ? obcSum / obcWet : 20;
    const alphaTopo = gradCnt > 0 && hMean > 1e-6 ? ((gradSum / gradCnt) * (6 * ds)) / hMean : 0;
    return {
      hObcMean: hMean,
      hObcMin: Number.isFinite(obcMin) ? obcMin : hMean,
      hObcMax: obcMax > 0 ? obcMax : hMean,
      alphaTopo,
      openWetFraction: obcTot > 0 ? obcWet / obcTot : 1,
      dryCellCount: dryCount,
    };
  }

  // Analytic bathymetry presets
  const p = scenario.bathymetry.params ?? {};
  const preset = scenario.bathymetry.preset;
  const d0 = p.depth0 ?? p.h0 ?? scenario.stage2?.verticalGrid?.domainDepthM ?? 50;
  let hMean = Math.max(1, d0);
  let hMin = hMean;
  let hMax = hMean;
  let alphaTopo = 0;
  let openWetFraction = 1;
  let dryCellCount = 0;

  if (preset === 'sloping_beach') {
    const dMin = p.depthMin ?? p.minDepth ?? 0.5;
    const dMax = p.depthMax ?? d0;
    hMean = 0.5 * (Math.max(0.5, dMin) + Math.max(1, dMax));
    hMin = Math.max(0.1, dMin);
    hMax = Math.max(hMean, dMax);
    alphaTopo = (6 * (hMax - hMin)) / Math.max(1, Math.min(nx, ny) * hMean);
    if (dMin <= hDry) {
      openWetFraction = 0.78;
      dryCellCount = Math.round(0.12 * nx * ny);
    }
  } else if (preset === 'shelf_slope' || preset === 'canyon' || preset === 'step') {
    const dShallow = p.depthShallow ?? p.hShallow ?? d0 * 0.25;
    const dDeep = p.depthDeep ?? p.hDeep ?? d0;
    hMean = 0.5 * (dShallow + dDeep);
    hMin = Math.max(1, dShallow);
    hMax = Math.max(hMean, dDeep);
    alphaTopo = (6 * Math.abs(dDeep - dShallow)) / Math.max(1, Math.min(nx, ny) * hMean);
  } else if (preset === 'island') {
    dryCellCount = Math.round(0.06 * nx * ny);
    alphaTopo = 0.15;
  } else if (preset === 'seamount' || preset === 'bump') {
    const amp = p.amp ?? p.height ?? d0 * 0.35;
    hMin = Math.max(1, d0 - amp);
    hMax = d0;
    alphaTopo = 0.12;
  }

  return { hObcMean: hMean, hObcMin: hMin, hObcMax: hMax, alphaTopo, openWetFraction, dryCellCount };
}

/**
 * Compute full prognostic + (optional) live diagnostic WBB OBC report for any 2D, 2.5D, or 3D
 * non-planetary scenario.
 */
export function analyzeScenarioWbbPrognostic(
  scenario: ScenarioConfig,
  liveWbb: WbbObcTelemetry | null = null,
): WbbPrognosticReport {
  const mode = detectWbbModelMode(scenario);
  const sidesObj = scenario.boundaryConditions.sides;
  const allSideKeys: ObcSideKey[] = ['north', 'south', 'east', 'west'];
  const openSides = allSideKeys.filter((k) => isOpenBoundaryKind(sidesObj[k].kind));

  if (mode === 'planetary_unsupported') {
    return {
      supported: false,
      mode,
      regime: 'planetary_unsupported',
      openSides: [],
      hObcMean: scenario.planetary?.meanDepthM ?? 4000,
      hObcMin: scenario.planetary?.meanDepthM ?? 4000,
      hObcMax: scenario.planetary?.meanDepthM ?? 4000,
      alphaTopo: 0,
      openWetFraction: 1,
      dryCellCount: 0,
      wetDryActive: false,
      c0Ms: 0,
      c1Ms: null,
      cEffMs: 0,
      cflObc: 0,
      rossbyRadiusKm: null,
      lambdaF: 0,
      currentSpongeGamma: 0,
      currentSpongeWidth: 0,
      currentOpticalDepth: 0,
      recommendedObcKind: 'periodic',
      recommendedTangentialRad: false,
      recommendedSpongeEnabled: false,
      recommendedSpongeWidth: 0,
      recommendedSpongeGamma: 0,
      recommendedOpticalDepth: 0,
      virtualWallWarning: false,
      underDampedWarning: false,
      summary: 'Planetary cubed-sphere mode has no lateral open boundaries; WBB OBC tuner applies to 2D, 2.5D, and 3D regional modes.',
      findings: ['Global cubed-sphere domain is topologically closed (no lateral OBCs).'],
      liveWbb,
    };
  }

  const bathy = estimateBathymetryAndMask(scenario);
  const hObcMean = liveWbb?.hObcMean && liveWbb.hObcMean > 0 ? liveWbb.hObcMean : bathy.hObcMean;
  const hObcMin = liveWbb?.hObcMin && liveWbb.hObcMin > 0 ? liveWbb.hObcMin : bathy.hObcMin;
  const hObcMax = liveWbb?.hObcMax && liveWbb.hObcMax > 0 ? liveWbb.hObcMax : bathy.hObcMax;
  const alphaTopo = liveWbb?.alphaTopo ?? bathy.alphaTopo;
  const openWetFraction = liveWbb?.openWetFraction ?? bathy.openWetFraction;
  const dryCellCount = liveWbb?.dryCellCount ?? bathy.dryCellCount;

  const g = scenario.physics.gravity || 9.81;
  const dt = scenario.time.dt || 4.0;
  const ds = 0.5 * (scenario.grid.dx + scenario.grid.dy);
  const f0Abs = scenario.physics.coriolis.enabled ? Math.abs(scenario.physics.coriolis.f0) : 0;

  const c0Ms = Math.sqrt(g * Math.max(1, hObcMean));
  let c1Ms: number | null = null;
  let cEffMs = c0Ms;

  if (mode === '2.5d_two_layer' && scenario.twoLayer) {
    const gPrime = (g * Math.max(0.1, scenario.twoLayer.rho2 - scenario.twoLayer.rho1)) / Math.max(1000, scenario.twoLayer.rho2);
    const h1 = Math.max(1, Math.min(0.8 * hObcMean, scenario.twoLayer.upperLayerRestDepth));
    const h2 = Math.max(1, hObcMean - h1);
    c1Ms = Math.sqrt((gPrime * h1 * h2) / (h1 + h2));
    cEffMs = Math.max(c1Ms, Math.sqrt(c0Ms * c1Ms));
  } else if (mode === '3d_baroclinic') {
    c1Ms = Math.max(0.5, (0.01 * hObcMean) / Math.PI);
    cEffMs = Math.max(c1Ms, Math.sqrt(c0Ms * c1Ms));
  }

  const cflObc = Math.max(1e-6, (cEffMs * dt) / Math.max(1, ds));
  const lDom = Math.min(scenario.grid.nx * scenario.grid.dx, scenario.grid.ny * scenario.grid.dy);
  const lambdaF = (f0Abs * lDom) / Math.max(1e-6, cEffMs);
  const rossbyRadiusKm = f0Abs > 1e-12 ? cEffMs / f0Abs / 1000 : null;

  let curGamma = 0;
  let curWidth = 0;
  for (const sKey of openSides) {
    const sp = sidesObj[sKey].sponge;
    if (sp.enabled && sp.gamma > curGamma) {
      curGamma = sp.gamma;
      curWidth = Math.max(curWidth, sp.widthCells);
    }
  }
  const currentOpticalDepth = curGamma > 0 && curWidth > 0 ? (curGamma * curWidth) / cflObc : 0;

  const minN = Math.min(scenario.grid.nx, scenario.grid.ny);
  const hasBackgroundGeostrophicTilt =
    Boolean(scenario.backgroundInflow?.enabled) ||
    scenario.initialElevation.preset === 'geostrophic_from_u' ||
    scenario.physics.wind.enabled;
  let regime: WbbRegimeLabel;
  let recommendedObcKind: BoundaryKind;
  let recommendedTangentialRad: boolean;
  let recommendedSpongeWidth: number;

  if (openSides.length === 0) {
    regime = 'closed_basin';
    recommendedObcKind = 'closed_freeslip';
    recommendedTangentialRad = false;
    recommendedSpongeWidth = 0;
  } else if (hasBackgroundGeostrophicTilt) {
    // Forced / geostrophic-tilt / wind-driven shelf: keep Flather without zero-relaxation sponge
    // so the sponge never fights the mean sea-surface tilt or tidal inflow!
    regime = lambdaF >= 0.25 ? 'mesoscale_rotating' : 'gravity_wave';
    recommendedObcKind = 'flather';
    recommendedTangentialRad = lambdaF >= 0.25;
    recommendedSpongeWidth = 0;
  } else if (lambdaF >= 1.5 || mode !== '2d_barotropic') {
    regime = 'geostrophic_baroclinic';
    recommendedObcKind = 'flather';
    recommendedTangentialRad = true;
    recommendedSpongeWidth = Math.max(6, Math.min(10, Math.round(minN / 8)));
  } else if (lambdaF >= 0.25) {
    regime = 'mesoscale_rotating';
    recommendedObcKind = 'flather';
    recommendedTangentialRad = true;
    recommendedSpongeWidth = Math.max(6, Math.min(8, Math.round(minN / 8)));
  } else {
    regime = 'gravity_wave';
    recommendedObcKind = 'flather';
    recommendedTangentialRad = false;
    recommendedSpongeWidth = Math.max(4, Math.min(6, Math.round(minN / 10)));
  }

  // Impedance-matched raised-cosine sponge optimal gamma* (Track 5 U-curve + topographic softening)
  const tauStar = 0.45 / (1 + 0.5 * alphaTopo);
  const recommendedSpongeGamma =
    recommendedSpongeWidth > 0
      ? Number(Math.max(0.001, Math.min(0.05, (tauStar * cflObc) / recommendedSpongeWidth)).toFixed(4))
      : 0;
  const recommendedOpticalDepth =
    recommendedSpongeWidth > 0 ? (recommendedSpongeGamma * recommendedSpongeWidth) / cflObc : 0;

  const liveR26 = liveWbb?.collarR26Topo ?? liveWbb?.collarR26 ?? 0;
  const virtualWallWarning = currentOpticalDepth > 2.0 || liveR26 > 0.35;
  const underDampedWarning =
    openSides.length > 0 && (regime === 'mesoscale_rotating' || regime === 'geostrophic_baroclinic') && currentOpticalDepth < 0.15;

  const findings: string[] = [];
  if (openSides.length === 0) {
    findings.push('All 4 lateral boundaries are closed — no open-boundary reflection to tune.');
  } else {
    findings.push(
      `Regime: ${regime.replace('_', ' ')} (Λ_f = ${lambdaF.toFixed(2)}, c_eff = ${cEffMs.toFixed(2)} m/s, CFL_OBC = ${cflObc.toFixed(3)}).`,
    );
    if (alphaTopo > 0.05) {
      findings.push(
        `Non-flat shelf detected (α_topo = ${alphaTopo.toFixed(2)}): optimal γ* softened by ${(1 / (1 + 0.5 * alphaTopo)).toFixed(2)}× to prevent topographic-sponge impedance wall.`,
      );
    }
    if (dryCellCount > 0 || openWetFraction < 0.99 || scenario.wettingDrying.enabled) {
      findings.push(
        `Dry/land cells active (${dryCellCount} cells, open wet frac ${(openWetFraction * 100).toFixed(0)}%): coastal curvature B_coast is separated from open-edge B_OBC.`,
      );
    }
    if (virtualWallWarning) {
      findings.push(
        `Virtual-wall reflection alert! Current optical depth τ_sponge = ${currentOpticalDepth.toFixed(2)} (> 2.0) or R_{2,6}^{topo} = ${liveR26.toFixed(2)} — reduce γ toward γ* = ${recommendedSpongeGamma.toFixed(4)}.`,
      );
    } else if (underDampedWarning) {
      findings.push(
        `Under-damped rotating/baroclinic OBC (τ_sponge = ${currentOpticalDepth.toFixed(2)} < 0.15): enable Flather + tangential radiation + sponge (W = ${recommendedSpongeWidth}, γ* = ${recommendedSpongeGamma.toFixed(4)}).`,
      );
    } else {
      findings.push(
        `Sponge optical depth τ_sponge = ${currentOpticalDepth.toFixed(2)} lies near the impedance-matched WBB optimum (τ* ≈ ${tauStar.toFixed(2)}).`,
      );
    }
  }

  const summary =
    openSides.length === 0
      ? 'Closed basin — WBB coastal budget active.'
      : `Recommended: ${recommendedObcKind.toUpperCase()}${recommendedTangentialRad ? ' + TanRad' : ''} + Sponge(W=${recommendedSpongeWidth}, γ*=${recommendedSpongeGamma.toFixed(4)})`;

  return {
    supported: true,
    mode,
    regime,
    openSides,
    hObcMean,
    hObcMin,
    hObcMax,
    alphaTopo,
    openWetFraction,
    dryCellCount,
    wetDryActive: scenario.wettingDrying.enabled,
    c0Ms,
    c1Ms,
    cEffMs,
    cflObc,
    rossbyRadiusKm,
    lambdaF,
    currentSpongeGamma: curGamma,
    currentSpongeWidth: curWidth,
    currentOpticalDepth,
    recommendedObcKind,
    recommendedTangentialRad,
    recommendedSpongeEnabled: recommendedSpongeWidth > 0,
    recommendedSpongeWidth,
    recommendedSpongeGamma,
    recommendedOpticalDepth,
    virtualWallWarning,
    underDampedWarning,
    summary,
    findings,
    liveWbb,
  };
}

/**
 * Build a clean `boundaryConditions` patch applying the WBB-recommended OBC kind,
 * tangential radiation, sponge width W, and optimal impedance-matched gamma*.
 */
export function buildWbbObcPatch(
  scenario: ScenarioConfig,
  report: WbbPrognosticReport,
  targetSides?: ObcSideKey[],
): ScenarioConfig['boundaryConditions'] {
  const sidesToTune =
    targetSides && targetSides.length > 0
      ? targetSides
      : report.openSides.length > 0
        ? report.openSides
        : (['north', 'south', 'east', 'west'] as ObcSideKey[]);

  const nextSides = { ...scenario.boundaryConditions.sides };
  for (const sKey of sidesToTune) {
    const prev = nextSides[sKey];
    const sideHasExternalTide =
      Boolean(prev.externalEta?.enabled) ||
      Boolean(scenario.tidalForcing?.edges?.includes(sKey));
    const enableSpongeHere = report.recommendedSpongeEnabled && !sideHasExternalTide;
    nextSides[sKey] = {
      ...prev,
      kind: report.recommendedObcKind === 'closed_freeslip' ? prev.kind : report.recommendedObcKind,
      tangentialRadiation: report.recommendedTangentialRad,
      sponge: {
        ...prev.sponge,
        enabled: enableSpongeHere,
        widthCells: enableSpongeHere ? report.recommendedSpongeWidth : 0,
        gamma: enableSpongeHere ? report.recommendedSpongeGamma : 0,
      },
    };
  }
  return {
    ...scenario.boundaryConditions,
    sides: nextSides,
  };
}
