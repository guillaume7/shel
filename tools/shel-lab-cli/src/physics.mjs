/**
 * Physics scaling & numerical stability calculator for SHEL ScenarioConfig v1.
 * Mirrors `src/web-lab/src/features/builder/physics.ts` and adds cell Péclet & Froude diagnostics.
 */

export const OMEGA_EARTH = 7.292115e-5;
export const EARTH_RADIUS_M = 6.371e6;

export function coriolisFromLatitude(latitudeDeg) {
  const clamped = Math.max(-90, Math.min(90, latitudeDeg));
  const rad = (clamped * Math.PI) / 180;
  const f0 = 2 * OMEGA_EARTH * Math.sin(rad);
  const beta = (2 * OMEGA_EARTH * Math.cos(rad)) / EARTH_RADIUS_M;
  return { f0, beta };
}

export function latitudeFromF0(f0) {
  const ratio = Math.max(-1, Math.min(1, f0 / (2 * OMEGA_EARTH)));
  return (Math.asin(ratio) * 180) / Math.PI;
}

export function roundSafeDt(rawDt) {
  if (!Number.isFinite(rawDt) || rawDt <= 0) return 0.1;
  if (rawDt >= 100) return Math.max(1, Math.floor(rawDt / 5) * 5);
  if (rawDt >= 10) return Math.max(1, Math.floor(rawDt));
  if (rawDt >= 1) return Math.max(0.1, Math.floor(rawDt * 10) / 10);
  return Math.max(0.01, Math.floor(rawDt * 100) / 100);
}

/**
 * Estimate characteristic advective velocity scale U_char (m/s) for cell Péclet / Froude numbers.
 */
export function estimateCharacteristicVelocity(scenario, hMax, cMax) {
  const velParams = scenario.initialVelocity?.params ?? {};
  const u0 = Number(velParams.u0 ?? 0);
  const v0 = Number(velParams.v0 ?? 0);
  const jetSpeed = Math.hypot(u0, v0);
  if (jetSpeed > 1e-6) return jetSpeed;

  const elevAmp = Math.abs(Number(scenario.initialElevation?.params?.amp ?? 0));
  const waveSpeed = hMax > 0 ? (elevAmp / hMax) * cMax : 0;

  let windScale = 0;
  if (scenario.physics?.wind?.enabled) {
    const wMag = Math.hypot(
      Number(scenario.physics.wind.uWind ?? 0),
      Number(scenario.physics.wind.vWind ?? 0),
    );
    // Order-of-magnitude barotropic wind-driven current ~ 2% of 10 m wind
    windScale = 0.02 * wMag;
  }

  let tideScale = 0;
  const sides = scenario.boundaryConditions?.sides ?? {};
  for (const side of Object.values(sides)) {
    if (side?.externalEta?.enabled && hMax > 0) {
      tideScale = Math.max(tideScale, (Math.abs(side.externalEta.amplitude) / hMax) * cMax);
    }
  }

  return Math.max(waveSpeed, windScale, tideScale, 0);
}

/**
 * Compute gravity-wave CFL, viscous diffusion number, Rossby deformation radius R_d,
 * cell Péclet number Pe_num, Froude number, and recommended safe timestep.
 */
export function computeStabilityMetrics(scenario, depthField, etaField) {
  const { dx, dy } = scenario.grid;
  const { dt, integrator } = scenario.time;
  const { gravity, coriolis, viscosity } = scenario.physics;
  const hDry = scenario.wettingDrying?.enabled ? scenario.wettingDrying.hDry : 0;

  let hMax = 0;
  let hMinWet = Infinity;

  if (depthField && depthField.length > 0) {
    for (let k = 0; k < depthField.length; k++) {
      const d = depthField[k];
      const e = etaField && etaField.length === depthField.length ? etaField[k] : 0;
      const h = d + e;
      const wet = scenario.wettingDrying?.enabled ? h > hDry : d > 0;
      if (wet) {
        if (h > hMax) hMax = h;
        if (h < hMinWet) hMinWet = h;
      }
    }
  } else if (Array.isArray(scenario.bathymetry?.customDepth) && scenario.bathymetry.customDepth.length > 0) {
    const customD = scenario.bathymetry.customDepth;
    const customE = Array.isArray(scenario.initialElevation?.customEta)
      ? scenario.initialElevation.customEta
      : null;
    for (let k = 0; k < customD.length; k++) {
      const d = customD[k];
      const e = customE && customE.length === customD.length ? customE[k] : 0;
      const h = d + e;
      const wet = scenario.wettingDrying?.enabled ? h > hDry : d > 0;
      if (wet) {
        if (h > hMax) hMax = h;
        if (h < hMinWet) hMinWet = h;
      }
    }
  } else {
    const fallbackDepth = Math.max(
      scenario.bathymetry?.params?.depth0 ?? 0,
      scenario.bathymetry?.params?.depthDeep ?? 0,
      10,
    );
    hMax = fallbackDepth + Math.max(0, scenario.initialElevation?.params?.amp ?? 0);
    hMinWet = fallbackDepth;
  }

  if (!Number.isFinite(hMinWet)) hMinWet = 0;
  const minGrid = Math.max(1e-6, Math.min(dx, dy));
  const cMax = Math.sqrt(Math.max(0, gravity * Math.max(0, hMax)));
  const cfl = cMax > 0 ? (cMax * dt) / minGrid : 0;
  const invD = Math.sqrt(1 / (dx * dx) + 1 / (dy * dy));
  const cfl2d = cMax * dt * invD;

  const viscNumber = viscosity?.enabled
    ? viscosity.scheme === 'biharmonic'
      ? (viscosity.nu * dt) / Math.pow(minGrid, 4)
      : (viscosity.nu * dt) / (minGrid * minGrid)
    : 0;

  const tracerDiffNumber = scenario.tracer?.enabled
    ? (scenario.tracer.diffusivityK * dt) / (minGrid * minGrid)
    : 0;

  const absF = coriolis?.enabled ? Math.abs(coriolis.f0) : 0;
  const rossbyRadiusM = absF > 1e-12 && cMax > 0 ? cMax / absF : null;
  const cellsPerRossby = rossbyRadiusM !== null ? rossbyRadiusM / minGrid : null;
  const inertialPeriodHours = absF > 1e-12 ? (2 * Math.PI) / absF / 3600 : null;

  const uChar = estimateCharacteristicVelocity(scenario, hMax, cMax);
  const froudeNum = cMax > 0 ? uChar / cMax : 0;
  const peNum =
    viscosity?.enabled && viscosity.nu > 0 && viscosity.scheme !== 'biharmonic'
      ? (uChar * minGrid) / viscosity.nu
      : null;

  const isAdi = integrator === 'semi_implicit_adi';
  const targetCfl1D = isAdi ? 6.0 : integrator === 'rk2_heun' ? 0.5 : 0.4;
  let safeDtRaw = cMax > 0 ? (targetCfl1D * minGrid) / cMax : dt;
  if (viscosity?.enabled && viscosity.nu > 0) {
    const dtVisc =
      viscosity.scheme === 'biharmonic'
        ? (0.04 * Math.pow(minGrid, 4)) / viscosity.nu
        : (0.08 * minGrid * minGrid) / viscosity.nu;
    safeDtRaw = Math.min(safeDtRaw, dtVisc);
  }
  const suggestedSafeDt = roundSafeDt(safeDtRaw);

  const warnings = [];
  if (hMax <= 0) {
    warnings.push('No wet water cells found (H_max <= 0). Lower seabed or raise water surface.');
  }
  if (isAdi) {
    if (cfl > 20.0) {
      warnings.push(
        `ADI gravity-wave CFL (${cfl.toFixed(2)}) exceeds 20. Suggested safe dt = ${suggestedSafeDt} s.`,
      );
    } else if (cfl > 12.0) {
      warnings.push(`ADI gravity-wave CFL (${cfl.toFixed(2)}) exceeds 12; check barotropic phase accuracy.`);
    }
  } else if (cfl2d > 0.95 || cfl > 0.7) {
    warnings.push(
      `Gravity-wave CFL (${cfl.toFixed(3)}, 2D ${cfl2d.toFixed(3)}) exceeds stable Leapfrog limit. Suggested safe dt = ${suggestedSafeDt} s.`,
    );
  } else if (cfl > 0.5 || cfl2d > 0.7) {
    warnings.push(`Gravity-wave CFL (${cfl.toFixed(3)}) is near the 2D stability margin.`);
  }
  if (viscosity?.enabled && viscNumber > 0.25) {
    warnings.push(
      `Explicit viscous diffusion number (${viscNumber.toExponential(2)}) exceeds stability limit (0.25). Reduce nu or dt.`,
    );
  } else if (viscosity?.enabled && viscNumber > 0.125) {
    warnings.push(`Viscous diffusion number (${viscNumber.toExponential(2)}) is elevated for Leapfrog.`);
  }
  if (cellsPerRossby !== null && cellsPerRossby < 2) {
    warnings.push(
      `Rossby radius R_d (${(rossbyRadiusM / 1000).toFixed(1)} km) is under-resolved (< 2 grid cells).`,
    );
  }
  if (peNum !== null && peNum > 2 && scenario.physics?.advection?.scheme === 'centered_flux_matlab') {
    warnings.push(
      `Cell Péclet number Pe_num (${peNum.toFixed(2)}) > 2 for centered advection; grid-scale oscillations may appear if viscosity nu is too small.`,
    );
  }

  let status = 'safe';
  if (
    hMax <= 0 ||
    (!isAdi && (cfl > 0.7 || cfl2d > 0.95)) ||
    (isAdi && cfl > 20.0) ||
    (viscosity?.enabled && viscNumber > 0.25)
  ) {
    status = 'danger';
  } else if (
    (!isAdi && (cfl > 0.5 || cfl2d > 0.7)) ||
    (isAdi && cfl > 12.0) ||
    (viscosity?.enabled && viscNumber > 0.125)
  ) {
    status = 'caution';
  }

  return {
    hMax,
    hMinWet,
    cMax,
    c_max: cMax,
    cfl,
    cfl2d,
    viscNumber,
    tracerDiffNumber,
    rossbyRadiusM,
    R_d: rossbyRadiusM,
    cellsPerRossby,
    inertialPeriodHours,
    uChar,
    froudeNum,
    peNum,
    Pe_num: peNum,
    suggestedSafeDt,
    status,
    unstable: hMax <= 0 || status === 'danger' || (!isAdi && (cfl >= 1.0 || cfl2d >= 1.0)),
    warnings,
  };
}
