import { describe, expect, it } from 'vitest';
import { BOUNDARY_BIT, createDefaultScenario, createDefaultSide } from '../../../contracts';
import {
  EARTH_RADIUS_M,
  OMEGA_EARTH,
  SCENARIO_PRESETS,
  applyBathymetryBrush,
  applyElevationBrush,
  buildCombinedStencilLink,
  buildStencilLinkForSide,
  computeDryWetStats,
  computeStabilityMetrics,
  computeWindDragCd,
  coriolisFromLatitude,
  decodeScenarioFromUrlToken,
  encodeScenarioToUrlToken,
  evaluateBathymetry,
  evaluateInitialElevation,
  evaluateInitialTracer,
  evaluateInitialVelocity,
  getPresetById,
  latitudeFromF0,
  parseScenarioJson,
  serializeScenarioJson,
  windFromSpeedAngle,
  windToSpeedAngle,
} from '../index';

describe('Stream 2 — Model Builder Construction Kit', () => {
  describe('CFL calculation & safe-dt recommendation', () => {
    it('computes exact gravity-wave phase speed, CFL, diffusion number, and Rossby radius', () => {
      const sc = createDefaultScenario();
      sc.grid = { nx: 20, ny: 20, dx: 1000, dy: 1000, xOrigin: 0, yOrigin: 0 };
      sc.time.dt = 10;
      sc.physics.gravity = 9.81;
      sc.physics.coriolis = { enabled: true, mode: 'f_plane', f0: 1e-4, beta: 0, latitudeDeg: 43.3 };
      sc.physics.viscosity = { enabled: true, nu: 50, scheme: 'laplacian_matlab' };
      sc.bathymetry = { preset: 'flat', params: { depth0: 100 } };
      sc.initialElevation = { preset: 'flat', params: { eta0: 0 } };

      const depth = evaluateBathymetry(sc);
      const eta = evaluateInitialElevation(sc, depth);
      const metrics = computeStabilityMetrics(sc, depth, eta);

      const expectedCMax = Math.sqrt(9.81 * 100);
      expect(metrics.hMax).toBeCloseTo(100, 6);
      expect(metrics.cMax).toBeCloseTo(expectedCMax, 6);
      expect(metrics.cfl).toBeCloseTo((expectedCMax * 10) / 1000, 6);
      expect(metrics.cfl2d).toBeCloseTo(expectedCMax * 10 * Math.SQRT2 / 1000, 6);
      expect(metrics.viscNumber).toBeCloseTo((50 * 10) / (1000 * 1000), 10);
      expect(metrics.rossbyRadiusM).toBeCloseTo(expectedCMax / 1e-4, 3);
      expect(metrics.status).toBe('safe');
    });

    it('flags unstable CFL and recommends a safe dt that restores stability', () => {
      const sc = createDefaultScenario();
      sc.grid = { nx: 32, ny: 32, dx: 500, dy: 500, xOrigin: 0, yOrigin: 0 };
      sc.bathymetry = { preset: 'flat', params: { depth0: 100 } };
      sc.initialElevation = { preset: 'flat', params: { eta0: 0 } };
      sc.time.dt = 20; // c_max ~ 31.3 m/s -> CFL ~ 1.25 (danger)

      const depth = evaluateBathymetry(sc);
      const eta = evaluateInitialElevation(sc, depth);
      const unstable = computeStabilityMetrics(sc, depth, eta);

      expect(unstable.status).toBe('danger');
      expect(unstable.cfl).toBeGreaterThan(0.7);
      expect(unstable.suggestedSafeDt).toBeLessThan(sc.time.dt);
      expect(unstable.warnings.length).toBeGreaterThan(0);

      // Applying suggestedSafeDt restores green 'safe' status
      const fixed = { ...sc, time: { ...sc.time, dt: unstable.suggestedSafeDt } };
      const recovered = computeStabilityMetrics(fixed, depth, eta);
      expect(recovered.status).toBe('safe');
      expect(recovered.cfl).toBeLessThanOrEqual(0.5);
    });

    it('accounts for high explicit viscosity when recommending safe dt', () => {
      const sc = createDefaultScenario();
      sc.grid = { nx: 20, ny: 20, dx: 100, dy: 100, xOrigin: 0, yOrigin: 0 };
      sc.bathymetry = { preset: 'flat', params: { depth0: 5 } };
      sc.initialElevation = { preset: 'flat', params: { eta0: 0 } };
      sc.physics.viscosity = { enabled: true, nu: 500, scheme: 'laplacian_matlab' };
      sc.time.dt = 6; // viscNumber = 500 * 6 / 10000 = 0.30 > 0.25

      const depth = evaluateBathymetry(sc);
      const eta = evaluateInitialElevation(sc, depth);
      const metrics = computeStabilityMetrics(sc, depth, eta);
      expect(metrics.status).toBe('danger');
      expect(metrics.viscNumber).toBeCloseTo(0.3, 6);

      const recovered = computeStabilityMetrics(
        { ...sc, time: { ...sc.time, dt: metrics.suggestedSafeDt } },
        depth,
        eta
      );
      expect(recovered.status).toBe('safe');
      expect(recovered.viscNumber).toBeLessThanOrEqual(0.125);
    });
  });

  describe('Coriolis latitude to (f0, beta) conversion', () => {
    it('matches exact analytical formulas at Equator, 45°N, and Poles', () => {
      const eq = coriolisFromLatitude(0);
      expect(eq.f0).toBeCloseTo(0, 12);
      expect(eq.beta).toBeCloseTo((2 * OMEGA_EARTH) / EARTH_RADIUS_M, 15);

      const mid = coriolisFromLatitude(45);
      expect(mid.f0).toBeCloseTo(2 * OMEGA_EARTH * Math.SQRT1_2, 12);
      expect(mid.beta).toBeCloseTo((2 * OMEGA_EARTH * Math.SQRT1_2) / EARTH_RADIUS_M, 15);

      const northPole = coriolisFromLatitude(90);
      expect(northPole.f0).toBeCloseTo(2 * OMEGA_EARTH, 12);
      expect(Math.abs(northPole.beta)).toBeLessThan(1e-20);

      const southPole = coriolisFromLatitude(-90);
      expect(southPole.f0).toBeCloseTo(-2 * OMEGA_EARTH, 12);
      expect(Math.abs(southPole.beta)).toBeLessThan(1e-20);
    });

    it('round-trips latitudeFromF0(coriolisFromLatitude(lat).f0)', () => {
      for (const lat of [-75, -30, 0, 23.5, 43.8, 60, 89]) {
        const { f0 } = coriolisFromLatitude(lat);
        expect(latitudeFromF0(f0)).toBeCloseTo(lat, 6);
      }
    });
  });

  describe('7 Curated Scientific Presets (ScenarioConfig v1)', () => {
    it('provides all 7 required presets with unique IDs, teaches notes, and valid stable ScenarioConfig v1', () => {
      expect(SCENARIO_PRESETS).toHaveLength(7);
      const ids = new Set(SCENARIO_PRESETS.map((p) => p.id));
      expect(ids.size).toBe(7);
      expect(ids.has('island-wake-vortex')).toBe(false);

      for (const preset of SCENARIO_PRESETS) {
        expect(preset.teaches.trim().length).toBeGreaterThan(20);
        const sc = preset.create();
        expect(sc.teaches?.trim().length).toBeGreaterThan(20);
        expect(sc.schemaVersion).toBe('shel-scenario/v1');
        expect(sc.grid.nx).toBeGreaterThanOrEqual(8);
        expect(sc.grid.ny).toBeGreaterThanOrEqual(8);
        expect(sc.grid.dx).toBeGreaterThan(0);
        expect(sc.grid.dy).toBeGreaterThan(0);
        expect(sc.time.dt).toBeGreaterThan(0);

        const nt = sc.grid.nx * sc.grid.ny;
        const depth = evaluateBathymetry(sc);
        const eta = evaluateInitialElevation(sc, depth);
        const vel = evaluateInitialVelocity(sc, eta, depth);
        const tracer = evaluateInitialTracer(sc, depth);

        expect(depth).toHaveLength(nt);
        expect(eta).toHaveLength(nt);
        expect(vel.u).toHaveLength(nt);
        expect(vel.v).toHaveLength(nt);
        expect(tracer).toHaveLength(nt);

        for (let k = 0; k < nt; k++) {
          expect(Number.isFinite(depth[k])).toBe(true);
          expect(Number.isFinite(eta[k])).toBe(true);
        }

        const metrics = computeStabilityMetrics(sc, depth, eta);
        expect(metrics.status, `Preset ${preset.id} should start stable`).toBe('safe');

        // JSON schema validation check
        const parsed = parseScenarioJson(serializeScenarioJson(sc));
        expect(parsed.ok).toBe(true);
      }
    });

    it('configures Coastal Sloping Beach and Tidal Estuary presets with wetting-drying & tidal Flather', () => {
      const beach = getPresetById('coastal-sloping-beach')!.create();
      expect(beach.wettingDrying.enabled).toBe(true);
      const bDepth = evaluateBathymetry(beach);
      const bEta = evaluateInitialElevation(beach, bDepth);
      const bStats = computeDryWetStats(beach, bDepth, bEta);
      expect(bStats.wetCells).toBeGreaterThan(0);
      expect(bStats.dryCells).toBeGreaterThan(0);

      const tide = getPresetById('tidal-estuary-flooding')!.create();
      expect(tide.wettingDrying.enabled).toBe(true);
      expect(tide.boundaryConditions.sides.west.kind).toBe('flather');
      expect(tide.boundaryConditions.sides.west.externalEta.enabled).toBe(true);
      expect(tide.boundaryConditions.sides.west.externalEta.amplitude).toBeGreaterThan(0);
    });
  });

  describe('Bathymetry & Surface brush sculpting with row-major (ny, nx) indexing', () => {
    it('updates customDepth at exact idx = j * nx + i on non-square grids', () => {
      const nx = 12;
      const ny = 8;
      const baseDepth = new Array<number>(nx * ny).fill(50);

      // Sculpt at (i = 3, j = 6) with tight radius so target index is 6 * 12 + 3 = 75
      const targetIdx = 6 * nx + 3;
      const transposedIdx = 3 * nx + 6; // 42 — must NOT be modified!

      const raised = applyBathymetryBrush(baseDepth, nx, ny, 3, 6, {
        tool: 'raise',
        radiusCells: 1.0,
        strength: 15,
        wettingDryingEnabled: false,
      });
      expect(raised).toHaveLength(nx * ny);
      expect(raised[targetIdx]).toBeCloseTo(35, 6);
      expect(raised[transposedIdx]).toBe(50);

      const lowered = applyBathymetryBrush(baseDepth, nx, ny, 3, 6, {
        tool: 'lower',
        radiusCells: 1.0,
        strength: 20,
        wettingDryingEnabled: false,
      });
      expect(lowered[targetIdx]).toBeCloseTo(70, 6);
      expect(lowered[transposedIdx]).toBe(50);

      const staticLand = applyBathymetryBrush(baseDepth, nx, ny, 3, 6, {
        tool: 'land',
        radiusCells: 0.8,
        strength: 5,
        wettingDryingEnabled: false,
      });
      expect(staticLand[targetIdx]).toBe(-99);

      const wetDryLand = applyBathymetryBrush(baseDepth, nx, ny, 3, 6, {
        tool: 'land',
        radiusCells: 0.8,
        strength: 4,
        wettingDryingEnabled: true,
      });
      expect(wetDryLand[targetIdx]).toBe(-4);

      // Smooth reduces a sharp bathymetric spike toward neighbors
      const spiked = [...baseDepth];
      spiked[targetIdx] = 10;
      const smoothed = applyBathymetryBrush(spiked, nx, ny, 3, 6, {
        tool: 'smooth',
        radiusCells: 1.0,
        strength: 10,
        wettingDryingEnabled: false,
      });
      expect(smoothed[targetIdx]).toBeGreaterThan(10);
      expect(smoothed[targetIdx]).toBeLessThan(50);
    });

    it('updates customEta at exact idx = j * nx + i for wave drop / trough / flatten brushes', () => {
      const nx = 10;
      const ny = 6;
      const zeroEta = new Array<number>(nx * ny).fill(0);
      const targetIdx = 4 * nx + 2;

      const bumped = applyElevationBrush(zeroEta, nx, ny, 2, 4, {
        tool: 'water_bump',
        radiusCells: 0.9,
        strength: 0.75,
      });
      expect(bumped[targetIdx]).toBeCloseTo(0.75, 6);

      const troughed = applyElevationBrush(bumped, nx, ny, 2, 4, {
        tool: 'water_trough',
        radiusCells: 0.9,
        strength: 1.0,
      });
      expect(troughed[targetIdx]).toBeCloseTo(-0.25, 6);

      const flattened = applyElevationBrush(troughed, nx, ny, 2, 4, {
        tool: 'water_flatten',
        radiusCells: 0.9,
        strength: 1.0,
      });
      expect(flattened[targetIdx]).toBeCloseTo(0, 6);
    });
  });

  describe('Scenario JSON & URL serialization round-trip', () => {
    it('round-trips a sculpted ScenarioConfig v1 through JSON without data loss', () => {
      const original = getPresetById('tidal-estuary-flooding')!.create();
      original.grid.nx = 8;
      original.grid.ny = 6;
      original.bathymetry = {
        preset: 'custom',
        params: { depth0: 12 },
        customDepth: Array.from({ length: 48 }, (_, k) => 12 - k * 0.25),
      };

      const json = serializeScenarioJson(original);
      const parsed = parseScenarioJson(json);
      expect(parsed.ok).toBe(true);
      if (parsed.ok) {
        expect(parsed.scenario).toEqual(original);
      }
    });

    it('rejects malformed JSON and invalid schemaVersion', () => {
      expect(parseScenarioJson('{bad json').ok).toBe(false);
      expect(parseScenarioJson(JSON.stringify({ schemaVersion: 'v0' })).ok).toBe(false);
    });

    it('round-trips through URL hash tokens (#scenario=...)', () => {
      const original = getPresetById('c-su-wind-shelf')!.create();
      const { token, strippedCustomArrays } = encodeScenarioToUrlToken(original);
      expect(strippedCustomArrays).toBe(false);
      expect(token.length).toBeGreaterThan(20);

      const decoded = decodeScenarioFromUrlToken(`https://shel.lab/#scenario=${token}`);
      expect(decoded.ok).toBe(true);
      if (decoded.ok) {
        expect(decoded.scenario).toEqual(original);
      }
    });
  });

  describe('OBC Stencil links & Wind-rose vector helpers', () => {
    it('maps compass sides to exact BOUNDARY_BIT masks and Stencil Lab links', () => {
      const westFlather = buildStencilLinkForSide('west', createDefaultSide('flather'));
      expect(westFlather.boundaryMask).toBe(BOUNDARY_BIT.WEST);
      expect(westFlather.topology).toBe('open');
      expect(westFlather.openBcScheme).toBe('flather');
      expect(westFlather.property).toBe('momentum_u');

      const northClosed = buildStencilLinkForSide('north', createDefaultSide('closed_noslip'));
      expect(northClosed.boundaryMask).toBe(BOUNDARY_BIT.NORTH);
      expect(northClosed.topology).toBe('closed');
      expect(northClosed.wallSlip).toBe('noslip');
      expect(northClosed.property).toBe('momentum_v');

      const dam = getPresetById('dam-break-channel')!.create();
      const combinedDam = buildCombinedStencilLink(dam);
      expect(combinedDam.topology).toBe('closed');
      expect(combinedDam.boundaryMask).toBe(15);
      expect(combinedDam.wallSlip).toBe('freeslip');
    });

    it('converts wind polar/cartesian coordinates and computes SHEL piecewise drag Cd', () => {
      const { uWind, vWind } = windFromSpeedAngle(10, 90); // Due East
      expect(uWind).toBeCloseTo(10, 3);
      expect(vWind).toBeCloseTo(0, 3);
      const back = windToSpeedAngle(uWind, vWind);
      expect(back.speed).toBeCloseTo(10, 3);
      expect(back.compassDeg).toBeCloseTo(90, 3);

      expect(computeWindDragCd(5, 'matlab_piecewise')).toBeCloseTo(1.2e-3, 8);
      expect(computeWindDragCd(20, 'matlab_piecewise')).toBeCloseTo((0.49 + 0.065 * 20) * 1e-3, 8);
      expect(computeWindDragCd(30, 'matlab_piecewise')).toBeCloseTo(2.115e-3, 8);
      expect(computeWindDragCd(30, 'constant_cd')).toBeCloseTo(1.3e-3, 8);
    });
  });
});
