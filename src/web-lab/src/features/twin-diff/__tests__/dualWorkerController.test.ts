import { describe, expect, it } from 'vitest';
import {
  createDefaultScenario,
  type FieldKey,
  type FrameEvent,
  type MooringProbeSpec,
  type ScalarTelemetry,
  type ScenarioConfig,
  type SimWorkerClient,
  type WorkerEvent,
} from '../../../contracts';
import { createLabExtensionRegistry } from '../../../app/labExtensionRegistry';
import {
  BUILT_IN_DUEL_PRESETS,
  cloneScenarioConfig,
  createCustomDuelFromScenario,
  summarizeScenarioDiff,
} from '../duelPresets';
import {
  computeFieldDiff,
  createDualWorkerController,
} from '../dualWorkerController';
import { registerTwinDiff, TWIN_DIFF_TAB_ID } from '../registerTwinDiff';

/**
 * Deterministic physics-sensitive in-memory SimWorkerClient for unit testing.
 * Responds to Coriolis `f0`, viscosity `nu`, and optional artificial latency so we can
 * verify both exact zero-diff identity and asynchronous lock-step pairing (`stepA === stepB`).
 */
class DeterministicTestWorkerClient implements SimWorkerClient {
  readonly backendName = 'mock' as const;

  private scenario: ScenarioConfig | null = null;
  private listeners = new Set<(event: WorkerEvent) => void>();
  private activeFields: FieldKey[] = ['eta', 'wet_mask'];
  private stepCount = 0;
  private delayMs: number;
  disposed = false;

  constructor(delayMs = 0) {
    this.delayMs = delayMs;
  }

  get listenerCount(): number {
    return this.listeners.size;
  }

  init(scenario: ScenarioConfig): void {
    this.scenario = scenario;
    this.stepCount = 0;
    const { nx, ny, dx, dy } = scenario.grid;
    const nt = nx * ny;
    const bathymetry = new Float32Array(nt).fill(100);
    const staticMask = new Uint8Array(nt).fill(1);

    const deliver = () => {
      if (this.disposed) return;
      this.emit({
        type: 'READY',
        nx,
        ny,
        dx,
        dy,
        bathymetry,
        staticMask,
      });
      this.emit(this.buildFrame());
    };

    if (this.delayMs > 0) {
      setTimeout(deliver, this.delayMs);
    } else {
      deliver();
    }
  }

  play(): void {
    // Lock-step controller drives stepping via `step()`, never independent `play()`.
  }

  pause(): void {
    // No-op
  }

  step(count: number, activeFields: FieldKey[]): void {
    this.activeFields = activeFields;
    this.stepCount += Math.max(1, count);
    const deliver = () => {
      if (this.disposed) return;
      this.emit(this.buildFrame());
    };
    if (this.delayMs > 0) {
      setTimeout(deliver, this.delayMs);
    } else {
      deliver();
    }
  }

  setActiveFields(activeFields: FieldKey[]): void {
    this.activeFields = activeFields;
  }

  setProbes(_probes: MooringProbeSpec[]): void {
    // No-op
  }

  exportSnapshot(): void {
    // No-op
  }

  subscribe(listener: (event: WorkerEvent) => void): () => void {
    this.listeners.add(listener);
    return () => {
      this.listeners.delete(listener);
    };
  }

  dispose(): void {
    this.disposed = true;
    this.listeners.clear();
  }

  private emit(ev: WorkerEvent): void {
    for (const fn of this.listeners) {
      fn(ev);
    }
  }

  private buildFrame(): FrameEvent {
    const sc = this.scenario!;
    const { nx, ny, dx, dy } = sc.grid;
    const nt = nx * ny;
    const t = this.stepCount * sc.time.dt;
    const f0 = sc.physics.coriolis.enabled ? sc.physics.coriolis.f0 : 0;
    const nu = sc.physics.viscosity.enabled ? sc.physics.viscosity.nu : 0;

    const eta = new Float32Array(nt);
    const wetMask = new Float32Array(nt).fill(1);
    const cx = (nx - 1) * 0.5;
    const cy = (ny - 1) * 0.5;

    let pe = 0;
    let ke = 0;
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        const idx = j * nx + i;
        const r2 = (i - cx) ** 2 + (j - cy) ** 2;
        const gaussian = Math.exp(-r2 / 18);
        // Rotating case retains a geostrophic mound proportional to f0 * t; non-rotating decays faster.
        const rotFactor = f0 > 0 ? 1 + 0.02 * this.stepCount : 1;
        const viscDecay = Math.exp(-nu * 1e-6 * t);
        const val = 0.5 * gaussian * viscDecay * rotFactor;
        eta[idx] = val;
        pe += 0.5 * 1033 * 9.81 * dx * dy * val * val;
        ke += 0.1 * pe;
      }
    }

    const telemetry: ScalarTelemetry = {
      step: this.stepCount,
      time: t,
      volume: 0,
      totalVolume: nt * 100 * dx * dy,
      kineticEnergy: ke,
      potentialEnergy: pe,
      totalEnergy: ke + pe,
      enstrophy: f0 > 0 ? 1e-4 * (1 + 0.01 * this.stepCount) : 1e-5,
      sqStrain: 0,
      okuboWeiss: 0,
      momentumU: 0,
      momentumV: 0,
      maxEta: 0.5,
      minEta: 0,
      maxSpeed: 0.1,
      cfl: 0.2,
      wetCellFraction: 1,
      tracerMass: 0,
    };

    const fields: Partial<Record<FieldKey, Float32Array>> = {
      eta,
      wet_mask: wetMask,
    };
    for (const key of this.activeFields) {
      if (!fields[key]) {
        fields[key] = new Float32Array(eta);
      }
    }

    return {
      type: 'FRAME',
      step: this.stepCount,
      time: t,
      cfl: 0.2,
      unstable: false,
      telemetry,
      fields,
      probeSamples: {},
      stepMs: 0.4,
    };
  }
}

describe('dualWorkerController', () => {
  it('produces exact zero difference (lInf === 0, l2Abs === 0) over 20 lock-step frames for identical A & B', async () => {
    const base = createDefaultScenario();
    base.grid = { nx: 16, ny: 16, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 };

    const ctrl = createDualWorkerController({
      createClient: () => new DeterministicTestWorkerClient(0),
      stepsPerBatch: 1,
      primaryField: 'eta',
    });

    ctrl.init(cloneScenarioConfig(base), cloneScenarioConfig(base));

    const initial = ctrl.getState().latest;
    expect(initial).not.toBeNull();
    expect(initial!.stepA).toBe(0);
    expect(initial!.stepB).toBe(0);
    expect(initial!.metrics.lInf).toBe(0);
    expect(initial!.metrics.l2Abs).toBe(0);

    for (let k = 1; k <= 20; k++) {
      const snap = await ctrl.stepAndWait(1);
      expect(snap.step).toBe(k);
      expect(snap.stepA).toBe(k);
      expect(snap.stepB).toBe(k);
      expect(snap.metrics.lInf).toBe(0);
      expect(snap.metrics.l2Abs).toBe(0);
      expect(snap.metrics.l2Rel).toBe(0);
      expect(snap.metrics.signedBias).toBe(0);
    }

    expect(ctrl.getState().history.length).toBe(21);
    ctrl.dispose();
  });

  it('maintains stepA === stepB lock-step with monotonic nonzero l2Abs for diverging scenarios (f=1e-4 vs f=0) even with staggered worker latency', async () => {
    const scenarioA = createDefaultScenario();
    scenarioA.grid = { nx: 16, ny: 16, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 };
    scenarioA.physics.coriolis = {
      enabled: true,
      mode: 'f_plane',
      f0: 1e-4,
      beta: 0,
      latitudeDeg: 43.3,
    };

    const scenarioB = cloneScenarioConfig(scenarioA);
    scenarioB.physics.coriolis = {
      enabled: false,
      mode: 'f_plane',
      f0: 0,
      beta: 0,
      latitudeDeg: 0,
    };

    // Simulate Model B being slower than Model A (staggered async responses)
    let created = 0;
    const ctrl = createDualWorkerController({
      createClient: () => {
        created++;
        return new DeterministicTestWorkerClient(created === 1 ? 0 : 4);
      },
      stepsPerBatch: 2,
      primaryField: 'eta',
    });

    const readyPromise = new Promise<void>((resolve) => {
      const unsub = ctrl.subscribe((s) => {
        if (s.readyA && s.readyB && s.latest && s.latest.step === 0) {
          unsub();
          resolve();
        }
      });
    });

    ctrl.init(scenarioA, scenarioB);
    await readyPromise;

    let prevL2 = 0;
    for (let frameIdx = 1; frameIdx <= 8; frameIdx++) {
      const snap = await ctrl.stepAndWait(2);
      expect(snap.stepA).toBe(frameIdx * 2);
      expect(snap.stepB).toBe(frameIdx * 2);
      expect(snap.stepA).toBe(snap.stepB);
      expect(snap.metrics.l2Abs).toBeGreaterThan(prevL2);
      expect(snap.metrics.lInf).toBeGreaterThan(0);
      prevL2 = snap.metrics.l2Abs;
    }

    ctrl.dispose();
  });

  it('disposes both workers cleanly with zero leaked listeners', () => {
    const clients: DeterministicTestWorkerClient[] = [];
    const ctrl = createDualWorkerController({
      createClient: () => {
        const c = new DeterministicTestWorkerClient(0);
        clients.push(c);
        return c;
      },
    });

    expect(clients).toHaveLength(2);
    expect(clients[0].listenerCount).toBe(1);
    expect(clients[1].listenerCount).toBe(1);

    let notifications = 0;
    ctrl.subscribe(() => {
      notifications++;
    });

    const sc = createDefaultScenario();
    sc.grid = { nx: 8, ny: 8, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 };
    ctrl.init(sc, cloneScenarioConfig(sc));
    const countBeforeDispose = notifications;
    expect(countBeforeDispose).toBeGreaterThan(0);

    ctrl.dispose();

    expect(clients[0].disposed).toBe(true);
    expect(clients[1].disposed).toBe(true);
    expect(clients[0].listenerCount).toBe(0);
    expect(clients[1].listenerCount).toBe(0);

    // Further calls after dispose must not emit
    ctrl.stepOnce(1);
    ctrl.play();
    expect(notifications).toBe(countBeforeDispose);
  });

  it('masks land and dry cells properly in computeFieldDiff', () => {
    const a = new Float32Array([10, 2, 4, 100]);
    const b = new Float32Array([0, 1, 2, 0]);
    const staticMask = new Uint8Array([0, 1, 1, 1]); // cell 0 is land
    const wetMask = new Float32Array([0, 1, 1, 0]); // cell 3 is dry

    const { diffField, metrics } = computeFieldDiff(a, b, {
      staticMask,
      wetMaskA: wetMask,
      wetMaskB: wetMask,
    });

    expect(diffField[0]).toBe(0);
    expect(diffField[1]).toBeCloseTo(1, 6);
    expect(diffField[2]).toBeCloseTo(2, 6);
    expect(diffField[3]).toBe(0);
    expect(metrics.wetCellCount).toBe(2);
    expect(metrics.lInf).toBeCloseTo(2, 6);
    expect(metrics.l2Abs).toBeCloseTo(Math.sqrt((1 + 4) / 2), 6);
    expect(metrics.signedBias).toBeCloseTo(1.5, 6);
  });
});

describe('duelPresets & registerTwinDiff', () => {
  it('provides 6 valid curated ScenarioConfig pairs with distinct A vs B configurations', () => {
    expect(BUILT_IN_DUEL_PRESETS).toHaveLength(10);

    const ids = new Set<string>();
    for (const preset of BUILT_IN_DUEL_PRESETS) {
      expect(ids.has(preset.id)).toBe(false);
      ids.add(preset.id);

      const { scenarioA: a, scenarioB: b } = preset;
      expect(a.schemaVersion).toBe('shel-scenario/v1');
      expect(b.schemaVersion).toBe('shel-scenario/v1');
      expect(a.grid.nx).toBeGreaterThan(0);
      expect(a.grid.ny).toBeGreaterThan(0);
      expect(a.grid.nx).toBe(b.grid.nx);
      expect(a.grid.ny).toBe(b.grid.ny);
      expect(a.time.dt).toBeGreaterThan(0);
      expect(b.time.dt).toBeGreaterThan(0);

      const diffs = summarizeScenarioDiff(a, b);
      expect(diffs.length).toBeGreaterThan(0);
    }
  });

  it('clones and patches an active ScenarioConfig into a custom duel without mutating the source', () => {
    const src = createDefaultScenario();
    const custom = createCustomDuelFromScenario(src, {
      time: { ...src.time, integrator: 'rk2_heun' },
    });

    expect(src.time.integrator).toBe('leapfrog_asselin');
    expect(custom.scenarioA.time.integrator).toBe('leapfrog_asselin');
    expect(custom.scenarioB.time.integrator).toBe('rk2_heun');
    expect(summarizeScenarioDiff(custom.scenarioA, custom.scenarioB)).toEqual(
      expect.arrayContaining([
        expect.objectContaining({
          key: 'integrator',
          valueA: 'leapfrog_asselin',
          valueB: 'rk2_heun',
        }),
      ]),
    );
  });

  it('registers the twin-diff workspace tab into labExtensionRegistry with domHandle tab-twin-diff', () => {
    const registry = createLabExtensionRegistry();
    const unregister = registerTwinDiff(registry);

    const tabs = registry.listWorkspaceTabs();
    expect(tabs).toHaveLength(1);
    expect(tabs[0].id).toBe(TWIN_DIFF_TAB_ID);
    expect(tabs[0].domHandle).toBe('tab-twin-diff');

    unregister();
    expect(registry.listWorkspaceTabs()).toHaveLength(0);
  });
});
