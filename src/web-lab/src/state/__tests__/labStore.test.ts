import { describe, expect, it, vi } from 'vitest';
import { createDefaultScenario, type WorkerCommand, type WorkerEvent } from '../../contracts';
import {
  applyScenarioPatch,
  buildScenarioShareHash,
  computeSafeRecoveryDt,
  readScenarioFromUrl,
} from '../labStore';
import { WasmSimWorkerClient } from '../../worker/wasmWorkerClient';

describe('labStore pure helpers & URL hash sharing', () => {
  it('deep-merges nested Method Builder patches without clobbering sibling fields', () => {
    const base = createDefaultScenario();
    const patched = applyScenarioPatch(base, {
      time: { ...base.time, integrator: 'rk2_heun', asselinNu: 0.05 },
      physics: {
        ...base.physics,
        advection: { enabled: true, scheme: 'upwind_first' },
        viscosity: { enabled: true, scheme: 'biharmonic', nu: 25 },
      },
      wettingDrying: { ...base.wettingDrying, enabled: true, hDry: 0.08 },
    });

    expect(patched.time.integrator).toBe('rk2_heun');
    expect(patched.time.dt).toBe(base.time.dt);
    expect(patched.physics.advection.scheme).toBe('upwind_first');
    expect(patched.physics.viscosity.scheme).toBe('biharmonic');
    expect(patched.physics.coriolis.f0).toBe(base.physics.coriolis.f0);
    expect(patched.wettingDrying.enabled).toBe(true);
    expect(patched.wettingDrying.hDry).toBe(0.08);
    expect(patched.grid.nx).toBe(base.grid.nx);
  });

  it('round-trips a ScenarioConfig cleanly via #scenario=<base64url> URL hash', () => {
    const base = createDefaultScenario();
    base.name = 'Custom Shareable Scenario';
    base.time.dt = 12.5;
    base.physics.wind.enabled = true;
    base.physics.wind.uWind = 9.5;

    const { hash } = buildScenarioShareHash(base);
    expect(hash.startsWith('#scenario=')).toBe(true);

    const decoded = readScenarioFromUrl(hash);
    expect(decoded).not.toBeNull();
    expect(decoded?.name).toBe('Custom Shareable Scenario');
    expect(decoded?.time.dt).toBe(12.5);
    expect(decoded?.physics.wind.enabled).toBe(true);
    expect(decoded?.physics.wind.uWind).toBe(9.5);
  });

  it('computes a strictly smaller safe recovery dt when current dt violates CFL', () => {
    const unstableScenario = createDefaultScenario();
    unstableScenario.time.dt = 500; // CFL >> 1 on 64x64 dx=2000m depth=120m
    const safeDt = computeSafeRecoveryDt(unstableScenario);
    expect(safeDt).toBeGreaterThan(0);
    expect(safeDt).toBeLessThan(unstableScenario.time.dt);
    expect(safeDt).toBeLessThanOrEqual(40);
  });
});

describe('WasmSimWorkerClient WorkerProtocol v1 bridge', () => {
  it('forwards all WorkerProtocol v1 commands and dispatches worker events cleanly', () => {
    const posted: WorkerCommand[] = [];
    const terminate = vi.fn();
    let capturedWorker: {
      onmessage: ((ev: MessageEvent<WorkerEvent>) => void) | null;
      onerror: ((ev: ErrorEvent) => void) | null;
      onmessageerror: (() => void) | null;
      postMessage: (msg: WorkerCommand) => void;
      terminate: () => void;
    } | null = null;

    const client = new WasmSimWorkerClient({
      createWorker: () => {
        capturedWorker = {
          onmessage: null,
          onerror: null,
          onmessageerror: null,
          postMessage: (msg: WorkerCommand) => posted.push(msg),
          terminate,
        };
        return capturedWorker as unknown as Worker;
      },
    });

    expect(client.backendName).toBe('wasm');

    const received: WorkerEvent[] = [];
    const unsub = client.subscribe((ev) => received.push(ev));

    const sc = createDefaultScenario();
    client.setProbes([{ id: 'p1', label: 'P1', ix: 10, iy: 12, color: '#22d3ee' }]);
    client.setActiveFields(['eta', 'speed']);
    client.init(sc);
    client.step(5, ['eta', 'speed']);
    client.play(2, 60, ['eta', 'speed']);
    client.pause();
    client.exportSnapshot();

    expect(posted.map((c) => c.type)).toEqual([
      'SET_PROBES',
      'SET_ACTIVE_FIELDS',
      'INIT',
      'STEP',
      'PLAY',
      'PAUSE',
      'EXPORT_SNAPSHOT',
    ]);

    // Simulate worker emitting READY and STATUS
    capturedWorker!.onmessage?.({
      data: {
        type: 'READY',
        nx: sc.grid.nx,
        ny: sc.grid.ny,
        dx: sc.grid.dx,
        dy: sc.grid.dy,
        bathymetry: new Float32Array(sc.grid.nx * sc.grid.ny),
        staticMask: new Uint8Array(sc.grid.nx * sc.grid.ny),
      },
    } as MessageEvent<WorkerEvent>);

    capturedWorker!.onerror?.({ message: 'Simulated WASM trap' } as ErrorEvent);

    expect(received.map((e) => e.type)).toEqual(['READY', 'STATUS']);
    expect(received[1]).toEqual({
      type: 'STATUS',
      state: 'error',
      message: 'Simulated WASM trap',
    });

    unsub();
    client.dispose();
    expect(terminate).toHaveBeenCalledTimes(1);
  });
});
