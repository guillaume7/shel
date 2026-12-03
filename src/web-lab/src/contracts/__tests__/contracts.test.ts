import { describe, expect, it } from 'vitest';
import { BOUNDARY_BIT, createDefaultScenario, FIELD_ID_MAP, type WorkerEvent } from '../index';
import { MockSimWorkerClient } from '../../worker/mockWorkerClient';

describe('Frozen Stream 0 contracts & MockSimWorkerClient', () => {
  it('produces valid default ScenarioConfig v1', () => {
    const sc = createDefaultScenario();
    expect(sc.schemaVersion).toBe('shel-scenario/v1');
    expect(sc.grid.nx).toBeGreaterThan(0);
    expect(sc.boundaryConditions.openBoundaryNumerics).toBe('matlab');
    expect(FIELD_ID_MAP.eta).toBe(0);
    expect(BOUNDARY_BIT.NORTH | BOUNDARY_BIT.EAST | BOUNDARY_BIT.SOUTH | BOUNDARY_BIT.WEST).toBe(15);
  });

  it('MockSimWorkerClient emits READY, FRAME, and probe samples', () => {
    const client = new MockSimWorkerClient();
    const events: WorkerEvent[] = [];
    client.subscribe((e) => events.push(e));
    const sc = createDefaultScenario();
    client.setProbes([{ id: 'p1', label: 'P1', ix: 10, iy: 10, color: '#22d3ee' }]);
    client.init(sc);
    client.step(5, ['eta', 'speed', 'tracer', 'wet_mask']);
    client.dispose();

    expect(events.some((e) => e.type === 'READY')).toBe(true);
    const frames = events.filter((e) => e.type === 'FRAME');
    expect(frames.length).toBeGreaterThanOrEqual(2);
    const last = frames[frames.length - 1];
    if (last.type === 'FRAME') {
      expect(last.step).toBe(5);
      expect(last.fields.eta?.length).toBe(sc.grid.nx * sc.grid.ny);
      expect(last.probeSamples.p1).toBeDefined();
    }
  });
});
