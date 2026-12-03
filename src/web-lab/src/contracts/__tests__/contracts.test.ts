import { describe, expect, it } from 'vitest';
import {
  BOUNDARY_BIT,
  createDefaultScenario,
  FIELD_ID_MAP,
  type AiHandleDefinition,
  type BrainNote,
  type ProviderConfig,
  type WorkerEvent,
} from '../index';
import { createLabExtensionRegistry } from '../../app/labExtensionRegistry';
import { MockSimWorkerClient } from '../../worker/mockWorkerClient';

describe('Frozen Stream 0 & Gate X0 contracts', () => {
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

  it('LabExtensionRegistry registers and unregisters AI handles and tutorial seed notes cleanly', () => {
    const reg = createLabExtensionRegistry();
    let notifications = 0;
    const unsub = reg.subscribe(() => {
      notifications += 1;
    });

    const handle: AiHandleDefinition = {
      name: 'test.ping',
      category: 'extension',
      description: 'Health check handle',
      mutatesState: false,
      parameters: { type: 'object', properties: {} },
      execute: () => ({ ok: true, data: { pong: true } }),
    };
    const rmHandle = reg.registerAiHandle(handle);
    const rmNotes = reg.registerTutorialSeedNotes([
      {
        id: 'tutorial/test-note',
        title: 'Test Tutorial',
        category: 'tutorial',
        tags: ['test'],
        source: 'seed',
        bodyMarkdown: 'Hello SHEL',
      },
    ]);

    expect(reg.listAiHandles().map((h) => h.name)).toEqual(['test.ping']);
    expect(reg.listTutorialSeedNotes().map((n) => n.id)).toEqual(['tutorial/test-note']);
    expect(notifications).toBe(2);

    // Type-check ProviderConfig and BrainNote shapes
    const cfg: ProviderConfig = {
      provider: 'gemini',
      apiKey: 'demo',
      model: 'gemini-2.5-flash',
      storageMode: 'session',
    };
    const sampleNote: BrainNote = {
      id: 'science/demo',
      title: 'Demo',
      category: 'science',
      tags: ['gfd'],
      links: [],
      source: 'seed',
      createdAt: '2026-12-03T00:00:00Z',
      updatedAt: '2026-12-03T00:00:00Z',
      bodyMarkdown: 'Demo body',
    };
    expect(cfg.provider).toBe('gemini');
    expect(sampleNote.id).toBe('science/demo');

    rmHandle();
    rmNotes();
    unsub();
    expect(reg.listAiHandles()).toHaveLength(0);
    expect(reg.listTutorialSeedNotes()).toHaveLength(0);
  });
});
