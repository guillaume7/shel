import { describe, expect, it, vi } from 'vitest';
import type {
  AiHandleDefinition,
  AiHandleDescriptor,
  AiHandleResult,
  LabSnapshotSummary,
  ShelLabAiBridge,
} from '../../../contracts/aiHandles';
import type {
  AiProviderAdapter,
  ChatTurnMessage,
  ProviderCompletionResponse,
  ProviderConfig,
} from '../../../contracts/aiProvider';
import type { BrainNote, BrainSearchHit, SecondBrainStore } from '../../../contracts/secondBrain';
import { runAgentLoop } from '../agentLoop';
import { OFFLINE_TOUR_STEPS, OfflineGuidedTourController } from '../OfflineGuidedTour';

function createMockBridge(initialDt = 2.0): {
  bridge: ShelLabAiBridge;
  invocations: Array<{ name: string; args: Record<string, unknown> }>;
} {
  let dt = initialDt;
  let step = 0;
  let activeTab = 'builder';
  const invocations: Array<{ name: string; args: Record<string, unknown> }> = [];

  const handles: AiHandleDefinition[] = [
    {
      name: 'scenario.patch',
      category: 'scenario',
      description: 'Patch current shallow-water scenario parameters',
      mutatesState: true,
      parameters: {
        type: 'object',
        properties: { dt: { type: 'number' } },
      },
      execute: (args) => {
        if (typeof args.dt === 'number') dt = args.dt;
        const cfl = (14.0 * dt) / 100.0;
        return {
          ok: true,
          data: { dt, cfl, status: cfl < 0.85 ? 'safe' : 'danger' },
          warnings: cfl >= 0.85 ? ['CFL exceeds 0.85'] : undefined,
        };
      },
    },
    {
      name: 'sim.step',
      category: 'simulation',
      description: 'Advance simulation by N time steps',
      mutatesState: true,
      parameters: {
        type: 'object',
        properties: { steps: { type: 'integer' } },
      },
      execute: (args) => {
        const count = typeof args.steps === 'number' ? args.steps : 1;
        step += count;
        return {
          ok: true,
          data: { step, timeSec: step * dt, maxEta: 0.42 },
        };
      },
    },
    {
      name: 'sim.reset',
      category: 'simulation',
      description: 'Reset current simulation back to t=0',
      mutatesState: true,
      requiresConfirmation: true,
      parameters: { type: 'object', properties: {} },
      execute: () => {
        step = 0;
        return { ok: true, data: { reset: true, step: 0 } };
      },
    },
    {
      name: 'brain.logExperiment',
      category: 'second_brain',
      description: 'Save a structured experiment record to the Second Brain',
      mutatesState: true,
      parameters: {
        type: 'object',
        properties: {
          title: { type: 'string' },
          hypothesis: { type: 'string' },
          observations: { type: 'string' },
        },
        required: ['title', 'hypothesis', 'observations'],
      },
      execute: (args) => ({
        ok: true,
        data: { id: 'experiment/2026-12-03-cfl-tuning', title: args.title },
      }),
    },
    {
      name: 'lab.navigate',
      category: 'navigation',
      description: 'Navigate to a SHEL workspace tab',
      mutatesState: true,
      parameters: {
        type: 'object',
        properties: { tab: { type: 'string' } },
      },
      execute: (args) => {
        if (typeof args.tab === 'string') activeTab = args.tab;
        return { ok: true, data: { activeTab } };
      },
    },
    {
      name: 'lab.highlightElement',
      category: 'navigation',
      description: 'Spotlight a DOM element in SHEL',
      mutatesState: false,
      parameters: {
        type: 'object',
        properties: {
          domHandle: { type: 'string' },
          title: { type: 'string' },
          message: { type: 'string' },
        },
      },
      execute: (args) => ({
        ok: true,
        data: { highlighted: args.domHandle },
      }),
    },
    {
      name: 'lab.clearHighlights',
      category: 'navigation',
      description: 'Clear active UI spotlight',
      mutatesState: false,
      parameters: { type: 'object', properties: {} },
      execute: () => ({ ok: true }),
    },
  ];

  const handleMap = new Map(handles.map((h) => [h.name, h]));

  const describe = (): LabSnapshotSummary => {
    const cfl = (14.0 * dt) / 100.0;
    return {
      schemaVersion: 'shel-ai-handles/v1',
      activeTab,
      engineBackend: 'wasm',
      simState: step > 0 ? 'paused' : 'idle',
      scenario: {
        id: 'coastal-tsunami',
        name: 'Coastal Tsunami',
        nx: 64,
        ny: 64,
        dx: 100,
        dy: 100,
        dt,
        numSteps: 200,
        integrator: 'rk2',
        coriolisEnabled: false,
        wettingDryingEnabled: true,
        tracerEnabled: false,
      },
      stability: {
        cfl,
        cMaxMs: 14.0,
        suggestedSafeDt: 2.5,
        rossbyRadiusM: null,
        status: cfl < 0.85 ? 'safe' : 'danger',
      },
      telemetry:
        step > 0
          ? {
              step,
              timeSec: step * dt,
              totalEnergy: 1.2e6,
              kineticEnergy: 4.0e5,
              potentialEnergy: 8.0e5,
              volume: 5.0e8,
              maxEta: 0.42,
              maxSpeed: 1.15,
            }
          : null,
      availableHandles: handles.map(({ execute: _exec, ...rest }) => rest),
      domHandles: ['builder.presets', 'builder.cfl-banner', 'telemetry.map2d'],
    };
  };

  const bridge: ShelLabAiBridge = {
    schemaVersion: 'shel-ai-handles/v1',
    describe,
    listHandles: (): AiHandleDescriptor[] => handles.map(({ execute: _exec, ...rest }) => rest),
    async invoke<T = unknown>(
      handleName: string,
      args: Record<string, unknown> = {},
    ): Promise<AiHandleResult<T>> {
      invocations.push({ name: handleName, args });
      const def = handleMap.get(handleName);
      if (!def) {
        return { ok: false, error: `Unknown handle: ${handleName}` };
      }
      return (await def.execute(args)) as AiHandleResult<T>;
    },
    registerHandle(def) {
      handleMap.set(def.name, def);
      return () => {
        handleMap.delete(def.name);
      };
    },
    subscribe() {
      return () => {};
    },
  };

  return { bridge, invocations };
}

function createMockBrainStore(): SecondBrainStore {
  const sampleNote: BrainNote = {
    id: 'numerics/cfl-stability',
    title: 'CFL Stability Condition',
    category: 'numerics',
    tags: ['cfl', 'stability'],
    links: [],
    source: 'seed',
    createdAt: '2026-12-03T00:00:00Z',
    updatedAt: '2026-12-03T00:00:00Z',
    bodyMarkdown: 'Keep CFL = c * dt / min(dx, dy) < 0.85 for explicit time stepping.',
  };
  const hit: BrainSearchHit = {
    note: sampleNote,
    score: 4.2,
    snippet: 'Keep CFL = c * dt / min(dx, dy) < 0.85 for explicit time stepping.',
    matchedTerms: ['cfl'],
  };

  return {
    init: vi.fn(async () => {}),
    listNotes: vi.fn(async () => [sampleNote]),
    getNote: vi.fn(async () => sampleNote),
    upsertNote: vi.fn(async (n) => ({
      ...n,
      links: [],
      createdAt: '2026-12-03T00:00:00Z',
      updatedAt: '2026-12-03T00:00:00Z',
    })),
    deleteNote: vi.fn(async () => true),
    search: vi.fn(async () => [hit]),
    getBacklinks: vi.fn(async () => []),
    logExperiment: vi.fn(async () => sampleNote),
    exportBundleJson: vi.fn(async () => '{}'),
    exportObsidianMarkdownFiles: vi.fn(async () => []),
    importBundle: vi.fn(async () => ({ imported: 0 })),
    resetSeedNotes: vi.fn(async () => {}),
  };
}

const TEST_CONFIG: ProviderConfig = {
  provider: 'gemini',
  apiKey: 'AIzaTestSecretKey',
  model: 'gemini-2.5-flash',
  storageMode: 'session',
};

describe('Agentic Tool-Calling Loop', () => {
  it('runs end-to-end tool loop: scenario.patch -> sim.step -> brain.logExperiment -> final summary', async () => {
    const { bridge, invocations } = createMockBridge(2.0);
    const brainStore = createMockBrainStore();

    const scriptedResponses: ProviderCompletionResponse[] = [
      {
        text: 'Let me lower dt to 1.0s and check CFL.',
        toolCalls: [{ id: 'tc1', name: 'scenario.patch', arguments: { dt: 1.0 } }],
      },
      {
        text: 'CFL is safe (0.14). Advancing 25 steps.',
        toolCalls: [{ id: 'tc2', name: 'sim.step', arguments: { steps: 25 } }],
      },
      {
        text: 'Logging the stable run to your Second Brain.',
        toolCalls: [
          {
            id: 'tc3',
            name: 'brain.logExperiment',
            arguments: {
              title: 'Stable Tsunami dt=1s',
              hypothesis: 'dt=1s keeps CFL well below 0.85',
              observations: 'Completed 25 steps cleanly with max|eta|=0.42m',
            },
          },
        ],
      },
      {
        text: 'Done! Patched `dt=1.0 s` ($\\mathrm{CFL}=0.14$), ran 25 steps, and logged `[[experiment/2026-12-03-cfl-tuning]]`.',
        toolCalls: [],
      },
    ];

    const seenSystemPrompts: string[] = [];
    let callIdx = 0;

    const mockAdapter: AiProviderAdapter = {
      id: 'gemini',
      displayName: 'Mock Gemini',
      defaultBaseUrl: 'https://example.test',
      keyPlaceholder: 'test',
      docsUrl: 'https://example.test',
      supportsDirectBrowserCors: 'native',
      listModels: async () => [],
      complete: async ({ messages }) => {
        const sys = messages.find((m) => m.role === 'system');
        if (sys) seenSystemPrompts.push(sys.content);
        return scriptedResponses[callIdx++];
      },
    };

    const result = await runAgentLoop({
      adapter: mockAdapter,
      config: TEST_CONFIG,
      bridge,
      brainStore,
      history: [],
      userMessage: 'Tune dt for CFL safety, run 25 steps, and log the experiment',
    });

    expect(result.aborted).toBe(false);
    expect(result.error).toBeUndefined();
    expect(result.roundsUsed).toBe(4);
    expect(invocations.map((i) => i.name)).toEqual([
      'scenario.patch',
      'sim.step',
      'brain.logExperiment',
    ]);
    expect(result.toolExecutions).toHaveLength(3);
    expect(result.toolExecutions.every((t) => t.ok)).toBe(true);
    expect(result.finalText).toContain('Patched `dt=1.0 s`');

    // Verify Auto-RAG & live snapshot injection in system prompt
    expect(brainStore.search).toHaveBeenCalledWith(
      'Tune dt for CFL safety, run 25 steps, and log the experiment',
      4,
    );
    expect(seenSystemPrompts[0]).toContain('[[numerics/cfl-stability]]');
    expect(seenSystemPrompts[0]).toContain('Coastal Tsunami');
    // Second round reflects updated dt=1 in live snapshot
    expect(seenSystemPrompts[1]).toContain('dt=1 s');
  });

  it('blocks requiresConfirmation tools in Safe Mode until user approves or skips', async () => {
    const { bridge, invocations } = createMockBridge(1.0);

    let turn = 0;
    const mockAdapter: AiProviderAdapter = {
      id: 'openai',
      displayName: 'Mock OpenAI',
      defaultBaseUrl: 'https://example.test',
      keyPlaceholder: 'sk-',
      docsUrl: 'https://example.test',
      supportsDirectBrowserCors: 'native',
      listModels: async () => [],
      complete: async ({ messages }) => {
        turn += 1;
        if (turn === 1) {
          return {
            text: 'Requesting simulation reset.',
            toolCalls: [{ id: 'reset_1', name: 'sim.reset', arguments: {} }],
          };
        }
        const toolReply = messages.find((m) => m.role === 'tool' && m.toolCallId === 'reset_1');
        return {
          text: toolReply?.toolOk ? 'Simulation reset completed.' : 'Okay, skipped reset per Safe Mode.',
          toolCalls: [],
        };
      },
    };

    // Case 1: User declines in Safe Mode
    const confirmDeny = vi.fn(async () => false);
    const denied = await runAgentLoop({
      adapter: mockAdapter,
      config: TEST_CONFIG,
      bridge,
      history: [],
      userMessage: 'Reset the sim',
      safeMode: true,
      requestConfirmation: confirmDeny,
    });

    expect(confirmDeny).toHaveBeenCalledTimes(1);
    expect(invocations).toHaveLength(0);
    expect(denied.toolExecutions[0].skipped).toBe(true);
    expect(denied.finalText).toContain('skipped reset');

    // Case 2: User approves in Safe Mode
    turn = 0;
    const confirmApprove = vi.fn(async () => true);
    const approved = await runAgentLoop({
      adapter: mockAdapter,
      config: TEST_CONFIG,
      bridge,
      history: [],
      userMessage: 'Reset the sim',
      safeMode: true,
      requestConfirmation: confirmApprove,
    });

    expect(confirmApprove).toHaveBeenCalledTimes(1);
    expect(invocations).toHaveLength(1);
    expect(invocations[0].name).toBe('sim.reset');
    expect(approved.toolExecutions[0].ok).toBe(true);
    expect(approved.finalText).toContain('Simulation reset completed');
  });

  it('aborts an active loop cleanly when AbortSignal fires', async () => {
    const { bridge } = createMockBridge(1.0);
    const controller = new AbortController();

    const slowAdapter: AiProviderAdapter = {
      id: 'anthropic',
      displayName: 'Slow Mock',
      defaultBaseUrl: 'https://example.test',
      keyPlaceholder: 'sk-ant-',
      docsUrl: 'https://example.test',
      supportsDirectBrowserCors: 'native',
      listModels: async () => [],
      complete: ({ signal }) =>
        new Promise<ProviderCompletionResponse>((_resolve, reject) => {
          signal?.addEventListener('abort', () => {
            const abortErr = new Error('The operation was aborted.');
            abortErr.name = 'AbortError';
            reject(abortErr);
          });
        }),
    };

    const history: ChatTurnMessage[] = [];
    const loopPromise = runAgentLoop({
      adapter: slowAdapter,
      config: TEST_CONFIG,
      bridge,
      history,
      userMessage: 'Explain Kelvin waves',
      signal: controller.signal,
    });

    controller.abort();
    const res = await loopPromise;
    expect(res.aborted).toBe(true);
    expect(res.error).toBeUndefined();
  });

  it('requests a closing debrief with toolChoice=none when model stops silently after executing tools', async () => {
    const { bridge } = createMockBridge(2.0);
    const seenToolChoices: Array<'auto' | 'none' | undefined> = [];
    const seenToolCounts: number[] = [];
    let turn = 0;

    const silentFlashAdapter: AiProviderAdapter = {
      id: 'gemini',
      displayName: 'Gemini Flash Mock',
      defaultBaseUrl: 'https://example.test',
      keyPlaceholder: 'AIza',
      docsUrl: 'https://example.test',
      supportsDirectBrowserCors: 'native',
      listModels: async () => [],
      complete: async ({ tools, toolChoice }) => {
        turn += 1;
        seenToolChoices.push(toolChoice);
        seenToolCounts.push(tools.length);
        if (turn === 1) {
          return {
            text: '',
            toolCalls: [{ id: 'tc1', name: 'sim.step', arguments: { steps: 10 } }],
          };
        }
        if (turn === 2) {
          // Simulates Gemini thinking-only stop with empty visible text
          return { text: '', toolCalls: [] };
        }
        return {
          text: 'Debrief: stepped 10 steps safely. Next steps: inspect vorticity or run 50 more steps.',
          toolCalls: [],
        };
      },
    };

    const res = await runAgentLoop({
      adapter: silentFlashAdapter,
      config: TEST_CONFIG,
      bridge,
      history: [],
      userMessage: 'Run 10 steps',
    });

    expect(turn).toBe(3);
    expect(seenToolChoices[2]).toBe('none');
    expect(seenToolCounts[2]).toBeGreaterThan(0);
    expect(res.finalText).toContain('Debrief: stepped 10 steps safely');
    expect(res.messages[res.messages.length - 1].role).toBe('assistant');
    expect(res.messages[res.messages.length - 1].content).toContain('Next steps');
  });

  it('synthesizes a deterministic fallback debrief if the closing debrief call also returns blank text', async () => {
    const { bridge } = createMockBridge(2.0);
    let turn = 0;

    const blankDebriefAdapter: AiProviderAdapter = {
      id: 'gemini',
      displayName: 'Blank Debrief Mock',
      defaultBaseUrl: 'https://example.test',
      keyPlaceholder: 'AIza',
      docsUrl: 'https://example.test',
      supportsDirectBrowserCors: 'native',
      listModels: async () => [],
      complete: async () => {
        turn += 1;
        if (turn === 1) {
          return {
            text: '',
            toolCalls: [{ id: 'tc1', name: 'scenario.patch', arguments: { dt: 1.5 } }],
          };
        }
        return { text: '   ', toolCalls: [] };
      },
    };

    const res = await runAgentLoop({
      adapter: blankDebriefAdapter,
      config: TEST_CONFIG,
      bridge,
      history: [],
      userMessage: 'Set dt to 1.5s',
    });

    expect(res.finalText).toContain('### Experiment Debrief');
    expect(res.finalText).toContain('`scenario.patch`');
    expect(res.finalText).toContain('### Suggested Next Steps');
  });
});

describe('OfflineGuidedTourController', () => {
  it('walks through all 4 SHEL spaces using lab.navigate and lab.highlightElement with no API key', async () => {
    const { bridge, invocations } = createMockBridge();
    const tour = new OfflineGuidedTourController(bridge, { settleDelayMs: 0 });

    const visitedSpaces = new Set<string>();
    let step = await tour.start();
    while (step) {
      visitedSpaces.add(step.space);
      step = await tour.next();
    }

    expect(visitedSpaces).toEqual(new Set(['builder', 'telemetry', 'stencil', 'lexicon']));
    const highlightCalls = invocations.filter((i) => i.name === 'lab.highlightElement');
    expect(highlightCalls).toHaveLength(OFFLINE_TOUR_STEPS.length);
    expect(invocations[invocations.length - 1].name).toBe('lab.clearHighlights');
  });
});
