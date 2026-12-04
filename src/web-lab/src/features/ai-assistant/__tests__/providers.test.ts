import { afterEach, describe, expect, it, vi } from 'vitest';
import type { ChatTurnMessage, ProviderToolDeclaration } from '../../../contracts/aiProvider';
import {
  PROVIDER_ADAPTERS,
  ProviderCorsError,
  anthropicProvider,
  geminiProvider,
  getProviderAdapter,
  githubCopilotProvider,
  openaiCompatibleProvider,
  openaiProvider,
  sanitizeGeminiSchema,
} from '../providers';

const SAMPLE_TOOLS: ProviderToolDeclaration[] = [
  {
    name: 'scenario.patch',
    description: 'Patch shallow-water scenario parameters',
    parameters: {
      type: 'object',
      additionalProperties: false,
      properties: {
        dt: { type: 'number', description: 'Time step in seconds', minimum: 0.01, maximum: 60 },
        integrator: { type: 'string', enum: ['fb', 'rk2', 'rk3'] },
      },
      required: ['dt'],
    },
  },
];

function mockJsonResponse(body: unknown, status = 200): Response {
  return new Response(JSON.stringify(body), {
    status,
    headers: { 'content-type': 'application/json' },
  });
}

afterEach(() => {
  vi.restoreAllMocks();
});

describe('BYOK Provider Registry', () => {
  it('registers all 5 providers and resolves them via getProviderAdapter', () => {
    expect(Object.keys(PROVIDER_ADAPTERS).sort()).toEqual([
      'anthropic',
      'gemini',
      'github_models',
      'openai',
      'openai_compatible',
    ]);
    expect(getProviderAdapter('gemini')).toBe(geminiProvider);
    expect(getProviderAdapter('openai')).toBe(openaiProvider);
    expect(getProviderAdapter('anthropic')).toBe(anthropicProvider);
    expect(getProviderAdapter('github_models')).toBe(githubCopilotProvider);
    expect(getProviderAdapter('openai_compatible')).toBe(openaiCompatibleProvider);
  });
});

describe('Gemini Provider Adapter', () => {
  it('sanitizes JSON Schema for Gemini functionDeclarations (strips additionalProperties)', () => {
    const clean = sanitizeGeminiSchema(SAMPLE_TOOLS[0].parameters);
    expect(clean.type).toBe('OBJECT');
    expect('additionalProperties' in clean).toBe(false);
    const props = clean.properties as Record<string, Record<string, unknown>>;
    expect(props.dt.type).toBe('NUMBER');
    expect(String(props.dt.description)).toContain('min=0.01');
    expect(props.integrator.type).toBe('STRING');
    expect(props.integrator.enum).toEqual(['fb', 'rk2', 'rk3']);
    expect(clean.required).toEqual(['dt']);
  });

  it('discovers models dynamically, filters generateContent, and prioritizes gemini-2.5-*', async () => {
    const fetchSpy = vi.spyOn(globalThis, 'fetch').mockResolvedValueOnce(
      mockJsonResponse({
        models: [
          {
            name: 'models/text-embedding-004',
            displayName: 'Embedding',
            supportedGenerationMethods: ['embedContent'],
          },
          {
            name: 'models/gemini-1.5-flash',
            displayName: 'Gemini 1.5 Flash',
            supportedGenerationMethods: ['generateContent'],
            inputTokenLimit: 1000000,
          },
          {
            name: 'models/gemini-2.5-flash',
            displayName: 'Gemini 2.5 Flash',
            supportedGenerationMethods: ['generateContent'],
            inputTokenLimit: 1048576,
          },
          {
            name: 'models/gemini-2.5-pro',
            displayName: 'Gemini 2.5 Pro',
            supportedGenerationMethods: ['generateContent'],
            inputTokenLimit: 2000000,
          },
        ],
      }),
    );

    const models = await geminiProvider.listModels('AIzaSecretKey12345');
    expect(fetchSpy).toHaveBeenCalledWith(
      expect.stringContaining('/v1beta/models?key=AIzaSecretKey12345'),
      expect.objectContaining({ method: 'GET' }),
    );
    expect(models.map((m) => m.id)).toEqual([
      'gemini-2.5-pro',
      'gemini-2.5-flash',
      'gemini-1.5-flash',
    ]);
    expect(models[0].recommended).toBe(true);
    expect(models[0].contextWindow).toBe(2000000);
  });

  it('formats generateContent tool declarations and parses functionCall responses', async () => {
    const fetchSpy = vi.spyOn(globalThis, 'fetch').mockResolvedValueOnce(
      mockJsonResponse({
        candidates: [
          {
            content: {
              role: 'model',
              parts: [
                { text: 'Adjusting dt for CFL safety.' },
                { functionCall: { name: 'scenario.patch', args: { dt: 0.5 } } },
              ],
            },
            finishReason: 'STOP',
          },
        ],
        usageMetadata: { promptTokenCount: 120, candidatesTokenCount: 45 },
      }),
    );

    const messages: ChatTurnMessage[] = [
      { id: 's1', role: 'system', content: 'You are SHEL tutor.', timestamp: '2026-12-03T00:00:00Z' },
      { id: 'u1', role: 'user', content: 'Set dt=0.5s', timestamp: '2026-12-03T00:00:01Z' },
      {
        id: 'a1',
        role: 'assistant',
        content: '',
        timestamp: '2026-12-03T00:00:02Z',
        toolCalls: [{ id: 'c1', name: 'scenario.patch', arguments: { dt: 1.0 } }],
      },
      {
        id: 't1',
        role: 'tool',
        content: '{"ok":true}',
        toolCallId: 'c1',
        toolName: 'scenario.patch',
        toolOk: true,
        timestamp: '2026-12-03T00:00:03Z',
      },
    ];

    const res = await geminiProvider.complete({
      apiKey: 'AIzaSecretKey12345',
      model: 'gemini-2.5-flash',
      messages,
      tools: SAMPLE_TOOLS,
    });

    const [, init] = fetchSpy.mock.calls[0];
    const sentBody = JSON.parse(String(init?.body));
    expect(sentBody.systemInstruction.parts[0].text).toBe('You are SHEL tutor.');
    expect(sentBody.tools[0].functionDeclarations[0].name).toBe('scenario.patch');
    expect(sentBody.contents.some((c: { parts: Array<{ functionResponse?: unknown }> }) =>
      c.parts.some((p) => Boolean(p.functionResponse)),
    )).toBe(true);

    expect(res.text).toBe('Adjusting dt for CFL safety.');
    expect(res.toolCalls).toHaveLength(1);
    expect(res.toolCalls[0].name).toBe('scenario.patch');
    expect(res.toolCalls[0].arguments).toEqual({ dt: 0.5 });
    expect(res.usage).toEqual({ inputTokens: 120, outputTokens: 45 });
  });

  it('captures thoughtSignature from Gemini thinking responses and echoes it back on multi-turn tool calls', async () => {
    const fetchSpy = vi
      .spyOn(globalThis, 'fetch')
      .mockResolvedValueOnce(
        mockJsonResponse({
          candidates: [
            {
              content: {
                role: 'model',
                parts: [
                  { thought: true, text: 'Internal reasoning should stay hidden' },
                  {
                    functionCall: { name: 'scenario.get', args: {} },
                    thoughtSignature: 'opaque_sig_abc123',
                  },
                ],
              },
              finishReason: 'STOP',
            },
          ],
        }),
      )
      .mockResolvedValueOnce(
        mockJsonResponse({
          candidates: [
            {
              content: { role: 'model', parts: [{ text: 'Von Karman street ready.' }] },
              finishReason: 'STOP',
            },
          ],
        }),
      );

    // Turn 1: capture thoughtSignature and hide internal thought text
    const r1 = await geminiProvider.complete({
      apiKey: 'AIzaTestKey',
      model: 'gemini-3-flash-preview',
      messages: [{ id: 'u1', role: 'user', content: 'Setup von Karman street', timestamp: '2026-12-04T00:00:00Z' }],
      tools: SAMPLE_TOOLS,
    });
    expect(r1.text).toBe('');
    expect(r1.toolCalls[0].thoughtSignature).toBe('opaque_sig_abc123');

    // Turn 2: echo captured thoughtSignature back in model functionCall part
    await geminiProvider.complete({
      apiKey: 'AIzaTestKey',
      model: 'gemini-3-flash-preview',
      messages: [
        { id: 'u1', role: 'user', content: 'Setup von Karman street', timestamp: '2026-12-04T00:00:00Z' },
        { id: 'a1', role: 'assistant', content: '', toolCalls: r1.toolCalls, timestamp: '2026-12-04T00:00:01Z' },
        {
          id: 't1',
          role: 'tool',
          content: '{"ok":true}',
          toolCallId: r1.toolCalls[0].id,
          toolName: 'scenario.get',
          toolOk: true,
          timestamp: '2026-12-04T00:00:02Z',
        },
      ],
      tools: SAMPLE_TOOLS,
    });

    const [, secondInit] = fetchSpy.mock.calls[1];
    const secondBody = JSON.parse(String(secondInit?.body));
    const modelTurn = secondBody.contents.find((c: { role: string }) => c.role === 'model');
    expect(modelTurn.parts[0].functionCall.name).toBe('scenario.get');
    expect(modelTurn.parts[0].thoughtSignature).toBe('opaque_sig_abc123');
  });

  it('scrubs API key from error messages on failure', async () => {
    vi.spyOn(globalThis, 'fetch').mockResolvedValueOnce(
      new Response('Invalid key AIzaSuperSecret99999 in request', { status: 400 }),
    );

    await expect(geminiProvider.listModels('AIzaSuperSecret99999')).rejects.toThrow(
      /\[REDACTED_KEY\]/,
    );
  });
});

describe('OpenAI / Codex Provider Adapter', () => {
  it('filters chat/reasoning/codex models and excludes embeddings/whisper/tts', async () => {
    vi.spyOn(globalThis, 'fetch').mockResolvedValueOnce(
      mockJsonResponse({
        data: [
          { id: 'text-embedding-3-large' },
          { id: 'whisper-1' },
          { id: 'tts-1' },
          { id: 'dall-e-3' },
          { id: 'gpt-4o-mini' },
          { id: 'o4-mini' },
          { id: 'gpt-4.1' },
          { id: 'codex-mini-latest' },
        ],
      }),
    );

    const models = await openaiProvider.listModels('sk-test-openai-key');
    const ids = models.map((m) => m.id);
    expect(ids).toContain('gpt-4.1');
    expect(ids).toContain('o4-mini');
    expect(ids).toContain('codex-mini-latest');
    expect(ids).not.toContain('text-embedding-3-large');
    expect(ids).not.toContain('whisper-1');
    expect(ids).not.toContain('tts-1');
    expect(ids).not.toContain('dall-e-3');
  });

  it('parses SSE streamed text and tool-call argument deltas cleanly', async () => {
    const ssePayload = [
      'data: {"choices":[{"delta":{"content":"Let me "}}]}\n\n',
      'data: {"choices":[{"delta":{"content":"patch dt."}}]}\n\n',
      'data: {"choices":[{"delta":{"tool_calls":[{"index":0,"id":"call_abc","function":{"name":"scenario.patch","arguments":"{\\"dt\\":"}}]}}]}\n\n',
      'data: {"choices":[{"delta":{"tool_calls":[{"index":0,"function":{"arguments":"0.25}"}}]},"finish_reason":"tool_calls"}]}\n\n',
      'data: [DONE]\n\n',
    ].join('');

    const stream = new ReadableStream({
      start(controller) {
        controller.enqueue(new TextEncoder().encode(ssePayload));
        controller.close();
      },
    });

    vi.spyOn(globalThis, 'fetch').mockResolvedValueOnce(
      new Response(stream, {
        status: 200,
        headers: { 'content-type': 'text/event-stream' },
      }),
    );

    const deltas: string[] = [];
    const res = await openaiProvider.complete({
      apiKey: 'sk-test-openai-key',
      model: 'gpt-4.1',
      messages: [{ id: 'u1', role: 'user', content: 'Lower dt', timestamp: '2026-12-03T00:00:00Z' }],
      tools: SAMPLE_TOOLS,
      onTokenDelta: (d) => deltas.push(d),
    });

    expect(deltas.join('')).toBe('Let me patch dt.');
    expect(res.text).toBe('Let me patch dt.');
    expect(res.toolCalls).toEqual([
      { id: 'call_abc', name: 'scenario.patch', arguments: { dt: 0.25 } },
    ]);
    expect(res.finishReason).toBe('tool_calls');
  });
});

describe('Anthropic Claude Provider Adapter', () => {
  it('sends direct-browser CORS header and discovers Claude models newest-first', async () => {
    const fetchSpy = vi.spyOn(globalThis, 'fetch').mockResolvedValueOnce(
      mockJsonResponse({
        data: [
          {
            id: 'claude-3-5-haiku-20241022',
            display_name: 'Claude 3.5 Haiku',
            created_at: '2024-10-22T00:00:00Z',
          },
          {
            id: 'claude-sonnet-4-20250514',
            display_name: 'Claude Sonnet 4',
            created_at: '2025-05-14T00:00:00Z',
          },
        ],
      }),
    );

    const models = await anthropicProvider.listModels('sk-ant-test-key');
    const [, init] = fetchSpy.mock.calls[0];
    const headers = init?.headers as Record<string, string>;
    expect(headers['x-api-key']).toBe('sk-ant-test-key');
    expect(headers['anthropic-version']).toBe('2023-06-01');
    expect(headers['anthropic-dangerous-direct-browser-access']).toBe('true');

    expect(models.map((m) => m.id)).toEqual([
      'claude-sonnet-4-20250514',
      'claude-3-5-haiku-20241022',
    ]);
  });

  it('sends native tools with input_schema and parses tool_use blocks', async () => {
    const fetchSpy = vi.spyOn(globalThis, 'fetch').mockResolvedValueOnce(
      mockJsonResponse({
        content: [
          { type: 'text', text: 'Inspecting CFL...' },
          { type: 'tool_use', id: 'toolu_01', name: 'scenario.patch', input: { dt: 0.4 } },
        ],
        stop_reason: 'tool_use',
        usage: { input_tokens: 210, output_tokens: 34 },
      }),
    );

    const res = await anthropicProvider.complete({
      apiKey: 'sk-ant-test-key',
      model: 'claude-sonnet-4-20250514',
      messages: [
        { id: 's1', role: 'system', content: 'System tutor', timestamp: '2026-12-03T00:00:00Z' },
        { id: 'u1', role: 'user', content: 'Patch dt', timestamp: '2026-12-03T00:00:01Z' },
      ],
      tools: SAMPLE_TOOLS,
    });

    const [, init] = fetchSpy.mock.calls[0];
    const body = JSON.parse(String(init?.body));
    expect(body.system).toBe('System tutor');
    expect(body.tools[0].input_schema).toEqual(SAMPLE_TOOLS[0].parameters);

    expect(res.text).toBe('Inspecting CFL...');
    expect(res.toolCalls).toEqual([
      { id: 'toolu_01', name: 'scenario.patch', arguments: { dt: 0.4 } },
    ]);
    expect(res.usage).toEqual({ inputTokens: 210, outputTokens: 34 });
  });
});

describe('GitHub Models / Copilot Provider Adapter', () => {
  it('discovers models from /catalog/models and invokes /inference/chat/completions', async () => {
    const fetchSpy = vi
      .spyOn(globalThis, 'fetch')
      .mockResolvedValueOnce(
        mockJsonResponse([
          {
            id: 'openai/gpt-4.1',
            friendly_name: 'OpenAI GPT-4.1',
            publisher: 'OpenAI',
            limits: { max_input_tokens: 128000 },
          },
          {
            id: 'meta/llama-3.3-70b-instruct',
            friendly_name: 'Llama 3.3 70B',
            publisher: 'Meta',
          },
        ]),
      )
      .mockResolvedValueOnce(
        mockJsonResponse({
          choices: [
            {
              message: {
                content: 'Running via GitHub Models.',
                tool_calls: [
                  {
                    id: 'gh_call_1',
                    function: { name: 'scenario.patch', arguments: '{"dt":0.3}' },
                  },
                ],
              },
              finish_reason: 'tool_calls',
            },
          ],
        }),
      );

    const models = await githubCopilotProvider.listModels('ghp_test_token');
    expect(fetchSpy.mock.calls[0][0]).toBe('https://models.github.ai/catalog/models');
    expect(models[0].id).toBe('openai/gpt-4.1');
    expect(models[0].recommended).toBe(true);

    const completion = await githubCopilotProvider.complete({
      apiKey: 'ghp_test_token',
      model: 'openai/gpt-4.1',
      messages: [{ id: 'u1', role: 'user', content: 'Patch dt', timestamp: '2026-12-03T00:00:00Z' }],
      tools: SAMPLE_TOOLS,
    });
    expect(fetchSpy.mock.calls[1][0]).toBe('https://models.github.ai/inference/chat/completions');
    expect(completion.toolCalls[0]).toEqual({
      id: 'gh_call_1',
      name: 'scenario.patch',
      arguments: { dt: 0.3 },
    });
  });

  it('throws actionable ProviderCorsError with relay guidance when browser CORS blocks fetch', async () => {
    vi.spyOn(globalThis, 'fetch').mockRejectedValueOnce(new TypeError('Failed to fetch'));

    let caught: unknown;
    try {
      await githubCopilotProvider.listModels('ghp_test_token');
    } catch (err) {
      caught = err;
    }

    expect(caught).toBeInstanceOf(ProviderCorsError);
    const corsErr = caught as ProviderCorsError;
    expect(corsErr.isCorsError).toBe(true);
    expect(corsErr.providerId).toBe('github_models');
    expect(corsErr.suggestedRelayUrl).toBe('http://127.0.0.1:8787/github');
    expect(corsErr.message).toContain('npx shel-lab relay');
    expect(corsErr.message).toContain('CORS');
  });
});

describe('Custom OpenAI-Compatible Provider Adapter', () => {
  it('supports keyless local endpoints like Ollama with custom baseUrl', async () => {
    const fetchSpy = vi.spyOn(globalThis, 'fetch').mockResolvedValueOnce(
      mockJsonResponse({ data: [{ id: 'qwen2.5-coder:7b' }, { id: 'llama3.2' }] }),
    );

    const models = await openaiCompatibleProvider.listModels('', 'http://localhost:11434/v1/');
    expect(fetchSpy).toHaveBeenCalledWith(
      'http://localhost:11434/v1/models',
      expect.objectContaining({ method: 'GET', headers: {} }),
    );
    expect(models.map((m) => m.id)).toEqual(['llama3.2', 'qwen2.5-coder:7b']);
  });
});

describe('Gemini toolChoice=none closing debrief support', () => {
  it('sets toolConfig.functionCallingConfig.mode=NONE while preserving functionDeclarations', async () => {
    const fetchSpy = vi.spyOn(globalThis, 'fetch').mockResolvedValueOnce(
      mockJsonResponse({
        candidates: [
          {
            content: {
              role: 'model',
              parts: [{ text: 'Closing debrief ready.' }],
            },
            finishReason: 'STOP',
          },
        ],
      }),
    );

    const res = await geminiProvider.complete({
      apiKey: 'AIzaTestKey',
      model: 'gemini-flash-latest',
      messages: [
        { id: 'u1', role: 'user', content: 'Summarize run', timestamp: '2026-12-04T00:00:00Z' },
      ],
      tools: SAMPLE_TOOLS,
      toolChoice: 'none',
    });

    const sentBody = JSON.parse(String(fetchSpy.mock.calls[0][1]?.body)) as {
      tools?: Array<{ functionDeclarations?: unknown[] }>;
      toolConfig?: { functionCallingConfig?: { mode?: string } };
    };
    expect(sentBody.tools?.[0]?.functionDeclarations?.length).toBe(SAMPLE_TOOLS.length);
    expect(sentBody.toolConfig?.functionCallingConfig?.mode).toBe('NONE');
    expect(res.text).toBe('Closing debrief ready.');
  });

  it('sanitizes orphaned tool responses and bridges user turns after functionResponse for Gemini', async () => {
    const fetchSpy = vi.spyOn(globalThis, 'fetch').mockResolvedValueOnce(
      mockJsonResponse({
        candidates: [
          {
            content: { role: 'model', parts: [{ text: 'Handled cleanly.' }] },
            finishReason: 'STOP',
          },
        ],
      }),
    );

    await geminiProvider.complete({
      apiKey: 'AIzaTestKey',
      model: 'gemini-flash-latest',
      messages: [
        // Orphaned assistant functionCall + tool result at start of trimmed history (no preceding user turn)
        {
          id: 'a0',
          role: 'assistant',
          content: '',
          toolCalls: [{ id: 'orphan', name: 'telemetry.sampleTransect', arguments: {} }],
          timestamp: '2026-12-03T23:59:59Z',
        },
        {
          id: 't0',
          role: 'tool',
          toolName: 'telemetry.sampleTransect',
          toolCallId: 'orphan',
          content: '{"ok":true}',
          timestamp: '2026-12-04T00:00:00Z',
        },
        { id: 'u1', role: 'user', content: 'Run experiment', timestamp: '2026-12-04T00:00:01Z' },
        {
          id: 'a1',
          role: 'assistant',
          content: '',
          toolCalls: [{ id: 'c1', name: 'scenario.patch', arguments: { dt: 0.5 } }],
          timestamp: '2026-12-04T00:00:02Z',
        },
        {
          id: 't1',
          role: 'tool',
          toolName: 'scenario.patch',
          toolCallId: 'c1',
          content: '{"ok":true}',
          timestamp: '2026-12-04T00:00:03Z',
        },
        // Next user message directly after tool result (previous turn had no assistant text)
        {
          id: 'u2',
          role: 'user',
          content: 'Tell me how it performs',
          timestamp: '2026-12-04T00:00:04Z',
        },
      ],
      tools: SAMPLE_TOOLS,
    });

    const sentBody = JSON.parse(String(fetchSpy.mock.calls[0][1]?.body)) as {
      contents: Array<{ role: string; parts: Array<Record<string, unknown>> }>;
    };

    // Orphaned telemetry.sampleTransect must NOT appear
    expect(JSON.stringify(sentBody.contents)).not.toContain('telemetry.sampleTransect');
    // Turn sequence must be: user -> model(functionCall) -> user(functionResponse) -> model(bridge) -> user(text)
    expect(sentBody.contents.map((c) => c.role)).toEqual(['user', 'model', 'user', 'model', 'user']);
    expect(sentBody.contents[2].parts.every((p) => 'functionResponse' in p)).toBe(true);
    expect(sentBody.contents[4].parts[0]).toEqual({ text: 'Tell me how it performs' });
  });
});
