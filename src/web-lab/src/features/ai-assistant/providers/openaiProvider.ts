/**
 * OpenAI / Codex REST API BYOK Adapter (native browser CORS).
 *
 * - Dynamic model discovery: GET /v1/models
 * - Chat + native tool calling: POST /v1/chat/completions (supports SSE streaming & JSON)
 */

import type {
  AiProviderAdapter,
  ModelDescriptor,
  ProviderCompletionResponse,
} from '../../../contracts/aiProvider';
import {
  mapMessagesToOpenAi,
  mapToolsToOpenAi,
  normalizeBaseUrl,
  parseOpenAiChatResponse,
  readSafeErrorMessage,
  scrubSecret,
} from './shared';

const DEFAULT_BASE_URL = 'https://api.openai.com/v1';

const EXCLUDED_MODEL_SUBSTRINGS = [
  'embedding',
  'tts',
  'whisper',
  'dall-e',
  'moderation',
  'audio',
  'realtime',
  'transcribe',
  'image',
  'sora',
  'babbage',
  'davinci',
];

function isChatOrCodexModel(id: string): boolean {
  const lower = id.toLowerCase();
  if (EXCLUDED_MODEL_SUBSTRINGS.some((s) => lower.includes(s))) return false;
  return (
    lower.startsWith('gpt-') ||
    lower.startsWith('o1') ||
    lower.startsWith('o3') ||
    lower.startsWith('o4') ||
    lower.startsWith('codex') ||
    lower.startsWith('chatgpt-')
  );
}

function openAiPriorityScore(id: string): number {
  const lower = id.toLowerCase();
  if (lower === 'gpt-4.1') return 100;
  if (lower === 'gpt-4o') return 96;
  if (lower === 'o4-mini') return 94;
  if (lower === 'gpt-4.1-mini') return 92;
  if (lower.startsWith('codex')) return 90;
  if (lower.startsWith('o3')) return 88;
  if (lower.startsWith('gpt-5')) return 102;
  if (lower.startsWith('gpt-4.1')) return 86;
  if (lower.startsWith('gpt-4o-mini')) return 84;
  if (lower.startsWith('gpt-4o')) return 82;
  if (lower.startsWith('o1')) return 75;
  if (lower.startsWith('gpt-4')) return 70;
  return 50;
}

export const openaiProvider: AiProviderAdapter = {
  id: 'openai',
  displayName: 'OpenAI / Codex',
  defaultBaseUrl: DEFAULT_BASE_URL,
  keyPlaceholder: 'sk-...',
  docsUrl: 'https://platform.openai.com/api-keys',
  supportsDirectBrowserCors: 'native',

  async listModels(apiKey: string, baseUrl?: string): Promise<ModelDescriptor[]> {
    const key = apiKey.trim();
    if (!key) {
      throw new Error('Please enter your OpenAI API key before discovering models.');
    }

    const base = normalizeBaseUrl(baseUrl, DEFAULT_BASE_URL);
    const url = `${base}/models`;

    let response: Response;
    try {
      response = await fetch(url, {
        method: 'GET',
        headers: {
          Authorization: `Bearer ${key}`,
        },
      });
    } catch (err) {
      throw new Error(
        scrubSecret(
          `Failed to reach OpenAI API: ${err instanceof Error ? err.message : String(err)}`,
          key,
        ),
      );
    }

    if (!response.ok) {
      const detail = await readSafeErrorMessage(response, key);
      throw new Error(`OpenAI model discovery failed (${response.status}): ${detail}`);
    }

    const json = (await response.json()) as {
      data?: Array<{ id?: string; created?: number }>;
    };
    const items = Array.isArray(json.data) ? json.data : [];

    return items
      .filter((m): m is { id: string; created?: number } => Boolean(m.id && isChatOrCodexModel(m.id)))
      .map((m) => ({
        id: m.id,
        label: m.id,
        provider: 'openai' as const,
        supportsTools: true,
        recommended: openAiPriorityScore(m.id) >= 90,
      }))
      .sort((a, b) => {
        const diff = openAiPriorityScore(b.id) - openAiPriorityScore(a.id);
        return diff !== 0 ? diff : a.id.localeCompare(b.id);
      });
  },

  async complete({
    apiKey,
    model,
    baseUrl,
    messages,
    tools,
    toolChoice,
    signal,
    onTokenDelta,
  }): Promise<ProviderCompletionResponse> {
    const key = apiKey.trim();
    if (!key) {
      throw new Error('OpenAI API key is required.');
    }

    const base = normalizeBaseUrl(baseUrl, DEFAULT_BASE_URL);
    const url = `${base}/chat/completions`;

    const payload: Record<string, unknown> = {
      model,
      messages: mapMessagesToOpenAi(messages),
    };

    if (tools.length > 0) {
      payload.tools = mapToolsToOpenAi(tools);
      payload.tool_choice = toolChoice === 'none' ? 'none' : 'auto';
    }

    if (onTokenDelta) {
      payload.stream = true;
    }

    let response: Response;
    try {
      response = await fetch(url, {
        method: 'POST',
        headers: {
          'Content-Type': 'application/json',
          Authorization: `Bearer ${key}`,
        },
        body: JSON.stringify(payload),
        signal,
      });
    } catch (err) {
      if (err instanceof Error && err.name === 'AbortError') throw err;
      throw new Error(
        scrubSecret(
          `OpenAI completion request failed: ${err instanceof Error ? err.message : String(err)}`,
          key,
        ),
      );
    }

    if (!response.ok) {
      const detail = await readSafeErrorMessage(response, key);
      throw new Error(`OpenAI completion failed (${response.status}): ${detail}`);
    }

    return parseOpenAiChatResponse(response, onTokenDelta);
  },
};
