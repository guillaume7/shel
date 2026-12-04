/**
 * Generic Custom OpenAI-Compatible BYOK Adapter.
 *
 * Works with local Ollama (`http://localhost:11434/v1`), LM Studio (`http://localhost:1234/v1`),
 * OpenRouter (`https://openrouter.ai/api/v1`), vLLM, or self-hosted `shel-lab relay` proxies.
 */

import type {
  AiProviderAdapter,
  ModelDescriptor,
  ProviderCompletionResponse,
} from '../../../contracts/aiProvider';
import {
  isLikelyCorsOrNetworkError,
  mapMessagesToOpenAi,
  mapToolsToOpenAi,
  normalizeBaseUrl,
  parseOpenAiChatResponse,
  ProviderCorsError,
  readSafeErrorMessage,
  scrubSecret,
} from './shared';

const DEFAULT_BASE_URL = 'http://localhost:11434/v1';

export const openaiCompatibleProvider: AiProviderAdapter = {
  id: 'openai_compatible',
  displayName: 'Custom OpenAI-Compatible',
  defaultBaseUrl: DEFAULT_BASE_URL,
  keyPlaceholder: 'Optional API key (leave blank for local Ollama / LM Studio)',
  docsUrl: 'https://openrouter.ai/keys',
  supportsDirectBrowserCors: 'conditional_relay',

  async listModels(apiKey: string, baseUrl?: string): Promise<ModelDescriptor[]> {
    const key = apiKey.trim();
    const base = normalizeBaseUrl(baseUrl, DEFAULT_BASE_URL);
    const url = `${base}/models`;

    const headers: Record<string, string> = {};
    if (key) {
      headers.Authorization = `Bearer ${key}`;
    }

    let response: Response;
    try {
      response = await fetch(url, { method: 'GET', headers });
    } catch (err) {
      if (isLikelyCorsOrNetworkError(err)) {
        throw new ProviderCorsError(
          'openai_compatible',
          `Could not reach ${base}/models from the browser (CORS or server offline). ` +
            `For Ollama set OLLAMA_ORIGINS="*", or run \`npx shel-lab relay\` as a local CORS bridge.`,
          base,
        );
      }
      throw new Error(
        scrubSecret(
          `Custom endpoint model discovery failed: ${err instanceof Error ? err.message : String(err)}`,
          key,
        ),
      );
    }

    if (!response.ok) {
      const detail = await readSafeErrorMessage(response, key);
      throw new Error(`Custom endpoint discovery failed (${response.status}): ${detail}`);
    }

    const json = (await response.json()) as {
      data?: Array<{ id?: string; name?: string; context_length?: number }>;
      models?: Array<{ id?: string; name?: string; context_length?: number }>;
    };
    const items = Array.isArray(json.data)
      ? json.data
      : Array.isArray(json.models)
        ? json.models
        : [];

    return items
      .filter((m) => Boolean(m.id || m.name))
      .map((m) => {
        const id = m.id ?? m.name ?? '';
        return {
          id,
          label: m.name && m.name !== id ? `${m.name} (${id})` : id,
          provider: 'openai_compatible' as const,
          supportsTools: true,
          contextWindow: typeof m.context_length === 'number' ? m.context_length : undefined,
        };
      })
      .sort((a, b) => a.id.localeCompare(b.id));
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
    const base = normalizeBaseUrl(baseUrl, DEFAULT_BASE_URL);
    const url = `${base}/chat/completions`;

    const headers: Record<string, string> = {
      'Content-Type': 'application/json',
    };
    if (key) {
      headers.Authorization = `Bearer ${key}`;
    }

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
        headers,
        body: JSON.stringify(payload),
        signal,
      });
    } catch (err) {
      if (err instanceof Error && err.name === 'AbortError') throw err;
      if (isLikelyCorsOrNetworkError(err)) {
        throw new ProviderCorsError(
          'openai_compatible',
          `Could not reach ${url} (CORS or server offline). Verify the server is running and allows browser origin requests.`,
          base,
        );
      }
      throw new Error(
        scrubSecret(
          `Custom endpoint request failed: ${err instanceof Error ? err.message : String(err)}`,
          key,
        ),
      );
    }

    if (!response.ok) {
      const detail = await readSafeErrorMessage(response, key);
      throw new Error(`Custom endpoint completion failed (${response.status}): ${detail}`);
    }

    return parseOpenAiChatResponse(response, onTokenDelta);
  },
};
