/**
 * GitHub Models / GitHub Copilot BYOK Adapter with CORS-safe Relay Guidance.
 *
 * - Default base URL: https://models.github.ai
 * - Dynamic model discovery: GET /catalog/models
 * - Chat + native tool calling: POST /inference/chat/completions
 * - If direct browser fetch fails due to CORS, throws a structured `ProviderCorsError`
 *   guiding the user to configure a Custom Relay Base URL (e.g. `npx shel-lab relay`).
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

const DEFAULT_BASE_URL = 'https://models.github.ai';
const SUGGESTED_RELAY_URL = 'http://127.0.0.1:8787/github';

interface GitHubCatalogModel {
  id?: string;
  name?: string;
  friendly_name?: string;
  publisher?: string;
  limits?: {
    max_input_tokens?: number;
  };
  capabilities?: string[];
}

function resolveCatalogUrl(base: string): string {
  if (base.endsWith('/v1')) return `${base}/models`;
  return `${base}/catalog/models`;
}

function resolveInferenceUrl(base: string): string {
  if (base.endsWith('/v1') || base.endsWith('/inference')) {
    return `${base}/chat/completions`;
  }
  return `${base}/inference/chat/completions`;
}

function githubCorsGuidanceMessage(action: string): string {
  return (
    `Direct browser ${action} to GitHub Models was blocked by browser CORS policy. ` +
    `Paste a Custom Relay Base URL (for example "${SUGGESTED_RELAY_URL}" via \`npx shel-lab relay\` ` +
    `or your own Cloudflare Worker proxy) in BYOK Setup, or switch to a native-CORS provider (Gemini, OpenAI, or Anthropic).`
  );
}

function githubPriorityScore(id: string): number {
  const lower = id.toLowerCase();
  if (lower.includes('gpt-4.1') && !lower.includes('nano')) return 100;
  if (lower.includes('gpt-4o') && !lower.includes('mini')) return 95;
  if (lower.includes('claude') && lower.includes('sonnet')) return 94;
  if (lower.includes('o4-mini') || lower.includes('o3')) return 90;
  if (lower.includes('gpt-4o-mini') || lower.includes('gpt-4.1-mini')) return 85;
  if (lower.includes('llama') || lower.includes('deepseek')) return 75;
  return 50;
}

export const githubCopilotProvider: AiProviderAdapter = {
  id: 'github_models',
  displayName: 'GitHub Models / Copilot',
  defaultBaseUrl: DEFAULT_BASE_URL,
  keyPlaceholder: 'ghp_... or github_pat_...',
  docsUrl: 'https://github.com/settings/tokens',
  supportsDirectBrowserCors: 'conditional_relay',

  async listModels(apiKey: string, baseUrl?: string): Promise<ModelDescriptor[]> {
    const key = apiKey.trim();
    if (!key) {
      throw new Error('Please enter your GitHub Models / Copilot token before discovering models.');
    }

    const base = normalizeBaseUrl(baseUrl, DEFAULT_BASE_URL);
    const url = resolveCatalogUrl(base);

    let response: Response;
    try {
      response = await fetch(url, {
        method: 'GET',
        headers: {
          Accept: 'application/vnd.github+json',
          Authorization: `Bearer ${key}`,
          'X-GitHub-Api-Version': '2022-11-28',
        },
      });
    } catch (err) {
      if (isLikelyCorsOrNetworkError(err)) {
        throw new ProviderCorsError(
          'github_models',
          githubCorsGuidanceMessage('model discovery'),
          SUGGESTED_RELAY_URL,
        );
      }
      throw new Error(
        scrubSecret(
          `Failed to reach GitHub Models catalog: ${err instanceof Error ? err.message : String(err)}`,
          key,
        ),
      );
    }

    if (!response.ok) {
      const detail = await readSafeErrorMessage(response, key);
      throw new Error(`GitHub Models discovery failed (${response.status}): ${detail}`);
    }

    const raw = (await response.json()) as
      | GitHubCatalogModel[]
      | { data?: GitHubCatalogModel[]; models?: GitHubCatalogModel[] };

    const list: GitHubCatalogModel[] = Array.isArray(raw)
      ? raw
      : Array.isArray(raw.data)
        ? raw.data
        : Array.isArray(raw.models)
          ? raw.models
          : [];

    return list
      .filter((m) => Boolean(m.id || m.name))
      .map((m) => {
        const id = m.id ?? m.name ?? '';
        const friendly = m.friendly_name || m.name || id;
        const label = m.publisher && !friendly.includes(m.publisher)
          ? `${friendly} (${id})`
          : friendly === id
            ? id
            : `${friendly} (${id})`;
        return {
          id,
          label,
          provider: 'github_models' as const,
          supportsTools: !m.capabilities || m.capabilities.includes('tool-calling') || m.capabilities.includes('streaming') || m.capabilities.length === 0,
          contextWindow: m.limits?.max_input_tokens,
          recommended: githubPriorityScore(id) >= 90,
        };
      })
      .sort((a, b) => {
        const diff = githubPriorityScore(b.id) - githubPriorityScore(a.id);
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
      throw new Error('GitHub Models / Copilot token is required.');
    }

    const base = normalizeBaseUrl(baseUrl, DEFAULT_BASE_URL);
    const url = resolveInferenceUrl(base);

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
          Accept: 'application/vnd.github+json',
          Authorization: `Bearer ${key}`,
          'X-GitHub-Api-Version': '2022-11-28',
        },
        body: JSON.stringify(payload),
        signal,
      });
    } catch (err) {
      if (err instanceof Error && err.name === 'AbortError') throw err;
      if (isLikelyCorsOrNetworkError(err)) {
        throw new ProviderCorsError(
          'github_models',
          githubCorsGuidanceMessage('chat completion'),
          SUGGESTED_RELAY_URL,
        );
      }
      throw new Error(
        scrubSecret(
          `GitHub Models request failed: ${err instanceof Error ? err.message : String(err)}`,
          key,
        ),
      );
    }

    if (!response.ok) {
      const detail = await readSafeErrorMessage(response, key);
      throw new Error(`GitHub Models completion failed (${response.status}): ${detail}`);
    }

    return parseOpenAiChatResponse(response, onTokenDelta);
  },
};
