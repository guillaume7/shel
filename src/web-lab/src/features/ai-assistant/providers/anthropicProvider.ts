/**
 * Anthropic Claude REST API BYOK Adapter (native browser CORS via header).
 *
 * Uses `anthropic-dangerous-direct-browser-access: true` and `anthropic-version: 2023-06-01`.
 * - Dynamic model discovery: GET /v1/models
 * - Chat + native tool calling: POST /v1/messages (`tools` / `tool_use` / `tool_result`)
 */

import type {
  AiProviderAdapter,
  ChatTurnMessage,
  ModelDescriptor,
  ProviderCompletionResponse,
  ToolCallRequest,
} from '../../../contracts/aiProvider';
import {
  normalizeBaseUrl,
  readSafeErrorMessage,
  safeJsonParseObject,
  scrubSecret,
} from './shared';

const DEFAULT_BASE_URL = 'https://api.anthropic.com/v1';
const ANTHROPIC_VERSION = '2023-06-01';

interface AnthropicModelItem {
  id?: string;
  display_name?: string;
  created_at?: string;
}

interface AnthropicContentBlock {
  type: 'text' | 'tool_use' | 'tool_result';
  text?: string;
  id?: string;
  name?: string;
  input?: Record<string, unknown>;
  tool_use_id?: string;
  content?: string;
  is_error?: boolean;
}

interface AnthropicMessagesResponse {
  content?: AnthropicContentBlock[];
  stop_reason?: string;
  usage?: {
    input_tokens?: number;
    output_tokens?: number;
  };
}

function buildAnthropicHeaders(apiKey: string, includeContentType = true): Record<string, string> {
  const headers: Record<string, string> = {
    'x-api-key': apiKey,
    'anthropic-version': ANTHROPIC_VERSION,
    'anthropic-dangerous-direct-browser-access': 'true',
  };
  if (includeContentType) {
    headers['content-type'] = 'application/json';
  }
  return headers;
}

function mapMessagesToAnthropic(messages: ChatTurnMessage[]): {
  system?: string;
  anthropicMessages: Array<{ role: 'user' | 'assistant'; content: string | AnthropicContentBlock[] }>;
} {
  const systemParts: string[] = [];
  const anthropicMessages: Array<{
    role: 'user' | 'assistant';
    content: string | AnthropicContentBlock[];
  }> = [];

  for (const msg of messages) {
    if (msg.role === 'system') {
      if (msg.content.trim()) systemParts.push(msg.content);
      continue;
    }

    if (msg.role === 'user') {
      const last = anthropicMessages[anthropicMessages.length - 1];
      if (last && last.role === 'user' && Array.isArray(last.content)) {
        last.content.push({ type: 'text', text: msg.content });
      } else if (last && last.role === 'user' && typeof last.content === 'string') {
        last.content = `${last.content}\n\n${msg.content}`;
      } else {
        anthropicMessages.push({ role: 'user', content: msg.content });
      }
      continue;
    }

    if (msg.role === 'assistant') {
      const blocks: AnthropicContentBlock[] = [];
      if (msg.content.trim()) {
        blocks.push({ type: 'text', text: msg.content });
      }
      if (msg.toolCalls && msg.toolCalls.length > 0) {
        for (const tc of msg.toolCalls) {
          blocks.push({
            type: 'tool_use',
            id: tc.id,
            name: tc.name,
            input: tc.arguments ?? {},
          });
        }
      }
      anthropicMessages.push({
        role: 'assistant',
        content: blocks.length > 0 ? blocks : msg.content,
      });
      continue;
    }

    if (msg.role === 'tool') {
      const resultBlock: AnthropicContentBlock = {
        type: 'tool_result',
        tool_use_id: msg.toolCallId ?? `tool_${msg.id}`,
        content: msg.content,
        is_error: msg.toolOk === false,
      };
      const last = anthropicMessages[anthropicMessages.length - 1];
      if (last && last.role === 'user' && Array.isArray(last.content)) {
        last.content.push(resultBlock);
      } else {
        anthropicMessages.push({ role: 'user', content: [resultBlock] });
      }
    }
  }

  return {
    system: systemParts.length > 0 ? systemParts.join('\n\n') : undefined,
    anthropicMessages,
  };
}

export const anthropicProvider: AiProviderAdapter = {
  id: 'anthropic',
  displayName: 'Anthropic Claude',
  defaultBaseUrl: DEFAULT_BASE_URL,
  keyPlaceholder: 'sk-ant-...',
  docsUrl: 'https://console.anthropic.com/settings/keys',
  supportsDirectBrowserCors: 'native',

  async listModels(apiKey: string, baseUrl?: string): Promise<ModelDescriptor[]> {
    const key = apiKey.trim();
    if (!key) {
      throw new Error('Please enter your Anthropic API key before discovering models.');
    }

    const base = normalizeBaseUrl(baseUrl, DEFAULT_BASE_URL);
    const url = `${base}/models`;

    let response: Response;
    try {
      response = await fetch(url, {
        method: 'GET',
        headers: buildAnthropicHeaders(key, false),
      });
    } catch (err) {
      throw new Error(
        scrubSecret(
          `Failed to reach Anthropic API: ${err instanceof Error ? err.message : String(err)}`,
          key,
        ),
      );
    }

    if (!response.ok) {
      const detail = await readSafeErrorMessage(response, key);
      throw new Error(`Anthropic model discovery failed (${response.status}): ${detail}`);
    }

    const json = (await response.json()) as { data?: AnthropicModelItem[] };
    const items = Array.isArray(json.data) ? json.data : [];

    const sorted = [...items]
      .filter((m): m is AnthropicModelItem & { id: string } => Boolean(m.id))
      .sort((a, b) => {
        const ta = a.created_at ? Date.parse(a.created_at) : 0;
        const tb = b.created_at ? Date.parse(b.created_at) : 0;
        if (tb !== ta) return tb - ta;
        return b.id.localeCompare(a.id);
      });

    return sorted.map((m, idx) => ({
      id: m.id,
      label: m.display_name ? `${m.display_name} (${m.id})` : m.id,
      provider: 'anthropic' as const,
      supportsTools: true,
      recommended: idx < 2 || m.id.includes('sonnet'),
    }));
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
      throw new Error('Anthropic API key is required.');
    }

    const base = normalizeBaseUrl(baseUrl, DEFAULT_BASE_URL);
    const url = `${base}/messages`;

    const { system, anthropicMessages } = mapMessagesToAnthropic(messages);

    const payload: Record<string, unknown> = {
      model,
      max_tokens: 4096,
      messages: anthropicMessages,
    };

    if (system) {
      payload.system = system;
    }

    if (tools.length > 0) {
      payload.tools = tools.map((tool) => ({
        name: tool.name,
        description: tool.description,
        input_schema: tool.parameters,
      }));
      if (toolChoice === 'none') {
        payload.tool_choice = { type: 'none' };
      }
    }

    let response: Response;
    try {
      response = await fetch(url, {
        method: 'POST',
        headers: buildAnthropicHeaders(key, true),
        body: JSON.stringify(payload),
        signal,
      });
    } catch (err) {
      if (err instanceof Error && err.name === 'AbortError') throw err;
      throw new Error(
        scrubSecret(
          `Anthropic completion request failed: ${err instanceof Error ? err.message : String(err)}`,
          key,
        ),
      );
    }

    if (!response.ok) {
      const detail = await readSafeErrorMessage(response, key);
      throw new Error(`Anthropic completion failed (${response.status}): ${detail}`);
    }

    const json = (await response.json()) as AnthropicMessagesResponse;
    const blocks = Array.isArray(json.content) ? json.content : [];

    let text = '';
    const toolCalls: ToolCallRequest[] = [];

    for (const block of blocks) {
      if (block.type === 'text' && block.text) {
        text += block.text;
      } else if (block.type === 'tool_use' && block.name) {
        toolCalls.push({
          id: block.id || `claude_call_${toolCalls.length}_${Date.now()}`,
          name: block.name,
          arguments: safeJsonParseObject(block.input),
        });
      }
    }

    if (text && onTokenDelta) {
      onTokenDelta(text);
    }

    return {
      text,
      toolCalls,
      usage: json.usage
        ? {
            inputTokens: json.usage.input_tokens,
            outputTokens: json.usage.output_tokens,
          }
        : undefined,
      finishReason: json.stop_reason,
    };
  },
};
