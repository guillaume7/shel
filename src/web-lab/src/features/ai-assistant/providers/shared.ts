/**
 * Shared client-side BYOK provider utilities.
 *
 * Strictly zero key leakage: any error message returned to callers scrubs the API key.
 */

import type { ChatTurnMessage, ProviderId, ProviderToolDeclaration, ToolCallRequest } from '../../../contracts/aiProvider';

export class ProviderCorsError extends Error {
  readonly isCorsError = true;
  readonly providerId: ProviderId;
  readonly suggestedRelayUrl: string;

  constructor(providerId: ProviderId, message: string, suggestedRelayUrl = 'http://127.0.0.1:8787/github') {
    super(message);
    this.name = 'ProviderCorsError';
    this.providerId = providerId;
    this.suggestedRelayUrl = suggestedRelayUrl;
  }
}

export function isLikelyCorsOrNetworkError(err: unknown): boolean {
  if (!(err instanceof Error)) return false;
  if (err.name === 'AbortError') return false;
  if (err instanceof TypeError) return true;
  const msg = err.message.toLowerCase();
  return (
    msg.includes('failed to fetch') ||
    msg.includes('networkerror') ||
    msg.includes('load failed') ||
    msg.includes('cors') ||
    msg.includes('network request failed')
  );
}

export function scrubSecret(text: string, secret?: string): string {
  if (!secret || secret.trim().length < 4) return text;
  const trimmed = secret.trim();
  const escaped = trimmed.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
  return text.replace(new RegExp(escaped, 'g'), '[REDACTED_KEY]');
}

export function normalizeBaseUrl(baseUrl: string | undefined, fallback: string): string {
  const raw = (baseUrl ?? '').trim() || fallback;
  return raw.replace(/\/+$/, '');
}

export async function readSafeErrorMessage(response: Response, apiKey?: string): Promise<string> {
  try {
    const text = await response.text();
    const cleaned = scrubSecret(text, apiKey);
    try {
      const parsed = JSON.parse(cleaned) as {
        error?: { message?: string } | string;
        message?: string;
      };
      if (typeof parsed.error === 'string' && parsed.error) return parsed.error;
      if (parsed.error && typeof parsed.error === 'object' && parsed.error.message) {
        return parsed.error.message;
      }
      if (typeof parsed.message === 'string' && parsed.message) return parsed.message;
    } catch {
      // Plain text error body
    }
    return cleaned.slice(0, 400) || `HTTP ${response.status} ${response.statusText}`;
  } catch {
    return `HTTP ${response.status} ${response.statusText}`;
  }
}

export function safeJsonParseObject(raw: string | Record<string, unknown> | undefined): Record<string, unknown> {
  if (!raw) return {};
  if (typeof raw === 'object' && !Array.isArray(raw)) return raw;
  if (typeof raw !== 'string') return {};
  try {
    const parsed = JSON.parse(raw);
    if (parsed && typeof parsed === 'object' && !Array.isArray(parsed)) {
      return parsed as Record<string, unknown>;
    }
    return { value: parsed };
  } catch {
    return { _raw: raw };
  }
}

/**
 * Shared OpenAI-format chat completion message mapper.
 * Used by OpenAI, GitHub Models, and Custom OpenAI-Compatible providers.
 */
export function mapMessagesToOpenAi(messages: ChatTurnMessage[]): Array<Record<string, unknown>> {
  return messages.map((msg) => {
    if (msg.role === 'tool') {
      return {
        role: 'tool',
        tool_call_id: msg.toolCallId ?? `call_${msg.id}`,
        name: msg.toolName,
        content: msg.content,
      };
    }

    if (msg.role === 'assistant' && msg.toolCalls && msg.toolCalls.length > 0) {
      return {
        role: 'assistant',
        content: msg.content || null,
        tool_calls: msg.toolCalls.map((tc) => ({
          id: tc.id,
          type: 'function',
          function: {
            name: tc.name,
            arguments: JSON.stringify(tc.arguments ?? {}),
          },
        })),
      };
    }

    return {
      role: msg.role,
      content: msg.content,
    };
  });
}

export function mapToolsToOpenAi(tools: ProviderToolDeclaration[]): Array<Record<string, unknown>> {
  return tools.map((tool) => ({
    type: 'function',
    function: {
      name: tool.name,
      description: tool.description,
      parameters: tool.parameters,
    },
  }));
}

interface OpenAiToolCallDelta {
  index?: number;
  id?: string;
  function?: {
    name?: string;
    arguments?: string;
  };
}

interface OpenAiChatResponseBody {
  choices?: Array<{
    message?: {
      content?: string | null;
      tool_calls?: Array<{
        id?: string;
        function?: {
          name?: string;
          arguments?: string;
        };
      }>;
    };
    delta?: {
      content?: string | null;
      tool_calls?: OpenAiToolCallDelta[];
    };
    finish_reason?: string | null;
  }>;
  usage?: {
    prompt_tokens?: number;
    completion_tokens?: number;
  };
}

/**
 * Parses either an SSE stream or a standard JSON body from an OpenAI-compatible
 * `/chat/completions` endpoint, accumulating streamed text and tool call deltas.
 */
export async function parseOpenAiChatResponse(
  response: Response,
  onTokenDelta?: (delta: string) => void,
): Promise<{
  text: string;
  toolCalls: ToolCallRequest[];
  usage?: { inputTokens?: number; outputTokens?: number };
  finishReason?: string;
}> {
  const contentType = response.headers?.get?.('content-type') ?? '';
  const isSse = contentType.includes('text/event-stream') && Boolean(response.body);

  if (!isSse) {
    const json = (await response.json()) as OpenAiChatResponseBody;
    const choice = json.choices?.[0];
    const text = choice?.message?.content ?? '';
    if (text && onTokenDelta) {
      onTokenDelta(text);
    }
    const toolCalls: ToolCallRequest[] = (choice?.message?.tool_calls ?? []).map((tc, idx) => ({
      id: tc.id || `call_${idx}_${Date.now()}`,
      name: tc.function?.name ?? '',
      arguments: safeJsonParseObject(tc.function?.arguments),
    })).filter((tc) => tc.name.length > 0);

    return {
      text,
      toolCalls,
      usage: json.usage
        ? {
            inputTokens: json.usage.prompt_tokens,
            outputTokens: json.usage.completion_tokens,
          }
        : undefined,
      finishReason: choice?.finish_reason ?? undefined,
    };
  }

  // Parse SSE stream
  const reader = response.body!.getReader();
  const decoder = new TextDecoder();
  let buffer = '';
  let text = '';
  let finishReason: string | undefined;
  let usage: { inputTokens?: number; outputTokens?: number } | undefined;

  const toolAcc = new Map<number, { id: string; name: string; argsRaw: string }>();

  const processLine = (line: string) => {
    const trimmed = line.trim();
    if (!trimmed.startsWith('data:')) return;
    const payload = trimmed.slice(5).trim();
    if (!payload || payload === '[DONE]') return;

    try {
      const chunk = JSON.parse(payload) as OpenAiChatResponseBody;
      if (chunk.usage) {
        usage = {
          inputTokens: chunk.usage.prompt_tokens,
          outputTokens: chunk.usage.completion_tokens,
        };
      }
      const choice = chunk.choices?.[0];
      if (!choice) return;
      if (choice.finish_reason) {
        finishReason = choice.finish_reason;
      }
      const deltaText = choice.delta?.content;
      if (deltaText) {
        text += deltaText;
        onTokenDelta?.(deltaText);
      }
      const deltaTools = choice.delta?.tool_calls;
      if (Array.isArray(deltaTools)) {
        for (const dt of deltaTools) {
          const idx = dt.index ?? 0;
          const existing = toolAcc.get(idx) ?? {
            id: dt.id || `call_${idx}_${Date.now()}`,
            name: '',
            argsRaw: '',
          };
          if (dt.id) existing.id = dt.id;
          if (dt.function?.name) existing.name += dt.function.name;
          if (dt.function?.arguments) existing.argsRaw += dt.function.arguments;
          toolAcc.set(idx, existing);
        }
      }
    } catch {
      // Ignore partial or non-JSON SSE keep-alive lines
    }
  };

  try {
    while (true) {
      const { value, done } = await reader.read();
      if (done) break;
      buffer += decoder.decode(value, { stream: true });
      const lines = buffer.split('\n');
      buffer = lines.pop() ?? '';
      for (const line of lines) {
        processLine(line);
      }
    }
    if (buffer.trim()) {
      processLine(buffer);
    }
  } finally {
    reader.releaseLock();
  }

  const toolCalls: ToolCallRequest[] = Array.from(toolAcc.entries())
    .sort(([a], [b]) => a - b)
    .map(([, item]) => ({
      id: item.id,
      name: item.name,
      arguments: safeJsonParseObject(item.argsRaw),
    }))
    .filter((tc) => tc.name.length > 0);

  return { text, toolCalls, usage, finishReason };
}
