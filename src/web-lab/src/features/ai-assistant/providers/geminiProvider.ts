/**
 * Google Gemini REST API BYOK Adapter (native browser CORS).
 *
 * - Dynamic model discovery: GET /v1beta/models?key=...
 * - Chat + native function calling: POST /v1beta/models/{model}:generateContent?key=...
 */

import type { JsonSchema } from '../../../contracts/aiHandles';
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

const DEFAULT_BASE_URL = 'https://generativelanguage.googleapis.com/v1beta';

interface GeminiModelItem {
  name?: string;
  displayName?: string;
  supportedGenerationMethods?: string[];
  inputTokenLimit?: number;
}

interface GeminiPart {
  text?: string;
  thought?: boolean;
  thoughtSignature?: string;
  thought_signature?: string;
  functionCall?: {
    name?: string;
    args?: Record<string, unknown>;
  };
  functionResponse?: {
    name: string;
    response: Record<string, unknown>;
  };
}

/** Official Gemini API sentinel for legacy/cross-provider tool calls that lack a captured thoughtSignature. */
const GEMINI_SKIP_THOUGHT_SIGNATURE = 'skip_thought_signature_validator';

interface GeminiGenerateContentResponse {
  candidates?: Array<{
    content?: {
      role?: string;
      parts?: GeminiPart[];
    };
    finishReason?: string;
  }>;
  usageMetadata?: {
    promptTokenCount?: number;
    candidatesTokenCount?: number;
  };
}

/**
 * Sanitizes a standard JSON Schema into the subset accepted by Gemini's
 * `functionDeclarations.parameters` API (strips `additionalProperties`,
 * converts `type` to Gemini uppercase OpenAPI types, and ensures `enum`
 * entries are strings or folded into description).
 */
export function sanitizeGeminiSchema(schema: JsonSchema): Record<string, unknown> {
  const typeMap: Record<JsonSchema['type'], string> = {
    object: 'OBJECT',
    string: 'STRING',
    number: 'NUMBER',
    integer: 'INTEGER',
    boolean: 'BOOLEAN',
    array: 'ARRAY',
  };

  const out: Record<string, unknown> = {
    type: typeMap[schema.type] ?? 'OBJECT',
  };

  let description = schema.description ?? '';

  if (Array.isArray(schema.enum) && schema.enum.length > 0) {
    if (schema.type === 'string') {
      out.enum = schema.enum.map((v) => String(v));
    } else {
      const allowed = schema.enum.join(', ');
      description = description
        ? `${description} (allowed values: ${allowed})`
        : `Allowed values: ${allowed}`;
    }
  }

  if (typeof schema.minimum === 'number' || typeof schema.maximum === 'number') {
    const bounds = [
      typeof schema.minimum === 'number' ? `min=${schema.minimum}` : '',
      typeof schema.maximum === 'number' ? `max=${schema.maximum}` : '',
    ]
      .filter(Boolean)
      .join(', ');
    description = description ? `${description} [${bounds}]` : `[${bounds}]`;
  }

  if (description) {
    out.description = description;
  }

  if (schema.type === 'array') {
    out.items = schema.items ? sanitizeGeminiSchema(schema.items) : { type: 'STRING' };
  }

  if (schema.type === 'object') {
    const cleanProps: Record<string, Record<string, unknown>> = {};
    if (schema.properties) {
      for (const [key, propSchema] of Object.entries(schema.properties)) {
        cleanProps[key] = sanitizeGeminiSchema(propSchema);
      }
    }
    if (Object.keys(cleanProps).length > 0) {
      out.properties = cleanProps;
    }
    if (Array.isArray(schema.required) && schema.required.length > 0) {
      const validReq = schema.required.filter((reqKey) => reqKey in cleanProps);
      if (validReq.length > 0) {
        out.required = validReq;
      }
    }
  }

  return out;
}

function modelPriorityScore(modelId: string): number {
  const id = modelId.toLowerCase();
  if (id.includes('gemini-3') && id.includes('pro')) return 110;
  if (id.includes('gemini-3') && id.includes('flash')) return 105;
  if (id.includes('gemini-3')) return 102;
  if (id.includes('gemini-2.5-pro')) return 100;
  if (id.includes('gemini-2.5-flash') && !id.includes('lite')) return 95;
  if (id.includes('gemini-2.5-flash-lite')) return 88;
  if (id.includes('gemini-2.5')) return 85;
  if (id.includes('gemini-2.0-flash') && !id.includes('lite')) return 80;
  if (id.includes('gemini-2.0')) return 75;
  if (id.includes('gemini-1.5-pro')) return 60;
  if (id.includes('gemini-1.5-flash')) return 55;
  if (id.includes('gemini')) return 40;
  return 10;
}

function mapMessagesToGemini(messages: ChatTurnMessage[]): {
  systemInstruction?: { parts: Array<{ text: string }> };
  contents: Array<{ role: 'user' | 'model'; parts: GeminiPart[] }>;
} {
  const systemTexts: string[] = [];
  const contents: Array<{ role: 'user' | 'model'; parts: GeminiPart[] }> = [];

  // Pre-scan non-system messages so we can check whether a model functionCall turn
  // is actually followed by tool responses (protecting against aborted/trimmed histories).
  const nonSystem = messages.filter((m) => {
    if (m.role === 'system') {
      if (m.content.trim()) systemTexts.push(m.content);
      return false;
    }
    return true;
  });

  for (let i = 0; i < nonSystem.length; i += 1) {
    const msg = nonSystem[i];

    if (msg.role === 'user') {
      const last = contents[contents.length - 1];
      const lastHasFnResp = Boolean(last?.parts.some((p) => Boolean(p.functionResponse)));
      if (last && last.role === 'user' && !lastHasFnResp) {
        last.parts.push({ text: msg.content });
      } else {
        if (last && last.role === 'user' && lastHasFnResp) {
          // Gemini requires a model turn between a functionResponse turn and a new user text turn.
          contents.push({ role: 'model', parts: [{ text: 'Tool execution completed.' }] });
        }
        contents.push({ role: 'user', parts: [{ text: msg.content }] });
      }
      continue;
    }

    if (msg.role === 'assistant') {
      // Gemini requires conversations (and especially functionCall turns) to begin with a user turn.
      if (contents.length === 0) {
        continue;
      }
      const last = contents[contents.length - 1];
      const lastHasFnCall = Boolean(last?.parts.some((p) => Boolean(p.functionCall)));
      const prevIsUser =
        last?.role === 'user' ||
        (last?.role === 'model' &&
          !lastHasFnCall &&
          contents.length >= 2 &&
          contents[contents.length - 2].role === 'user');

      const parts: GeminiPart[] = [];
      if (msg.content.trim()) {
        parts.push({ text: msg.content });
      }
      const nextMsg = nonSystem[i + 1];
      const hasFollowingToolResult = nextMsg?.role === 'tool';
      if (msg.toolCalls && msg.toolCalls.length > 0 && hasFollowingToolResult && prevIsUser) {
        const hasAnySignature = msg.toolCalls.some((tc) => Boolean(tc.thoughtSignature));
        for (let idx = 0; idx < msg.toolCalls.length; idx += 1) {
          const tc = msg.toolCalls[idx];
          const sig =
            tc.thoughtSignature ??
            (!hasAnySignature && idx === 0 ? GEMINI_SKIP_THOUGHT_SIGNATURE : undefined);
          const callPart: GeminiPart = {
            functionCall: {
              name: tc.name,
              args: tc.arguments ?? {},
            },
          };
          if (sig) {
            callPart.thoughtSignature = sig;
          }
          parts.push(callPart);
        }
      }
      if (parts.length === 0) {
        continue;
      }
      if (last && last.role === 'model' && !lastHasFnCall) {
        last.parts.push(...parts);
      } else if (last && last.role === 'model' && lastHasFnCall) {
        // Cannot place a model turn directly after a model(functionCall) turn
        continue;
      } else {
        contents.push({ role: 'model', parts });
      }
      continue;
    }

    if (msg.role === 'tool') {
      const last = contents[contents.length - 1];
      const followsModelFnCall = Boolean(
        last && last.role === 'model' && last.parts.some((p) => Boolean(p.functionCall)),
      );
      const continuesFnRespBatch = Boolean(
        last && last.role === 'user' && last.parts.every((p) => Boolean(p.functionResponse)),
      );

      // Skip orphaned tool responses (e.g. after chat history truncation or interrupted turns)
      // because Gemini rejects any functionResponse not immediately after a functionCall turn.
      if (!followsModelFnCall && !continuesFnRespBatch) {
        continue;
      }

      const parsed = safeJsonParseObject(msg.content);
      const responsePart: GeminiPart = {
        functionResponse: {
          name: msg.toolName ?? 'tool_result',
          response: parsed,
        },
      };
      if (continuesFnRespBatch && last) {
        last.parts.push(responsePart);
      } else {
        contents.push({ role: 'user', parts: [responsePart] });
      }
    }
  }

  return {
    systemInstruction:
      systemTexts.length > 0
        ? { parts: [{ text: systemTexts.join('\n\n') }] }
        : undefined,
    contents,
  };
}

export const geminiProvider: AiProviderAdapter = {
  id: 'gemini',
  displayName: 'Google Gemini',
  defaultBaseUrl: DEFAULT_BASE_URL,
  keyPlaceholder: 'AIza...',
  docsUrl: 'https://aistudio.google.com/apikey',
  supportsDirectBrowserCors: 'native',

  async listModels(apiKey: string, baseUrl?: string): Promise<ModelDescriptor[]> {
    const key = apiKey.trim();
    if (!key) {
      throw new Error('Please enter your Google Gemini API key before discovering models.');
    }

    const base = normalizeBaseUrl(baseUrl, DEFAULT_BASE_URL);
    const url = `${base}/models?key=${encodeURIComponent(key)}`;

    let response: Response;
    try {
      response = await fetch(url, { method: 'GET' });
    } catch (err) {
      throw new Error(
        scrubSecret(
          `Failed to reach Google Gemini API: ${err instanceof Error ? err.message : String(err)}`,
          key,
        ),
      );
    }

    if (!response.ok) {
      const detail = await readSafeErrorMessage(response, key);
      throw new Error(`Gemini model discovery failed (${response.status}): ${detail}`);
    }

    const data = (await response.json()) as { models?: GeminiModelItem[] };
    const rawModels = Array.isArray(data.models) ? data.models : [];

    const descriptors: ModelDescriptor[] = rawModels
      .filter((m) => {
        const methods = m.supportedGenerationMethods ?? [];
        const id = (m.name ?? '').replace(/^models\//, '');
        if (!id || !methods.includes('generateContent')) return false;
        if (id.includes('embedding') || id.includes('aqa') || id.includes('imagen')) return false;
        return true;
      })
      .map((m) => {
        const id = (m.name ?? '').replace(/^models\//, '');
        const score = modelPriorityScore(id);
        return {
          id,
          label: m.displayName ? `${m.displayName} (${id})` : id,
          provider: 'gemini' as const,
          supportsTools: true,
          contextWindow: m.inputTokenLimit,
          recommended: score >= 90,
        };
      })
      .sort((a, b) => {
        const diff = modelPriorityScore(b.id) - modelPriorityScore(a.id);
        return diff !== 0 ? diff : a.id.localeCompare(b.id);
      });

    return descriptors;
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
      throw new Error('Google Gemini API key is required.');
    }

    const base = normalizeBaseUrl(baseUrl, DEFAULT_BASE_URL);
    const cleanModel = model.replace(/^models\//, '');
    const url = `${base}/models/${encodeURIComponent(cleanModel)}:generateContent?key=${encodeURIComponent(key)}`;

    const { systemInstruction, contents } = mapMessagesToGemini(messages);

    const body: Record<string, unknown> = {
      contents,
    };

    if (systemInstruction) {
      body.systemInstruction = systemInstruction;
    }

    if (tools.length > 0) {
      body.tools = [
        {
          functionDeclarations: tools.map((tool) => ({
            name: tool.name,
            description: tool.description,
            parameters: sanitizeGeminiSchema(tool.parameters),
          })),
        },
      ];
      if (toolChoice === 'none') {
        body.toolConfig = {
          functionCallingConfig: {
            mode: 'NONE',
          },
        };
      }
    }

    let response: Response;
    try {
      response = await fetch(url, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify(body),
        signal,
      });
    } catch (err) {
      if (err instanceof Error && err.name === 'AbortError') throw err;
      throw new Error(
        scrubSecret(
          `Google Gemini request failed: ${err instanceof Error ? err.message : String(err)}`,
          key,
        ),
      );
    }

    if (!response.ok) {
      const detail = await readSafeErrorMessage(response, key);
      throw new Error(`Gemini completion failed (${response.status}): ${detail}`);
    }

    const json = (await response.json()) as GeminiGenerateContentResponse;
    const candidate = json.candidates?.[0];
    const parts = candidate?.content?.parts ?? [];

    let text = '';
    const toolCalls: ToolCallRequest[] = [];
    let pendingThoughtSignature: string | undefined;

    for (let i = 0; i < parts.length; i += 1) {
      const part = parts[i];
      const partSig = part.thoughtSignature ?? part.thought_signature;
      if (part.thought) {
        if (partSig) pendingThoughtSignature = partSig;
        continue;
      }
      if (typeof part.text === 'string' && part.text.length > 0) {
        text += part.text;
        if (partSig) pendingThoughtSignature = partSig;
      }
      if (part.functionCall && part.functionCall.name) {
        const sig = partSig ?? pendingThoughtSignature;
        if (sig) pendingThoughtSignature = undefined;
        toolCalls.push({
          id: `gemini_call_${i}_${Date.now()}`,
          name: part.functionCall.name,
          arguments: safeJsonParseObject(part.functionCall.args),
          ...(sig ? { thoughtSignature: sig } : {}),
        });
      }
    }

    if (text && onTokenDelta) {
      onTokenDelta(text);
    }

    return {
      text,
      toolCalls,
      usage: json.usageMetadata
        ? {
            inputTokens: json.usageMetadata.promptTokenCount,
            outputTokens: json.usageMetadata.candidatesTokenCount,
          }
        : undefined,
      finishReason: candidate?.finishReason,
    };
  },
};
