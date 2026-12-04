/**
 * Frozen Wave 2.5 BYOK Multi-Provider Contract (`shel-ai-provider/v1`).
 *
 * 100% client-side BYOK: API keys stay strictly in browser sessionStorage / localStorage
 * and are sent only to the user-selected provider endpoint.
 */

import type { JsonSchema } from './aiHandles';

export type ProviderId =
  | 'gemini'
  | 'openai'
  | 'anthropic'
  | 'github_models'
  | 'openai_compatible';

export interface ProviderConfig {
  provider: ProviderId;
  apiKey: string;
  model: string;
  /** Optional override for self-hosted proxy, Ollama, LM Studio, or `shel-lab relay` */
  baseUrl?: string;
  storageMode: 'session' | 'local';
}

export interface ModelDescriptor {
  id: string;
  label: string;
  provider: ProviderId;
  supportsTools: boolean;
  contextWindow?: number;
  recommended?: boolean;
}

export interface ToolCallRequest {
  id: string;
  name: string;
  arguments: Record<string, unknown>;
  /** Opaque provider thought signature (required by Gemini 2.5/3 thinking models on multi-turn tool calls). */
  thoughtSignature?: string;
}

export interface ChatTurnMessage {
  id: string;
  role: 'system' | 'user' | 'assistant' | 'tool';
  content: string;
  timestamp: string;
  toolCalls?: ToolCallRequest[];
  toolCallId?: string;
  toolName?: string;
  toolOk?: boolean;
}

export interface ProviderToolDeclaration {
  name: string;
  description: string;
  parameters: JsonSchema;
}

export interface ProviderCompletionResponse {
  text: string;
  toolCalls: ToolCallRequest[];
  usage?: { inputTokens?: number; outputTokens?: number };
  finishReason?: string;
}

export interface AiProviderAdapter {
  readonly id: ProviderId;
  readonly displayName: string;
  readonly defaultBaseUrl: string;
  readonly keyPlaceholder: string;
  readonly docsUrl: string;
  readonly supportsDirectBrowserCors: 'native' | 'conditional_relay';
  /** Dynamically query the provider API using the user's token to list available models */
  listModels(apiKey: string, baseUrl?: string): Promise<ModelDescriptor[]>;
  /** Execute one chat completion turn with JSON-Schema tool declarations */
  complete(params: {
    apiKey: string;
    model: string;
    baseUrl?: string;
    messages: ChatTurnMessage[];
    tools: ProviderToolDeclaration[];
    /** `'none'` keeps tool schemas valid for prior tool history while forcing a text-only response. */
    toolChoice?: 'auto' | 'none';
    signal?: AbortSignal;
    onTokenDelta?: (delta: string) => void;
  }): Promise<ProviderCompletionResponse>;
}
