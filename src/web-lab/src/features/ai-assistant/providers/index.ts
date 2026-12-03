/**
 * Registry of all client-side BYOK LLM provider adapters.
 */

import type { AiProviderAdapter, ProviderId } from '../../../contracts/aiProvider';
import { anthropicProvider } from './anthropicProvider';
import { geminiProvider, sanitizeGeminiSchema } from './geminiProvider';
import { githubCopilotProvider } from './githubCopilotProvider';
import { openaiCompatibleProvider } from './openaiCompatibleProvider';
import { openaiProvider } from './openaiProvider';
import { ProviderCorsError, scrubSecret } from './shared';

export const PROVIDER_ADAPTERS: Record<ProviderId, AiProviderAdapter> = {
  gemini: geminiProvider,
  openai: openaiProvider,
  anthropic: anthropicProvider,
  github_models: githubCopilotProvider,
  openai_compatible: openaiCompatibleProvider,
};

export const PROVIDER_LIST: AiProviderAdapter[] = [
  geminiProvider,
  openaiProvider,
  anthropicProvider,
  githubCopilotProvider,
  openaiCompatibleProvider,
];

export function getProviderAdapter(providerId: ProviderId): AiProviderAdapter {
  const adapter = PROVIDER_ADAPTERS[providerId];
  if (!adapter) {
    throw new Error(`Unsupported AI provider: ${String(providerId)}`);
  }
  return adapter;
}

export {
  geminiProvider,
  openaiProvider,
  anthropicProvider,
  githubCopilotProvider,
  openaiCompatibleProvider,
  sanitizeGeminiSchema,
  ProviderCorsError,
  scrubSecret,
};
