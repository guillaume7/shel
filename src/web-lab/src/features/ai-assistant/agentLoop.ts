/**
 * Bounded Multi-Step Tool-Calling Agent Orchestrator (`agentLoop.ts`).
 *
 * Connects any `AiProviderAdapter` to `ShelLabAiBridge` + `SecondBrainStore`:
 * - Injects live lab context + BM25 Second Brain Auto-RAG on every round
 * - Bounded execution (`maxToolRounds = 8`)
 * - Clean `AbortSignal` cancellation at every boundary
 * - Safe Mode confirmation hook for handles with `requiresConfirmation: true`
 * - Zero API key leakage in errors or tool payloads
 */

import type {
  AiHandleDescriptor,
  ShelLabAiBridge,
  SpotlightDirective,
} from '../../contracts/aiHandles';
import type {
  AiProviderAdapter,
  ChatTurnMessage,
  ProviderConfig,
  ProviderToolDeclaration,
  ToolCallRequest,
} from '../../contracts/aiProvider';
import type { BrainSearchHit, SecondBrainStore } from '../../contracts/secondBrain';
import { scrubSecret } from './providers/shared';
import { buildAutoRagHits, buildSystemPrompt } from './systemPrompt';

export interface ToolExecutionRecord {
  id: string;
  name: string;
  arguments: Record<string, unknown>;
  ok: boolean;
  result?: unknown;
  warnings?: string[];
  error?: string;
  durationMs: number;
  skipped?: boolean;
  spotlight?: SpotlightDirective;
}

export interface AgentLoopOptions {
  adapter: AiProviderAdapter;
  config: ProviderConfig;
  bridge: ShelLabAiBridge;
  brainStore?: SecondBrainStore | null;
  history: ChatTurnMessage[];
  userMessage: string;
  maxToolRounds?: number;
  safeMode?: boolean;
  signal?: AbortSignal;
  requestConfirmation?: (
    toolCall: ToolCallRequest,
    handle: AiHandleDescriptor,
  ) => Promise<boolean>;
  onMessagesUpdate?: (messages: ChatTurnMessage[]) => void;
  onStreamDelta?: (delta: string) => void;
  onToolExecution?: (record: ToolExecutionRecord) => void;
}

export interface AgentLoopResult {
  messages: ChatTurnMessage[];
  finalText: string;
  toolExecutions: ToolExecutionRecord[];
  roundsUsed: number;
  aborted: boolean;
  ragHits: BrainSearchHit[];
  error?: string;
}

const MAX_TOOL_RESULT_CHARS = 8_000;

function makeId(prefix: string): string {
  return `${prefix}_${Date.now()}_${Math.random().toString(36).slice(2, 8)}`;
}

function isAbortError(err: unknown, signal?: AbortSignal): boolean {
  if (signal?.aborted) return true;
  return err instanceof Error && err.name === 'AbortError';
}

function serializeToolResult(payload: unknown): string {
  try {
    const str = JSON.stringify(payload);
    if (str.length <= MAX_TOOL_RESULT_CHARS) return str;
    return `${str.slice(0, MAX_TOOL_RESULT_CHARS)}... [truncated ${str.length - MAX_TOOL_RESULT_CHARS} chars]`;
  } catch {
    return JSON.stringify({ ok: false, error: 'Unable to serialize tool result.' });
  }
}

function mapHandlesToTools(handles: AiHandleDescriptor[]): ProviderToolDeclaration[] {
  return handles.map((h) => ({
    name: h.name,
    description: h.description,
    parameters: h.parameters,
  }));
}

export async function runAgentLoop(options: AgentLoopOptions): Promise<AgentLoopResult> {
  const {
    adapter,
    config,
    bridge,
    brainStore,
    history,
    userMessage,
    maxToolRounds = 8,
    safeMode = false,
    signal,
    requestConfirmation,
    onMessagesUpdate,
    onStreamDelta,
    onToolExecution,
  } = options;

  const workingMessages: ChatTurnMessage[] = [
    ...history.filter((m) => m.role !== 'system'),
    {
      id: makeId('user'),
      role: 'user',
      content: userMessage,
      timestamp: new Date().toISOString(),
    },
  ];
  onMessagesUpdate?.([...workingMessages]);

  const toolExecutions: ToolExecutionRecord[] = [];
  let roundsUsed = 0;
  let finalText = '';

  if (signal?.aborted) {
    return {
      messages: workingMessages,
      finalText: '',
      toolExecutions,
      roundsUsed: 0,
      aborted: true,
      ragHits: [],
    };
  }

  const ragHits = await buildAutoRagHits(brainStore, userMessage, 4);

  if (signal?.aborted) {
    return {
      messages: workingMessages,
      finalText: '',
      toolExecutions,
      roundsUsed: 0,
      aborted: true,
      ragHits,
    };
  }

  try {
    while (roundsUsed < maxToolRounds) {
      if (signal?.aborted) {
        return {
          messages: workingMessages,
          finalText,
          toolExecutions,
          roundsUsed,
          aborted: true,
          ragHits,
        };
      }

      roundsUsed += 1;
      const snapshot = bridge.describe();
      const handles = bridge.listHandles();
      const handleMap = new Map<string, AiHandleDescriptor>(handles.map((h) => [h.name, h]));
      const tools = mapHandlesToTools(handles);

      const systemMsg: ChatTurnMessage = {
        id: 'system_live_context',
        role: 'system',
        content: buildSystemPrompt({ snapshot, ragHits, safeMode }),
        timestamp: new Date().toISOString(),
      };

      const completion = await adapter.complete({
        apiKey: config.apiKey,
        model: config.model,
        baseUrl: config.baseUrl,
        messages: [systemMsg, ...workingMessages],
        tools,
        signal,
        onTokenDelta: onStreamDelta,
      });

      if (signal?.aborted) {
        return {
          messages: workingMessages,
          finalText: completion.text || finalText,
          toolExecutions,
          roundsUsed,
          aborted: true,
          ragHits,
        };
      }

      const assistantMsg: ChatTurnMessage = {
        id: makeId('asst'),
        role: 'assistant',
        content: completion.text,
        timestamp: new Date().toISOString(),
        toolCalls: completion.toolCalls.length > 0 ? completion.toolCalls : undefined,
      };
      workingMessages.push(assistantMsg);
      onMessagesUpdate?.([...workingMessages]);

      if (completion.text) {
        finalText = completion.text;
      }

      if (completion.toolCalls.length === 0) {
        return {
          messages: workingMessages,
          finalText,
          toolExecutions,
          roundsUsed,
          aborted: false,
          ragHits,
        };
      }

      for (const toolCall of completion.toolCalls) {
        if (signal?.aborted) {
          return {
            messages: workingMessages,
            finalText,
            toolExecutions,
            roundsUsed,
            aborted: true,
            ragHits,
          };
        }

        const startedAt = Date.now();
        const descriptor = handleMap.get(toolCall.name);

        // Safe Mode confirmation gate for sensitive / state-mutating handles
        if (safeMode && descriptor?.requiresConfirmation) {
          let approved = false;
          if (requestConfirmation) {
            approved = await requestConfirmation(toolCall, descriptor);
          }

          if (signal?.aborted) {
            return {
              messages: workingMessages,
              finalText,
              toolExecutions,
              roundsUsed,
              aborted: true,
              ragHits,
            };
          }

          if (!approved) {
            const skippedRecord: ToolExecutionRecord = {
              id: toolCall.id,
              name: toolCall.name,
              arguments: toolCall.arguments,
              ok: false,
              skipped: true,
              error: 'Action skipped by user in Safe Mode.',
              durationMs: Date.now() - startedAt,
            };
            toolExecutions.push(skippedRecord);
            onToolExecution?.(skippedRecord);

            workingMessages.push({
              id: makeId('tool'),
              role: 'tool',
              content: serializeToolResult({
                ok: false,
                skipped: true,
                error: 'User declined this action in Safe Mode. Continue without executing it.',
              }),
              timestamp: new Date().toISOString(),
              toolCallId: toolCall.id,
              toolName: toolCall.name,
              toolOk: false,
            });
            onMessagesUpdate?.([...workingMessages]);
            continue;
          }
        }

        try {
          const result = await bridge.invoke(toolCall.name, toolCall.arguments);
          const durationMs = Date.now() - startedAt;

          const record: ToolExecutionRecord = {
            id: toolCall.id,
            name: toolCall.name,
            arguments: toolCall.arguments,
            ok: result.ok,
            result: result.data,
            warnings: result.warnings,
            error: result.error,
            durationMs,
            spotlight: result.spotlight,
          };
          toolExecutions.push(record);
          onToolExecution?.(record);

          workingMessages.push({
            id: makeId('tool'),
            role: 'tool',
            content: serializeToolResult(result),
            timestamp: new Date().toISOString(),
            toolCallId: toolCall.id,
            toolName: toolCall.name,
            toolOk: result.ok,
          });
          onMessagesUpdate?.([...workingMessages]);
        } catch (err) {
          const durationMs = Date.now() - startedAt;
          const safeErr = scrubSecret(
            err instanceof Error ? err.message : String(err),
            config.apiKey,
          );
          const failedRecord: ToolExecutionRecord = {
            id: toolCall.id,
            name: toolCall.name,
            arguments: toolCall.arguments,
            ok: false,
            error: safeErr,
            durationMs,
          };
          toolExecutions.push(failedRecord);
          onToolExecution?.(failedRecord);

          workingMessages.push({
            id: makeId('tool'),
            role: 'tool',
            content: serializeToolResult({ ok: false, error: safeErr }),
            timestamp: new Date().toISOString(),
            toolCallId: toolCall.id,
            toolName: toolCall.name,
            toolOk: false,
          });
          onMessagesUpdate?.([...workingMessages]);
        }
      }
    }

    // Bounded loop reached maxToolRounds — request a concise wrap-up without tools if not aborted
    if (!signal?.aborted) {
      const snapshot = bridge.describe();
      const wrapSystem: ChatTurnMessage = {
        id: 'system_live_context',
        role: 'system',
        content:
          buildSystemPrompt({ snapshot, ragHits, safeMode }) +
          '\n\nTool round budget reached. Summarize what you have done and observed clearly without calling additional tools.',
        timestamp: new Date().toISOString(),
      };
      const finalCompletion = await adapter.complete({
        apiKey: config.apiKey,
        model: config.model,
        baseUrl: config.baseUrl,
        messages: [wrapSystem, ...workingMessages],
        tools: [],
        signal,
        onTokenDelta: onStreamDelta,
      });
      if (finalCompletion.text) {
        finalText = finalCompletion.text;
        workingMessages.push({
          id: makeId('asst'),
          role: 'assistant',
          content: finalCompletion.text,
          timestamp: new Date().toISOString(),
        });
        onMessagesUpdate?.([...workingMessages]);
      }
    }

    return {
      messages: workingMessages,
      finalText,
      toolExecutions,
      roundsUsed,
      aborted: Boolean(signal?.aborted),
      ragHits,
    };
  } catch (err) {
    if (isAbortError(err, signal)) {
      return {
        messages: workingMessages,
        finalText,
        toolExecutions,
        roundsUsed,
        aborted: true,
        ragHits,
      };
    }

    const safeError = scrubSecret(
      err instanceof Error ? err.message : String(err),
      config.apiKey,
    );
    return {
      messages: workingMessages,
      finalText,
      toolExecutions,
      roundsUsed,
      aborted: false,
      ragHits,
      error: safeError,
    };
  }
}
