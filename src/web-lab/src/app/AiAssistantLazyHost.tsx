/**
 * Lazy-loaded host bundling Stream X4 (`AiAssistantDrawer`) with Stream X3 (`SecondBrainExplorer`)
 * so Vite splits the AI Assistant + Second Brain UI into an on-demand chunk.
 */

import { useCallback } from 'react';
import type { SecondBrainStore, ShelLabAiBridge } from '../contracts';
import { AiAssistantDrawer } from '../features/ai-assistant';
import { SecondBrainExplorer } from '../features/second-brain';
import { decodeScenarioFromUrlToken } from '../features/builder/serialization';

export interface AiAssistantLazyHostProps {
  bridge: ShelLabAiBridge;
  brainStore: SecondBrainStore;
  isOpen: boolean;
  onOpenChange: (open: boolean) => void;
}

export default function AiAssistantLazyHost({
  bridge,
  brainStore,
  isOpen,
  onOpenChange,
}: AiAssistantLazyHostProps) {
  const handleLoadScenarioHash = useCallback(
    (hash: string) => {
      const decoded = decodeScenarioFromUrlToken(hash);
      if (decoded.ok) {
        void bridge.invoke('scenario.patch', { patch: decoded.scenario });
        void bridge.invoke('lab.navigate', { tab: 'builder' });
      }
    },
    [bridge],
  );

  return (
    <AiAssistantDrawer
      bridge={bridge}
      brainStore={brainStore}
      isOpen={isOpen}
      onOpenChange={onOpenChange}
      renderBrainExplorer={() => (
        <SecondBrainExplorer
          store={brainStore}
          onLoadScenarioHash={handleLoadScenarioHash}
        />
      )}
    />
  );
}
