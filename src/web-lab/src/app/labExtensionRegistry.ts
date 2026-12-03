/**
 * Shared Extension Registry for Wave 2.5 (AI Agency) and Waves 3 & 4 (A1-A4, B1-B4).
 *
 * Allows independent feature modules to register workspace tabs, Live Lab drawers,
 * preset packs, bathymetry tools, AI handles, and Second Brain tutorial seed notes
 * without colliding on App.tsx.
 */

import type { ComponentType } from 'react';
import type { AiHandleDefinition, BrainNoteUpsertInput, ScenarioConfig } from '../contracts';

export interface WorkspaceTabExtension {
  id: string;
  label: string;
  badge?: string;
  domHandle: string;
  component: ComponentType;
}

export interface LiveLabDrawerExtension {
  id: string;
  label: string;
  badge?: string;
  component: ComponentType;
}

export interface PresetPackExtension {
  id: string;
  label: string;
  presets: ScenarioConfig[];
}

export interface BathymetrySourceExtension {
  id: string;
  label: string;
  component: ComponentType<{
    scenario: ScenarioConfig;
    onApplyScenario: (next: ScenarioConfig) => void;
  }>;
}

export interface LabExtensionRegistry {
  registerWorkspaceTab(ext: WorkspaceTabExtension): () => void;
  listWorkspaceTabs(): WorkspaceTabExtension[];
  registerLiveLabDrawer(ext: LiveLabDrawerExtension): () => void;
  listLiveLabDrawers(): LiveLabDrawerExtension[];
  registerPresetPack(pack: PresetPackExtension): () => void;
  listPresetPacks(): PresetPackExtension[];
  registerBathymetrySourceTool(ext: BathymetrySourceExtension): () => void;
  listBathymetrySourceTools(): BathymetrySourceExtension[];
  registerAiHandle(def: AiHandleDefinition): () => void;
  listAiHandles(): AiHandleDefinition[];
  registerTutorialSeedNotes(notes: BrainNoteUpsertInput[]): () => void;
  listTutorialSeedNotes(): BrainNoteUpsertInput[];
  subscribe(listener: () => void): () => void;
}

export function createLabExtensionRegistry(): LabExtensionRegistry {
  const tabs = new Map<string, WorkspaceTabExtension>();
  const drawers = new Map<string, LiveLabDrawerExtension>();
  const presetPacks = new Map<string, PresetPackExtension>();
  const bathyTools = new Map<string, BathymetrySourceExtension>();
  const aiHandles = new Map<string, AiHandleDefinition>();
  const seedNotes = new Map<string, BrainNoteUpsertInput>();
  const listeners = new Set<() => void>();

  const notify = () => {
    for (const fn of listeners) {
      fn();
    }
  };

  return {
    registerWorkspaceTab(ext) {
      tabs.set(ext.id, ext);
      notify();
      return () => {
        tabs.delete(ext.id);
        notify();
      };
    },
    listWorkspaceTabs: () => Array.from(tabs.values()),

    registerLiveLabDrawer(ext) {
      drawers.set(ext.id, ext);
      notify();
      return () => {
        drawers.delete(ext.id);
        notify();
      };
    },
    listLiveLabDrawers: () => Array.from(drawers.values()),

    registerPresetPack(pack) {
      presetPacks.set(pack.id, pack);
      notify();
      return () => {
        presetPacks.delete(pack.id);
        notify();
      };
    },
    listPresetPacks: () => Array.from(presetPacks.values()),

    registerBathymetrySourceTool(ext) {
      bathyTools.set(ext.id, ext);
      notify();
      return () => {
        bathyTools.delete(ext.id);
        notify();
      };
    },
    listBathymetrySourceTools: () => Array.from(bathyTools.values()),

    registerAiHandle(def) {
      aiHandles.set(def.name, def);
      notify();
      return () => {
        aiHandles.delete(def.name);
        notify();
      };
    },
    listAiHandles: () => Array.from(aiHandles.values()),

    registerTutorialSeedNotes(notes) {
      for (const n of notes) {
        seedNotes.set(n.id, n);
      }
      notify();
      return () => {
        for (const n of notes) {
          seedNotes.delete(n.id);
        }
        notify();
      };
    },
    listTutorialSeedNotes: () => Array.from(seedNotes.values()),

    subscribe(listener) {
      listeners.add(listener);
      return () => {
        listeners.delete(listener);
      };
    },
  };
}

export const labExtensionRegistry = createLabExtensionRegistry();
