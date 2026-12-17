import { BookmarkPlus, Camera, GraduationCap, Sparkles, Tag, X } from 'lucide-react';
import { useEffect, useState } from 'react';
import type { ScenarioConfig } from '../../contracts';
import { TOPIC_FILTERS, type AtlasTopic } from './atlasCatalog';
import {
  generatePresetAutoMetadata,
  saveUserPreset,
  updateUserPreset,
  type LiveSnapshotContext,
  type UserSavedPreset,
} from './userPresetsStore';

export interface SavePresetModalProps {
  open: boolean;
  scenario: ScenarioConfig;
  /** Optional existing user preset being edited from Experiment Atlas */
  editingPreset?: UserSavedPreset | null;
  /** Live PNG preview captured from 2D Map or 2DV X–Z Hero canvas */
  initialThumbnailDataUrl?: string;
  /** Optional live step / simulation time / active field label for auto-description */
  liveContext?: LiveSnapshotContext;
  /** Callback to re-capture a fresh PNG frame from the live 2D canvas */
  onRecapturePng?: () => Promise<string | undefined>;
  onSaved: (preset: UserSavedPreset) => void;
  onClose: () => void;
}

const EDITABLE_TOPICS = TOPIC_FILTERS.filter((t) => t.id !== 'all') as Array<{
  id: Exclude<AtlasTopic, 'all'>;
  label: string;
}>;

export function SavePresetModal({
  open,
  scenario,
  editingPreset,
  initialThumbnailDataUrl,
  liveContext,
  onRecapturePng,
  onSaved,
  onClose,
}: SavePresetModalProps) {
  const [title, setTitle] = useState('');
  const [code, setCode] = useState('MY-LAB');
  const [topic, setTopic] = useState<Exclude<AtlasTopic, 'all'>>('waves-rotation');
  const [description, setDescription] = useState('');
  const [teaches, setTeaches] = useState('');
  const [tagsText, setTagsText] = useState('');
  const [thumbnailDataUrl, setThumbnailDataUrl] = useState<string | undefined>(undefined);
  const [recapturing, setRecapturing] = useState(false);

  useEffect(() => {
    if (!open) return;
    if (editingPreset) {
      setTitle(editingPreset.title);
      setCode(editingPreset.code);
      setTopic(editingPreset.topic);
      setDescription(editingPreset.description);
      setTeaches(editingPreset.teaches);
      setTagsText(editingPreset.tags.join(', '));
      setThumbnailDataUrl(editingPreset.thumbnailDataUrl);
    } else {
      const auto = generatePresetAutoMetadata(scenario, liveContext);
      setTitle(auto.title);
      setCode(auto.code);
      setTopic(auto.topic);
      setDescription(auto.description);
      setTeaches(auto.teaches);
      setTagsText(auto.tags.join(', '));
      setThumbnailDataUrl(initialThumbnailDataUrl);
    }
  }, [open, editingPreset, scenario, initialThumbnailDataUrl, liveContext]);

  if (!open) return null;

  const handleAutoFill = () => {
    const auto = generatePresetAutoMetadata(scenario, liveContext);
    setTitle(auto.title);
    setCode(auto.code);
    setTopic(auto.topic);
    setDescription(auto.description);
    setTeaches(auto.teaches);
    setTagsText(auto.tags.join(', '));
  };

  const handleRecapture = async () => {
    if (!onRecapturePng) return;
    setRecapturing(true);
    try {
      const next = await onRecapturePng();
      if (next) setThumbnailDataUrl(next);
    } finally {
      setRecapturing(false);
    }
  };

  const handleSubmit = (e: React.FormEvent) => {
    e.preventDefault();
    const parsedTags = tagsText
      .split(',')
      .map((s) => s.trim())
      .filter(Boolean);

    const saved = editingPreset
      ? updateUserPreset(editingPreset.id, {
          title,
          code,
          topic,
          description,
          teaches,
          tags: parsedTags,
          thumbnailDataUrl,
        })
      : saveUserPreset({
          title,
          code,
          topic,
          description,
          teaches,
          tags: parsedTags,
          thumbnailDataUrl,
          scenario,
        });

    if (saved) {
      onSaved(saved);
      onClose();
    }
  };

  return (
    <div
      className="fixed inset-0 z-50 flex items-center justify-center bg-slate-950/80 p-3 backdrop-blur-sm"
      role="dialog"
      aria-modal="true"
      aria-label={editingPreset ? 'Edit Saved Preset' : 'Save Model to Presets Library'}
      data-testid="save-preset-modal"
    >
      <div className="flex max-h-[92vh] w-full max-w-2xl flex-col overflow-hidden rounded-xl border border-cyan-500/35 bg-slate-900 shadow-2xl">
        {/* Header */}
        <div className="flex items-center justify-between border-b border-slate-800 px-4 py-3">
          <div className="flex items-center gap-2">
            <BookmarkPlus className="h-4 w-4 text-cyan-400" />
            <div>
              <h3 className="text-sm font-bold text-white">
                {editingPreset ? 'Edit Saved Experiment Metadata' : 'Save Model to Presets Library'}
              </h3>
              <p className="text-[11px] text-slate-400">
                Auto-filled from live model parameters — edit &amp; enrich before adding to Experiment Atlas.
              </p>
            </div>
          </div>
          <button
            type="button"
            onClick={onClose}
            aria-label="Close save preset modal"
            className="rounded-md p-1 text-slate-400 hover:bg-slate-800 hover:text-white"
          >
            <X className="h-4 w-4" />
          </button>
        </div>

        {/* Form */}
        <form onSubmit={handleSubmit} className="flex min-h-0 flex-1 flex-col">
          <div className="min-h-0 flex-1 space-y-3.5 overflow-y-auto p-4">
            {/* Live Captured PNG Preview Banner */}
            <div className="grid grid-cols-1 gap-3 sm:grid-cols-12">
              <div className="sm:col-span-5">
                <div className="relative aspect-[2/1] w-full overflow-hidden rounded-lg border border-slate-700 bg-slate-950">
                  {thumbnailDataUrl ? (
                    <img
                      src={thumbnailDataUrl}
                      alt="Captured 2D simulation snapshot"
                      data-testid="save-preset-png-preview"
                      className="h-full w-full object-contain"
                    />
                  ) : (
                    <div className="flex h-full w-full flex-col items-center justify-center gap-1 text-[11px] text-slate-500">
                      <Camera className="h-5 w-5" />
                      <span>No live frame captured</span>
                    </div>
                  )}
                  <span className="absolute left-1.5 top-1.5 rounded bg-slate-950/85 px-1.5 py-0.5 font-mono text-[9px] font-semibold text-cyan-300">
                    LIVE PNG PREVIEW
                  </span>
                </div>
                <div className="mt-1.5 flex items-center justify-between gap-1.5">
                  {onRecapturePng && (
                    <button
                      type="button"
                      onClick={() => void handleRecapture()}
                      disabled={recapturing}
                      className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-800 px-2 py-1 text-[10.5px] text-slate-200 hover:bg-slate-700"
                    >
                      <Camera className="h-3 w-3 text-cyan-400" />
                      {recapturing ? 'Capturing...' : 'Recapture Frame'}
                    </button>
                  )}
                  <button
                    type="button"
                    onClick={handleAutoFill}
                    data-testid="save-preset-autofill-btn"
                    className="inline-flex items-center gap-1 rounded border border-amber-500/35 bg-amber-500/10 px-2 py-1 text-[10.5px] text-amber-200 hover:bg-amber-500/20"
                    title="Re-generate title, description, tags, and starter Teaches note from model parameters"
                  >
                    <Sparkles className="h-3 w-3" />
                    Auto-Fill
                  </button>
                </div>
              </div>

              <div className="space-y-2.5 sm:col-span-7">
                <div>
                  <label className="mb-1 block text-[11px] font-semibold text-slate-300">
                    Experiment Title
                  </label>
                  <input
                    type="text"
                    required
                    value={title}
                    onChange={(e) => setTitle(e.target.value)}
                    data-testid="save-preset-title-input"
                    className="w-full rounded-md border border-slate-700 bg-slate-950 px-2.5 py-1.5 text-xs text-white focus:border-cyan-500 focus:outline-none"
                  />
                </div>
                <div className="grid grid-cols-2 gap-2">
                  <div>
                    <label className="mb-1 block text-[11px] font-semibold text-slate-300">
                      Badge Code
                    </label>
                    <input
                      type="text"
                      maxLength={12}
                      value={code}
                      onChange={(e) => setCode(e.target.value)}
                      data-testid="save-preset-code-input"
                      className="w-full rounded-md border border-slate-700 bg-slate-950 px-2.5 py-1.5 font-mono text-xs uppercase text-cyan-200 focus:border-cyan-500 focus:outline-none"
                    />
                  </div>
                  <div>
                    <label className="mb-1 block text-[11px] font-semibold text-slate-300">
                      GFD Topic
                    </label>
                    <select
                      value={topic}
                      onChange={(e) => setTopic(e.target.value as Exclude<AtlasTopic, 'all'>)}
                      data-testid="save-preset-topic-select"
                      className="w-full rounded-md border border-slate-700 bg-slate-950 px-2 py-1.5 text-xs text-slate-100 focus:border-cyan-500 focus:outline-none"
                    >
                      {EDITABLE_TOPICS.map((t) => (
                        <option key={t.id} value={t.id}>
                          {t.label}
                        </option>
                      ))}
                    </select>
                  </div>
                </div>
                <div>
                  <label className="mb-1 flex items-center gap-1 text-[11px] font-semibold text-slate-300">
                    <Tag className="h-3 w-3 text-emerald-400" />
                    Auto-Generated Parameter Tags (comma-separated)
                  </label>
                  <input
                    type="text"
                    value={tagsText}
                    onChange={(e) => setTagsText(e.target.value)}
                    data-testid="save-preset-tags-input"
                    className="w-full rounded-md border border-slate-700 bg-slate-950 px-2.5 py-1.5 font-mono text-[11px] text-emerald-200 focus:border-cyan-500 focus:outline-none"
                  />
                </div>
              </div>
            </div>

            {/* Highlighted "What This Experiment Teaches..." Editor */}
            <div className="rounded-lg border border-cyan-500/35 bg-cyan-950/20 p-3">
              <label className="mb-1.5 flex items-center gap-1.5 text-[11px] font-bold uppercase tracking-wider text-cyan-300">
                <GraduationCap className="h-4 w-4" />
                What This Experiment Teaches...
              </label>
              <textarea
                rows={3}
                value={teaches}
                onChange={(e) => setTeaches(e.target.value)}
                data-testid="save-preset-teaches-input"
                placeholder="Explain the physical or numerical GFD concept this run demonstrates..."
                className="w-full rounded-md border border-cyan-500/30 bg-slate-950/90 px-2.5 py-1.5 text-xs leading-relaxed text-slate-100 placeholder:text-slate-500 focus:border-cyan-400 focus:outline-none"
              />
            </div>

            {/* Auto-Generated Scientific Description */}
            <div>
              <label className="mb-1 block text-[11px] font-semibold uppercase tracking-wider text-slate-400">
                Experimental Setup &amp; Parameter Description
              </label>
              <textarea
                rows={3}
                value={description}
                onChange={(e) => setDescription(e.target.value)}
                data-testid="save-preset-description-input"
                className="w-full rounded-md border border-slate-700 bg-slate-950 px-2.5 py-1.5 text-xs leading-relaxed text-slate-200 focus:border-cyan-500 focus:outline-none"
              />
            </div>
          </div>

          {/* Footer CTAs */}
          <div className="flex items-center justify-end gap-2 border-t border-slate-800 bg-slate-950/90 px-4 py-3">
            <button
              type="button"
              onClick={onClose}
              className="rounded-md border border-slate-700 bg-slate-800 px-3 py-1.5 text-xs font-medium text-slate-300 hover:bg-slate-700"
            >
              Cancel
            </button>
            <button
              type="submit"
              data-testid="save-preset-submit-btn"
              className="inline-flex items-center gap-1.5 rounded-md bg-cyan-600 px-4 py-1.5 text-xs font-bold text-white shadow hover:bg-cyan-500"
            >
              <BookmarkPlus className="h-3.5 w-3.5" />
              {editingPreset ? 'Save Changes' : 'Add to Presets Library'}
            </button>
          </div>
        </form>
      </div>
    </div>
  );
}
