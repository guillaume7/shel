import type { BrainNoteCategory } from '../../contracts';

/**
 * Normalize a note ID or [[wikilink]] target into a canonical lowercase slug path.
 * Examples:
 * - "Tutorial/Live Lab Space.md" -> "tutorial/live-lab-space"
 * - "science/shallow-water-equations#continuity|SWE" -> "science/shallow-water-equations"
 */
export function normalizeNoteSlug(raw: string): string {
  const withoutAlias = raw.split('|')[0] ?? raw;
  const withoutAnchor = withoutAlias.split('#')[0] ?? withoutAlias;
  const trimmed = withoutAnchor
    .trim()
    .replace(/\\/g, '/')
    .replace(/^\/+|\/+$/g, '')
    .replace(/\.md$/i, '');

  if (!trimmed) return '';

  return trimmed
    .split('/')
    .map((segment) =>
      segment
        .trim()
        .toLowerCase()
        .replace(/[^a-z0-9_-]+/g, '-')
        .replace(/-+/g, '-')
        .replace(/^-+|-+$/g, ''),
    )
    .filter(Boolean)
    .join('/');
}

/**
 * Generate a canonical slug ID from a note title and category.
 */
export function slugifyNoteTitle(
  title: string,
  category: BrainNoteCategory = 'user_note',
  datePrefix?: string,
): string {
  const prefixByCategory: Record<BrainNoteCategory, string> = {
    tutorial: 'tutorial',
    science: 'science',
    numerics: 'numerics',
    experiment: 'experiment',
    user_note: 'user',
  };

  const base = title
    .trim()
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, '-')
    .replace(/-+/g, '-')
    .replace(/^-+|-+$/g, '');

  const slugBody = base || 'untitled-note';
  const dated = datePrefix ? `${datePrefix}-${slugBody}` : slugBody;
  return normalizeNoteSlug(`${prefixByCategory[category]}/${dated}`);
}

/**
 * Strip fenced code blocks and inline code spans before scanning for [[wikilinks]],
 * so literal documentation examples like `[[note-id]]` are not treated as outgoing links.
 */
function stripCodeFromMarkdown(markdown: string): string {
  const withoutFenced = markdown.replace(/```[\s\S]*?```/g, ' ');
  return withoutFenced.replace(/`[^`\n]+`/g, ' ');
}

/**
 * Extract unique, normalized [[wikilink]] targets from Markdown text in order of appearance.
 * Supports `[[target]]`, `[[target|Display Label]]`, and `[[target#Heading|Label]]`.
 */
export function extractWikilinks(markdown: string): string[] {
  if (!markdown) return [];
  const cleaned = stripCodeFromMarkdown(markdown);
  const pattern = /\[\[([^\[\]\n]+)\]\]/g;
  const seen = new Set<string>();
  const links: string[] = [];

  let match: RegExpExecArray | null = pattern.exec(cleaned);
  while (match !== null) {
    const target = normalizeNoteSlug(match[1] ?? '');
    if (target && !seen.has(target)) {
      seen.add(target);
      links.push(target);
    }
    match = pattern.exec(cleaned);
  }

  return links;
}

/**
 * Parse a single raw wikilink inner string (inside `[[...]]`) into normalized target and label.
 */
export function parseWikilinkToken(inner: string): {
  targetId: string;
  label: string;
  anchor?: string;
} {
  const [targetPart = '', aliasPart] = inner.split('|');
  const [rawSlug = '', rawAnchor] = targetPart.split('#');
  const targetId = normalizeNoteSlug(rawSlug);
  const label = (aliasPart?.trim() || rawSlug.trim() || targetId);
  return {
    targetId,
    label,
    anchor: rawAnchor?.trim() || undefined,
  };
}
