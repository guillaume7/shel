import type { BrainNote, BrainSearchHit } from '../../contracts';

const STOPWORDS = new Set([
  'a',
  'an',
  'and',
  'are',
  'as',
  'at',
  'be',
  'by',
  'for',
  'from',
  'how',
  'in',
  'is',
  'it',
  'of',
  'on',
  'or',
  'that',
  'the',
  'this',
  'to',
  'with',
]);

const FIELD_WEIGHTS = {
  title: 3.0,
  tags: 2.5,
  body: 1.0,
} as const;

const BM25_K1 = 1.2;
const BM25_B_TITLE = 0.75;
const BM25_B_TAGS = 0.5;
const BM25_B_BODY = 0.75;

/**
 * Normalize and tokenize text into lowercase alphanumeric search terms.
 * Preserves short technical identifiers such as `2d`, `3d`, `m2`, `pv`, `dt`, `cfl`, `obc`.
 */
export function tokenizeForSearch(text: string): string[] {
  if (!text) return [];
  const rawTokens = text
    .toLowerCase()
    .replace(/['’]/g, '')
    .split(/[^a-z0-9]+/g)
    .filter((t) => t.length > 0);

  return rawTokens;
}

function normalizeQueryTerms(query: string): string[] {
  const all = tokenizeForSearch(query);
  if (all.length === 0) return [];
  const filtered = all.filter((t) => !STOPWORDS.has(t));
  const chosen = filtered.length > 0 ? filtered : all;
  return Array.from(new Set(chosen));
}

/**
 * Lightweight suffix stemmer for English plurals so "probes" matches "probe"
 * and "colormaps" matches "colormap" without distorting short GFD acronyms.
 */
function lightStem(token: string): string {
  if (token.length <= 3) return token;
  if (token.endsWith('ies') && token.length > 4) {
    return `${token.slice(0, -3)}y`;
  }
  if (
    token.endsWith('es') &&
    token.length > 4 &&
    (token.endsWith('shes') ||
      token.endsWith('ches') ||
      token.endsWith('xes') ||
      token.endsWith('zes') ||
      token.endsWith('ses'))
  ) {
    return token.slice(0, -2);
  }
  if (token.endsWith('s') && !token.endsWith('ss') && !token.endsWith('us') && !token.endsWith('is')) {
    return token.slice(0, -1);
  }
  return token;
}

function countTermFreqs(tokens: string[]): Map<string, number> {
  const counts = new Map<string, number>();
  for (const tok of tokens) {
    counts.set(tok, (counts.get(tok) ?? 0) + 1);
    const stemmed = lightStem(tok);
    if (stemmed !== tok) {
      counts.set(stemmed, (counts.get(stemmed) ?? 0) + 1);
    }
  }
  return counts;
}

function bm25FieldScore(tf: number, dl: number, avgdl: number, k1: number, b: number): number {
  if (tf <= 0 || dl <= 0 || avgdl <= 0) return 0;
  return (tf * (k1 + 1)) / (tf + k1 * (1 - b + b * (dl / avgdl)));
}

function cleanSnippetLine(markdown: string): string {
  return markdown
    .replace(/```[\s\S]*?```/g, ' ')
    .replace(/\$\$[\s\S]*?\$\$/g, ' [equation] ')
    .replace(/\[\[([^\]|]+)\|([^\]]+)\]\]/g, '$2')
    .replace(/\[\[([^\]]+)\]\]/g, '$1')
    .replace(/^#{1,6}\s+/gm, '')
    .replace(/[*_~`>#]+/g, ' ')
    .replace(/\s+/g, ' ')
    .trim();
}

function buildSnippet(note: BrainNote, matchedTerms: string[], maxLen = 190): string {
  const plain = cleanSnippetLine(note.bodyMarkdown);
  if (!plain) return note.title;
  if (plain.length <= maxLen) return plain;

  const lower = plain.toLowerCase();
  let bestPos = 0;
  let bestDensity = -1;

  for (const term of matchedTerms) {
    const stem = lightStem(term);
    let idx = lower.indexOf(stem);
    while (idx !== -1) {
      const windowEnd = Math.min(plain.length, idx + maxLen);
      const windowText = lower.slice(Math.max(0, idx - 30), windowEnd);
      let density = 0;
      for (const candidate of matchedTerms) {
        if (windowText.includes(lightStem(candidate))) {
          density += 1;
        }
      }
      if (density > bestDensity) {
        bestDensity = density;
        bestPos = Math.max(0, idx - 36);
      }
      idx = lower.indexOf(stem, idx + stem.length);
    }
  }

  let start = bestPos;
  if (start > 0) {
    const nextSpace = plain.indexOf(' ', start);
    if (nextSpace !== -1 && nextSpace - start < 18) {
      start = nextSpace + 1;
    }
  }

  let end = Math.min(plain.length, start + maxLen);
  if (end < plain.length) {
    const prevSpace = plain.lastIndexOf(' ', end);
    if (prevSpace > start + Math.floor(maxLen * 0.6)) {
      end = prevSpace;
    }
  }

  const prefix = start > 0 ? '…' : '';
  const suffix = end < plain.length ? '…' : '';
  return `${prefix}${plain.slice(start, end).trim()}${suffix}`;
}

interface IndexedDoc {
  note: BrainNote;
  titleTokens: string[];
  tagTokens: string[];
  bodyTokens: string[];
  titleTf: Map<string, number>;
  tagTf: Map<string, number>;
  bodyTf: Map<string, number>;
}

/**
 * Fast, zero-dependency BM25 lexical search weighting:
 * - `title` (3.0x)
 * - `tags` (2.5x)
 * - `bodyMarkdown` (1.0x)
 */
export function searchNotesBm25(
  notes: readonly BrainNote[],
  query: string,
  limit = 10,
): BrainSearchHit[] {
  const trimmed = query.trim();
  if (!trimmed || notes.length === 0 || limit <= 0) return [];

  const queryTerms = normalizeQueryTerms(trimmed);
  if (queryTerms.length === 0) return [];
  const stemmedQueryTerms = queryTerms.map((term) => ({
    raw: term,
    stem: lightStem(term),
  }));

  const docs: IndexedDoc[] = notes.map((note) => {
    const titleTokens = tokenizeForSearch(note.title);
    const tagTokens = tokenizeForSearch(note.tags.join(' '));
    const bodyTokens = tokenizeForSearch(note.bodyMarkdown);
    return {
      note,
      titleTokens,
      tagTokens,
      bodyTokens,
      titleTf: countTermFreqs(titleTokens),
      tagTf: countTermFreqs(tagTokens),
      bodyTf: countTermFreqs(bodyTokens),
    };
  });

  const N = docs.length;
  const avgTitleLen =
    docs.reduce((sum, d) => sum + d.titleTokens.length, 0) / Math.max(1, N);
  const avgTagLen =
    docs.reduce((sum, d) => sum + d.tagTokens.length, 0) / Math.max(1, N);
  const avgBodyLen =
    docs.reduce((sum, d) => sum + d.bodyTokens.length, 0) / Math.max(1, N);

  // Document frequency across any of the three indexed fields
  const docFreq = new Map<string, number>();
  for (const qt of stemmedQueryTerms) {
    let df = 0;
    for (const d of docs) {
      if (
        (d.titleTf.get(qt.stem) ?? 0) > 0 ||
        (d.tagTf.get(qt.stem) ?? 0) > 0 ||
        (d.bodyTf.get(qt.stem) ?? 0) > 0
      ) {
        df += 1;
      }
    }
    docFreq.set(qt.stem, df);
  }

  const lowerPhrase = trimmed.toLowerCase();
  const hits: BrainSearchHit[] = [];

  for (const d of docs) {
    let score = 0;
    const matchedTerms: string[] = [];

    for (const qt of stemmedQueryTerms) {
      const df = docFreq.get(qt.stem) ?? 0;
      if (df === 0) continue;

      const tfTitle = d.titleTf.get(qt.stem) ?? 0;
      const tfTag = d.tagTf.get(qt.stem) ?? 0;
      const tfBody = d.bodyTf.get(qt.stem) ?? 0;

      if (tfTitle === 0 && tfTag === 0 && tfBody === 0) continue;

      matchedTerms.push(qt.raw);

      // Smooth Lucene-style BM25 IDF (always strictly positive)
      const idf = Math.log(1 + (N - df + 0.5) / (df + 0.5));

      const sTitle =
        FIELD_WEIGHTS.title *
        bm25FieldScore(tfTitle, d.titleTokens.length, avgTitleLen, BM25_K1, BM25_B_TITLE);
      const sTag =
        FIELD_WEIGHTS.tags *
        bm25FieldScore(tfTag, d.tagTokens.length, avgTagLen, BM25_K1, BM25_B_TAGS);
      const sBody =
        FIELD_WEIGHTS.body *
        bm25FieldScore(tfBody, d.bodyTokens.length, avgBodyLen, BM25_K1, BM25_B_BODY);

      score += idf * (sTitle + sTag + sBody);
    }

    if (score <= 0 || matchedTerms.length === 0) continue;

    // Gentle multi-term coverage and phrase boosts
    const coverage = matchedTerms.length / stemmedQueryTerms.length;
    score *= 0.8 + 0.4 * coverage;

    if (queryTerms.length > 1) {
      if (d.note.title.toLowerCase().includes(lowerPhrase)) {
        score *= 1.25;
      } else if (d.note.bodyMarkdown.toLowerCase().includes(lowerPhrase)) {
        score *= 1.1;
      }
    }

    hits.push({
      note: d.note,
      score: Math.round(score * 10000) / 10000,
      snippet: buildSnippet(d.note, matchedTerms),
      matchedTerms,
    });
  }

  hits.sort((a, b) => {
    if (b.score !== a.score) return b.score - a.score;
    if (Boolean(b.note.pinned) !== Boolean(a.note.pinned)) {
      return b.note.pinned ? 1 : -1;
    }
    return a.note.id.localeCompare(b.note.id);
  });

  return hits.slice(0, limit);
}
