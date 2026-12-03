/**
 * Lightweight zero-dependency Markdown + KaTeX renderer for SHEL AI Tutor messages.
 *
 * Supports:
 * - Display equations: `$$...$$` and `\[...\]`
 * - Inline equations: `$...$` and `\(...\)`
 * - Fenced code blocks, inline `code`, headings, bullet/numbered lists, bold, italic, and `[[wikilinks]]`
 */

import React from 'react';
import { KatexMath } from '../lexicon/KatexMath';

interface MarkdownMathRendererProps {
  content: string;
  className?: string;
}

function renderInlineSegments(text: string, keyPrefix: string): React.ReactNode[] {
  const nodes: React.ReactNode[] = [];
  // Match inline code, inline math ($...$ or \(...\)), bold (**...**), italic (*...*), or [[wikilink]]
  const tokenRegex =
    /(`[^`\n]+`|\$(?!\$)(?:\\.|[^$\n])+\$|\\\((?:\\.|[^)\n])+\\\)|\*\*[^*\n]+\*\*|\*[^*\n]+\*|\[\[[^\]\n]+\]\])/g;

  let lastIndex = 0;
  let match: RegExpExecArray | null;
  let tokenIdx = 0;

  while ((match = tokenRegex.exec(text)) !== null) {
    if (match.index > lastIndex) {
      nodes.push(text.slice(lastIndex, match.index));
    }
    const token = match[0];
    const key = `${keyPrefix}-${tokenIdx++}`;

    if (token.startsWith('`') && token.endsWith('`')) {
      nodes.push(
        <code
          key={key}
          className="rounded bg-slate-800/90 px-1 py-0.5 font-mono text-[11px] text-cyan-200"
        >
          {token.slice(1, -1)}
        </code>,
      );
    } else if (token.startsWith('$') && token.endsWith('$')) {
      nodes.push(<KatexMath key={key} latex={token.slice(1, -1)} display={false} />);
    } else if (token.startsWith('\\(') && token.endsWith('\\)')) {
      nodes.push(<KatexMath key={key} latex={token.slice(2, -2)} display={false} />);
    } else if (token.startsWith('**') && token.endsWith('**')) {
      nodes.push(
        <strong key={key} className="font-semibold text-slate-50">
          {token.slice(2, -2)}
        </strong>,
      );
    } else if (token.startsWith('*') && token.endsWith('*')) {
      nodes.push(
        <em key={key} className="italic text-slate-200">
          {token.slice(1, -1)}
        </em>,
      );
    } else if (token.startsWith('[[') && token.endsWith(']]')) {
      nodes.push(
        <span
          key={key}
          className="inline-flex items-center rounded bg-cyan-950/80 px-1.5 py-0.5 font-mono text-[11px] text-cyan-300 ring-1 ring-cyan-500/30"
        >
          {token.slice(2, -2)}
        </span>,
      );
    } else {
      nodes.push(token);
    }

    lastIndex = match.index + token.length;
  }

  if (lastIndex < text.length) {
    nodes.push(text.slice(lastIndex));
  }

  return nodes;
}

export function MarkdownMathRenderer({ content, className = '' }: MarkdownMathRendererProps) {
  if (!content) return null;

  // Split out fenced code blocks and display math blocks first
  const blockRegex =
    /(```[\w-]*\n[\s\S]*?```|\$\$[\s\S]+?\$\$|\\\[[\s\S]+?\\\])/g;

  const segments = content.split(blockRegex);

  return (
    <div className={`space-y-2 text-xs leading-relaxed text-slate-200 ${className}`}>
      {segments.map((segment, segIdx) => {
        if (!segment) return null;

        if (segment.startsWith('```') && segment.endsWith('```')) {
          const inner = segment.slice(3, -3);
          const nlIdx = inner.indexOf('\n');
          const lang = nlIdx >= 0 ? inner.slice(0, nlIdx).trim() : '';
          const code = nlIdx >= 0 ? inner.slice(nlIdx + 1) : inner;
          return (
            <div
              key={`code-${segIdx}`}
              className="overflow-x-auto rounded-md border border-slate-700/80 bg-slate-950/90"
            >
              {lang && (
                <div className="border-b border-slate-800 px-2.5 py-1 font-mono text-[10px] uppercase tracking-wider text-slate-400">
                  {lang}
                </div>
              )}
              <pre className="p-2.5 font-mono text-[11px] leading-snug text-cyan-100">
                <code>{code.trimEnd()}</code>
              </pre>
            </div>
          );
        }

        if (segment.startsWith('$$') && segment.endsWith('$$')) {
          return (
            <div
              key={`math-d-${segIdx}`}
              className="rounded-md border border-slate-800/80 bg-slate-950/60 px-2.5 py-1.5"
            >
              <KatexMath latex={segment.slice(2, -2).trim()} display />
            </div>
          );
        }

        if (segment.startsWith('\\[') && segment.endsWith('\\]')) {
          return (
            <div
              key={`math-b-${segIdx}`}
              className="rounded-md border border-slate-800/80 bg-slate-950/60 px-2.5 py-1.5"
            >
              <KatexMath latex={segment.slice(2, -2).trim()} display />
            </div>
          );
        }

        // Parse plain markdown lines into paragraphs, headings, and lists
        const lines = segment.split('\n');
        const elements: React.ReactNode[] = [];
        let listItems: Array<{ ordered: boolean; text: string }> = [];

        const flushList = (idxKey: number) => {
          if (listItems.length === 0) return;
          const ordered = listItems[0].ordered;
          const Tag = ordered ? 'ol' : 'ul';
          elements.push(
            <Tag
              key={`list-${segIdx}-${idxKey}`}
              className={`${ordered ? 'list-decimal' : 'list-disc'} space-y-1 pl-4 text-slate-200`}
            >
              {listItems.map((item, li) => (
                <li key={li}>{renderInlineSegments(item.text, `${segIdx}-${idxKey}-li-${li}`)}</li>
              ))}
            </Tag>,
          );
          listItems = [];
        };

        lines.forEach((rawLine, lineIdx) => {
          const line = rawLine.trimEnd();
          const trimmed = line.trim();

          if (!trimmed) {
            flushList(lineIdx);
            return;
          }

          const ulMatch = /^[-*•]\s+(.*)$/.exec(trimmed);
          const olMatch = /^\d+\.\s+(.*)$/.exec(trimmed);

          if (ulMatch) {
            if (listItems.length > 0 && listItems[0].ordered) flushList(lineIdx);
            listItems.push({ ordered: false, text: ulMatch[1] });
            return;
          }

          if (olMatch) {
            if (listItems.length > 0 && !listItems[0].ordered) flushList(lineIdx);
            listItems.push({ ordered: true, text: olMatch[1] });
            return;
          }

          flushList(lineIdx);

          const headingMatch = /^(#{1,4})\s+(.*)$/.exec(trimmed);
          if (headingMatch) {
            const level = headingMatch[1].length;
            const textClass =
              level <= 2
                ? 'text-xs font-bold uppercase tracking-wider text-cyan-300 pt-1'
                : 'text-xs font-semibold text-slate-100 pt-0.5';
            elements.push(
              <div key={`h-${segIdx}-${lineIdx}`} className={textClass}>
                {renderInlineSegments(headingMatch[2], `${segIdx}-h-${lineIdx}`)}
              </div>,
            );
            return;
          }

          elements.push(
            <p key={`p-${segIdx}-${lineIdx}`} className="whitespace-pre-wrap">
              {renderInlineSegments(line, `${segIdx}-p-${lineIdx}`)}
            </p>,
          );
        });

        flushList(lines.length);

        return <React.Fragment key={`seg-${segIdx}`}>{elements}</React.Fragment>;
      })}
    </div>
  );
}
