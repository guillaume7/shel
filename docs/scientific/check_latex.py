#!/usr/bin/env python3
"""Audit built MkDocs HTML files for unrendered LaTeX or Markdown-mangled math."""
import re
import sys
from pathlib import Path


def audit_site(site_dir: Path) -> int:
    issues = []
    for html_file in sorted(site_dir.rglob("*.html")):
        if "html/swe-numerical-extensions.html" in str(html_file):
            continue
        text = html_file.read_text(encoding="utf-8", errors="ignore")
        # Strip scripts, styles, code, pre, nav/toc links (which mirror heading text)
        clean = re.sub(r'<(script|style|code|pre|nav)[^>]*>.*?</\1>', '', text, flags=re.S | re.I)
        # Strip properly wrapped arithmatex spans/divs
        no_math = re.sub(r'<(span|div) class="arithmatex">.*?</\1>', '', clean, flags=re.S)

        checks = [
            ("raw $$", r'\$\$'),
            (
                "raw LaTeX command outside arithmatex",
                r'\\(eqref|ref|dfrac|frac|partial|nabla|boldsymbol|mathbf|mathrm|begin\{|left\(|right\)|eta|rho|Omega|Delta|sigma|epsilon|tau|nu|phi|theta|uvec|vvec|xvec)\b',
            ),
            ("Markdown-mangled <em> in math", r'<em[^>]*>[^<]*[\\\{\}][^<]*</em>'),
        ]
        for label, pat in checks:
            matches = list(re.finditer(pat, no_math))
            if matches:
                m = matches[0]
                ctx = no_math[max(0, m.start() - 40): min(len(no_math), m.end() + 40)].replace('\n', ' ')
                issues.append((str(html_file.relative_to(site_dir)), label, len(matches), ctx))

    if issues:
        print("ERROR: LaTeX audit found unrendered or mangled math:", file=sys.stderr)
        for path, label, count, ctx in issues:
            print(f"  [{path}] {label} (x{count}): ...{ctx}...", file=sys.stderr)
        return 1
    print(f"LaTeX audit PASSED across all HTML pages in {site_dir}")
    return 0


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "site"
    sys.exit(audit_site(target))
