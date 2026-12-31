#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SITE_DIR="${1:-$SCRIPT_DIR/site}"
MKDOCS_BIN="${MKDOCS_BIN:-$SCRIPT_DIR/.venv/bin/mkdocs}"

if [[ ! -x "$MKDOCS_BIN" ]]; then
  MKDOCS_BIN="$(command -v mkdocs)"
fi

echo "==> Building SHEL Official Scientific Documentation into $SITE_DIR"
rm -rf "$SITE_DIR"
mkdir -p "$SITE_DIR"

build_version() {
  local ver="$1"
  local ver_dir="$SCRIPT_DIR/$ver"
  echo "  -> Syncing shared theme assets for $ver"
  mkdir -p "$ver_dir/docs/stylesheets" "$ver_dir/docs/javascripts"
  cp -f "$SCRIPT_DIR/theme/stylesheets/scientific.css" "$ver_dir/docs/stylesheets/scientific.css"
  cp -f "$SCRIPT_DIR/theme/javascripts/mathjax.js" "$ver_dir/docs/javascripts/mathjax.js"
  cp -f "$SCRIPT_DIR/theme/javascripts/telemetry.js" "$ver_dir/docs/javascripts/telemetry.js"

  # Stamp PostHog ingestion key & host if configured in CI/build environment
  local ph_key="${VITE_POSTHOG_KEY:-}"
  local ph_host="${VITE_POSTHOG_HOST:-https://eu.i.posthog.com}"
  if [[ -n "$ph_key" ]]; then
    python3 - "$ver_dir/docs/javascripts/telemetry.js" "$ph_key" "$ph_host" <<'PY'
import pathlib, sys
p = pathlib.Path(sys.argv[1])
txt = p.read_text(encoding="utf-8")
txt = txt.replace("__SHEL_POSTHOG_KEY__", sys.argv[2].strip())
txt = txt.replace("__SHEL_POSTHOG_HOST__", sys.argv[3].strip())
p.write_text(txt, encoding="utf-8")
PY
  fi

  echo "  -> Building $ver"
  "$MKDOCS_BIN" build --clean -f "$ver_dir/mkdocs.yml" -d "$SITE_DIR/$ver"
}

build_version "legacy"
build_version "v6.3.0"
build_version "v6.8.0"

cat > "$SITE_DIR/versions.json" <<'EOF'
[
  {
    "version": "v6.8.0",
    "title": "v6.8.0 (latest)",
    "aliases": ["latest"]
  },
  {
    "version": "v6.3.0",
    "title": "v6.3.0",
    "aliases": []
  },
  {
    "version": "legacy",
    "title": "legacy (2010–2026)",
    "aliases": []
  }
]
EOF

cat > "$SITE_DIR/index.html" <<'EOF'
<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta http-equiv="refresh" content="0; url=./v6.8.0/" />
  <link rel="canonical" href="./v6.8.0/" />
  <title>SHEL Official Scientific Documentation</title>
</head>
<body>
  <p>Redirecting to <a href="./v6.8.0/">SHEL Scientific Documentation (v6.8.0)</a>…</p>
</body>
</html>
EOF

# Also provide ./latest/ redirect for clean /docs/latest/ URLs
mkdir -p "$SITE_DIR/latest"
cat > "$SITE_DIR/latest/index.html" <<'EOF'
<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta http-equiv="refresh" content="0; url=../v6.8.0/" />
  <link rel="canonical" href="../v6.8.0/" />
  <title>SHEL Scientific Documentation (latest)</title>
</head>
<body>
  <p>Redirecting to <a href="../v6.8.0/">SHEL Scientific Documentation (v6.8.0)</a>…</p>
</body>
</html>
EOF

echo "==> Running automated LaTeX HTML audit"
python3 "$SCRIPT_DIR/check_latex.py" "$SITE_DIR"

echo "==> Done! Output in $SITE_DIR"
