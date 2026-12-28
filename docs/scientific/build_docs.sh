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

  echo "  -> Building $ver"
  "$MKDOCS_BIN" build --clean -f "$ver_dir/mkdocs.yml" -d "$SITE_DIR/$ver"
}

build_version "legacy"
build_version "v6.3.0"

cat > "$SITE_DIR/versions.json" <<'EOF'
[
  {
    "version": "v6.3.0",
    "title": "v6.3.0 (latest)",
    "aliases": ["latest"]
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
  <meta http-equiv="refresh" content="0; url=./v6.3.0/" />
  <link rel="canonical" href="./v6.3.0/" />
  <title>SHEL Official Scientific Documentation</title>
</head>
<body>
  <p>Redirecting to <a href="./v6.3.0/">SHEL Scientific Documentation (v6.3.0)</a>…</p>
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
  <meta http-equiv="refresh" content="0; url=../v6.3.0/" />
  <link rel="canonical" href="../v6.3.0/" />
  <title>SHEL Scientific Documentation (latest)</title>
</head>
<body>
  <p>Redirecting to <a href="../v6.3.0/">SHEL Scientific Documentation (v6.3.0)</a>…</p>
</body>
</html>
EOF

echo "==> Running automated LaTeX HTML audit"
python3 "$SCRIPT_DIR/check_latex.py" "$SITE_DIR"

echo "==> Done! Output in $SITE_DIR"
