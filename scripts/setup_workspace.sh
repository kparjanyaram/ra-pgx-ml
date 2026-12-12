#!/usr/bin/env bash
# setup_workspace.sh - scaffold ra-pgx-ml on the Windows Desktop from WSL or Git Bash. Safe to re-run.
# Usage: bash setup_workspace.sh   (keep pipeline_config.xml + requirements.txt next to it)
set -euo pipefail

SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Ask Windows itself: handles OneDrive-redirected Desktops (C:\Users\<you>\OneDrive\Desktop).
win_desktop="$(powershell.exe -NoProfile -Command "[Environment]::GetFolderPath('Desktop')" 2>/dev/null | tr -d '\r')"
[ -n "$win_desktop" ] || { echo "ERROR: could not get the Desktop path from Windows (is powershell.exe on PATH?)" >&2; exit 1; }
if command -v wslpath >/dev/null 2>&1; then DESKTOP="$(wslpath -u "$win_desktop")"; else DESKTOP="$(cygpath -u "$win_desktop")"; fi
[ -d "$DESKTOP" ] || { echo "ERROR: Desktop not found at $DESKTOP" >&2; exit 1; }

ROOT="$DESKTOP/ra-pgx-ml"
echo "Workspace: $ROOT"
cd "$DESKTOP" && mkdir -p ra-pgx-ml && cd ra-pgx-ml

for d in scripts config notebooks src app data/raw data/processed; do
  mkdir -p "$d"; touch "$d/.gitkeep"
done

# Copy the Day-1 files in, never overwriting edits already made in the workspace.
copy_once() { [ -f "$2" ] && echo "keep  $2" && return; [ -f "$SRC/$1" ] || { echo "WARN: $SRC/$1 missing, skipped" >&2; return; }; cp "$SRC/$1" "$2"; echo "added $2"; }
copy_once pipeline_config.xml config/pipeline_config.xml
copy_once requirements.txt    requirements.txt
copy_once setup_workspace.sh  scripts/setup_workspace.sh

[ -f .gitignore ] || cat > .gitignore <<'EOF'
# Data lives on Google Drive, never in git (GEO files are re-downloadable; outputs are large).
data/raw/*
data/processed/*
!.gitkeep
*.parquet
*.h5ad
__pycache__/
.ipynb_checkpoints/
.venv/
.env
EOF

# Force LF so Bash scripts written on Windows still run in WSL/Colab.
[ -f .gitattributes ] || printf '* text=auto eol=lf\n*.png binary\n*.gz binary\n' > .gitattributes

[ -f README.md ] || printf '# RA-PGx-ML\n\nExplainable pathway-level ML for anti-TNF response in rheumatoid arthritis.\n' > README.md

if [ ! -d .git ]; then
  git init -q -b main 2>/dev/null || { git init -q && git symbolic-ref HEAD refs/heads/main; }
  git config core.filemode false   # /mnt/c has no real Unix permissions
fi

if ! git config user.email >/dev/null; then
  echo "Set your git identity, then re-run:  git config --global user.name 'You'; git config --global user.email 'you@example.com'"
  exit 0
fi

# Only the first run commits; re-runs must never sweep up work in progress.
git rev-parse -q --verify HEAD >/dev/null || { git add -A; git commit -q -m "chore: scaffold ra-pgx-ml workspace (config, requirements, layout)"; }
git log --oneline -1
echo
echo "Next: create an EMPTY GitHub repo named ra-pgx-ml, then:"
echo "  git -C \"$ROOT\" remote add origin https://github.com/<your-user>/ra-pgx-ml.git"
echo "  git -C \"$ROOT\" push -u origin main"
