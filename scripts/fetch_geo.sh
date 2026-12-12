#!/usr/bin/env bash
# fetch_geo.sh - download every <miniml>/<counts>/<matrix>/<annotation> URL in config/pipeline_config.xml into data/raw,
# then pin SHA-256 checksums: new files are recorded on first download, later runs fail if a file changes.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
RAW=data/raw; SUMS="$RAW/SHA256SUMS"; mkdir -p "$RAW"; touch "$SUMS"

# "url<TAB>filename" per file; tr: Windows python prints CRLF, which breaks curl.
list=$(python -c "
import xml.etree.ElementTree as E, posixpath
r = E.parse('config/pipeline_config.xml').getroot()
for c in r.iter('cohort'):
    for tag in ('miniml', 'counts', 'matrix', 'annotation'):
        e = c.find(tag)
        if e is not None:
            u = e.text.strip(); print(u + '\t' + e.get('file', posixpath.basename(u)))
" | tr -d '\r')

while IFS=$'\t' read -r u name; do
  f="$RAW/$name"
  if [ ! -s "$f" ]; then
    echo "fetch $u"
    curl -fsSL --retry 3 -o "$f.part" "$u"   # .part: an interrupted download never looks complete
    mv "$f.part" "$f"
  fi
  # shortcut: GPL5175_table.txt is generated live by GEO, so its hash may change; delete its line in SHA256SUMS if it does.
  grep -qE "^[0-9a-f]+ [ *]$name$" "$SUMS" || (cd "$RAW" && sha256sum "$name" >> SHA256SUMS && echo "pinned $name")
done <<< "$list"
(cd "$RAW" && sha256sum -c --quiet SHA256SUMS) && echo "checksums OK"

mkdir -p "$RAW/miniml"
for t in "$RAW"/*_family.xml.tgz; do tar -xzf "$t" -C "$RAW/miniml"; done
