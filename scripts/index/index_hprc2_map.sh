#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
VG="$ROOT/bin/vg"
INPUT="$ROOT/data/hprc-release2/hprc-v2.1-mc-grch38.gfa.gz"
OUTPUT="$ROOT/data/hprc-release2/map-index"
TMP=${TMPDIR:-/tmp}/dozeu-hprc2-map
mkdir -p "$OUTPUT" "$TMP"
GFA="$OUTPUT/hprc-v2.1-mc-grch38.reference-paths.gfa"
PREFIX="$OUTPUT/hprc-v2.1-mc-grch38"

if [[ ! -f "$GFA" ]]; then
    echo "$(date -u --iso-8601=seconds) Preparing GFA (all topology, GRCh38/CHM13 reference paths)"
    bgzip -dc -@ 16 "$INPUT" | LC_ALL=C rg --text --pcre2 --invert-match \
        '^W\t(?!(?:GRCh38|CHM13)\t)' > "$GFA.part"
    mv "$GFA.part" "$GFA"
fi
echo "$(date -u --iso-8601=seconds) Starting whole-genome vg map autoindex"
/usr/bin/time -v "$VG" autoindex --workflow map --gfa "$GFA" \
    --prefix "$PREFIX" --tmp-dir "$TMP" \
    --target-mem 140G --threads 16 --verbosity 2
for suffix in xg gcsa gcsa.lcp; do
    test -s "$PREFIX.$suffix"
done
echo "$(date -u --iso-8601=seconds) Index construction completed"

"$VG" stats -z "$PREFIX.xg" > "$OUTPUT/graph-stats.txt"
"$VG" sim -x "$PREFIX.xg" -P 'GRCh38#0#chr20' -n 10 -l 150 -s 42 \
    > "$OUTPUT/smoke-reads.txt"
"$VG" map -x "$PREFIX.xg" -g "$PREFIX.gcsa" \
    -T "$OUTPUT/smoke-reads.txt" -t 8 -j > "$OUTPUT/smoke-alignments.jsonl"
python3 - "$OUTPUT/smoke-alignments.jsonl" <<'PY'
import json
import sys
with open(sys.argv[1]) as source:
    alignments = [json.loads(line) for line in source]
assert len(alignments) == 10, f'Expected 10 alignments, got {len(alignments)}'
assert all(a.get('path', {}).get('mapping') for a in alignments), 'Unmapped smoke read'
print('vg map smoke test: 10/10 reads mapped')
PY
date -u --iso-8601=seconds > "$OUTPUT/COMPLETE"
