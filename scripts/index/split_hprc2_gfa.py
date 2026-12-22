"""Split the chromosome blocks in the released HPRC Minigraph-Cactus GFA.

Preserves every topology record and reference path; fails on cross-block links.
"""
import json
from pathlib import Path

root = Path(__file__).resolve().parents[2]
source = root / 'data/hprc-release2/map-index/hprc-v2.1-mc-grch38.reference-paths.gfa'
dest = source.parent / 'chromosomes'
dest.mkdir(exist_ok=True)
manifest = []
header = b''
output = None
paths_seen = False
block = None

def finish():
    if output is None:
        return
    output.close()
    if block['edges']:
        assert block['min_node'] <= block['min_link'] <= block['max_link'] <= block['max_node'], block
    names = [p for p in block['paths'] if p.startswith('GRCh38#0#')]
    contigs = [p.split('#')[2] for p in names]
    primary = [c for c in contigs if c in {'chr' + str(i) for i in range(1, 23)} | {'chrX', 'chrY', 'chrM', 'chrEBV'}]
    name = primary[0] if primary else f'other-{len(manifest):02d}'
    assert not any(b['name'] == name for b in manifest), f'Duplicate block {name}'
    target = dest / (name + '.gfa')
    block['name'] = name
    block['gfa'] = str(target)
    partial.replace(target)
    manifest.append(block)
    print(f"{name}: {block['nodes']} nodes, {block['edges']} links", flush=True)

with source.open('rb') as stream:
    for line in stream:
        kind = line[:1]
        if kind == b'H':
            header = line
            continue
        if output is None or (kind == b'S' and paths_seen):
            finish()
            partial = dest / f'block-{len(manifest):02d}.gfa.part'
            output = partial.open('wb')
            output.write(header)
            block = dict(nodes=0, edges=0, min_node=2**63, max_node=0,
                         min_link=2**63, max_link=0, paths=[])
            paths_seen = False
        if kind == b'S':
            node = int(line.split(b'\t', 2)[1])
            block['nodes'] += 1
            block['min_node'] = min(block['min_node'], node)
            block['max_node'] = max(block['max_node'], node)
        elif kind == b'L':
            fields = line.split(b'\t', 5)
            a, b = int(fields[1]), int(fields[3])
            block['edges'] += 1
            block['min_link'] = min(block['min_link'], a, b)
            block['max_link'] = max(block['max_link'], a, b)
        elif kind in {b'P', b'W'}:
            paths_seen = True
            fields = line.split(b'\t', 6)
            name = fields[1].decode() if kind == b'P' else '#'.join(f.decode() for f in fields[1:4])
            if name not in block['paths']:
                block['paths'].append(name)
        output.write(line)
finish()
(dest / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
print(f"Split complete: {len(manifest)} blocks; {sum(b['nodes'] for b in manifest)} nodes", flush=True)
