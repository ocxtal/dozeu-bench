"""Keep all original S/L records while using the GBWT's chopped node IDs."""
import argparse
import json
import re
from pathlib import Path

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('reference_gfa', type=Path)
    ap.add_argument('translation', type=Path)
    ap.add_argument('output', type=Path)
    args = ap.parse_args()
    ranges = {}
    with args.translation.open() as source:
        for line in source:
            kind, segment, ids = line.rstrip().split('\t')
            assert kind == 'T'
            names = ids.split(',')
            lo, hi = int(names[0]), int(names[-1]) + 1
            assert len(names) == hi - lo
            ranges[int(segment)] = lo, hi
    assert ranges, 'Missing segment translation'
    part = args.output.with_suffix(args.output.suffix + '.part')
    counts = dict(nodes=0, edges=0, bases=0, W_records=0)
    with args.reference_gfa.open('rb') as source, part.open('wb') as out:
        for line in source:
            fields = line.rstrip(b'\n').split(b'\t')
            kind = fields[0]
            if kind == b'H':
                out.write(line)
            elif kind == b'S':
                lo, hi = ranges[int(fields[1])]
                sequence = fields[2]
                assert hi - lo == (len(sequence) + 31) // 32
                for i, node in enumerate(range(lo, hi)):
                    chunk = sequence[i * 32:(i + 1) * 32]
                    out.write(b'S\t' + str(node).encode() + b'\t' + chunk + b'\n')
                    counts['nodes'] += 1; counts['bases'] += len(chunk)
                    if node + 1 < hi:
                        out.write(f'L\t{node}\t+\t{node + 1}\t+\t0M\n'.encode())
                        counts['edges'] += 1
            elif kind == b'L':
                a = ranges[int(fields[1])]; b = ranges[int(fields[3])]
                fields[1] = str(a[1] - 1 if fields[2] == b'+' else a[0]).encode()
                fields[3] = str(b[0] if fields[4] == b'+' else b[1] - 1).encode()
                out.write(b'\t'.join(fields) + b'\n'); counts['edges'] += 1
            elif kind == b'W':
                walk = bytearray()
                for match in re.finditer(rb'([><])([0-9]+)', fields[6]):
                    orient = match[1]; lo, hi = ranges[int(match[2])]
                    ids = range(lo, hi) if orient == b'>' else range(hi - 1, lo - 1, -1)
                    for node in ids:
                        walk.extend(orient); walk.extend(str(node).encode())
                fields[6] = bytes(walk)
                out.write(b'\t'.join(fields) + b'\n'); counts['W_records'] += 1
            else:
                raise ValueError(f'Unsupported record {kind}')
    part.replace(args.output)
    args.output.with_suffix('.topology.json').write_text(json.dumps(counts, indent=2) + '\n')
    print(json.dumps(counts), flush=True)

if __name__ == '__main__':
    main()
