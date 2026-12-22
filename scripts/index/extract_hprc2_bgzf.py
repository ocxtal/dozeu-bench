"""Extract a chromosome block, including every walk, from the original BGZF.

The chromosome manifest bounds are used only to find the block. Every extracted
record is checked, and its S/L records must exactly match the existing split.
Random BGZF block probing avoids decompressing the preceding chromosomes.
"""
import argparse
import bisect
import hashlib
import json
import re
import struct
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MAGIC = bytes.fromhex('1f8b08040000000000ff060042430200')


class BGZF:
    def __init__(self, filename):
        self.file = Path(filename).open('rb')
        self.size = Path(filename).stat().st_size

    def read(self, offset):
        self.file.seek(offset)
        header = self.file.read(18)
        if header[:16] != MAGIC:
            raise ValueError(f'Invalid BGZF header at {offset}')
        size = struct.unpack_from('<H', header, 16)[0] + 1
        data = header + self.file.read(size - 18)
        return zlib.decompress(data, 31), offset + size

    def next_block(self, offset):
        self.file.seek(offset)
        data = self.file.read(131072)
        where = data.find(MAGIC)
        if where < 0:
            raise ValueError(f'Cannot find BGZF block after {offset}')
        return offset + where

    def next_record(self, offset):
        """Return the next complete record's prefix and its BGZF coordinates."""
        block = self.next_block(offset)
        data, following = self.read(block)
        newline = data.find(b'\n')
        while newline < 0:
            block = following
            data, following = self.read(block)
            if not data:
                return b'', (block, 0)
            newline = data.find(b'\n')
        within = newline + 1
        start = block, within
        prefix = data[within:within + 1024]
        while len(prefix) < 1024 and b'\n' not in prefix:
            data, following = self.read(following)
            if not data:
                break
            prefix += data[:1024 - len(prefix)]
        return prefix.split(b'\n', 1)[0], start

    def records(self, block, within):
        pending = bytearray()
        data, following = self.read(block)
        data = data[within:]
        while data:
            pieces = data.split(b'\n')
            if len(pieces) == 1:
                pending.extend(data)
            else:
                pending.extend(pieces[0])
                yield bytes(pending) + b'\n'
                for piece in pieces[1:-1]:
                    yield piece + b'\n'
                pending = bytearray(pieces[-1])
            data, following = self.read(following)
        if pending:
            yield bytes(pending)


def first_node(line):
    if line[:1] in {b'S', b'L'}:
        return int(line.split(b'\t', 2)[1])
    if line[:1] == b'W':
        fields = line.split(b'\t', 7)
        match = re.match(rb'[><]([0-9]+)', fields[6])
        if match:
            return int(match[1])
    raise ValueError(f'Unexpected GFA record: {line[:120]!r}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('chromosome')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    manifest = json.loads((ROOT / 'data/hprc-release2/map-index/chromosomes/manifest.json').read_text())
    selected = next(b for b in manifest if b['name'] == args.chromosome)
    source = ROOT / 'data/hprc-release2/hprc-v2.1-mc-grch38.gfa.gz'
    output = args.output or ROOT / f'data/hprc-release2/diagnostics/{args.chromosome}.all-paths.gfa'
    bgzf = BGZF(source)
    starts = [b['min_node'] for b in manifest]

    def rank(record):
        if not record:
            return len(manifest)
        node = first_node(record)
        which = bisect.bisect_right(starts, node) - 1
        if which < 0 or node > manifest[which]['max_node']:
            raise ValueError(f'Node {node} is outside chromosome manifest')
        return which

    target = manifest.index(selected)
    lo, hi = 0, bgzf.size - 28
    # Predicate uses the next record; the lower endpoint precedes the block.
    while hi - lo > 131072:
        middle = (lo + hi) // 2
        record, _ = bgzf.next_record(middle)
        which = rank(record)
        print(json.dumps(dict(probe=middle, chromosome=manifest[which]['name'] if which < len(manifest) else 'EOF')), flush=True)
        if which < target:
            lo = middle
        else:
            hi = middle
    _, (block, within) = bgzf.next_record(lo)
    partial = output.with_suffix(output.suffix + '.part')
    expected = hashlib.sha256()
    with Path(selected['gfa']).open('rb') as reference:
        for line in reference:
            if line[:1] in {b'S', b'L'}:
                expected.update(line)
    actual = hashlib.sha256()
    counts = dict(S=0, L=0, W=0)
    pairs = set()
    with partial.open('wb') as destination:
        destination.write(b'H\tVN:Z:1.1\tRS:Z:GRCh38 CHM13\n')
        for line in bgzf.records(block, within):
            which = rank(line)
            if which < target:
                continue
            if which > target:
                break
            kind = chr(line[0])
            if kind not in counts:
                raise ValueError(f'Unexpected record kind {kind}')
            counts[kind] += 1
            if kind in {'S', 'L'}:
                actual.update(line)
            else:
                fields = line.split(b'\t', 3)
                pairs.add((fields[1].decode(), fields[2].decode()))
            destination.write(line)
    assert counts['S'] == selected['nodes'], counts
    assert counts['L'] == selected['edges'], counts
    assert actual.digest() == expected.digest(), 'S/L topology differs from original chromosome split'
    partial.replace(output)
    result = dict(chromosome=args.chromosome, source=str(source), output=str(output), source_probe_block=block,
                  records=counts, sample_haplotype_pairs=len(pairs), sample_haplotype_names=sorted('#'.join(p) for p in pairs),
                  topology_sha256=actual.hexdigest(), topology_matches_reference_split=True)
    output.with_suffix('.extraction.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k:v for k,v in result.items() if k != 'sample_haplotype_names'}), flush=True)


if __name__ == '__main__':
    main()
