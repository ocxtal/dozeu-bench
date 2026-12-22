"""Put one indel of a given length at the middle of every read of a FASTQ.

usage: make_reads_indel.py IN.fq OUT.fq ins|del LENGTH

ins inserts LENGTH random bases at the middle of the read (with the quality of the base before them);
del removes LENGTH bases so that the same number of bases remains on both sides. Read names are
kept, so the truth GAM of IN.fq applies.
"""
import random, sys, zlib


def main():
    src, dst, kind, length = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    rng = random.Random(zlib.crc32(('%s:%d' % (kind, length)).encode()))
    with open(src) as f, open(dst, 'w') as o:
        while True:
            name, seq, plus, qual = (f.readline() for _ in range(4))
            if not name:
                break
            seq, qual = seq.strip(), qual.strip()
            if kind == 'del':
                m = (len(seq) - length) // 2
                seq, qual = seq[:m] + seq[m + length:], qual[:m] + qual[m + length:]
            else:
                m = len(seq) // 2
                seq = seq[:m] + ''.join(rng.choice('ACGT') for _ in range(length)) + seq[m:]
                qual = qual[:m] + qual[m - 1] * length + qual[m:]
            o.write('%s%s\n+\n%s\n' % (name, seq, qual))


if __name__ == '__main__':
    main()
