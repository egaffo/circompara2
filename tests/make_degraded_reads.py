#!/usr/bin/env python2
'''
Make a "degraded RNA" version of a paired-end read set, deterministically,
to test the PE_AS_SE option (paired-end reads processed as single-end).

For each read pair, a hash of the read ID (not a random generator, so the
output depends only on the input and the parameters) decides whether

  - mate 2 is truncated to --short-len bases (shorter than Trimmomatic's
    MINLEN: trimming discards it, mate 1 survives alone);
  - mate 2 is "lost": all bases N with quality 2 ('#'), so trimming
    discards it (the pair must stay in the files to keep the two files in
    sync);
  - mate 1 is truncated to --short-len bases (mate 2 survives alone).

The two categories of mate 2 are exclusive; a pair can lose both mates.
Output: <out>_1.fastq.gz and <out>_2.fastq.gz (gzip without time stamp and
file name, so the files are byte-identical between runs); a summary goes to
stderr.

Example (test data of CirComPara2, Trimmomatic MINLEN:35):
  make_degraded_reads.py -1 readsA_1.fastq.gz -2 readsA_2.fastq.gz -o degraded/readsA
'''

import argparse, gzip, hashlib, sys


def fastq_records(handle):
    while True:
        header = handle.readline()
        if not header:
            return
        seq = handle.readline().rstrip('\n')
        plus = handle.readline().rstrip('\n')
        qual = handle.readline().rstrip('\n')
        if not header.startswith('@') or not plus.startswith('+') or \
           len(seq) != len(qual):
            raise ValueError('Malformed FASTQ record: ' + header.strip())
        yield header.rstrip('\n'), seq, plus, qual


def unit(read_id, salt):
    '''Deterministic number in [0, 1) from the read ID.'''
    h = hashlib.md5(salt + ':' + read_id).hexdigest()
    return int(h[:12], 16) / float(16 ** 12)


def pair_id(header):
    rid = header[1:].split(None, 1)[0]
    if rid.endswith('/1') or rid.endswith('/2'):
        rid = rid[:-2]
    return rid


def open_out(path):
    raw = open(path, 'wb')
    return raw, gzip.GzipFile(filename = '', mode = 'wb', compresslevel = 6,
                              fileobj = raw, mtime = 0)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description = __doc__,
                                     formatter_class = argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-1', dest = 'm1', required = True, help = 'mate 1 FASTQ(.gz)')
    parser.add_argument('-2', dest = 'm2', required = True, help = 'mate 2 FASTQ(.gz)')
    parser.add_argument('-o', dest = 'out', required = True, help = 'output prefix')
    parser.add_argument('--trunc2', type = float, default = 0.30,
                        help = 'fraction of mate 2 reads truncated')
    parser.add_argument('--lost2', type = float, default = 0.10,
                        help = 'fraction of mate 2 reads made unusable (all N)')
    parser.add_argument('--trunc1', type = float, default = 0.05,
                        help = 'fraction of mate 1 reads truncated')
    parser.add_argument('--short-len', type = int, default = 25, dest = 'short_len',
                        help = 'length of the truncated reads')
    args = parser.parse_args()
    if args.trunc2 + args.lost2 > 1:
        parser.error('--trunc2 + --lost2 must be <= 1')

    op = lambda p: gzip.open(p, 'rb') if p.endswith('.gz') else open(p, 'r')
    in1, in2 = op(args.m1), op(args.m2)
    raw1, out1 = open_out(args.out + '_1.fastq.gz')
    raw2, out2 = open_out(args.out + '_2.fastq.gz')
    n = {'pairs': 0, 'mate2_truncated': 0, 'mate2_lost': 0, 'mate1_truncated': 0}
    recs2 = fastq_records(in2)
    for h1, s1, p1, q1 in fastq_records(in1):
        try:
            h2, s2, p2, q2 = next(recs2)
        except StopIteration:
            sys.exit('mate 2 file has fewer reads than mate 1')
        rid = pair_id(h1)
        if rid != pair_id(h2):
            sys.exit('mates out of sync: ' + h1 + ' vs ' + h2)
        n['pairs'] += 1
        u2 = unit(rid, 'mate2')
        if u2 < args.trunc2:
            s2, q2 = s2[:args.short_len], q2[:args.short_len]
            n['mate2_truncated'] += 1
        elif u2 < args.trunc2 + args.lost2:
            s2, q2 = 'N' * len(s2), '#' * len(q2)
            n['mate2_lost'] += 1
        if unit(rid, 'mate1') < args.trunc1:
            s1, q1 = s1[:args.short_len], q1[:args.short_len]
            n['mate1_truncated'] += 1
        out1.write('\n'.join([h1, s1, p1, q1]) + '\n')
        out2.write('\n'.join([h2, s2, p2, q2]) + '\n')
    if next(recs2, None) is not None:
        sys.exit('mate 2 file has more reads than mate 1')
    for f in (out1, out2, raw1, raw2):
        f.close()
    sys.stderr.write(' '.join('%s=%d' % (k, n[k]) for k in
                              ['pairs', 'mate2_truncated', 'mate2_lost',
                               'mate1_truncated']) + '\n')
