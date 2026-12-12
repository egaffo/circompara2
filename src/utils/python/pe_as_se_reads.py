#!/usr/bin/env python2
'''
Merge the reads of both mates of a paired-end sample into one single-end
FASTQ stream written to stdout (CirComPara2 option PE_AS_SE).

Each mate can come from more than one file (e.g. Trimmomatic's paired and
unpaired survivors), so a read whose mate was discarded is kept.

Read headers are rewritten as

    @<id> <mate> [original description]

where <id> is the original read ID (text before the first white space)
without its own trailing "/1" or "/2". Aligners such as HISAT2 cut the read
name at the first white space, so the two mates of a fragment get the same
name in the alignments (fragment-level counting merges them), while the mate
number is kept in the FASTQ description (HISAT2 --un-gz writes unaligned
reads unchanged); trim_read_header.py -m later makes it an ID suffix.

With --revcomp-mate the reads of that mate are reverse complemented (for
stranded libraries: mate 1 for RF/dUTP, mate 2 for FR), so that all the
reads are sense to the transcript. Read names are not changed.
'''

import argparse, gzip, string, sys

COMPLEMENT = string.maketrans('ACGTNacgtn', 'TGCANtgcan')


def open_fastq(path):
    if path == '-':
        return sys.stdin
    if path.endswith('.gz'):
        return gzip.open(path, 'rb')
    return open(path, 'r')


def fastq_records(handle, path):
    '''Yield (header without '@', seq, qual); fail on malformed records.'''
    while True:
        header = handle.readline()
        if not header:
            return
        seq = handle.readline().rstrip('\r\n')
        plus = handle.readline()
        qual = handle.readline().rstrip('\r\n')
        if not header.startswith('@') or not plus.startswith('+'):
            raise ValueError('Malformed FASTQ record in ' + path + ': ' +
                             header.strip())
        if len(seq) != len(qual):
            raise ValueError('Sequence and quality lengths differ in ' + path +
                             ', record ' + header.strip())
        yield header[1:].rstrip('\r\n'), seq, qual


def se_header(header, mate):
    '''"id/1 desc" (mate 1) -> "id 1 desc"'''
    parts = header.split(None, 1)
    read_id = parts[0] if parts else ''
    tag = '/' + str(mate)
    if read_id.endswith(tag):
        read_id = read_id[:-len(tag)]
    new = read_id + ' ' + str(mate)
    if len(parts) > 1:
        new = new + ' ' + parts[1]
    return new


def write_mate(paths, mate, revcomp, out):
    for path in paths:
        handle = open_fastq(path)
        for header, seq, qual in fastq_records(handle, path):
            if revcomp:
                seq = seq.translate(COMPLEMENT)[::-1]
                qual = qual[::-1]
            out.write('@' + se_header(header, mate) + '\n' + seq + '\n+\n' +
                      qual + '\n')
        if handle is not sys.stdin:
            handle.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description = __doc__,
                                     formatter_class = argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-1', '--mate1', nargs = '+', required = True,
                        help = 'FASTQ file(s) with mate 1 reads (gzip supported)')
    parser.add_argument('-2', '--mate2', nargs = '+', required = True,
                        help = 'FASTQ file(s) with mate 2 reads (gzip supported)')
    parser.add_argument('--revcomp-mate', type = int, choices = [1, 2],
                        default = None, dest = 'revcomp_mate',
                        help = 'Reverse complement the reads of this mate')
    args = parser.parse_args()

    try:
        write_mate(args.mate1, 1, args.revcomp_mate == 1, sys.stdout)
        write_mate(args.mate2, 2, args.revcomp_mate == 2, sys.stdout)
    except ValueError as e:
        sys.stderr.write('pe_as_se_reads.py: ' + str(e) + '\n')
        sys.exit(1)
