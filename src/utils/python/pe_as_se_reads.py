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

With --strip-mate-id a trailing ".1"/"_1" (mate 1) or ".2"/"_2" (mate 2) is
also removed from the read ID, for mate IDs such as fastq-dump --readids
"SRR.1.1"/"SRR.1.2". Only the first record of each mate is compared: the
run stops if the two mates do not get the same ID once stripped, or if they
already have the same ID (e.g. plain "SRR.506" IDs, where the number is the
spot: stripping would merge spot 1 of mate 1 with spot 2 of mate 2); without
the option a warning is printed when the option would make the first IDs
equal.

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


def strip_mate(read_id, mate, strip_mate_id = False):
    '''Remove the own mate tag "/<mate>" (and with strip_mate_id ".<mate>",
    "_<mate>") from the end of a read ID.'''
    seps = ('/', '.', '_') if strip_mate_id else ('/',)
    for sep in seps:
        tag = sep + str(mate)
        if read_id.endswith(tag) and len(read_id) > len(tag):
            return read_id[:-len(tag)]
    return read_id


def se_header(header, mate, strip_mate_id = False):
    '''"id/1 desc" (mate 1) -> "id 1 desc"'''
    parts = header.split(None, 1)
    read_id = strip_mate(parts[0] if parts else '', mate, strip_mate_id)
    new = read_id + ' ' + str(mate)
    if len(parts) > 1:
        new = new + ' ' + parts[1]
    return new


def first_read_id(path):
    '''ID of the first record of a file (None if empty or stdin).'''
    if path == '-':
        return None
    handle = open_fastq(path)
    header = handle.readline()
    handle.close()
    if not header.strip():
        return None
    parts = header[1:].split(None, 1)
    return parts[0] if parts else ''


def check_mate_ids(mate1, mate2, strip_mate_id):
    '''Compare the first read IDs of the first file of each mate (the two
    read files, or Trimmomatic's paired survivors: their first records are
    the two mates of one fragment). Return an error message
    (strip_mate_id and the IDs still differ), a warning (the IDs differ but
    strip_mate_id would make them equal) or None.'''
    id1, id2 = first_read_id(mate1[0]), first_read_id(mate2[0])
    if id1 is None or id2 is None:
        return None
    if strip_mate_id:
        if id1 == id2:
            return ('error', 'the first reads of the two mates already have '
                    'the same read ID ("' + id1 + '"), so --strip-mate-id '
                    '(PE_AS_SE_STRIP_MATE_ID) is not needed, and it would '
                    'remove a trailing .1/.2 that is not a mate number (e.g. '
                    'the spot number of "SRR.1" and "SRR.2"), merging '
                    'different fragments')
        if strip_mate(id1, 1, True) != strip_mate(id2, 2, True):
            return ('error', 'the first reads of the two mates ("' + id1 +
                    '", "' + id2 + '") do not get the same ID once the '
                    'mate number is removed: read IDs not as expected '
                    '(e.g. "SRR.1.1"/"SRR.1.2"); do not use --strip-mate-id '
                    '(PE_AS_SE_STRIP_MATE_ID) with these reads')
    elif strip_mate(id1, 1) != strip_mate(id2, 2) and \
         strip_mate(id1, 1, True) == strip_mate(id2, 2, True):
        return ('warning', 'the two mates of a fragment have different read '
                'IDs ("' + id1 + '", "' + id2 + '"), so they are counted as '
                'two fragments; set PE_AS_SE_STRIP_MATE_ID=True '
                '(--strip-mate-id) to merge them')
    return None


def write_mate(paths, mate, revcomp, out, strip_mate_id = False):
    for path in paths:
        handle = open_fastq(path)
        for header, seq, qual in fastq_records(handle, path):
            if revcomp:
                seq = seq.translate(COMPLEMENT)[::-1]
                qual = qual[::-1]
            out.write('@' + se_header(header, mate, strip_mate_id) + '\n' +
                      seq + '\n+\n' + qual + '\n')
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
    parser.add_argument('--strip-mate-id', action = 'store_true',
                        dest = 'strip_mate_id',
                        help = 'Also remove a trailing .1/_1 (mate 1) or .2/_2 '
                               '(mate 2) from the read IDs')
    args = parser.parse_args()

    try:
        check = check_mate_ids(args.mate1, args.mate2, args.strip_mate_id)
        if check is not None:
            sys.stderr.write('pe_as_se_reads.py: ' + check[0] + ': ' +
                             check[1] + '\n')
            if check[0] == 'error':
                sys.exit(1)
        write_mate(args.mate1, 1, args.revcomp_mate == 1, sys.stdout,
                   args.strip_mate_id)
        write_mate(args.mate2, 2, args.revcomp_mate == 2, sys.stdout,
                   args.strip_mate_id)
    except ValueError as e:
        sys.stderr.write('pe_as_se_reads.py: ' + str(e) + '\n')
        sys.exit(1)
