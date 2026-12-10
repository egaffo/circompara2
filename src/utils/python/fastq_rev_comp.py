#!/usr/bin/env python2
'''
Write to stdout the reverse complement of the input FASTQ reads.

Reads are streamed one record at a time, so memory use does not depend on
the input size. The output format matches the one previously produced with
HTSeq (SequenceWithQualities.get_reverse_complement + write_to_fastq_file):
read names get the "revcomp_of_" prefix, which downstream scripts
(get_circompara_counts.R) strip to match mates.
'''

import argparse, gzip, sys, string

COMPLEMENT = string.maketrans('ACGTNacgtn', 'TGCANtgcan')

def fastq_records(handle):
    '''Yield (name, seq, qual) tuples from a FASTQ stream.'''
    while True:
        header = handle.readline()
        if not header:
            return
        seq  = handle.readline().rstrip('\r\n')
        plus = handle.readline()
        qual = handle.readline().rstrip('\r\n')
        if not header.startswith('@') or not plus.startswith('+'):
            raise ValueError('Malformed FASTQ record: ' + header.strip())
        if len(seq) != len(qual):
            raise ValueError('Sequence and quality lengths differ in record ' +
                             header.strip())
        yield header[1:].rstrip('\r\n'), seq, qual

def write_revcomp(records, out):
    for name, seq, qual in records:
        out.write('@revcomp_of_' + name + '\n' +
                  seq.translate(COMPLEMENT)[::-1] + '\n' +
                  '+\n' +
                  qual[::-1] + '\n')

if __name__ == '__main__':

    ## Handle parameter arguments
    parser = argparse.ArgumentParser(description = "Return to stdout \
            the reverse complement of the input FASTQ reads.")

    parser.add_argument('-f', '--fastq-file',
            action = 'store',
            dest = "fastq_file",
            required = True,
            type = str,
            help = "The FASTQ file to be reverse complemented. Gzip\'d files "\
                   "and stdin are supported. Set '-' to read from stdin")
    parser.add_argument('-e','--quality-encoding',
            action = 'store',
            dest = "quality_encoding",
            required = False,
            default = 'phred',
            type = str,
            choices = ['phred'],
            help = "The quality encoding used in the FASTQ file. Qualities "\
                   "are reversed as they are, so only Phred encodings are "\
                   "supported")

    args = parser.parse_args()

    ## handle compressed files
    if args.fastq_file == '-':
        f = sys.stdin
    elif args.fastq_file.endswith('.gz'):
        f = gzip.open(args.fastq_file, 'rb')
    else:
        f = open(args.fastq_file, 'r')

    write_revcomp(fastq_records(f), sys.stdout)
