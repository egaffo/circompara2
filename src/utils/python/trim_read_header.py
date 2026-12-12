#!/usr/bin/env python2

import os, re, sys, argparse, gzip
from collections import namedtuple

def fq_blocks(lines):
    """
    Iterates over FASTQ text lines and yields
    NamedTuple instances of the FASTQ with attributes 
    fq.name, fq.seq, fq.plus, fq.qual
    """
    FQ = namedtuple("fq_tuple", "name, seq, plus, qual")
    
    I = lines.__iter__()

    try:
        while I:
            name = I.next().rstrip()
            seq = I.next().rstrip()
            plus = I.next().rstrip()
            qual = I.next().rstrip()
        
            yield FQ(name, seq, plus, qual)
    except StopIteration:
        pass

def output_fixed(filename, suffix, keep_description = False,
                 mate_in_description = False):

    ## handle compressed files 
    if filename.endswith('.gz'):
        f = gzip.open(filename, 'rb')
    elif filename == '-':
        f = sys.stdin
    else:
        f = open(filename, 'r')
    
    for fq in fq_blocks(f):

        if mate_in_description:
            ## header written by pe_as_se_reads.py: "@id mate [description]"
            parts = fq.name.split(None, 2)
            if len(parts) < 2 or parts[1] not in ('1', '2'):
                sys.stderr.write('trim_read_header.py: no mate number (1 or 2) '\
                                 'after the read ID in header ' + fq.name + '\n')
                sys.exit(1)
            name = parts[0] + suffix + parts[1]
            if keep_description and len(parts) > 2:
                name = name + ' ' + parts[2]
            print name
        elif keep_description:
            ## append the suffix to the read ID (up to the first white
            ## space) and keep the rest of the header unchanged
            parts = re.split(r'(\s)', fq.name, 1)
            parts[0] = parts[0] + suffix
            print ''.join(parts)
        else:
            print fq.name.split(" ")[0] + suffix
        print fq.seq
        print fq.plus
        print fq.qual

if __name__ == '__main__':

    usage = """
            Reduce read name to ID only, discard description if present.
            Optionally, append suffix to read ID. It can concatenate 
            paired-end reads and append '1' and '2' suffixes by default.
            """

    parser = argparse.ArgumentParser(description = usage, 
                                     formatter_class = argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-f', '--mate1', default = '-', required = True,
                        help = 'A FASTQ file or stream. Gzip\'d file '\
                               'supported. Use - for stream input')
    parser.add_argument('-r', '--mate2', default = None, required = False,
                        help = 'A FASTQ file. Gzip\'d file supported')
    parser.add_argument('-s', '--suffix', type = str, dest = 'suffix', 
                        default = '',
                        help = 'Suffix to append to read ID. '\
                               'When paired-end reads, the string is '\
                               'prepended to the default "1" and "2" suffixes')
    parser.add_argument('-k', '--keep-description', action = 'store_true',
                        dest = 'keep_description',
                        help = 'Do not trim the read header: only append '\
                               'the suffix to the read ID (the text before '\
                               'the first white space)')
    parser.add_argument('-m', '--mate-in-description', action = 'store_true',
                        dest = 'mate_in_description',
                        help = 'The first word after the read ID is the mate '\
                               'number (1 or 2), as written by '\
                               'pe_as_se_reads.py: append it to the suffix '\
                               'and remove it from the description. Single '\
                               'input file only')
    args = parser.parse_args()

    if args.mate_in_description and args.mate2:
        parser.error('-m/--mate-in-description works on a single input')

    suffix = args.suffix

    if args.mate2:
        suffix = args.suffix + '1'
    
    output_fixed(args.mate1, suffix, args.keep_description,
                 args.mate_in_description)

    if args.mate2:
        suffix = args.suffix + '2'
        output_fixed(args.mate2, suffix, args.keep_description)

