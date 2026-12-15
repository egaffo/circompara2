#!/usr/bin/env python2

import argparse

if __name__ == '__main__':

    usage = """
            Switch the strand (column 6) of circRNA_finder BED files, in
            place. circRNA_finder assumes antisense reads (dUTP libraries) and
            reports the strand opposite to the read alignments, which is wrong
            when STAR aligned sense reads.
            """

    parser = argparse.ArgumentParser(description = usage)
    parser.add_argument('bed', nargs = '+', help = 'BED files to modify')
    args = parser.parse_args()

    switch = {'+': '-', '-': '+'}

    for filename in args.bed:
        with open(filename) as f:
            lines = [l.rstrip('\n').split('\t') for l in f]
        for fields in lines:
            if len(fields) > 5:
                fields[5] = switch.get(fields[5], fields[5])
        with open(filename, 'w') as f:
            for fields in lines:
                f.write('\t'.join(fields) + '\n')
