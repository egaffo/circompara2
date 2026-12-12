#!/usr/bin/env python2
'''
Extract gene and exon records from a GTF file with uniform attributes, for
the circRNA host gene annotation (collect_circrnas.py).

Output attributes are always, in this order:
    gene_id "..."; gene_name "..."; gene_biotype "...";
gene_name falls back to the 'gene' attribute (NCBI RefSeq GTF) and then to
gene_id; gene_biotype falls back to 'gene_type' (GENCODE) and then to '.'.

Mode 'genes' (default) prints one 'gene' record per gene: the GTF 'gene'
record when present, otherwise the span of the gene's transcript and exon
records (GTFs from GENCODE subsets, UCSC, RefSeq or StringTie often have no
'gene' records). Genes without a 'gene' record are grouped by
(gene_id, chromosome, strand), so a gene ID used on two chromosomes gives
two spans instead of one spanning both.

Mode 'exons' prints the exon records with the uniform attributes.
'''

import argparse, re, sys

ATTR_RE = re.compile(r'\s*([^\s"]+)\s+"?([^";]*)"?\s*;?')


def parse_attributes(field):
    attrs = {}
    for part in field.strip().split(';'):
        part = part.strip()
        if not part:
            continue
        m = ATTR_RE.match(part)
        if m and m.group(1) not in attrs:
            attrs[m.group(1)] = m.group(2)
    return attrs


def uniform_attributes(attrs):
    gene_id = attrs['gene_id']
    gene_name = attrs.get('gene_name', attrs.get('gene', gene_id)) or gene_id
    biotype = attrs.get('gene_biotype', attrs.get('gene_type', '.')) or '.'
    return 'gene_id "%s"; gene_name "%s"; gene_biotype "%s";' % \
           (gene_id, gene_name, biotype)


def read_gtf(handle):
    for line in handle:
        if line.startswith('#') or not line.strip():
            continue
        fields = line.rstrip('\n\r').split('\t')
        if len(fields) < 9:
            continue
        attrs = parse_attributes(fields[8])
        if 'gene_id' not in attrs:
            continue
        yield fields, attrs


def genes(handle, out):
    gene_records = []
    has_gene_record = set()
    derived = {}  ## (gene_id, chr, strand) -> [fields, attrs]
    order = []
    for fields, attrs in read_gtf(handle):
        if fields[2] == 'gene':
            gene_records.append((fields, attrs))
            has_gene_record.add(attrs['gene_id'])
        elif fields[2] in ('transcript', 'exon'):
            key = (attrs['gene_id'], fields[0], fields[6])
            start, end = int(fields[3]), int(fields[4])
            if key not in derived:
                rec = fields[:]
                rec[2] = 'gene'
                rec[5] = '.'
                rec[7] = '.'
                derived[key] = [rec, attrs]
                order.append(key)
            else:
                rec = derived[key][0]
                rec[3] = str(min(int(rec[3]), start))
                rec[4] = str(max(int(rec[4]), end))
                ## a transcript record usually has more gene attributes than
                ## exons of some GTFs; keep the richest one
                if len(attrs) > len(derived[key][1]):
                    derived[key][1] = attrs
    records = gene_records + [derived[k] for k in order
                              if k[0] not in has_gene_record]
    records.sort(key=lambda r: (r[0][0], int(r[0][3]), int(r[0][4])))
    for fields, attrs in records:
        out.write('\t'.join(fields[:8] + [uniform_attributes(attrs)]) + '\n')


def exons(handle, out):
    for fields, attrs in read_gtf(handle):
        if fields[2] == 'exon':
            out.write('\t'.join(fields[:8] + [uniform_attributes(attrs)]) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('gtf', help='Input GTF file; - for stdin')
    parser.add_argument('-m', '--mode', choices=['genes', 'exons'],
                        default='genes',
                        help='Records to print (default: genes)')
    args = parser.parse_args()
    handle = sys.stdin if args.gtf == '-' else open(args.gtf)
    if args.mode == 'genes':
        genes(handle, sys.stdout)
    else:
        exons(handle, sys.stdout)
