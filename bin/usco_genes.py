#!/usr/bin/env python3
"""Collect nuclear BUSCO single-copy genes (USCOs) for a phylogeny.

Two subcommands, mirroring the mitochondrial harvest/aggregate pair:

  harvest    one sample: read the protein sequences of the complete
             single-copy BUSCO genes from the BUSCO output folder (plain or
             packed into run_*/details.tar.gz by the MARKERS step) and write
             them to one FASTA, header ">GENE|LABEL".

  aggregate  all samples: drop samples with fewer than --min-genes genes,
             keep genes present in at least --min-occupancy of the remaining
             samples (and in at least --min-taxa), and write one protein FASTA
             per kept gene plus an occupancy table.

Only complete single-copy genes are used: fragmented genes are partial by
definition, and duplicated genes have no clear one-to-one copy to compare.
Standard library only, so it runs in a plain python image.
"""
import argparse
import glob
import math
from fractions import Fraction
import os
import re
import sys
import tarfile

SC_DIR = 'busco_sequences/single_copy_busco_sequences/'


def sanitize_label(s):
    """Newick-safe ASCII token (same rule as harvest_mito_genes.py)."""
    s = (s or '').strip()
    s = re.sub(r'\s+', '_', s)
    s = re.sub(r'[^A-Za-z0-9_.-]', '', s)
    return s


def parse_fasta_text(text):
    out, header, seq = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith('>'):
            if header is not None:
                out.append((header, ''.join(seq)))
            header, seq = line[1:].strip(), []
        elif line:
            seq.append(line)
    if header is not None:
        out.append((header, ''.join(seq)))
    return out


def gene_seq(text):
    """Protein sequence of one single-copy .faa; None if empty or ambiguous.

    A single-copy file should hold one record. If it holds more, the copies
    are not one-to-one, so the gene is skipped for this sample.
    """
    recs = [s for _h, s in parse_fasta_text(text) if s]
    if len(recs) != 1:
        return None
    seq = recs[0].rstrip('*').upper()
    return seq or None


def read_busco_dir(busco_dir):
    """gene id -> protein sequence for the complete single-copy BUSCOs."""
    genes = {}
    for run in sorted(glob.glob(os.path.join(busco_dir, 'run_*'))):
        plain = os.path.join(run, SC_DIR)
        if os.path.isdir(plain):
            for f in sorted(os.listdir(plain)):
                if f.endswith('.faa'):
                    with open(os.path.join(plain, f)) as fh:
                        seq = gene_seq(fh.read())
                    if seq:
                        genes.setdefault(f[:-4], seq)
        packed = os.path.join(run, 'details.tar.gz')
        if os.path.isfile(packed):
            with tarfile.open(packed) as tar:
                for m in tar.getmembers():
                    name = m.name[2:] if m.name.startswith('./') else m.name
                    if not (m.isfile() and name.startswith(SC_DIR) and name.endswith('.faa')):
                        continue
                    fh = tar.extractfile(m)
                    if fh is None:
                        continue
                    seq = gene_seq(fh.read().decode('ascii', 'replace'))
                    if seq:
                        genes.setdefault(os.path.basename(name)[:-4], seq)
    return genes


def cmd_harvest(args):
    label = sanitize_label(args.label) or sanitize_label(args.sample_id) or 'unknown'
    genes = read_busco_dir(args.busco_dir)
    with open(args.out, 'w') as fh:
        for g in sorted(genes):
            fh.write('>%s|%s\n%s\n' % (g, label, genes[g]))
    sys.stderr.write('[usco harvest] %s: %d complete single-copy genes\n'
                     % (args.sample_id, len(genes)))
    return 0


def load_sample(path):
    """(label, {gene: seq}) from one harvest FASTA."""
    with open(path) as fh:
        recs = parse_fasta_text(fh.read())
    label, genes = None, {}
    for header, seq in recs:
        gene, _, lab = header.partition('|')
        label = label or lab
        genes[gene] = seq
    return label, genes


def cmd_aggregate(args):
    files = sorted(glob.glob(os.path.join(args.in_dir, '*.usco.faa')))
    samples = []    # (sample_id, label, genes)
    for f in files:
        sid = os.path.basename(f)[:-len('.usco.faa')]
        label, genes = load_sample(f)
        samples.append((sid, label or sid, genes))

    # Two kept samples with the same species label would give duplicate tips;
    # rename them label__sample_id, as the mitochondrial trees do.
    seen = {}
    for _sid, label, g in samples:
        if len(g) >= args.min_genes:
            seen[label] = seen.get(label, 0) + 1
    samples = [(sid, '%s__%s' % (label, sid) if seen.get(label, 0) > 1 else label, g)
               for sid, label, g in samples]

    kept = [s for s in samples if len(s[2]) >= args.min_genes]
    n_kept = len(kept)
    # Fraction(str(x)) avoids float rounding (0.55 * 100 = 55.000...01 -> 56).
    need = max(args.min_taxa,
               int(math.ceil(Fraction(str(args.min_occupancy)) * n_kept)))

    count = {}
    for _sid, _label, genes in kept:
        for g in genes:
            count[g] = count.get(g, 0) + 1
    used = sorted(g for g, c in count.items() if c >= need)

    os.makedirs(os.path.join(args.outdir, 'usco'), exist_ok=True)
    # The "BUSCO_" prefix keeps partition names from starting with a digit.
    for g in used:
        with open(os.path.join(args.outdir, 'usco', 'BUSCO_%s.faa' % g), 'w') as fh:
            for _sid, label, genes in kept:
                if g in genes:
                    fh.write('>%s\n%s\n' % (label, genes[g]))

    # A sample is in the tree only if at least one of its genes was kept.
    used_set = set(used)

    def n_used_of(genes):
        return len(used_set & set(genes)) if len(genes) >= args.min_genes else 0

    with open(os.path.join(args.outdir, 'usco_occupancy.tsv'), 'w') as fh:
        fh.write('sample\tlabel\tcomplete_single_copy\tin_tree\tgenes_in_tree\n')
        for sid, label, genes in samples:
            n_used = n_used_of(genes)
            fh.write('%s\t%s\t%d\t%s\t%d\n' % (sid, label, len(genes),
                                                'yes' if n_used else 'no', n_used))

    with open(os.path.join(args.outdir, 'usco_occupancy_mqc.tsv'), 'w') as fh:
        fh.write('# id: "usco_occupancy"\n'
                 '# section_name: "Nuclear BUSCO genes for the phylogeny"\n'
                 '# description: "Complete single-copy BUSCO genes per sample. '
                 'Samples with fewer than %d are left out of the nuclear tree; '
                 'genes found in fewer than %d of the remaining samples are '
                 'dropped. %d genes kept."\n'
                 '# plot_type: "table"\n' % (args.min_genes, need, len(used)))
        fh.write('Sample\tComplete_single_copy\tIn_tree\tGenes_in_tree\n')
        for sid, _label, genes in samples:
            n_used = n_used_of(genes)
            fh.write('%s\t%d\t%s\t%d\n' % (sid, len(genes), 'yes' if n_used else 'no',
                                           n_used))

    sys.stderr.write('[usco aggregate] %d of %d samples kept (>= %d genes); '
                     '%d genes in >= %d samples\n'
                     % (n_kept, len(samples), args.min_genes, len(used), need))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)

    h = sub.add_parser('harvest')
    h.add_argument('--busco-dir', required=True)
    h.add_argument('--sample-id', required=True)
    h.add_argument('--label', default='')
    h.add_argument('--out', required=True)

    a = sub.add_parser('aggregate')
    a.add_argument('--in-dir', required=True)
    a.add_argument('--outdir', required=True)
    a.add_argument('--min-genes', type=int, default=50,
                   help='leave out samples with fewer complete single-copy genes')
    a.add_argument('--min-occupancy', type=float, default=0.5,
                   help='keep genes found in at least this fraction of kept samples')
    a.add_argument('--min-taxa', type=int, default=4,
                   help='and in at least this many samples')

    args = ap.parse_args(argv)
    return cmd_harvest(args) if args.cmd == 'harvest' else cmd_aggregate(args)


if __name__ == '__main__':
    sys.exit(main())
