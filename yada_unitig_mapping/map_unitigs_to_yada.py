#!/usr/bin/env python3
"""
Map GWAS unitigs onto gene sequences (e.g. Nick's trimeric autotransporter / yadA set).

A unitig "maps" to a gene if its sequence (or its reverse complement) occurs
exactly inside the gene's DNA sequence. No dependencies beyond Python 3.

Usage:
  python3 map_unitigs_to_yada.py --unitigs UNITIG_TABLE.tsv[.gz] \
      --genes Mcat_yada_pfam_dna_nr.fasta [--genes other.fasta ...] \
      --out unitig_to_yada_map.tsv

The unitig table needs a column called 'unitig' (or 'variant'). All the other
columns (beta, p-values, gene...) are kept in the output next to the mapping.
Output (one row per unitig x gene hit; unitigs with no hit are kept, with 'NA'):
  <all unitig columns>  yada_gene  yada_fasta  strand  start_in_gene
A summary per gene is printed at the end and written to <out>.summary.tsv.
"""
import argparse
import csv
import gzip
import sys
from collections import Counter, defaultdict

COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_fasta(path):
    name, chunks = None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks).upper()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--unitigs", required=True, help="TSV (optionally .gz) with a 'unitig' or 'variant' column")
    ap.add_argument("--genes", required=True, action="append", help="gene FASTA (repeat for several)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--seq-col", default=None, help="name of the unitig sequence column (auto-detected otherwise)")
    args = ap.parse_args()

    genes = []  # (fasta_name, gene_id, seq)
    for fa in args.genes:
        n = 0
        for gid, seq in read_fasta(fa):
            genes.append((fa.split("/")[-1], gid, seq))
            n += 1
        print(f"Read {n} gene sequences from {fa}", file=sys.stderr)
    if not genes:
        sys.exit("No gene sequences found.")

    with open_text(args.unitigs) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols = rd.fieldnames or []
        seq_col = args.seq_col
        if seq_col is None:
            for cand in ("unitig", "variant", "Unitig", "Variant", "sequence"):
                if cand in cols:
                    seq_col = cand
                    break
        if seq_col is None or seq_col not in cols:
            sys.exit(f"Could not find a unitig column. Columns are: {cols}")
        rows = list(rd)
    print(f"Read {len(rows)} unitigs (column '{seq_col}')", file=sys.stderr)

    out_cols = cols + ["yada_gene", "yada_fasta", "strand", "start_in_gene"]
    per_gene = defaultdict(set)
    mapped_unitigs = 0
    with open(args.out, "w", newline="") as oh:
        wr = csv.writer(oh, delimiter="\t")
        wr.writerow(out_cols)
        for r in rows:
            u = (r[seq_col] or "").strip().upper()
            rc = revcomp(u)
            hits = []
            if u:
                for fa, gid, seq in genes:
                    p = seq.find(u)
                    if p >= 0:
                        hits.append((gid, fa, "+", p + 1))
                    else:
                        p = seq.find(rc)
                        if p >= 0:
                            hits.append((gid, fa, "-", p + 1))
            base = [r[c] for c in cols]
            if hits:
                mapped_unitigs += 1
                for gid, fa, strand, pos in hits:
                    per_gene[gid].add(u)
                    wr.writerow(base + [gid, fa, strand, pos])
            else:
                wr.writerow(base + ["NA", "NA", "NA", "NA"])

    print(f"\n{mapped_unitigs} of {len(rows)} unitigs map to at least one gene", file=sys.stderr)
    summ = args.out + ".summary.tsv"
    with open(summ, "w", newline="") as sh:
        w = csv.writer(sh, delimiter="\t")
        w.writerow(["yada_gene", "n_unitigs"])
        for gid, us in sorted(per_gene.items(), key=lambda kv: -len(kv[1])):
            w.writerow([gid, len(us)])
    print("Unitigs per gene (top 15):", file=sys.stderr)
    for gid, n in Counter({g: len(u) for g, u in per_gene.items()}).most_common(15):
        print(f"  {gid}\t{n}", file=sys.stderr)
    print(f"\nWrote {args.out} and {summ}", file=sys.stderr)


if __name__ == "__main__":
    main()
