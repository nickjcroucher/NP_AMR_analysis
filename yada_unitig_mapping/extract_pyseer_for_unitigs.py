#!/usr/bin/env python3
"""
Pull p-value / beta / SE / allele frequency for a list of unitigs out of a (large) pyseer results file.
Each unitig is looked up as written in the FASTA, and, if not found, as its reverse complement
(pyseer can write the unitig on either strand).

Usage (no dependencies, Python 3):
  python3 extract_pyseer_for_unitigs.py --pyseer Mcat_Pooled_cov_pyseer.txt \
      --fasta clean_gwas_export/Meta_Mcat_Pooled_987_sig.fasta --out Meta_Mcat_Pooled_987_sig_pyseer.tsv

Output columns: unitig_id, Unitig_sequence, pyseer_strand, af, lrt_pvalue, beta, beta_se, notes
"""
import argparse
import csv
import gzip
import sys

COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_fasta(p):
    name, chunks = None, []
    with opener(p) as fh:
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
    ap.add_argument("--pyseer", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    wanted = {}  # sequence in the pyseer file's orientation (either strand) -> (unitig_id, fasta seq, strand)
    ids = []
    for uid, seq in read_fasta(a.fasta):
        ids.append((uid, seq))
        wanted[seq] = (uid, seq, "+")
        wanted.setdefault(revcomp(seq), (uid, seq, "-"))
    print(f"Looking for {len(ids)} unitigs", file=sys.stderr)

    found = {}
    n = 0
    with opener(a.pyseer) as fh:
        rd = csv.reader(fh, delimiter="\t")
        hdr = next(rd)
        col = {h: i for i, h in enumerate(hdr)}
        need = ["variant", "af", "lrt-pvalue", "beta", "beta-std-err"]
        miss = [c for c in need if c not in col]
        if miss:
            sys.exit(f"Columns not found in {a.pyseer}: {miss}. Header is: {hdr[:12]}")
        inotes = col.get("notes")
        for row in rd:
            n += 1
            hit = wanted.get(row[col["variant"]].upper())
            if hit and hit[0] not in found:
                found[hit[0]] = (hit[1], hit[2], row[col["af"]], row[col["lrt-pvalue"]],
                                 row[col["beta"]], row[col["beta-std-err"]],
                                 row[inotes] if inotes is not None and inotes < len(row) else "")
    print(f"Scanned {n} rows; found {len(found)} of {len(ids)} unitigs", file=sys.stderr)

    with open(a.out, "w", newline="") as oh:
        w = csv.writer(oh, delimiter="\t")
        w.writerow(["unitig_id", "Unitig_sequence", "pyseer_strand", "af", "lrt_pvalue", "beta", "beta_se", "notes"])
        for uid, seq in ids:
            f = found.get(uid)
            w.writerow([uid, seq] + (list(f[1:]) if f else ["NA"] * 6))
    missing = [u for u, _ in ids if u not in found]
    if missing:
        print(f"WARNING: {len(missing)} unitigs not found, e.g. {missing[:5]}", file=sys.stderr)
    print(f"Wrote {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()

