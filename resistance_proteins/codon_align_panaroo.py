#!/usr/bin/env python3
"""Codon-aware MAFFT alignment for Panaroo gene clusters.

Aligns deduplicated protein sequences with MAFFT, back-translates to a
codon-preserving nucleotide alignment, and writes FASTA headers formatted as
`><annotation_id> <genome_id> <gene_cluster>` for compatibility with fastGEAR
and `plot_fastgear_mosaicism()`.
"""

import argparse
import csv
import subprocess
import tempfile
from pathlib import Path


def load_id_meta(header_csv: Path, pa_csv: Path):
    with open(header_csv, newline="") as fh:
        hdr = next(csv.reader(fh))
    genomes = [g.strip() for g in hdr[3:]]
    meta = {}
    with open(pa_csv, newline="") as fh:
        for row in csv.reader(fh):
            if not row or row[0].strip().lower() == "gene":
                continue
            cl = row[0].strip()
            for g, cell in zip(genomes, row[3:]):
                for raw in cell.split(";"):
                    aid = raw.strip()
                    if aid and aid not in meta:
                        meta[aid] = (g, cl)
    return meta


def read_fasta(fp: Path):
    recs = []
    cur, buf = None, []
    with open(fp) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    recs.append((cur, "".join(buf)))
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if cur is not None:
        recs.append((cur, "".join(buf)))
    return recs


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--presence", required=True, type=Path, help="Panaroo gene presence/absence CSV (subset)")
    ap.add_argument("--header", required=True, type=Path, help="Panaroo header CSV (genome column order)")
    ap.add_argument("--proteins", required=True, type=Path, help="Input protein FASTA")
    ap.add_argument("--dna", required=True, type=Path, help="Input nucleotide FASTA")
    ap.add_argument("--out-proteins", required=True, type=Path, help="Output aligned protein FASTA")
    ap.add_argument("--out-dna", required=True, type=Path, help="Output codon-aligned DNA FASTA")
    ap.add_argument("--mafft", default="mafft", help="Path to mafft binary (default: mafft)")
    ap.add_argument("--threads", type=int, default=4, help="MAFFT threads (default: 4)")
    args = ap.parse_args()

    meta = load_id_meta(args.header, args.presence)
    prots = read_fasta(args.proteins)
    dnas = dict(read_fasta(args.dna))

    uniq = {}
    prot_keys = []
    bad_frame = 0
    for aid, pseq in prots:
        pclean = pseq.rstrip("*")
        dseq = dnas[aid].upper()
        if len(dseq) not in (3 * len(pclean), 3 * (len(pclean) + 1)):
            bad_frame += 1
        if pclean not in uniq:
            uniq[pclean] = f"U{len(uniq)}"
        prot_keys.append((aid, pclean, dseq))

    with tempfile.TemporaryDirectory() as td:
        in_fa = Path(td) / "uniq.faa"
        out_fa = Path(td) / "uniq.aln"
        with open(in_fa, "w") as fh:
            for pclean, uid in uniq.items():
                fh.write(f">{uid}\n{pclean}\n")
        res = subprocess.run(
            [args.mafft, "--auto", "--thread", str(args.threads), str(in_fa)],
            capture_output=True,
            text=True,
            check=True,
        )
        out_fa.write_text(res.stdout)
        aln_map = dict(read_fasta(out_fa))

    aln_aa_len = len(next(iter(aln_map.values())))
    n_written = 0
    n_skipped = 0
    with open(args.out_proteins, "w") as fp, open(args.out_dna, "w") as fd:
        for aid, pclean, dseq in prot_keys:
            paln = aln_map[uniq[pclean]]
            g, cl = meta.get(aid, ("unknown", "unknown"))
            hdr = f">{aid} {g} {cl}"
            if len(dseq) >= 3 * len(pclean):
                codons = []
                ci = 0
                for ch in paln:
                    if ch == "-":
                        codons.append("---")
                    else:
                        codons.append(dseq[3 * ci : 3 * ci + 3])
                        ci += 1
                daln = "".join(codons).lower()
                if len(daln) == 3 * aln_aa_len:
                    fp.write(f"{hdr}\n{paln}\n")
                    wrapped = "\n".join(daln[i : i + 60] for i in range(0, len(daln), 60))
                    fd.write(f"{hdr}\n{wrapped}\n")
                    n_written += 1
                    continue
            n_skipped += 1

    print(
        f"Aligned {n_written}/{len(prots)} sequences ({len(uniq)} unique proteins) -> "
        f"{aln_aa_len} aa / {3 * aln_aa_len} bp (skipped={n_skipped}, bad_frame={bad_frame})"
    )


if __name__ == "__main__":
    main()
