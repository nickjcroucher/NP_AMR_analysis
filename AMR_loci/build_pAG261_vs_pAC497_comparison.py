#!/usr/bin/env python3
"""Build protein-level (blastp) comparison between M. catarrhalis pAG261_9 and H. influenzae pAC497_18.

Nucleotide comparisons (minimap2 -x asm20 and blastn -evalue 1e-3) yield zero hits
between the F-type conjugative M. catarrhalis plasmid pAG261_9 (40.5 kb) and the
P-type conjugative H. influenzae plasmid pAC497_18 (34.1 kb). This script translates
all Bakta CDSs on both plasmids, runs blastp (-evalue 1e-3, alignment >= 80 aa),
and writes genomic-coordinate CDS homology links to ./AMR_loci/pAG261_vs_pAC497_blastp.paf
for plotting with plot_locus_comparison().
"""

import csv
import os
import subprocess
import tempfile

CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "AGT": "S", "AGC": "S", "CCT": "P", "CCC": "P",
    "CCA": "P", "CCG": "P", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
    "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGA": "*", "CAT": "H",
    "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D",
    "GAC": "D", "GAA": "E", "GAG": "E", "TGT": "C", "TGC": "C", "TGG": "W", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

BLASTP = "/Users/nc3/miniconda3/envs/comparisons/bin/blastp"
if not os.path.exists(BLASTP):
    BLASTP = "blastp"


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def translate(s: str) -> str:
    return "".join(CODON.get(s[i : i + 3], "X") for i in range(0, len(s) - 2, 3)).rstrip("*")


def read_fa(path: str) -> str:
    with open(path) as f:
        return "".join(l.strip() for l in f if l.strip() and not l.startswith(">")).upper()


def load_cds(fa_path: str, tsv_path: str, rot_off: int = 0):
    seq = read_fa(fa_path)
    seq_len = len(seq)
    feats = {}
    with open(tsv_path) as f:
        for _ in range(5):
            next(f)
        for row in csv.DictReader(f, delimiter="\t"):
            if row["Type"] != "cds":
                continue
            orig_st = int(row["Start"])
            orig_en = int(row["Stop"])
            strand = row["Strand"]
            lt = row["Locus Tag"]
            st = ((orig_st - 1 - rot_off) % seq_len) + 1
            en = ((orig_en - 1 - rot_off) % seq_len) + 1
            if st > en:
                continue
            sub = seq[st - 1 : en]
            if strand == "-":
                sub = revcomp(sub)
            feats[lt] = {
                "start": st,
                "end": en,
                "strand": strand,
                "gene": row["Gene"],
                "product": row["Product"],
                "aa": translate(sub),
            }
    return seq_len, feats


def main():
    ag_id = "46321_1_343_plasmid_AG261_rot"
    ac_id = "46358_2_52_plasmid_AC497"

    ag_len, ag_feats = load_cds(
        "plasmid_annotations/46321_1_343_plasmid_AG261_rot.fa",
        "plasmid_annotations/46321_1#343_plasmid_AG261.tsv",
        rot_off=4295,
    )
    ac_len, ac_feats = load_cds(
        "plasmid_annotations/46358_2_52_plasmid_AC497.fa",
        "plasmid_annotations/46358_2_52_plasmid_AC497.tsv",
        rot_off=0,
    )

    with tempfile.TemporaryDirectory() as td:
        ag_faa = os.path.join(td, "ag261.faa")
        ac_faa = os.path.join(td, "ac497.faa")
        with open(ag_faa, "w") as f:
            for lt, d in ag_feats.items():
                f.write(f">{lt}\n{d['aa']}\n")
        with open(ac_faa, "w") as f:
            for lt, d in ac_feats.items():
                f.write(f">{lt}\n{d['aa']}\n")

        res = subprocess.run(
            [
                BLASTP,
                "-query", ag_faa,
                "-subject", ac_faa,
                "-evalue", "1e-3",
                "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore",
            ],
            capture_output=True,
            text=True,
            check=True,
        )

    out_paf = "AMR_loci/pAG261_vs_pAC497_blastp.paf"
    hits = []
    for line in res.stdout.splitlines():
        q, s, pid, alen, qst, qen, sst, sen, ev, bits = line.split("\t")
        pid_f = float(pid) / 100.0
        alen_i = int(alen)
        if alen_i < 80:
            continue
        qf = ag_feats[q]
        sf = ac_feats[s]
        # Map aligned aa intervals back to 0-based genomic coordinates
        if qf["strand"] == "+":
            gq_st = qf["start"] - 1 + (int(qst) - 1) * 3
            gq_en = qf["start"] - 1 + int(qen) * 3
        else:
            gq_en = qf["end"] - (int(qst) - 1) * 3
            gq_st = qf["end"] - int(qen) * 3

        if sf["strand"] == "+":
            gs_st = sf["start"] - 1 + (int(sst) - 1) * 3
            gs_en = sf["start"] - 1 + int(sen) * 3
        else:
            gs_en = sf["end"] - (int(sst) - 1) * 3
            gs_st = sf["end"] - int(sen) * 3

        rel_strand = "+" if qf["strand"] == sf["strand"] else "-"
        bp_len = alen_i * 3
        n_match = int(round(bp_len * pid_f))
        de = max(0.0, 1.0 - pid_f)
        hits.append(
            f"{ag_id}\t{ag_len}\t{gq_st}\t{gq_en}\t{rel_strand}\t"
            f"{ac_id}\t{ac_len}\t{gs_st}\t{gs_en}\t{n_match}\t{bp_len}\t60\t"
            f"de:f:{de:.4f}\tAS:i:{int(round(float(bits)))}"
        )
        print(
            f"  {q} ({qf['gene'] or qf['product'][:32]}) [{gq_st}-{gq_en} {qf['strand']}] "
            f"<-> {s} ({sf['gene'] or sf['product'][:32]}) [{gs_st}-{gs_en} {sf['strand']}] "
            f"({rel_strand}) aa_id={pid}% len={alen_i}aa E={ev}"
        )

    with open(out_paf, "w") as out:
        for h in hits:
            out.write(h + "\n")
    print(f"Wrote {len(hits)} blastp CDS links to {out_paf}")


if __name__ == "__main__":
    main()
