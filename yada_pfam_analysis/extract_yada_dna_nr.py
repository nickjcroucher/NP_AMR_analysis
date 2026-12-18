#!/usr/bin/env python3
"""
Extract DNA sequences of all Pfam-validated YadA-type trimeric autotransporter
adhesin CDSs from Panaroo gene_data.csv.tar.gz for H. influenzae and M. catarrhalis,
and generate exact-sequence non-redundant (100% DNA identity) FASTA sets plus a
representative-to-member mapping TSV in ./yada_pfam_analysis/.
"""
import csv
import io
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

WS = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis")
PANAROO_DIR = Path("/Users/nc3/Documents/NP_colonisation/genomes/panaroo")
YADA_DIR = WS / "yada_pfam_analysis"
HITS_DIR = YADA_DIR / "hmmsearch_out"


def load_hits(species_key: str):
    hits = {}
    with open(HITS_DIR / f"{species_key}_yada_pfam_hits.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            hits[(r["genome"], r["annotation_id"])] = r
    return hits


def stream_dna(tar_path: Path, hits: dict, sp_prefix: str):
    records = []
    with tarfile.open(tar_path, "r:gz") as tf:
        mem = next(m for m in tf.getmembers() if m.name.endswith("gene_data.csv"))
        rdr = csv.DictReader(io.TextIOWrapper(tf.extractfile(mem), encoding="utf-8", errors="replace"))
        for row in rdr:
            key = (row["gff_file"], row["annotation_id"])
            if key not in hits:
                continue
            h = hits[key]
            dna = row["dna_sequence"].strip().upper()
            seq_id = f"{sp_prefix}|{row['gff_file']}|{row['annotation_id']}"
            records.append((seq_id, dna, h))
    return records


def write_fasta(path: Path, entries):
    with open(path, "w") as fh:
        for hdr, seq in entries:
            fh.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")


def deduplicate(records):
    by_seq = defaultdict(list)
    for seq_id, dna, h in records:
        by_seq[dna].append((seq_id, h))
    nr_fasta = []
    nr_map = []
    for dna, members in sorted(by_seq.items(), key=lambda kv: (-len(kv[1]), kv[1][0][0])):
        rep_id, rep_h = members[0]
        clusters = sorted(set(m[1].get("cluster", "") for m in members if m[1].get("cluster")))
        pops = Counter(m[1].get("population", "Unknown").replace(" ", "_") for m in members)
        pop_str = ",".join(f"{k}:{v}" for k, v in pops.most_common())
        domains = rep_h.get("domains", "")
        score = rep_h.get("pf03895_score", "")
        aa_len = rep_h.get("aa_len", "")
        hdr = (
            f"{rep_id} n_copies={len(members)} cluster={','.join(clusters)} "
            f"pops={pop_str} domains={domains} pf03895_score={score} "
            f"aa_len={aa_len} bp_len={len(dna)}"
        )
        nr_fasta.append((hdr, dna))
        nr_map.append([
            rep_id, len(members), ",".join(clusters), pop_str, domains,
            score, aa_len, len(dna), ";".join(m[0] for m in members),
        ])
    return nr_fasta, nr_map


def main():
    hflu_recs = stream_dna(PANAROO_DIR / "Hflu_gene_data.csv.tar.gz", load_hits("hflu"), "Hflu")
    mcat_recs = stream_dna(PANAROO_DIR / "Mcat_gene_data.csv.tar.gz", load_hits("mcat"), "Mcat")
    all_recs = hflu_recs + mcat_recs

    for prefix, recs in [("Hflu", hflu_recs), ("Mcat", mcat_recs), ("Hflu_Mcat", all_recs)]:
        write_fasta(YADA_DIR / f"{prefix}_yada_pfam_dna.fasta", [(sid, dna) for sid, dna, _ in recs])
        nr_fa, nr_map = deduplicate(recs)
        write_fasta(YADA_DIR / f"{prefix}_yada_pfam_dna_nr.fasta", nr_fa)
        if prefix == "Hflu_Mcat":
            with open(YADA_DIR / f"{prefix}_yada_pfam_dna_nr_map.tsv", "w", newline="") as fh:
                w = csv.writer(fh, delimiter="\t")
                w.writerow(["rep_id", "n_copies", "clusters", "populations", "domains",
                            "pf03895_score", "aa_len", "bp_len", "member_ids"])
                w.writerows(nr_map)


if __name__ == "__main__":
    main()
