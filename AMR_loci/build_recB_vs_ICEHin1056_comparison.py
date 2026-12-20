#!/usr/bin/env python3
"""
Build the inter-species comparison between the M. catarrhalis PCV-C-0245-2 recB
chromosomal resistance locus (42.8 kb) and the two closest closed long-read
H. influenzae ICEHin1056 resistance regions:
  1. Hflu_0762-2_ICEHin (12,000-58,000; 46.0 kb): shares the intact non-inverted
     7.46 kb IS10R-gltS-hmoA-aCTx2-arsR-tetR(B)-tet(B)-tetC block (99.84% id)
  2. M. catarrhalis PCV-C-0245-2 recB locus (42.8 kb): recB-PRCI + 13.9 kb MDR
     island (Tn3-spoIVCA + IS10R-gltS-tet(B)-tetC + sul2-aph(3'')-Ib-aph(6)-Id) + emrA-tolC-hrpA
  3. Hflu_1453-2_ICEHin (13,000-61,000; 48.0 kb): highest total sequence overlap
     among complete ONT ICEHin1056 elements (11.79 kb at 98.98% wt id), sharing
     Tn3 tnpA (3.35 kb, 99.88%), hmoA-tet(B)-tetC + IS10R (5.70 kb, 99.91% inv.),
     and sul2-aph(3'')-Ib-aph(6)-Id (2.74 kb, 95.88%).

Outputs:
  - AMR_loci/recB_vs_ICEHin1056_tracks/Hflu_0762-2_ICE_46kb.{fa,tsv}
  - AMR_loci/recB_vs_ICEHin1056_tracks/Mcat_0245-2_recB.{fa,tsv}
  - AMR_loci/recB_vs_ICEHin1056_tracks/Hflu_1453-2_ICE_48kb.{fa,tsv}
  - AMR_loci/recB_vs_ICEHin1056_sequences.fna
  - AMR_loci/recB_vs_ICEHin1056_comp.paf
"""
import csv
import os
import re
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = REPO_ROOT / "AMR_loci" / "recB_vs_ICEHin1056_tracks"
OUT_DIR.mkdir(parents=True, exist_ok=True)
MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
if not os.path.exists(MINIMAP2):
    MINIMAP2 = "minimap2"


def read_single_fa(path: Path) -> str:
    return "".join(l.strip().upper() for l in open(path) if not l.startswith(">"))


def write_fa(path: Path, header: str, seq: str) -> None:
    with open(path, "w") as fh:
        fh.write(f">{header}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")


def slice_ice(src_fa: Path, src_tsv: Path, start_1: int, end_1: int, track_id: str):
    seq = read_single_fa(src_fa)[start_1 - 1 : end_1]
    write_fa(OUT_DIR / f"{track_id}.fa", track_id, seq)

    rows = []
    with open(src_tsv) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            s, e = int(row["Start"]), int(row["Stop"])
            if s < start_1 or e > end_1:
                continue
            rows.append((
                track_id, row["Type"], s - start_1 + 1, e - start_1 + 1,
                row["Strand"], row["Locus_Tag"], row["Gene"], row["Product"]
            ))
    with open(OUT_DIR / f"{track_id}.tsv", "w") as out:
        out.write("Sequence_Id\tType\tStart\tStop\tStrand\tLocus_Tag\tGene\tProduct\n")
        for x in rows:
            out.write("\t".join(map(str, x)) + "\n")
    print(f"Wrote {track_id}: {len(seq):,} bp, {len(rows)} feats")
    return OUT_DIR / f"{track_id}.fa"


def export_recb(track_id: str):
    fa_src = REPO_ROOT / "AMR_loci" / "PCV-C-0245-2_recB_locus.fa"
    gff_src = REPO_ROOT / "AMR_loci" / "PCV-C-0245-2_recB_locus.gff"
    seq = read_single_fa(fa_src)
    write_fa(OUT_DIR / f"{track_id}.fa", track_id, seq)

    rows = []
    with open(gff_src) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] not in ("CDS", "tRNA"):
                continue
            attrs = dict(kv.split("=", 1) for kv in c[8].split(";") if "=" in kv)
            lt = attrs.get("locus_tag", attrs.get("ID", ""))
            g = attrs.get("gene", "")
            pr = attrs.get("product", "").replace("%2C", ",")
            rows.append((track_id, c[2], int(c[3]), int(c[4]), c[6], lt, g, pr))
    with open(OUT_DIR / f"{track_id}.tsv", "w") as out:
        out.write("Sequence_Id\tType\tStart\tStop\tStrand\tLocus_Tag\tGene\tProduct\n")
        for x in rows:
            out.write("\t".join(map(str, x)) + "\n")
    print(f"Wrote {track_id}: {len(seq):,} bp, {len(rows)} feats")
    return OUT_DIR / f"{track_id}.fa"


def main():
    f1 = slice_ice(
        REPO_ROOT / "plasmid_annotations" / "ICEHin1056_lr_variants" / "Hflu_0762-2_ICEHin.fa",
        REPO_ROOT / "plasmid_annotations" / "ICEHin1056_lr_variants" / "Hflu_0762-2_ICEHin.tsv",
        1, 48000, "Hflu_0762-2_ICE_48kb"
    )
    f2 = export_recb("Mcat_0245-2_recB")
    f3 = slice_ice(
        REPO_ROOT / "plasmid_annotations" / "ICEHin1056_lr_variants" / "Hflu_1453-2_ICEHin.fa",
        REPO_ROOT / "plasmid_annotations" / "ICEHin1056_lr_variants" / "Hflu_1453-2_ICEHin.tsv",
        13000, 61000, "Hflu_1453-2_ICE_48kb"
    )

    tracks = [("Hflu_0762-2_ICE_48kb", f1), ("Mcat_0245-2_recB", f2), ("Hflu_1453-2_ICE_48kb", f3)]
    seq_fna = REPO_ROOT / "AMR_loci" / "recB_vs_ICEHin1056_sequences.fna"
    with open(seq_fna, "w") as out:
        for _, fp in tracks:
            out.write(fp.read_text().rstrip() + "\n")

    # Adjacent-pair minimap2 alignments so ribbons cleanly link Mcat recB upward to Hflu_0762-2 and downward to Hflu_1453-2
    paf_lines = []
    for (t1, fp1), (t2, fp2) in zip(tracks[:-1], tracks[1:]):
        res = subprocess.check_output(
            [MINIMAP2, "-N", "50", "-p", "0.02", "-g", "500", "--eqx", "-c", str(fp1), str(fp2)],
            text=True, stderr=subprocess.DEVNULL
        )
        kept = []
        for l in res.strip().splitlines():
            if not l.strip():
                continue
            c = l.split("\t")
            if int(c[10]) < 400:
                continue
            kept.append(l)
            print(f"  {c[0]}:{c[2]}-{c[3]} ({c[4]}) -> {c[5]}:{c[7]}-{c[8]} len={c[10]} id={100*int(c[9])/int(c[10]):.2f}%")
        paf_lines.extend(kept)

    paf_out = REPO_ROOT / "AMR_loci" / "recB_vs_ICEHin1056_comp.paf"
    paf_out.write_text("\n".join(paf_lines) + "\n")
    print(f"Wrote {paf_out} ({len(paf_lines)} records)")


if __name__ == "__main__":
    main()
