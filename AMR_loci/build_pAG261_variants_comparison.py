#!/usr/bin/env python3
"""
Rotate the four additional CP018060-family (pAG261) t-SNE variant assemblies
(pAG261_10, pAG261_14, pAG261_17, pAG261_20) to the conserved intergenic anchor
used by p195ME_CP018060_rot.fa, verify CDS coordinates, and rebuild the 7-track
minimap2 comparison PAF (AMR_loci/pAG261_vs_CP018060_comp.paf).
"""
import csv
import subprocess
from pathlib import Path

SRC_DIR = Path("/Users/nc3/Documents/NP_colonisation/plasmid_sequences")
PLAS_DIR = Path("plasmid_annotations")
AMR_DIR = Path("AMR_loci")
REF_FA = PLAS_DIR / "p195ME_CP018060_rot.fa"
MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"


def read_fa(path: Path) -> str:
    seq = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip().upper())
    return "".join(seq)


def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def write_fa(path: Path, header: str, seq: str) -> None:
    with open(path, "w") as fh:
        fh.write(f">{header}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")


def find_rotation(ref_seq: str, seq: str, tmp_dir: Path, stem: str):
    q_fa = tmp_dir / f"{stem}_raw.fa"
    write_fa(q_fa, stem, seq)
    paf = subprocess.check_output(
        [MINIMAP2, "-x", "asm20", "-c", str(REF_FA), str(q_fa)],
        text=True,
        stderr=subprocess.DEVNULL,
    )
    plus_bp = minus_bp = 0
    for line in paf.strip().splitlines():
        cols = line.split("\t")
        blen = int(cols[10])
        if cols[4] == "+":
            plus_bp += blen
        else:
            minus_bp += blen
    dom_strand = "+" if plus_bp >= minus_bp else "-"
    oriented = seq if dom_strand == "+" else rc(seq)

    ref_head = tmp_dir / "ref_head.fa"
    write_fa(ref_head, "ref_head", ref_seq[:4000])
    ori2 = tmp_dir / f"{stem}_ori2.fa"
    write_fa(ori2, stem, oriented + oriented)
    paf2 = subprocess.check_output(
        [MINIMAP2, "-x", "asm20", "-c", str(ori2), str(ref_head)],
        text=True,
        stderr=subprocess.DEVNULL,
    )
    best_off, best_len = 0, -1
    for line in paf2.strip().splitlines():
        cols = line.split("\t")
        qs, strand, ts, blen = int(cols[2]), cols[4], int(cols[7]), int(cols[10])
        if strand == "+" and qs < 500 and blen > best_len:
            best_len = blen
            best_off = (ts - qs) % len(seq)
    rot_seq = oriented[best_off:] + oriented[:best_off]
    return dom_strand, best_off, rot_seq


def check_tsv_rotation(tsv_path: Path, seq_len: int, rot_strand: str, rot_off: int):
    wrapped = []
    notable = []
    with open(tsv_path) as fh:
        for _ in range(5):
            next(fh)
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["Type"] != "cds":
                continue
            s, e, st = int(row["Start"]), int(row["Stop"]), row["Strand"]
            ns = (seq_len - e + 1) if rot_strand == "-" else s
            ne = (seq_len - s + 1) if rot_strand == "-" else e
            rs = ((ns - 1 - rot_off) % seq_len) + 1
            re_ = ((ne - 1 - rot_off) % seq_len) + 1
            if rs > re_:
                wrapped.append((row["Locus Tag"], row["Gene"], rs, re_))
            g = (row["Gene"] or "").strip()
            p = (row["Product"] or "").strip()
            if any(k in g.lower() or k in p.lower() for k in ["trbc", "traw", "tran", "para", "pemk", "mazf", "maze", "abrb", "toxin"]):
                notable.append((row["Locus Tag"], g, rs, re_, p))
    return wrapped, notable


def main():
    ref_seq = read_fa(REF_FA)
    tmp_dir = Path("/tmp/ag261_rot_tmp")
    tmp_dir.mkdir(exist_ok=True)

    new_variants = [
        ("pAG261_10", "46321_2_278_plasmid_AG261", SRC_DIR / "46321_2#278_plasmid_AG261.fasta", PLAS_DIR / "46321_2#278_plasmid_AG261.tsv"),
        ("pAG261_14", "SAMEA4620371_plasmid_AG261", SRC_DIR / "SAMEA4620371_plasmid_AG261.fasta", PLAS_DIR / "SAMEA4620371_plasmid_AG261.tsv"),
        ("pAG261_17", "SAMEA4620430_plasmid_AG261", SRC_DIR / "SAMEA4620430_plasmid_AG261.fasta", PLAS_DIR / "SAMEA4620430_plasmid_AG261.tsv"),
        ("pAG261_20", "SAMEA4621056_plasmid_AG261", SRC_DIR / "SAMEA4621056_plasmid_AG261.fasta", PLAS_DIR / "SAMEA4621056_plasmid_AG261.tsv"),
    ]

    for tag, stem, src_fa, tsv in new_variants:
        seq = read_fa(src_fa)
        strand, off, rot_seq = find_rotation(ref_seq, seq, tmp_dir, stem)
        out_fa = PLAS_DIR / f"{stem}_rot.fa"
        write_fa(out_fa, f"{stem}_rot", rot_seq)
        wrapped, notable = check_tsv_rotation(tsv, len(seq), strand, off)
        print(f"{tag:10s} | {stem}_rot | len={len(seq)}L | rot_strand='{strand}' | rot_off={off}L | wrapped_CDS={len(wrapped)}")
        if wrapped:
            print("   WRAPPED:", wrapped)
        for n in notable:
            print(f"   notable: {n[0]:12s} {n[1]:8s} {n[2]:5d}-{n[3]:5d}  {n[4]}")

    # Also check notable divergent genes on pAG261_11 and pAG261_9
    for tag, tsv, slen, rstr, roff in [
        ("pAG261_9", PLAS_DIR / "46321_1#343_plasmid_AG261.tsv", 40503, "+", 4295),
        ("pAG261_11", PLAS_DIR / "46321_1#151_plasmid_AG261.tsv", 40691, "-", 5179),
    ]:
        wrapped, notable = check_tsv_rotation(tsv, slen, rstr, roff)
        print(f"{tag:10s} | existing | len={slen}L | rot_strand='{rstr}' | rot_off={roff}L | wrapped_CDS={len(wrapped)}")
        for n in notable:
            print(f"   notable: {n[0]:12s} {n[1]:8s} {n[2]:5d}-{n[3]:5d}  {n[4]}")

    # Concatenate all 7 rotated sequences in display order and run minimap2
    ordered_fas = [
        PLAS_DIR / "46321_1_343_plasmid_AG261_rot.fa",
        PLAS_DIR / "p195ME_CP018060_rot.fa",
        PLAS_DIR / "46321_2_278_plasmid_AG261_rot.fa",
        PLAS_DIR / "SAMEA4620371_plasmid_AG261_rot.fa",
        PLAS_DIR / "SAMEA4620430_plasmid_AG261_rot.fa",
        PLAS_DIR / "SAMEA4621056_plasmid_AG261_rot.fa",
        PLAS_DIR / "46321_1_151_plasmid_AG261_rot.fa",
    ]
    out_fna = AMR_DIR / "pAG261_vs_CP018060_sequences.fna"
    with open(out_fna, "w") as out:
        for p in ordered_fas:
            out.write(p.read_text())

    out_paf = AMR_DIR / "pAG261_vs_CP018060_comp.paf"
    subprocess.check_call(
        [MINIMAP2, "-X", "-N", "50", "-p", "0.1", "-g", "500", "-c", "-o", str(out_paf), str(out_fna), str(out_fna)],
        stderr=subprocess.DEVNULL,
    )
    n_paf = sum(1 for _ in open(out_paf))
    print(f"\nWrote {out_fna} (7 sequences) and {out_paf} ({n_paf} PAF records).")


if __name__ == "__main__":
    main()
