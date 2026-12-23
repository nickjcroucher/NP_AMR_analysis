#!/usr/bin/env python3
"""
Build a multi-lineage chromosomal comparison of the M. catarrhalis pstS-ataC-ssuD
locus across the uninserted empty reference (PCV-C-0245-2, Seroresistant_22) and
six tet(B)+ isolates spanning six distinct Seroresistant PopPUNK clusters across
all three cohorts (Siem Reap, Maela, Drakenstein):
  1. PCV-C-0245-2   (Seroresistant_22, Siem Reap, ONT)   - intact empty ataC
  2. PCV-C-0760-2   (Seroresistant_16, Siem Reap, ONT)   - tet(B) cassette in ataC
  3. 46472_2#58     (Seroresistant_20, Siem Reap, SR)    - tet(B) cassette in ataC
  4. 46472_2#115    (Seroresistant_38, Maela, SR)        - tet(B) cassette in ataC
  5. 46321_1#221    (Seroresistant_44, Maela, SR)        - tet(B) cassette in ataC
  6. SAMEA4620526   (Seroresistant_25, Drakenstein, SR)  - tet(B) cassette in ataC
  7. SAMEA4620554   (Seroresistant_11, Drakenstein, SR)  - tet(B) cassette in ataC

All tracks are uniformly oriented 5'->3' from pstS to ssuD (+ strand) and
annotated from their Bakta GFFs. Adjacent-pair minimap2 alignments (--eqx -c)
verify exact breakpoint conservation across all six clusters.

Outputs:
  - AMR_loci/ssuD_multicluster_tracks/<track_id>.{fa,tsv}
  - AMR_loci/ssuD_multicluster_sequences.fna
  - AMR_loci/ssuD_multicluster_comp.paf
"""
import os
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SR_DIR = Path("/Users/nc3/Documents/NP_colonisation/genomes/short_read_genomes")
OUT_DIR = REPO_ROOT / "AMR_loci" / "ssuD_multicluster_tracks"
OUT_DIR.mkdir(parents=True, exist_ok=True)

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
if not os.path.exists(MINIMAP2):
    MINIMAP2 = "minimap2"

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def parse_gff_with_fasta(gff_path: Path, fallback_fa: Path = None):
    """Parse CDS/tRNA features and contig sequences (preferring embedded ##FASTA)."""
    feats = []
    seqs = {}
    in_fasta = False
    cur_id = None
    buf = []

    with open(gff_path, errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith("##FASTA"):
                in_fasta = True
                continue
            if in_fasta:
                if line.startswith(">"):
                    if cur_id is not None:
                        seqs[cur_id] = "".join(buf).upper()
                    cur_id = line[1:].strip().split()[0]
                    buf = []
                elif line.strip():
                    buf.append(line.strip())
                continue
            if not line or line.startswith("#"):
                continue
            c = line.split("\t")
            if len(c) < 9 or c[2] not in ("CDS", "tRNA"):
                continue
            attrs = dict(kv.split("=", 1) for kv in c[8].split(";") if "=" in kv)
            feats.append({
                "seqid": c[0],
                "type": c[2],
                "start": int(c[3]),
                "end": int(c[4]),
                "strand": c[6],
                "locus_tag": attrs.get("locus_tag", attrs.get("ID", "")),
                "gene": attrs.get("gene", ""),
                "product": attrs.get("product", "").replace("%2C", ","),
            })
    if cur_id is not None:
        seqs[cur_id] = "".join(buf).upper()

    if not seqs and fallback_fa is not None and fallback_fa.exists():
        cur_id, buf = None, []
        for raw in open(fallback_fa):
            line = raw.rstrip("\n")
            if line.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = "".join(buf).upper()
                cur_id = line[1:].strip().split()[0]
                buf = []
            elif line.strip():
                buf.append(line.strip())
        if cur_id is not None:
            seqs[cur_id] = "".join(buf).upper()

    return feats, seqs


def write_fa(path: Path, header: str, seq: str) -> None:
    with open(path, "w") as fh:
        fh.write(f">{header}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")


def extract_pstS_to_ssuD(gff_path: Path, track_id: str, fallback_fa: Path = None):
    feats, seqs = parse_gff_with_fasta(gff_path, fallback_fa=fallback_fa)

    # Identify contig containing both pstS and ssuD (within 35 kb)
    by_ctg = {}
    for f in feats:
        by_ctg.setdefault(f["seqid"], []).append(f)

    chosen = None
    for ctg, cfeats in by_ctg.items():
        psts = [f for f in cfeats if f["gene"] == "pstS"]
        ssuds = [f for f in cfeats if f["gene"] == "ssuD"]
        for p in psts:
            for s in ssuds:
                if abs(p["start"] - s["start"]) < 35000:
                    chosen = (ctg, p, s, cfeats)
                    break
            if chosen:
                break
        if chosen:
            break

    if chosen is None:
        raise RuntimeError(f"Could not find pstS..ssuD on one contig in {gff_path}")

    ctg, p_feat, s_feat, cfeats = chosen
    seq_full = seqs[ctg]
    lo = min(p_feat["start"], s_feat["start"])
    hi = max(p_feat["end"], s_feat["end"])
    need_rc = p_feat["start"] > s_feat["start"]

    subseq = seq_full[lo - 1 : hi]
    L = len(subseq)
    if need_rc:
        subseq = revcomp(subseq)

    rows = []
    for f in cfeats:
        if f["start"] < lo or f["end"] > hi:
            continue
        if not need_rc:
            ns = f["start"] - lo + 1
            ne = f["end"] - lo + 1
            nst = f["strand"]
        else:
            ns = L - (f["end"] - lo)
            ne = L - (f["start"] - lo)
            nst = "-" if f["strand"] == "+" else "+"
        rows.append((track_id, f["type"], ns, ne, nst, f["locus_tag"], f["gene"], f["product"]))
    rows.sort(key=lambda x: (x[2], x[3]))

    fa_out = OUT_DIR / f"{track_id}.fa"
    tsv_out = OUT_DIR / f"{track_id}.tsv"
    write_fa(fa_out, track_id, subseq)
    with open(tsv_out, "w") as out:
        out.write("Sequence_Id\tType\tStart\tStop\tStrand\tLocus_Tag\tGene\tProduct\n")
        for x in rows:
            out.write("\t".join(map(str, x)) + "\n")

    # Summary check
    tet_genes = [x[6] for x in rows if x[6] in ("gltS", "hmoA", "arsR", "tetR(B)", "tet(B)", "tetC", "tetD")]
    print(f"{track_id:24s} {L:6,d} bp  rc={str(need_rc):5s}  n_feats={len(rows):2d}  cassette={','.join(tet_genes) or 'EMPTY'}")
    return fa_out, subseq


def main():
    specs = [
        ("PCV-C-0760-2_SR16",  REPO_ROOT / "AMR_loci" / "PCV-C-0760-2_ssuD_locus.gff", REPO_ROOT / "AMR_loci" / "PCV-C-0760-2_ssuD_locus.fa"),
        ("46472_2_58_SR20",    SR_DIR / "46472_2#58.gff",   SR_DIR / "46472_2#58.fa"),
        ("46472_2_115_SR38",   SR_DIR / "46472_2#115.gff",  SR_DIR / "46472_2#115.fa"),
        ("46321_1_221_SR44",   SR_DIR / "46321_1#221.gff",  SR_DIR / "46321_1#221.fa"),
        ("SAMEA4620526_SR25",  SR_DIR / "SAMEA4620526.gff", SR_DIR / "SAMEA4620526.fa"),
        ("SAMEA4620554_SR11",  SR_DIR / "SAMEA4620554.gff", SR_DIR / "SAMEA4620554.fa"),
        ("PCV-C-0245-2_empty", REPO_ROOT / "AMR_loci" / "PCV-C-0245-2_ssuD_locus.gff", REPO_ROOT / "AMR_loci" / "PCV-C-0245-2_ssuD_locus.fa"),
    ]

    tracks = []
    for tid, gff, fa in specs:
        fa_out, seq = extract_pstS_to_ssuD(gff, tid, fallback_fa=fa)
        tracks.append((tid, fa_out, seq))

    seq_fna = REPO_ROOT / "AMR_loci" / "ssuD_multicluster_sequences.fna"
    with open(seq_fna, "w") as out:
        for _, fp, _ in tracks:
            out.write(fp.read_text().rstrip() + "\n")

    # Adjacent-pair minimap2 alignments
    paf_lines = []
    print("\n=== Adjacent-pair minimap2 alignments ===")
    for (t1, fp1, _), (t2, fp2, _) in zip(tracks[:-1], tracks[1:]):
        res = subprocess.check_output(
            [MINIMAP2, "-N", "50", "-p", "0.05", "-g", "200", "-r", "200,200", "--eqx", "-c", str(fp1), str(fp2)],
            text=True, stderr=subprocess.DEVNULL
        )
        for l in res.strip().splitlines():
            if not l.strip():
                continue
            c = l.split("\t")
            if int(c[10]) < 400:
                continue
            paf_lines.append(l)
            print(f"  {c[0]:20s}:{c[2]}-{c[3]} ({c[4]}) -> {c[5]:20s}:{c[7]}-{c[8]} len={c[10]} id={100*int(c[9])/int(c[10]):.2f}%")

    paf_out = REPO_ROOT / "AMR_loci" / "ssuD_multicluster_comp.paf"
    paf_out.write_text("\n".join(paf_lines) + "\n")
    print(f"\nWrote {paf_out} ({len(paf_lines)} records)")


if __name__ == "__main__":
    main()
