#!/usr/bin/env python3
"""
Extract non-redundant long-read ICEHin1056 variants (all distinct AMR/structural
architectures across the 22 closed ONT H. influenzae genomes, excluding identical
copies) and build adjacent-track CIGAR-split minimap2 alignments against
PCV-C-0707-2_pAF100_rot and archetypal ICEHin1056 (NC_011409.1).

Outputs:
  - plasmid_annotations/ICEHin1056_lr_variants/<track_id>.fa
  - plasmid_annotations/ICEHin1056_lr_variants/<track_id>.tsv
  - AMR_loci/ICEHin1056_vs_pAF100_sequences.fna
  - AMR_loci/ICEHin1056_vs_pAF100_comp.paf
"""

import os
import re
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
LR_DIR = Path("/Users/nc3/Documents/NP_colonisation/genomes/long_read_genomes/annotations")
SR_DIR = Path("/Users/nc3/Documents/NP_colonisation/genomes/short_read_genomes")
OUT_VAR_DIR = REPO_ROOT / "plasmid_annotations" / "ICEHin1056_lr_variants"
OUT_VAR_DIR.mkdir(parents=True, exist_ok=True)

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
if not os.path.exists(MINIMAP2):
    MINIMAP2 = "minimap2"

# Ordered tracks (top -> bottom):
# 1. PCV-C-0707-2 (pAF100, 74.7 kb) [existing rotated reference] - 8 AMR genes (full MDR, inv tet-catA2)
# 2. Hflu_0632-2 (run_1_barcode39, 73.7 kb) - 7 AMR genes (-blaTEM-1)
# 3. Hflu_1453-2 (run_1_barcode40, 73.6 kb) - 7 AMR genes (-aph(3')-Ia)
# 4. Hflu_1403-2 (run_1_barcode32, 71.0 kb) - 7 AMR genes (-dfrA4)
# 5. Hflu_1793-2 (run_2_barcode96, pAF098_29, 53.2 kb) - 6 AMR genes (-traG/T4SS, -aph(3')-Ia, -dfrA4)
# 6. ICEHin1056 (NC_011409.1, 59.4 kb) [existing rotated reference] - archetypal 3 AMR genes (non-inv tet-catA2)
# 7. Hflu_1617-2 (run_2_barcode64, 64.8 kb) - 3 AMR genes (tet(B), catA2, blaTEM-1; non-inv)
# 8. Hflu_0762-2 (run_1_barcode55, 64.3 kb) - 2 AMR genes (tet(B), blaTEM-1; -catA2)
# 9. Hflu_1737-2 (run_2_barcode93, 52.5 kb) - 1 AMR gene (blaTEM-1 only)
# 10. Hflu_46358_2_26 (46358_2#26 / PCV-C-1442-2, SR chr., 55.7 kb) - 1 AMR gene (blaTEM-33 only)
# 11. Hflu_1262-2 (run_1_barcode24 / 46321_1#350, 60.6 kb) - 3 AMR genes (blaTEM-1 + Tn916-like mef(A)/msr(D))
# 12. Hflu_36774_1_33 (36774_1#33 / HINTVAC9414203, SR chr., 62.7 kb) - 1 AMR gene (catP only)

LR_VARIANTS = [
    ("Hflu_0632-2_ICEHin", "run_1_barcode39"),
    ("Hflu_1453-2_ICEHin", "run_1_barcode40"),
    ("Hflu_1403-2_ICEHin", "run_1_barcode32"),
    ("Hflu_1793-2_ICEHin", "run_2_barcode96"),
    ("Hflu_1617-2_ICEHin", "run_2_barcode64"),
    ("Hflu_0762-2_ICEHin", "run_1_barcode55"),
    ("Hflu_1737-2_ICEHin", "run_2_barcode93"),
    ("Hflu_1262-2_ICEHin", "run_1_barcode24"),
]

SR_VARIANTS = [
    ("Hflu_46358_2_26_ICEHin", "46358_2#26"),
    ("Hflu_36774_1_33_ICEHin", "36774_1#33"),
]

TRACK_ORDER = [
    ("PCV-C-0707-2_pAF100_rot",  REPO_ROOT / "plasmid_annotations" / "PCV-C-0707-2_pAF100_rot.fa"),
    ("Hflu_0632-2_ICEHin",       OUT_VAR_DIR / "Hflu_0632-2_ICEHin.fa"),
    ("Hflu_1453-2_ICEHin",       OUT_VAR_DIR / "Hflu_1453-2_ICEHin.fa"),
    ("Hflu_1403-2_ICEHin",       OUT_VAR_DIR / "Hflu_1403-2_ICEHin.fa"),
    ("Hflu_1793-2_ICEHin",       OUT_VAR_DIR / "Hflu_1793-2_ICEHin.fa"),
    ("ICEHin1056_NC_011409_rot", REPO_ROOT / "plasmid_annotations" / "ICEHin1056_NC_011409_rot.fa"),
    ("Hflu_1617-2_ICEHin",       OUT_VAR_DIR / "Hflu_1617-2_ICEHin.fa"),
    ("Hflu_0762-2_ICEHin",       OUT_VAR_DIR / "Hflu_0762-2_ICEHin.fa"),
    ("Hflu_36774_1_33_ICEHin",   OUT_VAR_DIR / "Hflu_36774_1_33_ICEHin.fa"),
    ("Hflu_1737-2_ICEHin",       OUT_VAR_DIR / "Hflu_1737-2_ICEHin.fa"),
    ("Hflu_46358_2_26_ICEHin",   OUT_VAR_DIR / "Hflu_46358_2_26_ICEHin.fa"),
    ("Hflu_1262-2_ICEHin",       OUT_VAR_DIR / "Hflu_1262-2_ICEHin.fa"),
]


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def read_fna(path: Path) -> dict:
    seqs = {}
    cur = None
    buf = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def parse_gbff_record(rec: str):
    hdr = rec.splitlines()[0].split()
    cid, clen = hdr[0], int(hdr[1])
    fm = re.search(r"(?m)^FEATURES\s+Location/Qualifiers\n(.*?)(?:^ORIGIN\s*$|\Z)", rec, flags=re.S)
    if not fm:
        return cid, clen, []
    chunks = re.split(r"(?m)^     (?=\S)", fm.group(1))
    feats = []
    for ch in chunks:
        if not ch.strip():
            continue
        lines = ch.splitlines()
        m = re.match(r"(\S+)\s+(.+)", lines[0])
        if not m:
            continue
        ft, loc = m.group(1), m.group(2)
        if ft not in ("CDS", "tRNA"):
            continue
        strand = "-" if "complement(" in loc else "+"
        nums = [int(x) for x in re.findall(r"\d+", loc)]
        st, en = min(nums), max(nums)
        qtxt = " ".join(l.strip() for l in lines[1:])
        gm = re.search(r'/gene="([^"]+)"', qtxt)
        pm = re.search(r'/product="([^"]+)"', qtxt)
        ltm = re.search(r'/locus_tag="([^"]+)"', qtxt)
        g = gm.group(1) if gm else ""
        pr = pm.group(1) if pm else ""
        lt = ltm.group(1) if ltm else ""
        feats.append((ft, strand, st, en, g, pr, lt))
    return cid, clen, feats


def normalise_gene_name(ft: str, gene: str, prod: str) -> str:
    """Match gene symbol conventions in PCV-C-0707-2_pAF100.tsv / pAF100_palette."""
    pl = prod.lower()
    if ft == "tRNA" and gene == "trnL":
        return "trnL"
    if gene in (
        "tet(B)", "tetC", "tetD", "tetR(B)", "dfrA4", "catA2", "catP", "sul2",
        "aph(3')-Ia", "aph(3'')-Ib", "aph(6)-Id", "blaTEM-1", "blaTEM-2", "blaTEM-33",
        "mef(A)", "msr(D)",
        "topB", "traX", "traD", "traG", "traC", "mobH", "trnL", "dnaB", "ssb", "tnp"
    ):
        return gene
    if "catp" in pl or "type a-11 chloramphenicol" in pl:
        return "catP"
    if "tem-33" in pl:
        return "blaTEM-33"
    if "macrolide efflux" in pl or "mef(a)" in pl:
        return "mef(A)"
    if "msr(d)" in pl or "abc-f type ribosomal protection" in pl:
        return "msr(D)"
    if "aph(3')-ia" in pl:
        return "aph(3')-Ia"
    if "aph(3'')-ib" in pl:
        return "aph(3'')-Ib"
    if "aph(6)-id" in pl:
        return "aph(6)-Id"
    if "tetracycline efflux" in pl:
        return "tet(B)"
    if "tetracycline repressor" in pl or "tet(b)" in pl and "repressor" in pl:
        return "tetR(B)"
    if "chloramphenicol" in pl and "acetyltransferase" in pl:
        return "catA2"
    if "beta-lactamase tem" in pl:
        return "blaTEM-1"
    if "sulfonamide" in pl:
        return "sul2"
    if "trimethoprim-resistant" in pl:
        return "dfrA4"
    if "mobh" in pl:
        return "mobH"
    if "dna topoisomerase" in pl:
        return "topB"
    if "replicative dna helicase" in pl:
        return "dnaB"
    if "single-stranded dna-binding" in pl:
        return "ssb"
    if "conjugal transfer protein trax" in pl or "trax family" in pl:
        return "traX"
    if "coupling protein" in pl and "type iv" in pl:
        return "traD"
    if "trag n-terminal" in pl or "conjugal transfer protein trag" in pl:
        return "traG"
    if "transposase" in pl or "excisionase" in pl or gene in ("tnpA", "tnpR", "int-Tn", "xis"):
        return "tnp"
    return gene


def extract_variant(track_id: str, stem: str):
    gbff_path = LR_DIR / f"{stem}.gbff"
    fna_path = LR_DIR / f"{stem}.fna"
    txt = gbff_path.read_text(errors="ignore")
    recs = re.split(r"(?m)^LOCUS\s+", txt)[1:]
    seqs = read_fna(fna_path)

    for rec in recs:
        if "MobH family relaxase" not in rec:
            continue
        cid, clen, feats = parse_gbff_record(rec)
        seq_full = seqs[cid]
        assert len(seq_full) == clen

        mobh = [f for f in feats if "MobH" in f[5]][0]
        trnls = [f for f in feats if f[0] == "tRNA" and f[4] == "trnL" and "taa" in f[5].lower()]

        best = None
        for i in range(len(trnls)):
            for j in range(len(trnls)):
                if i == j:
                    continue
                s1_c, e2_c = trnls[i][2], trnls[j][3]
                span_c = (e2_c - s1_c) % clen + 1
                if 40000 <= span_c <= 95000 and (mobh[2] - s1_c) % clen <= span_c:
                    best = (s1_c, e2_c, span_c)
        assert best is not None, f"Could not bracket ICE in {stem}"
        s1, e2, span = best

        if s1 <= e2:
            subseq = seq_full[s1 - 1 : e2]
        else:
            subseq = seq_full[s1 - 1 :] + seq_full[:e2]
        assert len(subseq) == span

        # Orient so dnaB is near start (left) and mobH is near end (right)
        rel_mob = (mobh[2] - s1) % clen
        do_rc = rel_mob < (span // 2)
        if do_rc:
            subseq = revcomp(subseq)

        # Transform feature coordinates into oriented 1..span coordinates
        out_feats = []
        for ft, strand, st, en, g, pr, lt in feats:
            rel_s = (st - s1) % clen + 1
            rel_e = (en - s1) % clen + 1
            if rel_s > span or rel_e > span:
                continue
            if rel_s > rel_e:
                # Feature spans circular boundary of extraction (skip if partial)
                continue
            if do_rc:
                new_s = span - rel_e + 1
                new_e = span - rel_s + 1
                new_strand = "-" if strand == "+" else "+"
            else:
                new_s, new_e, new_strand = rel_s, rel_e, strand
            ng = normalise_gene_name(ft, g, pr)
            out_feats.append((new_s, new_e, new_strand, ft, lt or f"{track_id}_{len(out_feats)+1}", ng, pr))

        out_feats.sort(key=lambda x: x[0])

        # Write FASTA
        fa_out = OUT_VAR_DIR / f"{track_id}.fa"
        with open(fa_out, "w") as fout:
            fout.write(f">{track_id}\n")
            for pos in range(0, len(subseq), 80):
                fout.write(subseq[pos : pos + 80] + "\n")

        # Write Bakta-compatible TSV (no comment header needed; clean columns)
        tsv_out = OUT_VAR_DIR / f"{track_id}.tsv"
        with open(tsv_out, "w") as fout:
            fout.write("Sequence_Id\tType\tStart\tStop\tStrand\tLocus_Tag\tGene\tProduct\n")
            for st, en, strd, ft, lt, ng, pr in out_feats:
                fout.write(f"{track_id}\t{ft}\t{st}\t{en}\t{strd}\t{lt}\t{ng}\t{pr}\n")

        amrs = sorted(set(x[5] for x in out_feats if x[5] in (
            "tet(B)", "catA2", "blaTEM-1", "blaTEM-2", "sul2", "dfrA4",
            "aph(3')-Ia", "aph(3'')-Ib", "aph(6)-Id", "mef(A)", "msr(D)"
        )))
        print(f"Extracted {track_id:20s} ({stem}): {span:6,d} bp, rc={str(do_rc):5s}, {len(out_feats):3d} feats, AMR={amrs}")
        return


def split_paf_on_indels(paf_lines, min_indel=500, min_block=500):
    """Split --eqx PAF records at insertions/deletions >= min_indel so every block has exact de:f:."""
    out = []
    cigar_re = re.compile(r"(\d+)([=XIDM])")
    for line in paf_lines:
        if not line.strip():
            continue
        p = line.rstrip("\n").split("\t")
        qname, qlen, qstart, qend, strand = p[0], int(p[1]), int(p[2]), int(p[3]), p[4]
        tname, tlen, tstart, tend = p[5], int(p[6]), int(p[7]), int(p[8])
        mapq = p[11]
        cg = None
        for tag in p[12:]:
            if tag.startswith("cg:Z:"):
                cg = tag[5:]
                break
        if cg is None:
            if int(p[10]) >= min_block:
                out.append(line.rstrip("\n"))
            continue

        # Walk CIGAR; emit sub-block whenever I or D >= min_indel
        qcur = qstart if strand == "+" else qend
        tcur = tstart
        seg_q0, seg_t0 = qcur, tcur
        seg_eq, seg_x, seg_id = 0, 0, 0

        def flush(q1, t1):
            nonlocal seg_q0, seg_t0, seg_eq, seg_x, seg_id
            aln_len = seg_eq + seg_x + seg_id
            if aln_len >= min_block:
                qs = min(seg_q0, q1)
                qe = max(seg_q0, q1)
                ts = min(seg_t0, t1)
                te = max(seg_t0, t1)
                de = (seg_x + seg_id) / aln_len if aln_len > 0 else 0.0
                if de <= 0.12:
                    out.append(
                        f"{qname}\t{qlen}\t{qs}\t{qe}\t{strand}\t{tname}\t{tlen}\t{ts}\t{te}\t"
                        f"{seg_eq}\t{aln_len}\t{mapq}\tde:f:{de:.6f}"
                    )

        for m in cigar_re.finditer(cg):
            n, op = int(m.group(1)), m.group(2)
            if op in ("I", "D") and n >= min_indel:
                flush(qcur, tcur)
                if op == "I":
                    qcur += n if strand == "+" else -n
                else:
                    tcur += n
                seg_q0, seg_t0 = qcur, tcur
                seg_eq, seg_x, seg_id = 0, 0, 0
            else:
                if op == "=":
                    qcur += n if strand == "+" else -n
                    tcur += n
                    seg_eq += n
                elif op in ("X", "M"):
                    qcur += n if strand == "+" else -n
                    tcur += n
                    seg_x += n
                elif op == "I":
                    qcur += n if strand == "+" else -n
                    seg_id += n
                elif op == "D":
                    tcur += n
                    seg_id += n
        flush(qcur, tcur)
    return out


def extract_sr_variant(track_id: str, stem: str):
    """Extract a complete linear trnL..trnL chromosomal ICEHin1056 from a short-read GFF (+ embedded FASTA)."""
    gff_path = SR_DIR / f"{stem}.gff"
    fa_path = SR_DIR / f"{stem}.fa"

    feats_by_c = {}
    seqs = {}
    in_fasta = False
    cur_id = None
    buf = []
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                in_fasta = True
                continue
            if in_fasta:
                if line.startswith(">"):
                    if cur_id is not None:
                        seqs[cur_id] = "".join(buf)
                    cur_id = line[1:].strip().split()[0]
                    buf = []
                else:
                    buf.append(line.strip())
                continue
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] not in ("CDS", "tRNA"):
                continue
            attrs = dict(kv.split("=", 1) for kv in cols[8].split(";") if "=" in kv)
            feats_by_c.setdefault(cols[0], []).append((
                cols[2], cols[6], int(cols[3]), int(cols[4]),
                attrs.get("gene", ""), attrs.get("product", ""),
                attrs.get("locus_tag", attrs.get("ID", ""))
            ))
    if cur_id is not None:
        seqs[cur_id] = "".join(buf)
    if not seqs:
        seqs = read_fna(fa_path)

    for cid, feats in feats_by_c.items():
        mobhs = [f for f in feats if "mobh" in (f[4] + " " + f[5]).lower()]
        if not mobhs:
            continue
        mobh = mobhs[0]
        seq_full = seqs[cid]
        trnls = [f for f in feats if f[0] == "tRNA" and ("trnl" in f[4].lower() or "trna-leu(taa)" in f[5].lower())]
        best = None
        for i in range(len(trnls)):
            for j in range(i + 1, len(trnls)):
                s1_c, e2_c = trnls[i][2], trnls[j][3]
                span_c = e2_c - s1_c + 1
                if 40000 <= span_c <= 95000 and s1_c <= mobh[2] <= e2_c:
                    best = (s1_c, e2_c, span_c)
        if best is None:
            continue
        s1, e2, span = best
        subseq = seq_full[s1 - 1 : e2]
        assert len(subseq) == span

        # Orient so dnaB is near start (left) and mobH is near end (right)
        rel_mob = mobh[2] - s1
        do_rc = rel_mob < (span // 2)
        if do_rc:
            subseq = revcomp(subseq)

        out_feats = []
        for ft, strand, st, en, g, pr, lt in feats:
            if st < s1 or en > e2:
                continue
            rel_s = st - s1 + 1
            rel_e = en - s1 + 1
            if do_rc:
                new_s = span - rel_e + 1
                new_e = span - rel_s + 1
                new_strand = "-" if strand == "+" else "+"
            else:
                new_s, new_e, new_strand = rel_s, rel_e, strand
            ng = normalise_gene_name(ft, g, pr)
            out_feats.append((new_s, new_e, new_strand, ft, lt or f"{track_id}_{len(out_feats)+1}", ng, pr))

        out_feats.sort(key=lambda x: x[0])

        fa_out = OUT_VAR_DIR / f"{track_id}.fa"
        with open(fa_out, "w") as fout:
            fout.write(f">{track_id}\n")
            for pos in range(0, len(subseq), 80):
                fout.write(subseq[pos : pos + 80] + "\n")

        tsv_out = OUT_VAR_DIR / f"{track_id}.tsv"
        with open(tsv_out, "w") as fout:
            fout.write("Sequence_Id\tType\tStart\tStop\tStrand\tLocus_Tag\tGene\tProduct\n")
            for st, en, strd, ft, lt, ng, pr in out_feats:
                fout.write(f"{track_id}\t{ft}\t{st}\t{en}\t{strd}\t{lt}\t{ng}\t{pr}\n")

        amrs = sorted(set(x[5] for x in out_feats if x[5] in (
            "tet(B)", "catA2", "catP", "blaTEM-1", "blaTEM-2", "blaTEM-33", "sul2", "dfrA4",
            "aph(3')-Ia", "aph(3'')-Ib", "aph(6)-Id", "mef(A)", "msr(D)"
        )))
        print(f"Extracted {track_id:24s} ({stem}): {span:6,d} bp, rc={str(do_rc):5s}, {len(out_feats):3d} feats, AMR={amrs}")
        return
    raise RuntimeError(f"Could not extract ICEHin1056 from {stem}")


def main():
    for track_id, stem in LR_VARIANTS:
        extract_variant(track_id, stem)
    for track_id, stem in SR_VARIANTS:
        extract_sr_variant(track_id, stem)

    # Concatenate all 9 tracks into AMR_loci/ICEHin1056_vs_pAF100_sequences.fna
    seq_fna = REPO_ROOT / "AMR_loci" / "ICEHin1056_vs_pAF100_sequences.fna"
    with open(seq_fna, "w") as fout:
        for tid, fpath in TRACK_ORDER:
            fout.write(Path(fpath).read_text().rstrip() + "\n")

    # Run minimap2 between adjacent pairs only (so ribbons connect adjacent tracks cleanly)
    all_paf = []
    for (tid1, fp1), (tid2, fp2) in zip(TRACK_ORDER[:-1], TRACK_ORDER[1:]):
        cmd = [MINIMAP2, "-N", "50", "-p", "0.02", "-g", "500", "--eqx", "-c", str(fp1), str(fp2)]
        res = subprocess.check_output(cmd, text=True, stderr=subprocess.DEVNULL)
        blocks = split_paf_on_indels(res.splitlines(), min_indel=500, min_block=500)
        # Drop strictly nested repeat sub-alignments (contained on query OR target within a longer block)
        parsed = []
        for b in blocks:
            p = b.split("\t")
            parsed.append((int(p[2]), int(p[3]), int(p[7]), int(p[8]), int(p[10]), b))
        kept = []
        for i, (qs, qe, ts, te, bl, b) in enumerate(parsed):
            nested = False
            for j, (qs2, qe2, ts2, te2, bl2, _) in enumerate(parsed):
                if i == j or bl2 <= bl:
                    continue
                if (qs2 - 50 <= qs and qe <= qe2 + 50) or (ts2 - 50 <= ts and te <= te2 + 50):
                    nested = True
                    break
            if not nested:
                kept.append(b)
        all_paf.extend(kept)
        print(f"Aligned {tid1} <-> {tid2}: {len(kept)} blocks (from {len(blocks)})")

    paf_out = REPO_ROOT / "AMR_loci" / "ICEHin1056_vs_pAF100_comp.paf"
    paf_out.write_text("\n".join(all_paf) + "\n")
    print(f"Wrote {paf_out} ({len(all_paf)} total blocks)")


if __name__ == "__main__":
    main()
