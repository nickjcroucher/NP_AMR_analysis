#!/usr/bin/env python3
"""
Build a 5-track colinear comparison of the pAF098 Tn10-tet(B) module across:
  1. H. influenzae Hflu_1793-2 (46321_2#12, pAF098_29 embedded in chromosomal ICEHin1056, 17.5 kb)
  2. H. influenzae 36774_1#134 (pAF098_29 short-read extraction, 7.3 kb)
  3. H. influenzae 36812_1#12  (pAF098_3 short-read extraction with Tn3-blaTEM-2 + gltS, 11.3 kb)
  4. M. catarrhalis PCV-C-0760-2 ssuD/ataC chromosomal integration (21.4 kb, no ICEHin1056 backbone)
  5. M. catarrhalis PCV-C-0245-2 recB chromosomal integration (25.6 kb window, no ICEHin1056 backbone)

All tracks are oriented left-to-right along gltS -> hmoA -> aCTx2 -> arsR -> tetR(B) -> tet(B) -> tetC -> tetD.

Outputs:
  - AMR_loci/pAF098_chromosomal_tracks/<track>.fa & .tsv
  - AMR_loci/pAF098_chromosomal_sequences.fna
  - AMR_loci/pAF098_chromosomal_comp.paf
"""

import csv
import os
import re
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
OUT_DIR = REPO / "AMR_loci" / "pAF098_chromosomal_tracks"
OUT_DIR.mkdir(parents=True, exist_ok=True)

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
if not os.path.exists(MINIMAP2):
    MINIMAP2 = "minimap2"


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def read_fasta(path: Path) -> dict:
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


def write_fa(path: Path, seq_id: str, seq: str):
    with open(path, "w") as f:
        f.write(f">{seq_id}\n")
        for i in range(0, len(seq), 80):
            f.write(seq[i : i + 80] + "\n")


def write_tsv(path: Path, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["seq_id", "start", "end", "strand", "feat_id", "type", "gene", "product"])
        for r in rows:
            w.writerow(r)


def parse_gff_window(gff_path: Path, seq_id: str, win_start: int, win_end: int):
    rows = []
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or "\t" not in line:
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "CDS":
                continue
            st, en, strand, attr = int(p[3]), int(p[4]), p[6], p[8]
            if en < win_start or st > win_end:
                continue
            st_c = max(st, win_start) - win_start + 1
            en_c = min(en, win_end) - win_start + 1
            idm = re.search(r"ID=([^;]+)", attr)
            gm = re.search(r"gene=([^;]+)", attr) or re.search(r"Name=([^;]+)", attr)
            pm = re.search(r"product=([^;]+)", attr)
            fid = idm.group(1) if idm else f"{seq_id}_{len(rows)+1}"
            g = gm.group(1) if gm else ""
            pr = pm.group(1).replace("%2C", ",") if pm else ""
            if not g or g == fid:
                pl = pr.lower()
                if "transposase" in pl:
                    g = "tnp"
                elif "act domain" in pl:
                    g = "aCTx2"
                elif "aph(3'')-ib" in pl:
                    g = "aph(3'')-Ib"
                elif "aph(6)-id" in pl:
                    g = "aph(6)-Id"
                else:
                    g = ""
            rows.append((seq_id, st_c, en_c, strand, fid, "CDS", g, pr))
    return rows


def split_paf_on_indels(paf_lines, min_indel=400, min_block=400):
    out = []
    cigar_re = re.compile(r"(\d+)([=XIDM])")
    for line in paf_lines:
        if not line.strip():
            continue
        p = line.rstrip("\n").split("\t")
        qname, qlen, qstart, qend, strand = p[0], int(p[1]), int(p[2]), int(p[3]), p[4]
        tname, tlen, tstart, tend = p[5], int(p[6]), int(p[7]), int(p[8])
        mapq = p[11]
        cg = next((tag[5:] for tag in p[12:] if tag.startswith("cg:Z:")), None)
        if cg is None:
            continue
        qcur = qstart if strand == "+" else qend
        tcur = tstart
        seg_q0, seg_t0 = qcur, tcur
        seg_eq = seg_x = seg_id = 0

        def flush(q1, t1):
            nonlocal seg_q0, seg_t0, seg_eq, seg_x, seg_id
            aln_len = seg_eq + seg_x + seg_id
            if aln_len >= min_block:
                qs, qe = min(seg_q0, q1), max(seg_q0, q1)
                ts, te = min(seg_t0, t1), max(seg_t0, t1)
                de = (seg_x + seg_id) / aln_len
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
                seg_eq = seg_x = seg_id = 0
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


def main():
    tracks = []

    # Track 1: Hflu_1793-2 (46321_2#12) chromosomal ICEHin1056-embedded pAF098_29
    # Window 12,400..28,600 (16,201 bp), reverse-complemented so catA2 -> hmoA -> tet(B) -> tetD goes L->R
    s1_full = next(iter(read_fasta(REPO / "plasmid_annotations/ICEHin1056_lr_variants/Hflu_1793-2_ICEHin.fa").values()))
    w1_s, w1_e = 12400, 28600
    w1_len = w1_e - w1_s + 1
    s1 = revcomp(s1_full[w1_s - 1 : w1_e])
    tid1 = "Hflu_1793-2_ICE_pAF098"
    write_fa(OUT_DIR / f"{tid1}.fa", tid1, s1)
    f1 = []
    with open(REPO / "plasmid_annotations/ICEHin1056_lr_variants/Hflu_1793-2_ICEHin.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            st, en = int(r["Start"]), int(r["Stop"])
            if en < w1_s or st > w1_e or r["Type"] != "CDS":
                continue
            nst = w1_e - min(en, w1_e) + 1
            nen = w1_e - max(st, w1_s) + 1
            nstr = "-" if r["Strand"] == "+" else "+"
            g = r["Gene"]
            if not g and "STY4534" in r["Product"]:
                g = "STY4534"
            f1.append((tid1, nst, nen, nstr, r["Locus_Tag"], "CDS", g, r["Product"]))
    f1.sort(key=lambda x: x[1])
    write_tsv(OUT_DIR / f"{tid1}.tsv", f1)
    tracks.append((tid1, OUT_DIR / f"{tid1}.fa"))

    # Track 2: Hflu 36774_1#134 pAF098_29 short-read extraction (concat contig 2 [rc catA2-ISAeca1] + 200N spacer + contig 1 [hmoA..tetD])
    s2_map = read_fasta(REPO / "plasmid_annotations/36774_1_134_plasmid_AF098.fa")
    c_keys = list(s2_map.keys())
    c1_seq = s2_map[c_keys[0]]  # hmoA..tetD (4828 bp)
    c2_seq = revcomp(s2_map[c_keys[1]])  # catA2..ISAeca1 reversed to match Hflu_1793-2 (2496 bp)
    gap = 150
    s2 = c2_seq + ("N" * gap) + c1_seq
    tid2 = "Hflu_36774_pAF098_29"
    write_fa(OUT_DIR / f"{tid2}.fa", tid2, s2)
    f2 = []
    c2_len = len(c2_seq)
    with open(REPO / "plasmid_annotations/36774_1#134_plasmid_AF098.tsv") as f:
        lines = [l for l in f if not l.startswith("#") or l.startswith("#Sequence")]
    for r in csv.DictReader(lines, delimiter="\t"):
        if r["Type"] != "cds":
            continue
        st, en, strd = int(r["Start"]), int(r["Stop"]), r["Strand"]
        if r["#Sequence Id"] == "contig_2":
            nst = c2_len - en + 1
            nen = c2_len - st + 1
            nstr = "-" if strd == "+" else "+"
        else:
            nst = c2_len + gap + st
            nen = c2_len + gap + en
            nstr = strd
        f2.append((tid2, nst, nen, nstr, r["Locus Tag"], "CDS", r["Gene"], r["Product"]))
    f2.sort(key=lambda x: x[1])
    write_tsv(OUT_DIR / f"{tid2}.tsv", f2)
    tracks.append((tid2, OUT_DIR / f"{tid2}.fa"))

    # Track 3: Hflu 36812_1#12 pAF098_3 short-read contig 1 (11,315 bp, reverse-complemented so gltS -> Tn3(blaTEM-2) -> hmoA -> tet(B) -> tetC)
    s3_raw = next(iter(read_fasta(REPO / "plasmid_annotations/36812_1_12_plasmid_AF098_c1.fa").values()))
    s3_len = len(s3_raw)
    s3 = revcomp(s3_raw)
    tid3 = "Hflu_36812_pAF098_3"
    write_fa(OUT_DIR / f"{tid3}.fa", tid3, s3)
    f3 = []
    with open(REPO / "plasmid_annotations/36812_1_12_plasmid_AF098.tsv") as f:
        lines = [l for l in f if not l.startswith("#") or l.startswith("#Sequence")]
    for r in csv.DictReader(lines, delimiter="\t"):
        if r["Type"] != "cds" or r["#Sequence Id"] != "contig_1":
            continue
        st, en, strd = int(r["Start"]), int(r["Stop"]), r["Strand"]
        nst = s3_len - en + 1
        nen = s3_len - st + 1
        nstr = "-" if strd == "+" else "+"
        f3.append((tid3, nst, nen, nstr, r["Locus Tag"], "CDS", r["Gene"], r["Product"]))
    f3.sort(key=lambda x: x[1])
    write_tsv(OUT_DIR / f"{tid3}.tsv", f3)
    tracks.append((tid3, OUT_DIR / f"{tid3}.fa"))

    # Track 4: M. catarrhalis PCV-C-0760-2 ssuD/ataC chromosomal integration (full 21,442 bp, already oriented gltS -> hmoA -> tet(B) -> tetD!)
    s4 = next(iter(read_fasta(REPO / "AMR_loci/PCV-C-0760-2_ssuD_locus.fa").values()))
    tid4 = "Mcat_0760_chr_ssuD"
    write_fa(OUT_DIR / f"{tid4}.fa", tid4, s4)
    f4 = parse_gff_window(REPO / "AMR_loci/PCV-C-0760-2_ssuD_locus.gff", tid4, 1, len(s4))
    write_tsv(OUT_DIR / f"{tid4}.tsv", f4)
    tracks.append((tid4, OUT_DIR / f"{tid4}.fa"))

    # Track 5: M. catarrhalis PCV-C-0245-2 recB chromosomal integration (17,500..42,606 = 25,107 bp, already oriented Tn3/IS10R -> gltS -> hmoA -> tet(B) -> sul2 -> aph -> tolC -> hrpA!)
    s5_full = next(iter(read_fasta(REPO / "AMR_loci/PCV-C-0245-2_recB_locus.fa").values()))
    w5_s, w5_e = 17500, len(s5_full)
    s5 = s5_full[w5_s - 1 : w5_e]
    tid5 = "Mcat_0245_chr_recB"
    write_fa(OUT_DIR / f"{tid5}.fa", tid5, s5)
    f5 = parse_gff_window(REPO / "AMR_loci/PCV-C-0245-2_recB_locus.gff", tid5, w5_s, w5_e)
    write_tsv(OUT_DIR / f"{tid5}.tsv", f5)
    tracks.append((tid5, OUT_DIR / f"{tid5}.fa"))

    # Write combined FASTA and adjacent-pair minimap2 PAF
    seq_fna = REPO / "AMR_loci/pAF098_chromosomal_sequences.fna"
    with open(seq_fna, "w") as fout:
        for _, fp in tracks:
            fout.write(fp.read_text().rstrip() + "\n")

    all_paf = []
    for (t1, fp1), (t2, fp2) in zip(tracks[:-1], tracks[1:]):
        cmd = [MINIMAP2, "-N", "50", "-p", "0.02", "-g", "400", "--eqx", "-c", str(fp1), str(fp2)]
        res = subprocess.check_output(cmd, text=True, stderr=subprocess.DEVNULL)
        blocks = split_paf_on_indels(res.splitlines(), min_indel=400, min_block=400)
        # Drop strictly nested repeat sub-blocks
        parsed = []
        for b in blocks:
            p = b.split("\t")
            parsed.append((int(p[2]), int(p[3]), int(p[7]), int(p[8]), int(p[10]), b))
        kept = []
        for i, (qs, qe, ts, te, bl, b) in enumerate(parsed):
            nested = any(
                i != j and bl2 > bl and ((qs2 - 50 <= qs and qe <= qe2 + 50) or (ts2 - 50 <= ts and te <= te2 + 50))
                for j, (qs2, qe2, ts2, te2, bl2, _) in enumerate(parsed)
            )
            if not nested:
                kept.append(b)
        all_paf.extend(kept)
        print(f"Aligned {t1:24s} <-> {t2:24s}: {len(kept)} blocks")

    paf_out = REPO / "AMR_loci/pAF098_chromosomal_comp.paf"
    paf_out.write_text("\n".join(all_paf) + "\n")
    print(f"Wrote {paf_out} ({len(all_paf)} total blocks)")


if __name__ == "__main__":
    main()
