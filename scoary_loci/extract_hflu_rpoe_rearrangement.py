#!/usr/bin/env python3
"""
Extract the full ~130-145 kb chromosomal region spanning the H. influenzae
recD -> rng rearrangement (distinguishing ancestral Division II / Atypical
from rearranged Division I / Atypical) across 4 contiguous genomes:

  1. Atypical (ancestral):   HINTVAC9416990 (36984_2#14)  - intact tapD1 + 2nd TAA at glnS-tdeA
  2. Division II (ancestral): HINTVAC9414317 (36774_1#70) - intact tapD1 at rpoE-rng
  3. Division I (rearranged): PCV-C-1737-2 (run_2_barcode93, ONT) - carries BOTH tapD_trunc1 & tapD_trunc2
  4. Atypical (rearranged):   HINF4139UHS (48373_1#293)   - rearranged like Div I, retains TAA at glnS-rng

All 4 tracks are oriented identically with recB/recD(+) on the left and rng(-)/putP(+) on the right,
and adjacent pairs are aligned with minimap2 (-x asm20 -N 50 -p 0.1 -c) with CIGAR indel splitting (>= 300 bp).
"""
import json
import re
import subprocess
from pathlib import Path

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
BASE = Path("/Users/nc3/Documents/NP_colonisation")
LR = BASE / "genomes/long_read_genomes/annotations"
SR = BASE / "genomes/short_read_genomes"
OUT = BASE / "genomes/NP_AMR_analysis/scoary_loci"
LOCUS = "hflu_rpoe_rearrangement"
FLANK_BP = 5500

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta(fp: Path):
    seqs, cur, buf = {}, None, []
    for line in fp.read_text(errors="replace").splitlines():
        if line.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf).upper()
            cur = line[1:].strip().split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if cur is not None:
        seqs[cur] = "".join(buf).upper()
    return seqs


def parse_gff_cds(fp: Path):
    cds = []
    for line in fp.read_text(errors="replace").splitlines():
        if line.startswith("##FASTA"):
            break
        if not line or line.startswith("#"):
            continue
        p = line.split("\t")
        if len(p) < 9 or p[2] != "CDS":
            continue
        attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
        cds.append({
            "contig": p[0], "start": int(p[3]), "end": int(p[4]), "strand": p[6],
            "id": attrs.get("ID", attrs.get("locus_tag", "")),
            "gene": attrs.get("gene", attrs.get("Name", "")),
            "product": attrs.get("product", ""),
        })
    return cds


def parse_gbff_cds(fp: Path):
    cds, seqid, cur, in_cds = [], None, None, False
    for line in fp.read_text(errors="replace").splitlines():
        if line.startswith("LOCUS"):
            if cur:
                cds.append(cur)
                cur = None
            in_cds = False
            seqid = line.split()[1]
        elif line.startswith("     CDS             "):
            if cur:
                cds.append(cur)
            loc = line[21:].strip()
            st = "-" if "complement" in loc else "+"
            nums = [int(x) for x in re.findall(r"\d+", loc)]
            cur = {"contig": seqid, "start": min(nums), "end": max(nums), "strand": st,
                   "id": "", "gene": "", "product": ""} if len(nums) >= 2 else None
            in_cds = cur is not None
        elif line.startswith("     ") and not line.startswith("                     "):
            if cur:
                cds.append(cur)
                cur = None
            in_cds = False
        elif in_cds and cur:
            s = line.strip()
            if s.startswith("/locus_tag="):
                cur["id"] = s.split("=", 1)[1].strip('"')
            elif s.startswith("/gene="):
                cur["gene"] = s.split("=", 1)[1].strip('"')
            elif s.startswith("/product="):
                cur["product"] = s.split("=", 1)[1].strip('"')
    if cur:
        cds.append(cur)
    return cds


def write_fasta(fp: Path, name: str, seq: str):
    lines = [f">{name}"] + [seq[i:i + 80] for i in range(0, len(seq), 80)]
    fp.write_text("\n".join(lines) + "\n")


def split_paf_cigar(paf_lines, min_indel=300, min_block=400):
    out = []
    for line in paf_lines:
        if not line.strip():
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 12:
            continue
        qn, ql, qs, qe, st, tn, tl, ts, te = (
            cols[0], int(cols[1]), int(cols[2]), int(cols[3]), cols[4],
            cols[5], int(cols[6]), int(cols[7]), int(cols[8]),
        )
        cg = None
        for tag in cols[12:]:
            if tag.startswith("cg:Z:"):
                cg = tag[5:]
                break
        if cg is None:
            if (qe - qs) >= min_block:
                out.append(line.rstrip("\n"))
            continue
        # Parse CIGAR and split on I/D >= min_indel
        ops = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cg)]
        # Walk along target (forward) and query (forward if + else reverse from qe)
        t_cur = ts
        q_cur = qs if st == "+" else qe
        blk_ts, blk_qs = t_cur, q_cur
        blk_m, blk_len = 0, 0
        # Estimate base identity from overall PAF matches / aln_len for M ops
        tot_m, tot_l = int(cols[9]), max(1, int(cols[10]))
        id_frac = tot_m / tot_l

        def flush(t_end, q_end, bm, bl):
            q1, q2 = (blk_qs, q_end) if st == "+" else (q_end, blk_qs)
            t1, t2 = blk_ts, t_end
            if (q2 - q1) >= min_block and (t2 - t1) >= min_block and bl >= min_block:
                m_est = max(1, min(bl, int(round(bm))))
                de_val = max(0.0, min(1.0, 1.0 - (m_est / bl)))
                out.append(f"{qn}\t{ql}\t{q1}\t{q2}\t{st}\t{tn}\t{tl}\t{t1}\t{t2}\t{m_est}\t{bl}\t60\tde:f:{de_val:.4f}")

        for n, op in ops:
            if op in ("M", "=", "X"):
                t_cur += n
                q_cur += n if st == "+" else -n
                blk_len += n
                blk_m += n if op == "=" else (0 if op == "X" else n * id_frac)
            elif op == "I":
                if n >= min_indel:
                    flush(t_cur, q_cur, blk_m, blk_len)
                    q_cur += n if st == "+" else -n
                    blk_ts, blk_qs = t_cur, q_cur
                    blk_m, blk_len = 0, 0
                else:
                    q_cur += n if st == "+" else -n
                    blk_len += n
            elif op in ("D", "N"):
                if n >= min_indel:
                    flush(t_cur, q_cur, blk_m, blk_len)
                    t_cur += n
                    blk_ts, blk_qs = t_cur, q_cur
                    blk_m, blk_len = 0, 0
                else:
                    t_cur += n
                    blk_len += n
        flush(t_cur, q_cur, blk_m, blk_len)
    return out


TRACKS = [
    ("1_AT_36984_2_14",   SR / "36984_2#14.fa",       SR / "36984_2#14.gff",       "gff"),
    ("2_D2_36774_1_70",   SR / "36774_1#70.fa",       SR / "36774_1#70.gff",       "gff"),
    ("3_D1_PCV_C_1737_2", LR / "run_2_barcode93.fna", LR / "run_2_barcode93.gbff", "gbff"),
    ("4_AT_48373_1_293",  SR / "48373_1#293.fa",      SR / "48373_1#293.gff",      "gff"),
]

extracted_fastas = []
summary = {}

for prefix, fa_path, ann_path, fmt in TRACKS:
    seqs = read_fasta(fa_path)
    cds = parse_gff_cds(ann_path) if fmt == "gff" else parse_gbff_cds(ann_path)
    # Locate recD and putP on same contig
    recD_hits = [g for g in cds if g["gene"] == "recD"]
    putP_hits = [g for g in cds if g["gene"] == "putP"]
    assert recD_hits and putP_hits, f"Missing recD/putP in {prefix}"
    rd, pp = recD_hits[0], putP_hits[0]
    assert rd["contig"] == pp["contig"], f"Different contigs in {prefix}"
    ctg = rd["contig"]
    if ctg in seqs:
        full_seq = seqs[ctg]
    elif ctg.startswith("contig_") and ctg[7:] in seqs:
        full_seq = seqs[ctg[7:]]
    elif f"contig_{ctg}" in seqs:
        full_seq = seqs[f"contig_{ctg}"]
    else:
        raise KeyError(f"Contig {ctg} not in {list(seqs.keys())[:5]}")
    clen = len(full_seq)

    lo = max(1, min(rd["start"], pp["start"]) - FLANK_BP)
    hi = min(clen, max(rd["end"], pp["end"]) + FLANK_BP)
    # Orient so recD is on the LEFT and putP is on the RIGHT (i.e. recD(+), putP(+))
    need_rc = rd["start"] > pp["start"]
    sub_seq = full_seq[lo - 1:hi]
    if need_rc:
        sub_seq = revcomp(sub_seq)
    sub_len = len(sub_seq)

    seq_name = f"{prefix}_{LOCUS}_locus"
    fa_out = OUT / f"{seq_name}.fa"
    gff_out = OUT / f"{seq_name}.gff"
    write_fasta(fa_out, seq_name, sub_seq)

    gff_lines = ["##gff-version 3", f"##sequence-region {seq_name} 1 {sub_len}"]
    sub_cds = [g for g in cds if g["contig"] == ctg and g["end"] >= lo and g["start"] <= hi]
    landmarks = {}
    for g in sub_cds:
        s0 = max(lo, g["start"]) - lo + 1
        e0 = min(hi, g["end"]) - lo + 1
        st = g["strand"]
        if need_rc:
            s1 = sub_len - e0 + 1
            e1 = sub_len - s0 + 1
            st = "-" if st == "+" else "+"
        else:
            s1, e1 = s0, e0
        gid = g["id"] or f"{prefix}_cds_{s1}"
        gname = g["gene"]
        prod = g["product"].replace(";", ",")
        # Tag YadA/TAA genes clearly
        aa_len = (e1 - s1 + 1) // 3
        is_taa = any(k in prod.lower() for k in ("trimeric autotransporter", "yada-like"))
        if prefix == "2_D2_36774_1_70" and 175800 <= g["start"] <= 177000 and prod.lower() == "hypothetical protein":
            is_taa = True
            gname = "tapD1"
            prod = "tapD1 trimeric autotransporter adhesin (320 aa)"
        elif is_taa:
            if not gname:
                if prefix in ("1_AT_36984_2_14",):
                    gname = "tapD1" if abs(g["start"] - 86294) < 5000 else "tapD_dup"
                elif prefix == "3_D1_PCV_C_1737_2":
                    gname = "tapD_trunc1" if aa_len > 60 else "tapD_trunc2"
                elif prefix == "4_AT_48373_1_293":
                    gname = "tapD_AT"

        attrs = [f"ID={gid}", f"locus_tag={gid}"]
        if gname:
            attrs.append(f"gene={gname}")
        if prod:
            attrs.append(f"product={prod}")
        gff_lines.append(f"{seq_name}\tannotation\tCDS\t{s1}\t{e1}\t.\t{st}\t0\t" + ";".join(attrs))
        if gname in ("recB", "recD", "ybaK", "trpB", "uspE", "fnr", "pstS", "malQ", "glnS",
                     "tdeA", "glmM", "folP", "matP", "cspD", "dxs", "msrB", "rpoE",
                     "tapD1", "tapD_dup", "tapD_trunc1", "tapD_trunc2", "tapD_AT", "rng", "putP", "cdd"):
            landmarks[gname] = {"id": gid, "start": s1, "end": e1, "strand": st, "aa": aa_len}

    gff_out.write_text("\n".join(gff_lines) + "\n")
    extracted_fastas.append((seq_name, fa_out))
    summary[seq_name] = {"len": sub_len, "n_cds": len(sub_cds), "landmarks": landmarks}
    print(f"Extracted {seq_name}: {sub_len:,} bp, {len(sub_cds)} CDSs (rc={need_rc})")

# Align all adjacent track pairs with minimap2 and CIGAR-split
all_paf = []
for i in range(len(extracted_fastas) - 1):
    n1, f1 = extracted_fastas[i]
    n2, f2 = extracted_fastas[i + 1]
    cmd = [MINIMAP2, "-x", "asm20", "-N", "50", "-p", "0.1", "-c", "--eqx", str(f1), str(f2)]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    split_lines = split_paf_cigar(res.stdout.splitlines(), min_indel=300, min_block=400)
    print(f"  Pair {n1} vs {n2}: {len(res.stdout.splitlines())} raw PAF -> {len(split_lines)} split blocks")
    all_paf.extend(split_lines)

paf_out = OUT / f"{LOCUS}_locus_comp.paf"
paf_out.write_text("\n".join(all_paf) + "\n")
print(f"Wrote {paf_out} ({len(all_paf)} blocks)")

# Print landmark IDs for Rmd plotting
print("\n=== Landmark gene IDs ===")
for sn, info in summary.items():
    print(f"\n{sn} ({info['len']:,} bp):")
    for k, v in sorted(info["landmarks"].items(), key=lambda x: x[1]["start"]):
        print(f"  {k:12s}: {v['id']:16s} {v['start']:7d}-{v['end']:7d} ({v['strand']}) {v['aa']}aa")
