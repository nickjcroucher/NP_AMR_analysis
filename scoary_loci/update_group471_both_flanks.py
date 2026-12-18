#!/usr/bin/env python3
"""
Replace scoary_loci/*mcat_sr_ss_group_471* with the full circular-unwrapped
comparison capturing BOTH conserved flanks:
  - Left/top flank : moaA - narL - narX - narT - narK - moeB
  - Right/bottom flank: hchA - opuCD - opuCC - gabD
Using SR_205 (46321_2#205, PCV-C-1526-2) wrapped across its circular chromosome
origin (1,847,000..1,860,381 + 1..26,200 = 39,582 bp) vs
SS_243 (46321_1#243, PCV-C-0867-3, 700,500..733,500 = 33,001 bp).
"""
import re, subprocess
from pathlib import Path

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
comp_dir = Path("/Users/nc3/Documents/NP_colonisation/ONT_data/comparisons")
out_dir  = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis/scoary_loci")

# Remove previous group_471 files
for f in out_dir.glob("*mcat_sr_ss_group_471*"):
    f.unlink()

def read_fasta_c1(fp: Path) -> str:
    cur, buf = None, []
    for l in fp.read_text(errors="replace").splitlines():
        if l.startswith(">"):
            if cur == "contig_1": break
            cur = l[1:].strip().split()[0]
        elif cur == "contig_1":
            buf.append(l.strip())
    return "".join(buf)

def parse_gff_c1(fp: Path):
    cds = []
    for l in fp.read_text(errors="replace").splitlines():
        if l.startswith("##FASTA"): break
        if not l or l.startswith("#"): continue
        p = l.split("\t")
        if len(p) < 9 or p[2] != "CDS": continue
        if not (p[0].endswith("_1") or p[0] == "contig_1"): continue
        attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
        cds.append({
            "start": int(p[3]), "end": int(p[4]), "strand": p[6],
            "id": attrs.get("ID", attrs.get("locus_tag", "")),
            "gene": attrs.get("gene", "").replace(";", ",").replace("=", " "),
            "product": attrs.get("product", "").replace(";", ",").replace("=", " "),
        })
    return cds

def write_fa_gff(prefix: str, desc: str, seq: str, features: list[dict]):
    fa_path = out_dir / f"{prefix}.fa"
    lines = [f">{prefix} {desc}"]
    for i in range(0, len(seq), 60):
        lines.append(seq[i : i + 60])
    fa_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    gff_path = out_dir / f"{prefix}.gff"
    glines = ["##gff-version 3", f"##sequence-region {prefix} 1 {len(seq)}"]
    for c in features:
        attrs = [f"ID={c['id']}", f"locus_tag={c['id']}"]
        if c["gene"]: attrs.append(f"gene={c['gene']}")
        if c["product"]: attrs.append(f"product={c['product']}")
        glines.append(f"{prefix}\tannotation\tCDS\t{c['start']}\t{c['end']}\t.\t{c['strand']}\t0\t{';'.join(attrs)}")
    gff_path.write_text("\n".join(glines) + "\n", encoding="utf-8")
    return fa_path

def split_paf_on_indels(paf_text: str, min_indel: int = 150, min_block: int = 150) -> list[str]:
    out_lines = []
    cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")
    for raw in paf_text.splitlines():
        if not raw.strip(): continue
        cols = raw.split("\t")
        qname, qlen, qs, qe, strand, tname, tlen, ts, te, nmatch, blen, mapq = (
            cols[0], int(cols[1]), int(cols[2]), int(cols[3]), cols[4],
            cols[5], int(cols[6]), int(cols[7]), int(cols[8]),
            int(cols[9]), int(cols[10]), int(cols[11])
        )
        if qname == tname: continue
        tags = cols[12:]
        cg_tag = next((t[5:] for t in tags if t.startswith("cg:Z:")), None)
        de_tag = next((t for t in tags if t.startswith("de:f:")), "de:f:0.05")
        if not cg_tag:
            out_lines.append(raw); continue

        q_cur = qs if strand == "+" else qe
        t_cur = ts
        blk_qs, blk_ts, blk_len = q_cur, t_cur, 0
        blocks = []
        for n_str, op in cigar_re.findall(cg_tag):
            n = int(n_str)
            if op in ("I", "D") and n >= min_indel:
                if blk_len >= min_block:
                    b_qs, b_qe = (blk_qs, q_cur) if strand == "+" else (q_cur, blk_qs)
                    blocks.append((b_qs, b_qe, blk_ts, t_cur, blk_len))
                if op == "I":
                    q_cur = q_cur + n if strand == "+" else q_cur - n
                else:
                    t_cur += n
                blk_qs, blk_ts, blk_len = q_cur, t_cur, 0
            else:
                if op in ("M", "=", "X"):
                    q_cur = q_cur + n if strand == "+" else q_cur - n
                    t_cur += n
                    blk_len += n
                elif op == "I":
                    q_cur = q_cur + n if strand == "+" else q_cur - n
                    blk_len += n
                elif op in ("D", "N"):
                    t_cur += n
                    blk_len += n
        if blk_len >= min_block:
            b_qs, b_qe = (blk_qs, q_cur) if strand == "+" else (q_cur, blk_qs)
            blocks.append((b_qs, b_qe, blk_ts, t_cur, blk_len))

        de_val = float(de_tag[5:])
        for bqs, bqe, bts, bte, bl in blocks:
            nm = max(1, int(round(bl * (1.0 - de_val))))
            out_lines.append("\t".join([
                qname, str(qlen), str(bqs), str(bqe), strand,
                tname, str(tlen), str(bts), str(bte),
                str(nm), str(bl), str(mapq), f"de:f:{de_val:.4f}"
            ]))
    return out_lines

# 1. SR_205 circular-unwrapped: [1,847,000 .. L205] + [1 .. 26,200]
seq205_full = read_fasta_c1(comp_dir / "46321_2#205.fasta")
L205 = len(seq205_full)
s_tail = 1847000
e_head = 26200
tail_len = L205 - s_tail + 1
sr_seq = seq205_full[s_tail - 1 :] + seq205_full[: e_head]

sr_feats = []
for c in parse_gff_c1(comp_dir / "46321_2#205.gff"):
    if c["start"] >= s_tail:
        sr_feats.append({**c, "start": c["start"] - s_tail + 1, "end": min(tail_len, c["end"] - s_tail + 1)})
    elif c["end"] <= e_head:
        sr_feats.append({**c, "start": tail_len + c["start"], "end": tail_len + c["end"]})
sr_feats.sort(key=lambda x: x["start"])

p1 = "1_Mcat_SR_46321_2_205_mcat_sr_ss_group_471_locus"
fa1 = write_fa_gff(p1, f"Mcat_SR_205:contig_1:{s_tail}-{L205}+1-{e_head}", sr_seq, sr_feats)

# 2. SS_243 linear: [700,500 .. 733,500]
seq243_full = read_fasta_c1(comp_dir / "46321_1#243.fasta")
ss_s, ss_e = 700500, 733500
ss_seq = seq243_full[ss_s - 1 : ss_e]
ss_feats = []
for c in parse_gff_c1(comp_dir / "46321_1#243.gff"):
    ov = min(c["end"], ss_e) - max(c["start"], ss_s) + 1
    if ov > 0 and ov >= 0.5 * (c["end"] - c["start"] + 1):
        ss_feats.append({**c, "start": max(1, c["start"] - ss_s + 1), "end": min(len(ss_seq), c["end"] - ss_s + 1)})

p2 = "2_Mcat_SS_46321_1_243_mcat_sr_ss_group_471_locus"
fa2 = write_fa_gff(p2, f"Mcat_SS_243:contig_1:{ss_s}-{ss_e}", ss_seq, ss_feats)

# 3. Run minimap2 + split on indels >= 150 bp
comb = out_dir / "mcat_sr_ss_group_471_sequences.fna"
comb.write_text(fa1.read_text() + fa2.read_text(), encoding="utf-8")
res = subprocess.run(
    [MINIMAP2, "-x", "asm20", "-X", "-N", "50", "-p", "0.1", "-c", str(comb), str(comb)],
    capture_output=True, text=True, check=True
)
split_lines = split_paf_on_indels(res.stdout, min_indel=150, min_block=250)
(out_dir / "mcat_sr_ss_group_471_locus_comp.paf").write_text("\n".join(split_lines) + "\n", encoding="utf-8")

print(f"SR_205 wrapped: {len(sr_seq)} bp ({len(sr_feats)} CDS) | SS_243: {len(ss_seq)} bp ({len(ss_feats)} CDS)")
print(f"Split PAF links ({len(split_lines)}):")
for l in split_lines:
    f = l.split("\t")
    print(f"  SR:{f[2]:>5s}-{f[3]:<5s} ({f[4]}) <-> SS:{f[7]:>5s}-{f[8]:<5s} len={f[10]:>5s} {f[12]}")
