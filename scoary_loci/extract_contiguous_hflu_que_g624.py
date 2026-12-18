#!/usr/bin/env python3
"""
Extract a single contiguous ~31.5-33.0 kb comparison for hflu_in_og1_que_group_624:
  - Hflu_IN  (PCV-C-0029-2 / run_1_barcode07): contig_1: 755,000 - 786,500 (31,501 bp)
  - Hflu_OG1 (HINF14431SOL / 48373_1#284):     contig_3:  12,500 -  45,500 (33,001 bp)
"""
import re, subprocess
from pathlib import Path

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
out_dir  = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis/scoary_loci")

for f in out_dir.glob("*hflu_in_og1_que_group_624*"):
    f.unlink()

def read_fasta(fp: Path) -> dict[str, str]:
    seqs, cur, buf = {}, None, []
    for l in fp.read_text(errors="replace").splitlines():
        if l.startswith(">"):
            if cur is not None: seqs[cur] = "".join(buf)
            cur = l[1:].strip().split()[0]; buf = []
        else:
            buf.append(l.strip())
    if cur is not None: seqs[cur] = "".join(buf)
    return seqs

def parse_gbff_cds(fp: Path):
    cds, seqid, in_cds, cur = [], None, False, None
    for l in fp.read_text(errors="replace").splitlines():
        if l.startswith("LOCUS"):
            seqid = l.split()[1]; in_cds = False
        elif l.startswith("     CDS             "):
            if cur: cds.append(cur)
            loc = l[21:].strip()
            strand = "-" if loc.startswith("complement(") else "+"
            nums = [int(x) for x in re.findall(r"\d+", loc)]
            cur = {"seqid": seqid, "start": min(nums), "end": max(nums), "strand": strand,
                   "id": "", "gene": "", "product": ""}
            in_cds = True
        elif l.startswith("     ") and not l.startswith("                     "):
            if cur: cds.append(cur); cur = None
            in_cds = False
        elif in_cds and cur is not None:
            s = l.strip()
            for key in ("locus_tag", "gene", "product"):
                m = re.match(rf'/{key}="([^"]*)"?$', s)
                if m:
                    cur[key] = m.group(1)
                    if key == "locus_tag": cur["id"] = m.group(1)
    if cur: cds.append(cur)
    return cds

def parse_gff_cds(fp: Path):
    cds = []
    for l in fp.read_text(errors="replace").splitlines():
        if l.startswith("##FASTA"): break
        if not l or l.startswith("#"): continue
        p = l.split("\t")
        if len(p) < 9 or p[2] != "CDS": continue
        attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
        seqid = re.sub(r"^contig_", "", p[0])
        cds.append({
            "seqid": seqid, "start": int(p[3]), "end": int(p[4]), "strand": p[6],
            "id": attrs.get("ID", attrs.get("locus_tag", "")),
            "gene": attrs.get("gene", "").replace(";", ",").replace("=", " "),
            "product": attrs.get("product", "").replace(";", ",").replace("=", " "),
        })
    return cds

def write_contig(prefix: str, ctg: str, s: int, e: int, fa_dict, cds_list):
    subseq = fa_dict[ctg][s - 1 : e]
    fa_lines = [f">{prefix} {ctg}:{s}-{e}"] + [subseq[i:i+60] for i in range(0, len(subseq), 60)]
    gff_lines = ["##gff-version 3", f"##sequence-region {prefix} 1 {len(subseq)}"]
    kept = []
    for c in cds_list:
        if c["seqid"] != ctg: continue
        ov = min(c["end"], e) - max(c["start"], s) + 1
        if ov <= 0 or ov < 0.5 * (c["end"] - c["start"] + 1): continue
        ns = max(1, c["start"] - s + 1)
        ne = min(len(subseq), c["end"] - s + 1)
        attrs = [f"ID={c['id']}", f"locus_tag={c['id']}"]
        if c["gene"]: attrs.append(f"gene={c['gene']}")
        if c["product"]: attrs.append(f"product={c['product']}")
        gff_lines.append(f"{prefix}\tannotation\tCDS\t{ns}\t{ne}\t.\t{c['strand']}\t0\t{';'.join(attrs)}")
        kept.append((ns, ne, c["strand"], c["id"], c["gene"], c["product"]))
    fa_path = out_dir / f"{prefix}.fa"
    fa_path.write_text("\n".join(fa_lines) + "\n", encoding="utf-8")
    (out_dir / f"{prefix}.gff").write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
    return fa_path, kept

def split_paf(paf_text: str, min_indel: int = 150, min_block: int = 200):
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

in_fa  = read_fasta(Path("/Users/nc3/Documents/NP_colonisation/genomes/long_read_genomes/annotations/run_1_barcode07.fna"))
in_cds = parse_gbff_cds(Path("/Users/nc3/Documents/NP_colonisation/genomes/long_read_genomes/annotations/run_1_barcode07.gbff"))

og1_fa  = read_fasta(Path("/Users/nc3/Documents/NP_colonisation/genomes/short_read_genomes/48373_1#284.fa"))
og1_cds = parse_gff_cds(Path("/Users/nc3/Documents/NP_colonisation/genomes/short_read_genomes/48373_1#284.gff"))

locus = "hflu_in_og1_que_group_624"
p1 = f"1_Hflu_IN_46321_2_144_{locus}_locus"
p2 = f"2_Hflu_OG1_48373_1_284_{locus}_locus"

fa1, cds1 = write_contig(p1, "contig_1", 755000, 786500, in_fa, in_cds)
fa2, cds2 = write_contig(p2, "3",         12500,  45500, og1_fa, og1_cds)

comb = out_dir / f"{locus}_sequences.fna"
comb.write_text(fa1.read_text() + fa2.read_text(), encoding="utf-8")

res = subprocess.run(
    [MINIMAP2, "-x", "asm20", "-X", "-N", "50", "-p", "0.1", "-c", str(comb), str(comb)],
    capture_output=True, text=True, check=True
)
split_lines = split_paf(res.stdout)
(out_dir / f"{locus}_locus_comp.paf").write_text("\n".join(split_lines) + "\n", encoding="utf-8")

print(f"PAF links ({len(split_lines)}):")
for l in split_lines:
    f = l.split("\t")
    print(f"  IN:{f[2]:>5s}-{f[3]:<5s} ({f[4]}) <-> OG1:{f[7]:>5s}-{f[8]:<5s} len={f[10]:>5s} {f[12]}")

print(f"\n=== IN ({len(cds1)} CDS) ===")
for c in cds1:
    print(f"  {c[0]:5d}-{c[1]:5d} ({c[2]}) {c[3]:14s} {c[4]:10s} | {c[5][:50]}")

print(f"\n=== OG1 ({len(cds2)} CDS) ===")
for c in cds2:
    print(f"  {c[0]:5d}-{c[1]:5d} ({c[2]}) {c[3]:14s} {c[4]:10s} | {c[5][:50]}")
