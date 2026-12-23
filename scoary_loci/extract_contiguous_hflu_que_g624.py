#!/usr/bin/env python3
"""
Extract a 4-track reciprocal-boundary comparison for hflu_in_og1_que_group_624
showing BOTH boundaries of the Division I vs. Division II queCDE / group_624
chromosomal rearrangement:
  1. Div II (HINF14431SOL / 48373_1#284) contig_1: 511,500 - 530,000 (18.5 kb)
     rluB-sucC-gcvA-ilvE-queC (3' breakpoint; queDE deleted) fused to nIF3-ffh-serS
  2. Div I  (PCV-C-0029-2 / run_1_barcode07) contig_1: 754,500 - 786,500 (32.0 kb)
     rluB-sucC-gcvA-ilvE - queC-queD-queE - [uvrD..metK (14.0 kb)] - pabA-trpE-serC-ompA
  3. Div II (HINF14431SOL / 48373_1#284) contig_3: 10,500 - 45,500 (35.0 kb)
     cof-ybeY - [metK..uvrD (inverted)] - group_624-htpG-relE-arsC-dapE-fbpCBA - pabA-trpE-serC-ompA
  4. Div I  (PCV-C-0029-2 / run_1_barcode07) contig_1: 9,800 - 44,800 (35.0 kb)
     serS-ffh-hsdM-nIF3 - htpG-arsC-dapE-fbpCBA - gntP-gntT-glxK-thrABC (donor locus)
"""
import re
import subprocess
from pathlib import Path

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
out_dir  = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis/scoary_loci")

for f in out_dir.glob("*hflu_in_og1_que_group_624*"):
    f.unlink()


def read_fasta(fp: Path) -> dict[str, str]:
    seqs, cur, buf = {}, None, []
    for l in fp.read_text(errors="replace").splitlines():
        if l.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf)
            cur = l[1:].strip().split()[0]
            buf = []
        else:
            buf.append(l.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def parse_gbff_cds(fp: Path):
    cds, seqid, in_cds, cur = [], None, False, None
    for l in fp.read_text(errors="replace").splitlines():
        if l.startswith("LOCUS"):
            seqid = l.split()[1]
            in_cds = False
        elif l.startswith("     CDS             "):
            if cur:
                cds.append(cur)
            loc = l[21:].strip()
            strand = "-" if loc.startswith("complement(") else "+"
            nums = [int(x) for x in re.findall(r"\d+", loc)]
            cur = {
                "seqid": seqid, "start": min(nums), "end": max(nums), "strand": strand,
                "id": "", "gene": "", "product": ""
            }
            in_cds = True
        elif l.startswith("     ") and not l.startswith("                     "):
            if cur:
                cds.append(cur)
                cur = None
            in_cds = False
        elif in_cds and cur is not None:
            s = l.strip()
            for key in ("locus_tag", "gene", "product"):
                m = re.match(rf'/{key}="([^"]*)"?$', s)
                if m:
                    cur[key] = m.group(1)
                    if key == "locus_tag":
                        cur["id"] = m.group(1)
    if cur:
        cds.append(cur)
    return cds


def parse_gff_cds(fp: Path):
    cds = []
    for l in fp.read_text(errors="replace").splitlines():
        if l.startswith("##FASTA"):
            break
        if not l or l.startswith("#"):
            continue
        p = l.split("\t")
        if len(p) < 9 or p[2] != "CDS":
            continue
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
        if c["seqid"] != ctg:
            continue
        ov = min(c["end"], e) - max(c["start"], s) + 1
        if ov <= 0 or ov < 0.5 * (c["end"] - c["start"] + 1):
            continue
        ns = max(1, c["start"] - s + 1)
        ne = min(len(subseq), c["end"] - s + 1)
        attrs = [f"ID={c['id']}", f"locus_tag={c['id']}"]
        if c["gene"]:
            attrs.append(f"gene={c['gene']}")
        if c["product"]:
            attrs.append(f"product={c['product']}")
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
        if not raw.strip():
            continue
        cols = raw.split("\t")
        qname, qlen, qs, qe, strand, tname, tlen, ts, te, nmatch, blen, mapq = (
            cols[0], int(cols[1]), int(cols[2]), int(cols[3]), cols[4],
            cols[5], int(cols[6]), int(cols[7]), int(cols[8]),
            int(cols[9]), int(cols[10]), int(cols[11])
        )
        if qname == tname:
            continue
        tags = cols[12:]
        cg_tag = next((t[5:] for t in tags if t.startswith("cg:Z:")), None)
        de_tag = next((t for t in tags if t.startswith("de:f:")), "de:f:0.05")
        if not cg_tag:
            out_lines.append(raw)
            continue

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
                elif op == "D" or op == "N":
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
specs = [
    (f"1_Hflu_OG1_ctg1_{locus}_locus", "1",        511500, 530000, og1_fa, og1_cds),
    (f"2_Hflu_IN_que_{locus}_locus",   "contig_1", 754500, 786500, in_fa,  in_cds),
    (f"3_Hflu_OG1_ctg3_{locus}_locus", "3",         10500,  45500, og1_fa, og1_cds),
    (f"4_Hflu_IN_htpG_{locus}_locus",  "contig_1",   9800,  44800, in_fa,  in_cds),
]

fastas = []
all_cds = []
for prefix, ctg, s, e, fd, cl in specs:
    fp, kept = write_contig(prefix, ctg, s, e, fd, cl)
    fastas.append((prefix, fp))
    all_cds.append((prefix, kept))

comb = out_dir / f"{locus}_sequences.fna"
comb.write_text("".join(fp.read_text() for _, fp in fastas), encoding="utf-8")

# Adjacent-pair minimap2 alignments so ribbons cleanly link 1<->2, 2<->3, 3<->4
split_lines = []
for (p1, fp1), (p2, fp2) in zip(fastas[:-1], fastas[1:]):
    res = subprocess.run(
        [MINIMAP2, "-x", "asm20", "-N", "50", "-p", "0.1", "-c", str(fp1), str(fp2)],
        capture_output=True, text=True, check=True
    )
    split_lines.extend(split_paf(res.stdout, min_indel=150, min_block=300))

(out_dir / f"{locus}_locus_comp.paf").write_text("\n".join(split_lines) + "\n", encoding="utf-8")

print(f"PAF links ({len(split_lines)}):")
for l in split_lines:
    f = l.split("\t")
    print(f"  {f[0][:18]:18s}:{f[2]:>5s}-{f[3]:<5s} ({f[4]}) <-> {f[5][:18]:18s}:{f[7]:>5s}-{f[8]:<5s} len={f[10]:>5s} {f[12]}")

for prefix, kept in all_cds:
    print(f"\n=== {prefix} ({len(kept)} CDS) ===")
    for c in kept:
        print(f"  {c[0]:5d}-{c[1]:5d} ({c[2]}) {c[3]:14s} {c[4]:10s} | {c[5][:50]}")
