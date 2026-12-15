#!/usr/bin/env python3
"""
Extract and align the 4-way M. catarrhalis rocF-rocD2 inverted translocation locus
between Atypical 1 (46472_2#146 / PCV-C-1072-2) and Seroresistant (46472_2#60 / PCV-C-0760-2):
  1. SR (PCV-C-0760-2)  lpd-btuB site   (no rocF-rocD2)
  2. AT1 (PCV-C-1072-2) lpd-btuB site   (carries rocF-rocD2, +)
  3. SR (PCV-C-0760-2)  anmK-rarA site  (carries rocD2-rocF, -)
  4. AT1 (PCV-C-1072-2) anmK-rarA site  (no rocD2-rocF)
"""
import re
import subprocess
from pathlib import Path

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
ONT = Path("/Users/nc3/Documents/NP_colonisation/ONT_data/comparisons")
OUT = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis/scoary_loci")
OUT.mkdir(parents=True, exist_ok=True)

LOCUS = "mcat_at_sr_rocFD_translocation"
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta(fp: Path) -> dict[str, str]:
    seqs, cur, buf = {}, None, []
    for l in fp.read_text(errors="replace").splitlines():
        if l.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf).upper()
            cur = l[1:].strip().split()[0]
            buf = []
        else:
            buf.append(l.strip())
    if cur is not None:
        seqs[cur] = "".join(buf).upper()
    return seqs


def norm_contig(raw: str, keys: set[str]) -> str:
    if raw in keys:
        return raw
    m = re.search(r"_gene_(\d+)$", raw)
    if m and f"contig_{m.group(1)}" in keys:
        return f"contig_{m.group(1)}"
    return raw


def parse_gff_cds(gff_path: Path, keys: set[str]):
    cds = []
    for l in gff_path.read_text(errors="replace").splitlines():
        if l.startswith("##FASTA"):
            break
        if not l or l.startswith("#"):
            continue
        p = l.split("\t")
        if len(p) < 9 or p[2] != "CDS":
            continue
        attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
        cds.append({
            "seqid": norm_contig(p[0], keys),
            "start": int(p[3]),
            "end": int(p[4]),
            "strand": p[6],
            "id": attrs.get("ID", attrs.get("locus_tag", "")),
            "gene": attrs.get("gene", attrs.get("Name", "")),
            "product": attrs.get("product", ""),
        })
    return cds


def split_paf_on_indels(paf_text: str, min_indel: int = 150, min_block: int = 120):
    cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")
    out_lines = []
    for line in paf_text.splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        qname, qlen, qs, qe, strand = f[0], int(f[1]), int(f[2]), int(f[3]), f[4]
        tname, tlen, ts, te = f[5], int(f[6]), int(f[7]), int(f[8])
        mapq = int(f[11])
        if qname == tname:
            continue
        cg_tag = next((x for x in f[12:] if x.startswith("cg:Z:")), None)
        de_tag = next((x for x in f[12:] if x.startswith("de:f:")), "de:f:0.0")
        if not cg_tag:
            out_lines.append(line)
            continue
        q_cur = qs if strand == "+" else qe
        t_cur = ts
        blk_qs, blk_ts, blk_len = q_cur, t_cur, 0
        blocks = []
        for n_str, op in cigar_re.findall(cg_tag[5:]):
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
                str(nm), str(bl), str(mapq), f"de:f:{de_val:.4f}",
            ]))
    return out_lines


FA = {g: read_fasta(ONT / f"{g}.fasta") for g in ("46472_2#146", "46472_2#60")}
CDS = {g: parse_gff_cds(ONT / f"{g}.gff", set(FA[g].keys())) for g in ("46472_2#146", "46472_2#60")}


def find_gene(gid, gname, near_pos=None):
    hits = [c for c in CDS[gid] if c["gene"] == gname]
    if near_pos is not None and len(hits) > 1:
        hits.sort(key=lambda c: abs(c["start"] - near_pos))
    assert hits, f"Gene {gname} not found in {gid}"
    return hits[0]


# Balanced ~19-22 kb windows so rocF-rocD2 on Track 2 sits directly above rocD2-rocF on Track 3!
SPECS = [
    ("1_SR_lpd_empty",   "46472_2#60",  "sucB",   "btuB_2", True,  300, 3200),
    ("2_AT_lpd_rocFD",   "46472_2#146", "sucB",   "btuB_1", False, 300, 3200),
    ("3_SR_anmK_rocFD",  "46472_2#60",  "btuD_2", "tsaC",   True, 1600,  300),
    ("4_AT_anmK_empty",  "46472_2#146", "btuD",   "tsaC",   False, 1600, 300),
]

for f in OUT.glob(f"*{LOCUS}_locus*"):
    f.unlink()

fa_paths = []
for prefix_tag, gid, g_left, g_right, flip, pad_l, pad_r in SPECS:
    c_l = find_gene(gid, g_left)
    c_r = find_gene(gid, g_right, near_pos=c_l["start"])
    scaf = c_l["seqid"]
    assert scaf == c_r["seqid"]
    if not flip:
        s = max(1, min(c_l["start"], c_r["start"]) - pad_l)
        e = min(len(FA[gid][scaf]), max(c_l["end"], c_r["end"]) + pad_r)
    else:
        s = max(1, min(c_l["start"], c_r["start"]) - pad_r)
        e = min(len(FA[gid][scaf]), max(c_l["end"], c_r["end"]) + pad_l)
    subseq = FA[gid][scaf][s - 1:e]
    if flip:
        subseq = revcomp(subseq)
    L = len(subseq)
    out_prefix = f"{prefix_tag}_{LOCUS}_locus"
    fa_path = OUT / f"{out_prefix}.fa"
    fa_path.write_text(f">{out_prefix}\n" + "\n".join(subseq[i:i + 80] for i in range(0, L, 80)) + "\n")
    gff_lines = ["##gff-version 3", f"##sequence-region {out_prefix} 1 {L}"]
    kept = []
    for c in CDS[gid]:
        if c["seqid"] != scaf:
            continue
        ov = min(c["end"], e) - max(c["start"], s) + 1
        clen = c["end"] - c["start"] + 1
        if ov <= 0 or ov < 0.55 * clen:
            continue
        ns = max(1, c["start"] - s + 1)
        ne = min(L, c["end"] - s + 1)
        st = c["strand"]
        if flip:
            ns, ne = L - ne + 1, L - ns + 1
            st = "-" if st == "+" else "+"
        cid = c["id"]
        gene = c["gene"].replace(";", ",").replace("=", " ")
        prod = c["product"].replace(";", ",").replace("=", " ")
        attrs = [f"ID={cid}", f"locus_tag={cid}"]
        if gene:
            attrs.append(f"gene={gene}")
        if prod:
            attrs.append(f"product={prod}")
        gff_lines.append(f"{out_prefix}\tannotation\tCDS\t{ns}\t{ne}\t.\t{st}\t0\t{';'.join(attrs)}")
        kept.append((ns, ne, st, cid, gene, prod))
    kept.sort()
    (OUT / f"{out_prefix}.gff").write_text("\n".join(gff_lines) + "\n")
    fa_paths.append(fa_path)
    print(f"\n=== {out_prefix} (len={L} bp, {len(kept)} CDS) ===")
    for ns, ne, st, cid, gene, prod in kept:
        print(f"  {ns:>6}-{ne:<6} ({ne-ns+1:>4}bp) {st} {cid:<24} {gene:<10} {prod[:52]}")

paf_all = []
for i in range(len(fa_paths) - 1):
    t_fa, q_fa = fa_paths[i], fa_paths[i + 1]
    res = subprocess.run(
        [MINIMAP2, "-x", "asm20", "-N", "50", "-p", "0.1", "-c", str(t_fa), str(q_fa)],
        capture_output=True, text=True, check=True,
    )
    split_lines = split_paf_on_indels(res.stdout, min_indel=150, min_block=120)
    print(f"\n=== PAF {t_fa.stem} <-> {q_fa.stem} ({len(split_lines)} blocks) ===")
    for l in split_lines:
        f = l.split("\t")
        print(f"  Q {f[2]:>6}-{f[3]:<6} {f[4]} T {f[7]:>6}-{f[8]:<6} len={f[10]:>5} {f[12]}")
    paf_all.extend(split_lines)

paf_out = OUT / f"{LOCUS}_locus_comp.paf"
paf_out.write_text("\n".join(paf_all) + "\n")
print(f"\nWrote {paf_out} ({len(paf_all)} total alignment blocks)")
