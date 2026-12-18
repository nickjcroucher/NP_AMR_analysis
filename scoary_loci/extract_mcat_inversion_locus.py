#!/usr/bin/env python3
"""
Extract and align the 4-way M. catarrhalis 18.9 kb inversion locus (rhlB-trmL ... xseA-recB)
across:
  1. Atypical 1 (ancestral, ONT):                   46472_2#146 (PCV-C-1072-2)
  2. Seroresistant (ancestral, ONT):                46472_2#60  (PCV-C-0760-2)
  3. Serosensitive (inverted, prophage-free):       47195_1#135 (MCAT3238UHS)
  4. Serosensitive (inverted, with phage/IS, ONT):  46321_1#243 (PCV-C-0867-3)
into ./scoary_loci/.
"""
import re
import subprocess
from pathlib import Path

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
ONT = Path("/Users/nc3/Documents/NP_colonisation/ONT_data/comparisons")
SR  = Path("/Users/nc3/Documents/NP_colonisation/genomes/short_read_genomes")
OUT = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis/scoary_loci")
OUT.mkdir(parents=True, exist_ok=True)

LOCUS = "mcat_trmL_xseA_inversion"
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
    m2 = re.match(r"^contig_(\d+)$", raw)
    if m2 and m2.group(1) in keys:
        return m2.group(1)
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


def split_paf_on_indels(paf_text: str, min_indel: int = 150, min_block: int = 150):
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


# 4 tracks oriented with rhlB/srmB -> hemW -> trmL on LEFT (+) and xseA -> dusB -> recD -> recB on RIGHT
TRACKS = [
    ("1_AT_46472_2_146", ONT / "46472_2#146.fasta", ONT / "46472_2#146.gff", True),
    ("2_SR_46472_2_60",  ONT / "46472_2#60.fasta",  ONT / "46472_2#60.gff",  False),
    ("3_SS_47195_1_135", SR  / "47195_1#135.fa",    SR  / "47195_1#135.gff", False),
    ("4_SS_46321_1_243", ONT / "46321_1#243.fasta", ONT / "46321_1#243.gff", False),
]

for f in OUT.glob(f"*{LOCUS}_locus*"):
    f.unlink()

fa_paths = []
for prefix_tag, fa_fp, gff_fp, flip in TRACKS:
    fa = read_fasta(fa_fp)
    cds = parse_gff_cds(gff_fp, set(fa.keys()))
    # Anchor left on rhlB (Prokka) or srmB next to hemW (Bakta: product contains "RhlB")
    rhlb_hits = [c for c in cds if c["gene"] == "rhlB" or "rhlb" in c["product"].lower()]
    recb_hits = [c for c in cds if c["gene"] == "recB"]
    assert rhlb_hits and recb_hits, f"Missing anchor in {prefix_tag}"
    rhlb, recb = rhlb_hits[0], recb_hits[0]
    scaf = rhlb["seqid"]
    assert scaf == recb["seqid"]
    s = max(1, min(rhlb["start"], recb["start"]) - 600)
    e = min(len(fa[scaf]), max(rhlb["end"], recb["end"]) + 600)
    subseq = fa[scaf][s - 1:e]
    if flip:
        subseq = revcomp(subseq)
    L = len(subseq)
    out_prefix = f"{prefix_tag}_{LOCUS}_locus"
    fa_path = OUT / f"{out_prefix}.fa"
    fa_path.write_text(f">{out_prefix}\n" + "\n".join(subseq[i:i + 80] for i in range(0, L, 80)) + "\n")
    gff_lines = ["##gff-version 3", f"##sequence-region {out_prefix} 1 {L}"]
    kept = []
    for c in cds:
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
    print(f"Extracted {out_prefix}: len={L} bp, {len(kept)} CDS")

paf_all = []
for i in range(len(fa_paths) - 1):
    t_fa, q_fa = fa_paths[i], fa_paths[i + 1]
    res = subprocess.run(
        [MINIMAP2, "-x", "asm20", "-N", "50", "-p", "0.1", "-c", str(t_fa), str(q_fa)],
        capture_output=True, text=True, check=True,
    )
    split_lines = split_paf_on_indels(res.stdout, min_indel=150, min_block=150)
    print(f"\n=== PAF {t_fa.stem} <-> {q_fa.stem} ({len(split_lines)} blocks) ===")
    for l in split_lines:
        f = l.split("\t")
        print(f"  Q {f[2]:>6}-{f[3]:<6} {f[4]} T {f[7]:>6}-{f[8]:<6} len={f[10]:>5} {f[12]}")
    paf_all.extend(split_lines)

paf_out = OUT / f"{LOCUS}_locus_comp.paf"
paf_out.write_text("\n".join(paf_all) + "\n")
print(f"\nWrote {paf_out} ({len(paf_all)} total alignment blocks)")
