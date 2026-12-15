#!/usr/bin/env python3
"""
Extract all 11 Scoary pairwise comparison loci (FASTA + GFF3 + CIGAR-split minimap2 PAF)
into /Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis/scoary_loci/
compatible with R/comparison_plotting.R :: plot_amr_locus_comparison().
"""
import json, re, subprocess
from pathlib import Path

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
ws       = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis")
out_dir  = ws / "scoary_loci"
out_dir.mkdir(parents=True, exist_ok=True)
for f in out_dir.glob("*"):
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

def norm_contig_id(raw_seqid: str, fa_keys: set[str]) -> str:
    if raw_seqid in fa_keys:
        return raw_seqid
    m = re.search(r"_gene_(\d+)$", raw_seqid)
    if m and f"contig_{m.group(1)}" in fa_keys:
        return f"contig_{m.group(1)}"
    m2 = re.match(r"^contig_(\d+)$", raw_seqid)
    if m2 and m2.group(1) in fa_keys:
        return m2.group(1)
    return raw_seqid

def parse_gff_cds(gff_path: Path, fa_keys: set[str]):
    cds = []
    for line in gff_path.read_text(errors="replace").splitlines():
        if line.startswith("##FASTA"): break
        if not line or line.startswith("#"): continue
        p = line.split("\t")
        if len(p) < 9 or p[2] != "CDS": continue
        attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
        cds.append({
            "seqid": norm_contig_id(p[0], fa_keys),
            "start": int(p[3]), "end": int(p[4]), "strand": p[6],
            "id": attrs.get("ID", attrs.get("locus_tag", "")),
            "gene": attrs.get("gene", ""),
            "product": attrs.get("product", "")
        })
    return cds

def parse_gbff_cds(gbff_path: Path, fa_keys: set[str]):
    cds, seqid, in_cds, cur = [], None, False, None
    for line in gbff_path.read_text(errors="replace").splitlines():
        if line.startswith("LOCUS"):
            seqid = norm_contig_id(line.split()[1], fa_keys)
            in_cds = False
        elif line.startswith("     CDS             "):
            if cur: cds.append(cur)
            loc = line[21:].strip()
            strand = "-" if loc.startswith("complement(") else "+"
            nums = [int(x) for x in re.findall(r"\d+", loc)]
            cur = {"seqid": seqid, "start": min(nums), "end": max(nums), "strand": strand,
                   "id": "", "gene": "", "product": ""}
            in_cds = True
        elif line.startswith("     ") and not line.startswith("                     "):
            if cur: cds.append(cur); cur = None
            in_cds = False
        elif in_cds and cur is not None:
            s = line.strip()
            for key in ("locus_tag", "gene", "product"):
                m = re.match(rf'/{key}="([^"]*)"?$', s)
                if m:
                    cur[key] = m.group(1)
                    if key == "locus_tag": cur["id"] = m.group(1)
    if cur: cds.append(cur)
    return cds

def split_paf_on_indels(paf_text: str, min_indel: int = 150, min_block: int = 150) -> list[str]:
    """
    Drop self-self hits and split minimap2 PAF records at any CIGAR insertion/deletion
    >= min_indel bp so deletions (e.g. wzb, yiiM, relE/TA) are not bridged by a single ribbon.
    """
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

        # Walk CIGAR: in minimap2 PAF, CIGAR is oriented along target (ts -> te);
        # when strand == '-', query walks descending (qe -> qs) while target walks ascending (ts -> te)!
        q_cur = qs if strand == "+" else qe
        t_cur = ts
        blk_qs = q_cur
        blk_ts = t_cur
        blk_len = 0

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
                blk_qs = q_cur
                blk_ts = t_cur
                blk_len = 0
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

G_PATHS = {
    "Mcat_SR_205": (Path("/Users/nc3/Documents/NP_colonisation/ONT_data/comparisons/46321_2#205.fasta"),
                    Path("/Users/nc3/Documents/NP_colonisation/ONT_data/comparisons/46321_2#205.gff"), "gff"),
    "Mcat_SR_313": (Path("/Users/nc3/Documents/NP_colonisation/ONT_data/comparisons/46321_1#313.fasta"),
                    Path("/Users/nc3/Documents/NP_colonisation/ONT_data/comparisons/46321_1#313.gff"), "gff"),
    "Mcat_SS_243": (Path("/Users/nc3/Documents/NP_colonisation/ONT_data/comparisons/46321_1#243.fasta"),
                    Path("/Users/nc3/Documents/NP_colonisation/ONT_data/comparisons/46321_1#243.gff"), "gff"),
    "Mcat_OG_356": (Path("/Users/nc3/Documents/NP_colonisation/genomes/short_read_genomes/46358_2#356.fa"),
                    Path("/Users/nc3/Documents/NP_colonisation/genomes/short_read_genomes/46358_2#356.gff"), "gff"),
    "Hflu_IN_bc07": (Path("/Users/nc3/Documents/NP_colonisation/genomes/long_read_genomes/annotations/run_1_barcode07.fna"),
                     Path("/Users/nc3/Documents/NP_colonisation/genomes/long_read_genomes/annotations/run_1_barcode07.gbff"), "gbff"),
    "Hflu_OG1_284": (Path("/Users/nc3/Documents/NP_colonisation/genomes/short_read_genomes/48373_1#284.fa"),
                     Path("/Users/nc3/Documents/NP_colonisation/genomes/short_read_genomes/48373_1#284.gff"), "gff"),
    "Hflu_OG2_293": (Path("/Users/nc3/Documents/NP_colonisation/genomes/short_read_genomes/48373_1#293.fa"),
                     Path("/Users/nc3/Documents/NP_colonisation/genomes/short_read_genomes/48373_1#293.gff"), "gff"),
}

FA = {k: read_fasta(v[0]) for k, v in G_PATHS.items()}
CDS = {k: (parse_gff_cds(v[1], set(FA[k])) if v[2] == "gff" else parse_gbff_cds(v[1], set(FA[k]))) for k, v in G_PATHS.items()}

def extract_window(gkey: str, ctg: str, start: int, end: int, out_prefix: str):
    seq_full = FA[gkey][ctg]
    s = max(1, start)
    e = min(len(seq_full), end)
    subseq = seq_full[s - 1 : e]

    fa_path = out_dir / f"{out_prefix}.fa"
    lines = [f">{out_prefix} {gkey}:{ctg}:{s}-{e}"]
    for i in range(0, len(subseq), 60):
        lines.append(subseq[i : i + 60])
    fa_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    gff_path = out_dir / f"{out_prefix}.gff"
    gff_lines = ["##gff-version 3", f"##sequence-region {out_prefix} 1 {len(subseq)}"]
    kept = []
    for c in CDS[gkey]:
        if c["seqid"] != ctg:
            continue
        ov = min(c["end"], e) - max(c["start"], s) + 1
        clen = c["end"] - c["start"] + 1
        if ov <= 0 or ov < 0.5 * clen:
            continue
        ns = max(1, c["start"] - s + 1)
        ne = min(len(subseq), c["end"] - s + 1)
        cid = c["id"]
        gene = c["gene"].replace(";", ",").replace("=", " ")
        prod = c["product"].replace(";", ",").replace("=", " ")
        attr_parts = [f"ID={cid}", f"locus_tag={cid}"]
        if gene:
            attr_parts.append(f"gene={gene}")
        if prod:
            attr_parts.append(f"product={prod}")
        gff_lines.append(f"{out_prefix}\tannotation\tCDS\t{ns}\t{ne}\t.\t{c['strand']}\t0\t{';'.join(attr_parts)}")
        kept.append({"id": cid, "start": ns, "end": ne, "strand": c["strand"], "gene": gene, "product": prod})
    gff_path.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
    return fa_path, gff_path, kept

loci_specs = [
    ("mcat_sr_ss_tnpA",
     ("1_Mcat_SR_46321_2_205", "Mcat_SR_205", "contig_1", 1726500, 1739200),
     ("2_Mcat_SS_46321_1_243", "Mcat_SS_243", "contig_1",  841500,  851800)),

    ("mcat_sr_ss_pst",
     ("1_Mcat_SR_46321_2_205", "Mcat_SR_205", "contig_1",  909500,  925000),
     ("2_Mcat_SS_46321_1_243", "Mcat_SS_243", "contig_1", 1683500, 1693000)),

    ("mcat_sr_ss_group_471",
     ("1_Mcat_SR_46321_1_313", "Mcat_SR_313", "contig_1",  950500,  967500),
     ("2_Mcat_SS_46321_1_243", "Mcat_SS_243", "contig_1",  714500,  732500)),

    ("mcat_sr_ss_yjiH",
     ("1_Mcat_SR_46321_2_205", "Mcat_SR_205", "contig_1", 1481000, 1493000),
     ("2_Mcat_SS_46321_1_243", "Mcat_SS_243", "contig_1", 1105500, 1119500)),

    ("mcat_sr_og_wzb",
     ("1_Mcat_SR_46321_2_205", "Mcat_SR_205", "contig_1", 1809000, 1822000),
     ("2_Mcat_OG_46358_2_356", "Mcat_OG_356", "1",         709000,  722700)),

    ("mcat_sr_og_yiiM",
     ("1_Mcat_SR_46321_2_205", "Mcat_SR_205", "contig_1", 1840500, 1853500),
     ("2_Mcat_OG_46358_2_356", "Mcat_OG_356", "1",         679000,  691800)),

    ("mcat_sr_og_argC",
     ("1_Mcat_SR_46321_2_205", "Mcat_SR_205", "contig_1",  426500,  440000),
     ("2_Mcat_OG_46358_2_356", "Mcat_OG_356", "1",         220800,  234500)),

    ("hflu_in_og1_group_624",
     ("1_Hflu_IN_46321_2_144",  "Hflu_IN_bc07", "contig_1",  15500,  34200),
     ("2_Hflu_OG1_48373_1_284", "Hflu_OG1_284", "3",         19500,  36600)),

    ("hflu_in_og1_que",
     ("1_Hflu_IN_46321_2_144",  "Hflu_IN_bc07", "contig_1", 755000, 773100),
     ("2_Hflu_OG1_48373_1_284", "Hflu_OG1_284", "1",        512200, 529500)),

    ("hflu_in_og2_group_3767",
     ("1_Hflu_IN_46321_2_144",  "Hflu_IN_bc07", "contig_1", 1875500, 1884800),
     ("2_Hflu_OG2_48373_1_293", "Hflu_OG2_293", "5",          47800,   59800)),

    ("hflu_in_og2_ompU1",
     ("1_Hflu_IN_46321_2_144",  "Hflu_IN_bc07", "contig_1",  950000,  965000),
     ("2_Hflu_OG2_48373_1_293", "Hflu_OG2_293", "1",         385200,  395500)),
]

for locus, s1, s2 in loci_specs:
    p1_name = f"{s1[0]}_{locus}_locus"
    p2_name = f"{s2[0]}_{locus}_locus"
    fa1, gff1, cds1 = extract_window(s1[1], s1[2], s1[3], s1[4], p1_name)
    fa2, gff2, cds2 = extract_window(s2[1], s2[2], s2[3], s2[4], p2_name)

    comb_fna = out_dir / f"{locus}_sequences.fna"
    comb_fna.write_text(fa1.read_text() + fa2.read_text(), encoding="utf-8")
    res = subprocess.run(
        [MINIMAP2, "-x", "asm20", "-X", "-N", "50", "-p", "0.1", "-c", str(comb_fna), str(comb_fna)],
        capture_output=True, text=True, check=True
    )
    split_lines = split_paf_on_indels(res.stdout, min_indel=150, min_block=150)
    (out_dir / f"{locus}_locus_comp.paf").write_text("\n".join(split_lines) + "\n", encoding="utf-8")
    print(f"{locus:24s} | {len(cds1):2d} vs {len(cds2):2d} CDS | {len(split_lines)} split PAF links")
    for l in split_lines:
        f = l.split("\t")
        print(f"    {f[2]:>5s}-{f[3]:<5s} ({f[4]}) <-> {f[7]:>5s}-{f[8]:<5s} len={f[10]:>5s} {f[12]}")
