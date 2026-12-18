#!/usr/bin/env python3
"""
Extract and align all 7 multi-way YadA-family locus comparisons across
M. catarrhalis (3 loci: Hag/MID, UspA2, UspA1) and H. influenzae
(4 loci: Hia/Hsf rnb-pxpB, artM-lomR, tacA-srmB, rpoE/rng) into
./yada_pfam_analysis/loci/, auto-oriented collinearly to Track 1 with
adjacent-pair CIGAR-split minimap2 PAF alignments.
"""
import csv, json, re, subprocess
from pathlib import Path

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
BASE = Path("/Users/nc3/Documents/NP_colonisation")
ONT  = BASE / "ONT_data/comparisons"
LR   = BASE / "genomes/long_read_genomes/annotations"
SR   = BASE / "genomes/short_read_genomes"
WS   = BASE / "genomes/NP_AMR_analysis"
OUT  = WS / "yada_pfam_analysis/loci"
TMP_DIR = OUT / "_tmp"
OUT.mkdir(parents=True, exist_ok=True)
for f in OUT.glob("*"):
    f.unlink()

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]

def read_fasta(fp: Path) -> dict[str, str]:
    seqs, cur, buf = {}, None, []
    for l in fp.read_text(errors="replace").splitlines():
        if l.startswith(">"):
            if cur is not None: seqs[cur] = "".join(buf).upper()
            cur = l[1:].strip().split()[0]; buf = []
        else:
            buf.append(l.strip())
    if cur is not None: seqs[cur] = "".join(buf).upper()
    return seqs

def norm_contig(raw: str, keys: set[str]) -> str:
    if raw in keys: return raw
    m = re.search(r"_gene_(\d+)$", raw)
    if m and f"contig_{m.group(1)}" in keys: return f"contig_{m.group(1)}"
    m2 = re.match(r"^contig_(\d+)$", raw)
    if m2 and m2.group(1) in keys: return m2.group(1)
    if f"contig_{raw}" in keys: return f"contig_{raw}"
    return raw

def parse_gff_cds(gff_path: Path, keys: set[str]):
    cds = []
    for l in gff_path.read_text(errors="replace").splitlines():
        if l.startswith("##FASTA"): break
        if not l or l.startswith("#"): continue
        p = l.split("\t")
        if len(p) < 9 or p[2] != "CDS": continue
        attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
        cds.append({
            "seqid": norm_contig(p[0], keys),
            "start": int(p[3]), "end": int(p[4]), "strand": p[6],
            "id": attrs.get("ID", attrs.get("locus_tag", "")),
            "gene": attrs.get("gene", attrs.get("Name", "")),
            "product": attrs.get("product", "")
        })
    return cds

def parse_gbff_cds(gbff_path: Path, keys: set[str]):
    cds = []
    seqid = None
    in_cds = False
    cur = None
    for line in gbff_path.read_text(errors="replace").splitlines():
        if line.startswith("LOCUS"):
            if cur: cds.append(cur); cur = None
            in_cds = False
            raw = line.split()[1]
            seqid = norm_contig(raw, keys)
        elif line.startswith("     CDS             "):
            if cur: cds.append(cur)
            loc = line[21:].strip()
            strand = "-" if "complement" in loc else "+"
            nums = [int(x) for x in re.findall(r"\d+", loc)]
            if len(nums) >= 2:
                cur = {"seqid": seqid, "start": min(nums), "end": max(nums), "strand": strand, "id": "", "gene": "", "product": ""}
                in_cds = True
            else:
                cur = None; in_cds = False
        elif line.startswith("     ") and not line.startswith("                     "):
            if cur: cds.append(cur); cur = None
            in_cds = False
        elif in_cds and cur is not None:
            s = line.strip()
            if s.startswith("/locus_tag="):
                cur["id"] = s.split("=", 1)[1].strip('"')
            elif s.startswith("/gene="):
                cur["gene"] = s.split("=", 1)[1].strip('"')
            elif s.startswith("/product="):
                cur["product"] = s.split("=", 1)[1].strip('"')
    if cur: cds.append(cur)
    return cds

# Load genome sources
SOURCES = {
    # Mcat ONT
    "M_SR_99":   (ONT / "46321_2#99.fasta",  ONT / "46321_2#99.gff",  "gff"),
    "M_SR_205":  (ONT / "46321_2#205.fasta", ONT / "46321_2#205.gff", "gff"),
    "M_SS_243":  (ONT / "46321_1#243.fasta", ONT / "46321_1#243.gff", "gff"),
    "M_AT_146":  (ONT / "46472_2#146.fasta", ONT / "46472_2#146.gff", "gff"),
    # Mcat SR
    "M_SS_350":  (SR / "46358_2#350.fa",     SR / "46358_2#350.gff",  "gff"),
    "M_SS_347":  (SR / "46321_1#347.fa",     SR / "46321_1#347.gff",  "gff"),
    "M_SS_1689": (SR / "SAMEA4621689.fa",    SR / "SAMEA4621689.gff", "gff"),
    "M_SS_255":  (SR / "46472_2#255.fa",     SR / "46472_2#255.gff",  "gff"),
    "M_SS_0326": (SR / "SAMEA4620326.fa",    SR / "SAMEA4620326.gff", "gff"),
    # Hflu LR
    "H_LR_bc07": (LR / "run_1_barcode07.fna", LR / "run_1_barcode07.gbff", "gbff"),
    "H_LR_bc16": (LR / "run_1_barcode16.fna", LR / "run_1_barcode16.gbff", "gbff"),
    "H_LR_bc31": (LR / "run_1_barcode31.fna", LR / "run_1_barcode31.gbff", "gbff"),
    "H_LR_bc32": (LR / "run_1_barcode32.fna", LR / "run_1_barcode32.gbff", "gbff"),
    "H_LR_bc48": (LR / "run_1_barcode48.fna", LR / "run_1_barcode48.gbff", "gbff"),
    # Hflu SR
    "H_SR_192":  (SR / "46321_1#192.fa",     SR / "46321_1#192.gff",  "gff"),
    "H_SR_288":  (SR / "36812_1#288.fa",     SR / "36812_1#288.gff",  "gff"),
    "H_SR_293":  (SR / "48373_1#293.fa",     SR / "48373_1#293.gff",  "gff"),
    "H_SR_343":  (SR / "36984_2#343.fa",     SR / "36984_2#343.gff",  "gff"),
    "H_SR_70":   (SR / "36774_1#70.fa",      SR / "36774_1#70.gff",   "gff"),
    "H_SR_180":  (SR / "38087_1#180.fa",     SR / "38087_1#180.gff",  "gff"),
    "H_SR_14":   (SR / "36984_2#14.fa",      SR / "36984_2#14.gff",   "gff"),
}

FA, CDS = {}, {}
for k, (fp, gp, fmt) in SOURCES.items():
    FA[k] = read_fasta(fp)
    CDS[k] = parse_gff_cds(gp, set(FA[k].keys())) if fmt == "gff" else parse_gbff_cds(gp, set(FA[k].keys()))

# Load extracted YadA DNA sequences (to locate exact CDS in ONT/LR/SR genomes seamlessly!)
def load_dna_by_gid_cluster(fa_path: Path):
    m = {}  # (gid, cluster) -> list of (aid, seq)
    hdr, seq = None, []
    for l in fa_path.read_text().splitlines():
        if l.startswith(">"):
            if hdr:
                gid = hdr.split("|")[1]; aid = hdr.split("|")[2].split()[0]
                cl = hdr.split("cluster=")[1].split()[0]
                m.setdefault((gid, cl), []).append((aid, "".join(seq)))
            hdr, seq = l[1:], []
        else:
            seq.append(l.strip())
    if hdr:
        gid = hdr.split("|")[1]; aid = hdr.split("|")[2].split()[0]
        cl = hdr.split("cluster=")[1].split()[0]
        m.setdefault((gid, cl), []).append((aid, "".join(seq)))
    return m

MCAT_DNA = load_dna_by_gid_cluster(WS / "yada_pfam_analysis/Mcat_yada_pfam_dna.fasta")
HFLU_DNA = load_dna_by_gid_cluster(WS / "yada_pfam_analysis/Hflu_yada_pfam_dna.fasta")

def locate_target(gkey: str, species: str, gid: str, cluster: str, anchor_gene_hint: str = None, prefer_flank: str = None):
    """Find (seqid, start, end, target_cds_id) in genome gkey."""
    # 1. If cluster == 'EMPTY', locate directly by anchor_gene_hint pair (e.g. 'rnb,pxpB' or 'trmN6,tacA') or by minimap2 flank mapping
    if cluster == "EMPTY":
        g1, g2 = [x.lower() for x in anchor_gene_hint.split(",")]
        by_scaf = {}
        for c in CDS[gkey]:
            by_scaf.setdefault(c["seqid"], []).append(c)
        for scaf, arr in by_scaf.items():
            for i, c in enumerate(arr):
                if c["gene"].lower().startswith(g1) or g1 in c["product"].lower():
                    for j in range(max(0, i-8), min(len(arr), i+9)):
                        if arr[j]["gene"].lower().startswith(g2) or g2 in arr[j]["product"].lower():
                            s = min(c["start"], arr[j]["start"])
                            e = max(c["end"], arr[j]["end"])
                            return scaf, s, e, None
        raise RuntimeError(f"Could not find EMPTY locus {anchor_gene_hint} in {gkey}")

    # 2. First try exact annotation_id match in CDS[gkey] (works for all short-read Bakta GFFs!)
    dna_map = MCAT_DNA if species == "mcat" else HFLU_DNA
    hits = dna_map.get((gid, cluster), [])
    if not hits:
        raise RuntimeError(f"No DNA sequence for ({gid}, {cluster})")
    # If multiple (e.g. group_900 at UspA1 vs UspA2), filter by prefer_flank!
    best_cand = None
    for aid, seq in hits:
        for idx, c in enumerate(CDS[gkey]):
            if c["id"] == aid:
                if prefer_flank:
                    # check +/- 5 CDSs
                    sc_cds = [x for x in CDS[gkey] if x["seqid"] == c["seqid"]]
                    pos = next(i for i, x in enumerate(sc_cds) if x["id"] == aid)
                    nb = " ".join(f"{x['gene']} {x['product']}" for x in sc_cds[max(0,pos-4):pos+5]).lower()
                    if not any(k in nb for k in prefer_flank.split("|")):
                        continue
                return c["seqid"], c["start"], c["end"], c["id"]

    # 3. Otherwise map DNA sequence with minimap2 onto genome FASTA (for ONT / LR genomes whose GFF IDs differ from Panaroo short-read IDs!)
    TMP_DIR.mkdir(parents=True, exist_ok=True); qfa = TMP_DIR / f"_tmp_loc_{gkey}.fa"
    qfa.write_text("".join(f">{aid}\n{seq}\n" for aid, seq in hits))
    res = subprocess.run([MINIMAP2, "-x", "asm20", str(SOURCES[gkey][0]), str(qfa)], capture_output=True, text=True, check=True)
    qfa.unlink(missing_ok=True)
    best_aln = None
    for l in res.stdout.splitlines():
        f = l.split("\t")
        scaf, ts, te, nm = f[5], int(f[7])+1, int(f[8]), int(f[9])
        if prefer_flank:
            nb = " ".join(
                f"{x['gene']} {x['product']}" for x in CDS[gkey]
                if x["seqid"] == scaf and x["end"] >= ts - 5000 and x["start"] <= te + 5000
            ).lower()
            if not any(k in nb for k in prefer_flank.split("|")):
                continue
        if best_aln is None or nm > best_aln[0]:
            best_aln = (nm, scaf, ts, te)
    if not best_aln:
        raise RuntimeError(f"Could not map ({gid}, {cluster}) onto {gkey}")
    _, scaf, ts, te = best_aln
    # Find longest overlapping CDS in gkey
    ov = [c for c in CDS[gkey] if c["seqid"] == scaf and c["start"] <= te and c["end"] >= ts]
    if ov:
        ov.sort(key=lambda c: -(min(c["end"], te) - max(c["start"], ts)))
        tc = ov[0]
        return scaf, tc["start"], tc["end"], tc["id"]
    return scaf, ts, te, None

def extract_subwindow(gkey: str, scaf: str, s: int, e: int, flip: bool, out_prefix: str):
    full = FA[gkey][scaf]
    s = max(1, s); e = min(len(full), e)
    subseq = full[s-1:e]
    L = len(subseq)
    if flip:
        subseq = revcomp(subseq)
    fa_path = OUT / f"{out_prefix}.fa"
    fa_path.write_text(f">{out_prefix}\n" + "\n".join(subseq[i:i+80] for i in range(0, L, 80)) + "\n")
    gff_lines = ["##gff-version 3", f"##sequence-region {out_prefix} 1 {L}"]
    kept = []
    for c in CDS[gkey]:
        if c["seqid"] != scaf: continue
        ov = min(c["end"], e) - max(c["start"], s) + 1
        clen = c["end"] - c["start"] + 1
        if ov <= 0 or ov < 0.55 * clen: continue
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
        if gene: attrs.append(f"gene={gene}")
        if prod: attrs.append(f"product={prod}")
        gff_lines.append(f"{out_prefix}\tannotation\tCDS\t{ns}\t{ne}\t.\t{st}\t0\t{';'.join(attrs)}")
        kept.append({"id": cid, "start": ns, "end": ne, "strand": st, "aa": (ne-ns+1)//3, "gene": gene, "product": prod})
    kept.sort(key=lambda x: x["start"])
    gff_path = OUT / f"{out_prefix}.gff"
    gff_path.write_text("\n".join(gff_lines) + "\n")
    return fa_path, gff_path, kept

def split_paf_on_indels(paf_text: str, min_indel: int = 150, min_block: int = 120):
    cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")
    out_lines = []
    for line in paf_text.splitlines():
        if not line.strip(): continue
        f = line.split("\t")
        qname, qlen, qs, qe, strand = f[0], int(f[1]), int(f[2]), int(f[3]), f[4]
        tname, tlen, ts, te = f[5], int(f[6]), int(f[7]), int(f[8])
        mapq = int(f[11])
        if qname == tname: continue
        cg_tag = next((x for x in f[12:] if x.startswith("cg:Z:")), None)
        de_tag = next((x for x in f[12:] if x.startswith("de:f:")), "de:f:0.0")
        if not cg_tag:
            out_lines.append(line); continue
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
                if op == "I": q_cur = q_cur + n if strand == "+" else q_cur - n
                else: t_cur += n
                blk_qs, blk_ts, blk_len = q_cur, t_cur, 0
            else:
                if op in ("M", "=", "X"):
                    q_cur = q_cur + n if strand == "+" else q_cur - n
                    t_cur += n; blk_len += n
                elif op == "I":
                    q_cur = q_cur + n if strand == "+" else q_cur - n; blk_len += n
                elif op in ("D", "N"):
                    t_cur += n; blk_len += n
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

def check_need_flip(ref_fa: Path, qry_fa: Path) -> bool:
    res = subprocess.run([MINIMAP2, "-x", "asm20", str(ref_fa), str(qry_fa)], capture_output=True, text=True, check=True)
    plus = minus = 0
    for l in res.stdout.splitlines():
        f = l.split("\t")
        if f[4] == "+": plus += int(f[9])
        else: minus += int(f[9])
    return minus > plus

# Define all 7 multi-way loci!
# Each track: (prefix_tag, gkey, species, gid, cluster, flank_bp, empty_hint, prefer_flank)
LOCI = [
    ("mcat_yada_hag_mid", 6000, [
        ("1_SR_g887",  "M_SR_99",  "mcat", "46321_2#99",  "group_887",  6200, None, "purh|fis"),
        ("2_SR_g1145", "M_SR_205", "mcat", "46321_2#205", "group_1145", 6200, None, "purh|fis"),
        ("3_SS_g1145", "M_SS_243", "mcat", "46321_1#243", "group_1145", 6200, None, "purh|fis"),
    ]),
    ("mcat_yada_uspa2", 5200, [
        ("1_SR_uspA2",   "M_SR_205",  "mcat", "46321_2#205",  "uspA2~~~yadA", 5200, None, "tsad|metr|lysr"),
        ("2_SS_g1017",   "M_SS_243",  "mcat", "46321_1#243",  "group_1017",   5200, None, "tsad|metr|lysr"),
        ("3_SS_yadA",    "M_SS_350",  "mcat", "46358_2#350",  "yadA",         5200, None, "tsad|metr|lysr"),
        ("4_SS_g2487",   "M_SS_347",  "mcat", "46321_1#347",  "group_2487",   5200, None, "tsad|metr|lysr"),
        ("5_AT_g2454",   "M_AT_146",  "mcat", "46472_2#146",  "group_2454",   5200, None, "tsad|metr|lysr"),
        ("6_SS_UspA2H",  "M_SS_1689", "mcat", "SAMEA4621689", "group_900",    5200, None, "tsad|metr|lysr"),
    ]),
    ("mcat_yada_uspa1", 5000, [
        ("1_SR_uspA1",  "M_SR_205",  "mcat", "46321_2#205",  "uspA1~~~yadA~~~hia", 5000, None, "yjjp|leua"),
        ("2_SS_g900",   "M_SS_243",  "mcat", "46321_1#243",  "group_900",          5000, None, "yjjp|leua"),
        ("3_SS_g2258",  "M_SS_255",  "mcat", "46472_2#255",  "group_2258",         5000, None, "yjjp|leua"),
        ("4_SS_g2334",  "M_SS_0326", "mcat", "SAMEA4620326", "group_2334",         5000, None, "yjjp|leua"),
        ("5_SS_g2424",  "M_SS_1689", "mcat", "SAMEA4621689", "group_2424",         5000, None, "yjjp|leua"),
        ("6_SS_g2501",  "M_SS_347",  "mcat", "46321_1#347",  "group_2501",         5000, None, "yjjp|leua"),
        ("7_SS_g2498",  "M_SS_350",  "mcat", "46358_2#350",  "group_2498",         5000, None, "yjjp|leua"),
    ]),
    ("hflu_yada_hia_hsf", 4800, [
        ("1_D1_Empty",     "H_LR_bc32", "hflu", "46358_2#159", "EMPTY",       4800, "rnb,pxpB", None),
        ("2_D1_hia",       "H_LR_bc48", "hflu", "46321_1#152", "yadA~~~hia",  4800, None, "rnb|pxpb|fabi"),
        ("3_D1_g1090",     "H_LR_bc31", "hflu", "46358_2#126", "group_1090",  4800, None, "rnb|pxpb|fabi"),
        ("4_D1_nhhA",      "H_LR_bc07", "hflu", "46321_2#144", "yadA~~~nhhA", 4800, None, "rnb|pxpb|fabi"),
        ("5_D1_hsf",       "H_SR_288",  "hflu", "36812_1#288", "yadA~~~hsf",  4800, None, "rnb|pxpb|fabi"),
        ("6_D2_g1089",     "H_SR_192",  "hflu", "46321_1#192", "group_1089",  4800, None, "rnb|pxpb|fabi"),
        ("7_AT_g1088",     "H_SR_293",  "hflu", "48373_1#293", "group_1088",  4800, None, "rnb|pxpb|fabi"),
    ]),
    ("hflu_yada_artm_lomr", 5000, [
        ("1_D1_g2662", "H_LR_bc07", "hflu", "46321_2#144", "group_2662", 5000, None, "artm|lomr|sprt"),
        ("2_D1_g1289", "H_SR_343",  "hflu", "36984_2#343", "group_1289", 5000, None, "artm|lomr|sprt"),
        ("3_D2_g1042", "H_SR_192",  "hflu", "46321_1#192", "group_1042", 5000, None, "artm|lomr|sprt"),
    ]),
    ("hflu_yada_taca_srmb", 5000, [
        ("1_D1_yadA",  "H_LR_bc48", "hflu", "46321_1#152", "yadA",       5000, None, "taca|srmb|dead"),
        ("2_D2_g2245", "H_SR_192",  "hflu", "46321_1#192", "group_2245", 5000, None, "taca|srmb|dead"),
        ("3_D2_g2244", "H_SR_70",   "hflu", "36774_1#70",  "group_2244", 5000, None, "taca|srmb|dead"),
        ("4_D1_g2744", "H_SR_343",  "hflu", "36984_2#343", "group_2744", 5000, None, "taca|srmb|dead"),
        ("5_D1_g2243", "H_SR_180",  "hflu", "38087_1#180", "group_2243", 5000, None, "taca|srmb|dead"),
        ("6_D1_Empty", "H_LR_bc07", "hflu", "46321_2#144", "EMPTY_REF",  5000, None, None),
    ]),
    ("hflu_yada_rpoe_rng", 5200, [
        ("1_D1_g713",  "H_LR_bc16", "hflu", "46321_2#232", "group_713", 5200, None, "rng|glns|putp"),
        ("2_D2_g722",  "H_SR_70",   "hflu", "36774_1#70",  "group_722", 5200, None, "rng|rpoe|putp"),
        ("3_AT_g722",  "H_SR_14",   "hflu", "36984_2#14",  "group_722", 5200, None, "rng|rpoe|putp"),
        ("4_D1_g727",  "H_LR_bc48", "hflu", "46321_1#152", "group_727", 5200, None, "rpoe|tdea"),
    ]),
]

manifest = {}
for locus, _, tracks in LOCI:
    print(f"\n==================== {locus} ({len(tracks)} tracks) ====================")
    extracted = []
    manifest[locus] = []
    ref_fa = None
    for idx, (tag, gkey, sp, gid, cl, flank, ehint, pflank) in enumerate(tracks):
        if cl == "EMPTY_REF":
            # Map Track 1 extracted locus onto gkey genome to find exact orthologous empty site
            res = subprocess.run([MINIMAP2, "-x", "asm20", str(SOURCES[gkey][0]), str(ref_fa)], capture_output=True, text=True, check=True)
            hits = []
            for l in res.stdout.splitlines():
                f = l.split("\t")
                if int(f[10]) >= 1000:
                    hits.append((f[5], int(f[7])+1, int(f[8]), int(f[9])))
            # Group by scaffold, pick scaffold with most aligned bases
            by_sc = {}
            for sc, a, b, nm in hits:
                by_sc.setdefault(sc, []).append((a, b, nm))
            scaf = max(by_sc, key=lambda k: sum(x[2] for x in by_sc[k]))
            s = min(x[0] for x in by_sc[scaf])
            e = max(x[1] for x in by_sc[scaf])
            tid = None
        else:
            scaf, ts, te, tid = locate_target(gkey, sp, gid, cl, ehint, pflank)
            s, e = ts - flank, te + flank
        out_prefix = f"{tag}_{locus}_locus"
        # Extract unflipped first; check orientation vs Track 1 (or previous track for rpoe_rng track 4!)
        fa_p, gff_p, kept = extract_subwindow(gkey, scaf, s, e, False, out_prefix)
        flipped = False
        if idx == 0:
            ref_fa = fa_p
        else:
            cmp_ref = extracted[-1][0] if locus == "hflu_yada_rpoe_rng" and idx == 3 else ref_fa
            if check_need_flip(cmp_ref, fa_p):
                fa_p, gff_p, kept = extract_subwindow(gkey, scaf, s, e, True, out_prefix)
                flipped = True
        extracted.append((fa_p, gff_p, out_prefix, tid, kept))
        # Find target CDS entry in kept
        t_rec = next((x for x in kept if x["id"] == tid), None)
        print(f"  [{tag:<12s}] {gkey:<9s} {scaf}:{s:,}-{e:,} flip={str(flipped):<5s} | target={tid} ({t_rec['aa'] if t_rec else 0}aa) | {len(kept)} CDS")
        manifest[locus].append({
            "prefix": out_prefix, "gkey": gkey, "gid": gid, "cluster": cl,
            "target_id": tid, "target_aa": t_rec["aa"] if t_rec else 0,
            "cds": kept
        })
    # Align adjacent pairs only (1<->2, 2<->3, ..., N-1<->N) without -X!
    all_paf = []
    for i in range(len(extracted) - 1):
        fa_a, fa_b = extracted[i][0], extracted[i+1][0]
        res = subprocess.run(
            [MINIMAP2, "-x", "asm20", "-N", "50", "-p", "0.1", "-c", str(fa_a), str(fa_b)],
            capture_output=True, text=True, check=True
        )
        all_paf.extend(split_paf_on_indels(res.stdout, min_indel=150, min_block=120))
    (OUT / f"{locus}_locus_comp.paf").write_text("\n".join(all_paf) + "\n")
    print(f"  -> Wrote {len(all_paf)} adjacent-pair split PAF links to {locus}_locus_comp.paf")

(OUT / "multiway_yada_manifest.json").write_text(json.dumps(manifest, indent=2))
print("\nSaved manifest to multiway_yada_manifest.json")
PY