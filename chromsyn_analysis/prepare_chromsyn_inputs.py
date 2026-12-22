#!/usr/bin/env python3
"""
Prepare dnaA-rotated circular chromosomes, rRNA feature tables (ft.fofn),
sequence tables (sequences.fofn), and minimap2 whole-chromosome synteny
tables (regdata.tsv) for SLiMSuite ChromSyn across:
  1. All 9 complete ONT M. catarrhalis genomes
  2. All 22 complete ONT H. influenzae genomes
"""
import csv
import glob
import os
import re
import subprocess
from collections import Counter
from pathlib import Path

MINIMAP2 = "/Users/nc3/miniconda3/envs/comparisons/bin/minimap2"
BASE = Path("/Users/nc3/Documents/NP_colonisation")
WS = BASE / "genomes/NP_AMR_analysis"
OUT_ROOT = WS / "chromsyn_analysis"
MCAT_ONT = BASE / "ONT_data/comparisons"
HFLU_ONT = BASE / "genomes/long_read_genomes/annotations"

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_main_contig(fp: Path):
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
    main = max(seqs, key=lambda k: len(seqs[k]))
    return main, seqs[main]


def parse_gff_dnaA_rrna(gff_path: Path, main_contig: str):
    """Return (dnaA_start_1based, dnaA_strand, list of (pos_1based, strand) for 16S rRNAs)."""
    dnaA = None
    rrnas = []
    # Match contig either exact or suffix _gene_1 / contig_1
    def contig_ok(raw):
        if raw == main_contig:
            return True
        m = re.search(r"_gene_(\d+)$", raw)
        if m and f"contig_{m.group(1)}" == main_contig:
            return True
        return False

    for l in gff_path.read_text(errors="replace").splitlines():
        if l.startswith("##FASTA"):
            break
        if not l or l.startswith("#"):
            continue
        p = l.split("\t")
        if len(p) < 9 or not contig_ok(p[0]):
            continue
        ftype, s, e, st, attrs = p[2], int(p[3]), int(p[4]), p[6], p[8]
        ad = dict(kv.split("=", 1) for kv in attrs.split(";") if "=" in kv)
        gene = ad.get("gene", "")
        prod = ad.get("product", "").lower()
        if ftype == "CDS" and (gene == "dnaA" or "replication initiator protein dnaa" in prod) and (e - s + 1) >= 1100:
            if dnaA is None or (e - s) > (dnaA[1] - dnaA[0]):
                dnaA = (s, e, st)
        elif ftype == "rRNA" and "16s" in prod:
            rrnas.append(((s + e) // 2, st))
    return dnaA, rrnas


def parse_gbff_dnaA_rrna(gbff_path: Path, main_contig: str):
    """Parse main contig dnaA and 16S rRNA positions from Bakta GBFF."""
    dnaA = None
    rrnas = []
    in_main = False
    cur_type = None
    cur_loc = None
    cur_gene = ""
    cur_prod = ""

    def flush():
        nonlocal dnaA
        if not in_main or not cur_type or not cur_loc:
            return
        st = "-" if "complement" in cur_loc else "+"
        nums = [int(x) for x in re.findall(r"\d+", cur_loc)]
        if len(nums) < 2:
            return
        s, e = min(nums), max(nums)
        if cur_type == "CDS" and (cur_gene == "dnaA" or "replication initiator protein dnaa" in cur_prod.lower()):
            dnaA = (s, e, st)
        elif cur_type == "rRNA" and "16s" in cur_prod.lower():
            rrnas.append(((s + e) // 2, st))

    for line in gbff_path.read_text(errors="replace").splitlines():
        if line.startswith("LOCUS"):
            flush()
            cur_type = None
            locus = line.split()[1]
            in_main = (locus == main_contig)
        elif not in_main:
            continue
        elif line.startswith("     ") and not line.startswith("                     "):
            flush()
            parts = line.strip().split(None, 1)
            if len(parts) == 2 and parts[0] in ("CDS", "rRNA"):
                cur_type, cur_loc = parts[0], parts[1]
                cur_gene = cur_prod = ""
            else:
                cur_type = cur_loc = None
        elif cur_type and line.startswith("                     "):
            s = line.strip()
            if s.startswith("/gene="):
                cur_gene = s.split("=", 1)[1].strip('"')
            elif s.startswith("/product="):
                cur_prod = s.split("=", 1)[1].strip('"')
    flush()
    return dnaA, rrnas


def rotate_circular(seq: str, dnaA, rrnas):
    """Orient dnaA to '+' strand and rotate circular chromosome so dnaA starts at pos 1."""
    L = len(seq)
    if dnaA is None:
        return seq, rrnas
    s, e, st = dnaA
    if st == "-":
        seq = revcomp(seq)
        # New 1-based start of dnaA after revcomp
        new_s = L - e + 1
        rrnas = [(L - pos + 1, "+" if rst == "-" else "-") for pos, rst in rrnas]
    else:
        new_s = s
    # Rotate left by (new_s - 1) so new_s becomes 1
    shift = new_s - 1
    rot_seq = seq[shift:] + seq[:shift]
    rot_rrnas = [(((pos - 1 - shift) % L) + 1, rst) for pos, rst in rrnas]
    rot_rrnas.sort()
    return rot_seq, rot_rrnas


def split_paf_to_regdata(paf_text: str, g_target: str, g_query: str, min_indel: int = 5000, min_block: int = 2000):
    """Parse minimap2 PAF (t=g_target, q=g_query), splitting large indels >= min_indel."""
    cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")
    rows = []
    for line in paf_text.splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        qname, qlen, qs, qe, strand = f[0], int(f[1]), int(f[2]), int(f[3]), f[4]
        tname, tlen, ts, te = f[5], int(f[6]), int(f[7]), int(f[8])
        cg_tag = next((x for x in f[12:] if x.startswith("cg:Z:")), None)
        if not cg_tag:
            if (te - ts) >= min_block and (qe - qs) >= min_block:
                rows.append((g_target, g_query, tname, ts + 1, te, strand, qname, qs + 1, qe))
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
                    blocks.append((b_qs, b_qe, blk_ts, t_cur))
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
            blocks.append((b_qs, b_qe, blk_ts, t_cur))
        for bqs, bqe, bts, bte in blocks:
            if (bte - bts) >= min_block and (bqe - bqs) >= min_block:
                rows.append((g_target, g_query, tname, bts + 1, bte, strand, qname, bqs + 1, bqe))
    return rows


def tree_tip_order(nwk_path: Path):
    nwk = nwk_path.read_text()
    tips = [t.strip("'\"") for t in re.findall(r"[(,]([^():,;]+):", nwk)]
    return {t: i for i, t in enumerate(tips)}


def build_dataset(name: str, entries: list, ref_label: str, min_block: int = 2000, min_indel: int = 5000):
    """
    entries: list of dicts with keys:
      label (no spaces), col (hex), fasta (Path), annot (Path), fmt ('gff'|'gbff')
    """
    out_dir = OUT_ROOT / name
    rot_dir = out_dir / "rotated_fasta"
    seq_dir = out_dir / "seq_tables"
    ft_dir = out_dir / "ft_tables"
    for d in (out_dir, rot_dir, seq_dir, ft_dir):
        d.mkdir(parents=True, exist_ok=True)

    seq_fofn_lines = []
    ft_fofn_lines = []
    rot_fastas = []
    print(f"\n==================== PREPARING {name} ({len(entries)} genomes) ====================")
    for ent in entries:
        lbl = ent["label"]
        main_c, seq = read_main_contig(ent["fasta"])
        if ent["fmt"] == "gff":
            dnaA, rrnas = parse_gff_dnaA_rrna(ent["annot"], main_c)
        else:
            dnaA, rrnas = parse_gbff_dnaA_rrna(ent["annot"], main_c)
        rot_seq, rot_rrnas = rotate_circular(seq, dnaA, rrnas)
        L = len(rot_seq)
        chr_name = "Chr1"
        rot_fa = rot_dir / f"{lbl}.fa"
        rot_fa.write_text(f">{chr_name}\n" + "\n".join(rot_seq[i:i + 80] for i in range(0, L, 80)) + "\n")
        rot_fastas.append((lbl, rot_fa, L))

        # Sequence table for ChromSyn (SeqName, SeqLen, Col)
        seq_tsv = seq_dir / f"{lbl}.sequences.tdt"
        seq_tsv.write_text(f"SeqName\tSeqLen\tCol\n{chr_name}\t{L}\t{ent['col']}\n")
        seq_fofn_lines.append(f"{lbl} {seq_tsv}")

        # Feature table for ChromSyn (rRNA operons: SeqName, Pos, Strand, Col, Shape)
        ft_tsv = ft_dir / f"{lbl}.rrna.tdt"
        ft_lines = ["SeqName\tPos\tStrand\tCol\tShape"]
        for pos, st in rot_rrnas:
            ft_lines.append(f"{chr_name}\t{pos}\t{st}\t#F59E0B\t23")
        ft_tsv.write_text("\n".join(ft_lines) + "\n")
        ft_fofn_lines.append(f"{lbl} {ft_tsv}")
        print(f"  {lbl:<32} len={L:>7} bp  dnaA={dnaA}  16S_rRNAs={len(rot_rrnas)}")

    (out_dir / "sequences.fofn").write_text("\n".join(seq_fofn_lines) + "\n")
    (out_dir / "ft.fofn").write_text("\n".join(ft_fofn_lines) + "\n")

    # Align adjacent pairs (and genome 0 vs every genome as backup for focus) -> regdata.tsv
    reg_rows = []
    inv_summary = []
    for i in range(len(rot_fastas) - 1):
        g1, fa1, L1 = rot_fastas[i]
        g2, fa2, L2 = rot_fastas[i + 1]
        res = subprocess.run(
            [MINIMAP2, "-x", "asm20", "-c", "--secondary=no", str(fa1), str(fa2)],
            capture_output=True, text=True, check=True,
        )
        rows = split_paf_to_regdata(res.stdout, g1, g2, min_indel=min_indel, min_block=min_block)
        reg_rows.extend(rows)
        invs = [r for r in rows if r[5] == "-"]
        inv_bp = sum(r[4] - r[3] + 1 for r in invs)
        inv_summary.append((g1, g2, len(rows), len(invs), inv_bp, [(r[3], r[4], r[7], r[8], r[4]-r[3]+1) for r in invs]))

    reg_tsv = out_dir / "regdata.tsv"
    with open(reg_tsv, "w") as fh:
        fh.write("Genome\tHitGenome\tSeqName\tStart\tEnd\tStrand\tHit\tHitStart\tHitEnd\n")
        for r in reg_rows:
            fh.write("\t".join(map(str, r)) + "\n")

    print(f"\nAdjacent-pair synteny summary ({name}, {len(reg_rows)} total blocks >= {min_block} bp):")
    for g1, g2, nb, ni, ibp, inv_list in inv_summary:
        inv_str = ", ".join(f"{a//1000}-{b//1000}kb ({ln//1000}kb)" for a, b, c, d, ln in inv_list[:6])
        print(f"  {g1:<30} <-> {g2:<30} blocks={nb:>2}  invs={ni:>2} ({ibp/1000:6.1f} kb)  {inv_str}")

    # Build invdata.tsv: segments inverted ('-') relative to consensus reference ref_label
    ref_fa = dict((g, fa) for g, fa, _ in rot_fastas)[ref_label]
    inv_rows = []
    for g, q_fa, L in rot_fastas:
        if g == ref_label:
            continue
        res = subprocess.run(
            [MINIMAP2, "-x", "asm20", "-c", "--secondary=no", str(ref_fa), str(q_fa)],
            capture_output=True, text=True, check=True,
        )
        # Collect both '+' and '-' blocks in query coordinates
        all_blks = []
        for line in res.stdout.splitlines():
            p = line.split("\t")
            qs, qe, st, ts, te = int(p[2]) + 1, int(p[3]), p[4], int(p[7]) + 1, int(p[8])
            if (qe - qs + 1) >= min_block:
                all_blks.append((qs, qe, st, ts, te))
        # Also catch short inverted translocations (e.g., 2.2 kb rocF-rocD2) if missed by --secondary=no
        if name == "Mcat" and g == "PCV-C-1072-2":
            res2 = subprocess.run(
                [MINIMAP2, "-x", "asm20", "-N", "20", "-p", "0.1", "-c", str(ref_fa), str(q_fa)],
                capture_output=True, text=True, check=True,
            )
            for line in res2.stdout.splitlines():
                p = line.split("\t")
                qs, qe, st, ts, te = int(p[2]) + 1, int(p[3]), p[4], int(p[7]) + 1, int(p[8])
                bl = qe - qs + 1
                # Specifically catch rocF-rocD2 (~2.2-2.6 kb inverted translocation shifted ~105 kb)
                if st == "-" and 2000 <= bl <= 3500 and abs(qs - ts) > 50000:
                    if not any(abs(qs - b[0]) < 1000 for b in all_blks if b[2] == "-"):
                        all_blks.append((qs, qe, st, ts, te))
        all_blks.sort()
        fwd_blks = [(s, e) for s, e, st, _, _ in all_blks if st == "+" and (e - s + 1) >= 3000]
        raw_invs = [(s, e) for s, e, st, _, _ in all_blks if st == "-"]
        # Merge adjacent inverted blocks within 15 kb ONLY if no >=3 kb '+' block lies between them
        merged = []
        for s, e in raw_invs:
            if merged and (s - merged[-1][1]) <= 15000:
                gap_s, gap_e = merged[-1][1], s
                has_fwd = any(fs < gap_e and fe > gap_s for fs, fe in fwd_blks)
                if not has_fwd:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], e))
                    continue
            merged.append((s, e))
        for s, e in merged:
            lbl_txt = ""
            if name == "Mcat":
                if g == "PCV-C-0867-3" and 15000 <= (e - s + 1) <= 25000:
                    lbl_txt = 'italic("trmL")*"\u2013"*italic("xseA")*" (18.9 kb)"'
                elif g == "PCV-C-1072-2" and (e - s + 1) <= 3500 and s < 200000:
                    lbl_txt = 'italic("rocF")*"\u2013"*italic("rocD2")*" (2.2 kb)"'
            elif name == "Hflu":
                if g == "PCV-C-1650-2" and 1400000 <= s <= 1470000:
                    lbl_txt = 'italic("hmw1ABC")*"\u2013"*italic("hmw2ABC")*" region"'
            inv_rows.append((g, "Chr1", s, e, "#084594", lbl_txt))

    inv_tsv = out_dir / "invdata.tsv"
    with open(inv_tsv, "w") as fh:
        fh.write("Genome\tSeqName\tStart\tEnd\tCol\tLabel\n")
        for r in inv_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"Wrote {inv_tsv} ({len(inv_rows)} inverted segments relative to consensus {ref_label}):")
    for r in inv_rows:
        print(f"  {r[0]:<16} {r[2]:>7}-{r[3]:<7} ({(r[3]-r[2]+1)/1000:5.1f} kb)  {r[5]}")

    if name == "Hflu":
        # Landmark operon queC-queD-queE (Division I-fixed queuosine biosynthesis locus) on top sequence PCV-C-1650-2
        loci_tsv = out_dir / "loci.tsv"
        loci_tsv.write_text(
            "Genome\tSeqName\tStart\tEnd\tCol\tLabel\n"
            "PCV-C-1650-2\tChr1\t1674825\t1676562\t#111827\titalic(\"queC\")*\"\u2013\"*italic(\"queE\")\n"
        )
        print(f"Wrote {loci_tsv}")


def main():
    # 1. M. catarrhalis (all 9 complete ONT genomes)
    mcat_mr = {}
    with open(WS / "microreact_analysis/Mcat_microreact.csv") as fh:
        for r in csv.DictReader(fh):
            mcat_mr[r["id"].replace("_fa", "")] = r
    mcat_tidx = tree_tip_order(WS / "PopPUNK_analysis/Mcat_seroClassification_viz_core_NJ.nwk")

    mcat_raw = [
        ("46472_2#146", "AT1", "#DDD6FE"),
        ("46321_2#205", "SR",  "#D1FAE5"),
        ("46472_2#60",  "SR",  "#D1FAE5"),
        ("46321_2#99",  "SR",  "#D1FAE5"),
        ("46321_1#241", "SR",  "#D1FAE5"),
        ("46321_1#313", "SR",  "#D1FAE5"),
        ("46321_2#352", "SR",  "#D1FAE5"),
        ("46321_1#243", "SS",  "#FDE68A"),
        ("46321_2#81",  "SS",  "#FDE68A"),
    ]
    # Fallback isolate names from sample_data/long_read_sequence_data.csv when absent from Mcat_microreact.csv
    mcat_iso_fallback = {"46321_2#352": "PCV-C-0901-2"}
    # Sort within each lineage by tree order
    grp_rank = {"AT1": 0, "SR": 1, "SS": 2}
    mcat_raw.sort(key=lambda x: (grp_rank[x[1]], mcat_tidx.get(x[0] + "_fa", 99999)))
    mcat_entries = []
    for gid, grp, col in mcat_raw:
        iso = mcat_mr.get(gid, {}).get("Isolate") or mcat_iso_fallback.get(gid, gid)
        mcat_entries.append({
            "label": iso, "col": col,
            "fasta": MCAT_ONT / f"{gid}.fasta",
            "annot": MCAT_ONT / f"{gid}.gff",
            "fmt": "gff",
        })
    build_dataset("Mcat", mcat_entries, ref_label="PCV-C-0760-2", min_block=2000, min_indel=5000)

    # 2. H. influenzae (all 22 complete ONT genomes)
    # Read barcode -> Isolate mapping using Rscript/csv? We have the exact 22 mappings verified above!
    hflu_bc_iso = [
        ("run_1_barcode07", "PCV-C-0029-2"),
        ("run_1_barcode16", "PCV-C-1243-2"),
        ("run_1_barcode23", "PCV-C-0134-2"),
        ("run_1_barcode24", "PCV-C-1262-2"),
        ("run_1_barcode31", "PCV-C-0385-2"),
        ("run_1_barcode32", "PCV-C-1403-2"),
        ("run_1_barcode39", "PCV-C-0632-2"),
        ("run_1_barcode40", "PCV-C-1453-2"),
        ("run_1_barcode47", "PCV-C-0707-2"),
        ("run_1_barcode48", "PCV-C-1482-2"),
        ("run_1_barcode55", "PCV-C-0762-2"),
        ("run_2_barcode63", "PCV-C-0764-2"),
        ("run_2_barcode64", "PCV-C-1617-2"),
        ("run_2_barcode71", "PCV-C-0879-2"),
        ("run_2_barcode72", "PCV-C-1650-2"),
        ("run_2_barcode79", "PCV-C-0889-2"),
        ("run_2_barcode80", "PCV-C-1694-2"),
        ("run_2_barcode87", "PCV-C-0909-2"),
        ("run_2_barcode88", "PCV-C-1718-2"),
        ("run_2_barcode93", "PCV-C-1737-2"),
        ("run_2_barcode95", "PCV-C-1075-2"),
        ("run_2_barcode96", "PCV-C-1793-2"),
    ]
    hflu_mr = {}
    with open(WS / "microreact_analysis/Hflu_microreact.csv") as fh:
        for r in csv.DictReader(fh):
            hflu_mr[r["Isolate"]] = r
    hflu_tidx = tree_tip_order(WS / "PopPUNK_analysis/Hflu_viz_core_NJ.nwk")

    hflu_entries = []
    for bc, iso in hflu_bc_iso:
        r = hflu_mr[iso]
        tid = hflu_tidx.get(r["id"], 99999)
        hflu_entries.append((tid, {
            "label": iso,
            "col": "#D1FAE5",
            "fasta": HFLU_ONT / f"{bc}.fna",
            "annot": HFLU_ONT / f"{bc}.gbff",
            "fmt": "gbff",
        }))
    hflu_entries.sort(key=lambda x: x[0])
    build_dataset("Hflu", [x[1] for x in hflu_entries], ref_label="PCV-C-1482-2", min_block=2000, min_indel=5000)


if __name__ == "__main__":
    main()
