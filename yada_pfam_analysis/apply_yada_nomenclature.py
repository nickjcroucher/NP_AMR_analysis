#!/usr/bin/env python3
"""
Apply standardized YadA/TAA allele and locus nomenclature across:
  1. yada_pfam_analysis/yada_nomenclature_mapping.tsv (master reference table)
  2. yada_pfam_analysis/{mcat,hflu}_yada_pfam_clusters.tsv
  3. yada_pfam_analysis/{mcat,hflu}_yada_per_genome.tsv (presence/absence matrices)
  4. microreact_analysis/{Mcat,Hflu}_microreact.csv
  5. yada_pfam_analysis/*_yada_pfam_dna_nr.fasta & Hflu_Mcat_yada_pfam_dna_nr_map.tsv
  6. yada_pfam_analysis/loci/ (rename mcat_yada_hag_mid -> mcat_yada_mid & update target gene names in GFFs)
"""
import csv
import re
from collections import defaultdict
from pathlib import Path

WS = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis")
YADA = WS / "yada_pfam_analysis"
LOCI = YADA / "loci"
MICRO = WS / "microreact_analysis"

# Canonical nomenclature mapping: (Species, Panaroo_cluster) -> (Assigned_Name, Locus, Flanks, Status, Reference_or_Basis)
MCAT_MAP = {
    "group_1145":         ("mid1",       "mid",   "purH-fis",  "Full-length", "MID (Forsgren et al., 2001); universal SS/Atypical & 47.3% SR"),
    "group_887":          ("mid2",       "mid",   "purH-fis",  "Full-length", "MID (Forsgren et al., 2001); SR-specific allele (52.5% SR)"),
    "uspA2~~~yadA":       ("uspA2",      "uspA2", "tsaD-metR", "Full-length", "Canonical SR UspA2 (Aebi et al., 1997; Lafontaine et al., 2000)"),
    "group_1017":         ("uspA2V",     "uspA2", "tsaD-metR", "Full-length", "UspA2V (Hill et al., 2012); dominant SS/Outgroup variant"),
    "group_2383":         ("uspA2H",     "uspA2", "tsaD-metR", "Hybrid",      "UspA2H hybrid (Lafontaine et al., 2000)"),
    "yadA":               ("uspA2a1",    "uspA2", "tsaD-metR", "Full-length", "Divergent SS/Outgroup UspA2-locus allele (unnamed in Brooks 2008 / Earl 2016)"),
    "group_2487":         ("uspA2a2",    "uspA2", "tsaD-metR", "Full-length", "Divergent SS UspA2-locus allele (unnamed in Brooks 2008 / Earl 2016)"),
    "group_2454":         ("uspA2a3",    "uspA2", "tsaD-metR", "Full-length", "Divergent Atypical UspA2-locus allele (unnamed in Brooks 2008 / Earl 2016)"),
    "group_2271":         ("uspA2a4",    "uspA2", "tsaD-metR", "Full-length", "Rare SS UspA2-locus allele (n = 1)"),
    "group_2302":         ("uspA2a5",    "uspA2", "tsaD-metR", "Full-length", "Rare SS UspA2-locus allele (n = 1; Pfam-discovered)"),
    "uspA1~~~yadA~~~hia": ("uspA1",      "uspA1", "yjjP-leuA", "Full-length", "Canonical SR UspA1 (Aebi et al., 1997; Lafontaine et al., 2000)"),
    "group_900":          ("uspA1V1",    "uspA1", "yjjP-leuA", "Full-length", "Dominant SS/Outgroup UspA1 variant (also forms UspA2H chimera at tsaD-metR)"),
    "group_2258":         ("uspA1V2",    "uspA1", "yjjP-leuA", "Full-length", "SS UspA1 variant (Pfam-discovered hypothetical)"),
    "group_2334":         ("uspA1V3",    "uspA1", "yjjP-leuA", "Full-length", "SS UspA1 variant (Pfam-discovered hypothetical)"),
    "group_2424":         ("uspA1V4",    "uspA1", "yjjP-leuA", "Full-length", "SS UspA1 variant (Pfam-discovered hypothetical)"),
    "group_2501":         ("uspA1V5",    "uspA1", "yjjP-leuA", "Full-length", "SS/Outgroup UspA1 variant"),
    "group_2498":         ("uspA1V6",    "uspA1", "yjjP-leuA", "Full-length", "SS UspA1 variant (Pfam-discovered hypothetical)"),
    "group_2335":         ("uspA1V7",    "uspA1", "yjjP-leuA", "Full-length", "Rare SS UspA1 variant (n = 2; Pfam-discovered)"),
    "group_2519":         ("uspA1V8",    "uspA1", "yjjP-leuA", "Full-length", "Rare SS UspA1 variant (n = 1; Pfam-discovered)"),
    "group_2193":         ("uspA1_frag", "uspA1", "yjjP-leuA", "Fragment",    "ESPR-only N-terminal fragment (n = 1)"),
}

HFLU_MAP = {
    # Locus 1: rnb-pxpB (Hia / Hsf; Rd KW20 HI1732)
    "yadA~~~hia":  ("hia",         "Locus 1 (hia/hsf)", "rnb-pxpB",   "Full-length", "Canonical NTHi Hia (Barenkamp & St. Geme, 1996; HI1732)"),
    "group_1090":  ("hiaV1",       "Locus 1 (hia/hsf)", "rnb-pxpB",   "Full-length", "Division I NTHi Hia variant (1,105 aa; conserved ESPR & PF03895)"),
    "yadA~~~nhhA": ("hiaV2",       "Locus 1 (hia/hsf)", "rnb-pxpB",   "Full-length", "NTHi Hia variant (660 aa; Bakta nhhA transfer from N. meningitidis)"),
    "yadA~~~hsf":  ("hsfV1",       "Locus 1 (hia/hsf)", "rnb-pxpB",   "Full-length", "Giant Hsf variant (St. Geme et al., 1996; Division I, mainly serotype b; 2,707 aa)"),
    "group_1089":  ("hsfV2",       "Locus 1 (hia/hsf)", "rnb-pxpB",   "Full-length", "Giant Hsf variant (Division II, serotypes e/f; 2,402 aa)"),
    "group_1088":  ("hsfV3",       "Locus 1 (hia/hsf)", "rnb-pxpB",   "Full-length", "Giant Hsf variant (Atypical/encapsulated; up to 4,002 aa)"),
    # Locus 2: artM-lomR (tapB; Rd KW20 HI1176)
    "group_1042":  ("tapB1",       "Locus 2 (tapB)",    "artM-lomR",  "Full-length", "Intact Division II TAA (651 aa, N-terminal signal peptide + PF03895)"),
    "group_2662":  ("tapB_trunc1", "Locus 2 (tapB)",    "artM-lomR",  "Truncated",   "Division I C-terminal anchor remnant of tapB1 (Rd KW20 HI_1176; 104-111 aa)"),
    "group_1289":  ("tapB_trunc2", "Locus 2 (tapB)",    "artM-lomR",  "Truncated",   "Divergent C-terminal anchor remnant of tapB1 (93-94 aa)"),
    # Locus 3: srmB-tacA (tapC; HadA / Adhesion A family)
    "group_2245":  ("tapC1",       "Locus 3 (tapC)",    "srmB-tacA",  "Full-length", "Short HadA-like TAA (358-377 aa; conserved Sec SP + PF03895)"),
    "yadA":        ("tapC2",       "Locus 3 (tapC)",    "srmB-tacA",  "Full-length", "Short HadA-like TAA (201-205 aa; conserved Sec SP + PF03895)"),
    "group_2244":  ("tapC3",       "Locus 3 (tapC)",    "srmB-tacA",  "Full-length", "Short HadA-like TAA (323-336 aa; annotated Adhesion A)"),
    "group_2744":  ("tapC4",       "Locus 3 (tapC)",    "srmB-tacA",  "Full-length", "Short HadA-like TAA (up to 536 aa; adjacent IS1595)"),
    "group_2243":  ("tapC5",       "Locus 3 (tapC)",    "srmB-tacA",  "Full-length", "Short HadA-like TAA (310-343 aa; Pfam-discovered Adhesion A)"),
    # Locus 4: rpoE-rng (tapD; chromosomal breakpoint in Division I)
    "group_722":   ("tapD1",       "Locus 4 (tapD)",    "rpoE-rng",   "Full-length", "Intact ancestral TAA in Division II (320 aa) & Atypical (601 aa)"),
    "group_727":   ("tapD_trunc1", "Locus 4 (tapD)",    "rpoE-tdeA",  "Truncated",   "Division I C-terminal anchor remnant on rpoE breakpoint flank (123-124 aa)"),
    "group_713":   ("tapD_trunc2", "Locus 4 (tapD)",    "rng-malQ",   "Truncated",   "Division I C-terminal anchor remnant on rng breakpoint flank (41-42 aa)"),
    # Accessory Division II / Atypical TAAs outside Loci 1-4 (retained with explicit locus status)
    "ehaG~~~yadA": ("ehaG_yadA",   "Accessory (Div I/II)", "other",   "Variable",    "EhaG-like TAA (19.5% Div I, 94.1% Div II; median 158 aa)"),
    "nhhA":        ("DivII_nhhA",  "Accessory (Div II)",   "other",   "Variable",    "Division II-specific TAA (100% Div II; Bakta nhhA transfer)"),
    "group_2600":  ("DivII_g2600", "Accessory (Div II)",   "other",   "Variable",    "Division II/Atypical TAA (100% Div II, 75% Atypical)"),
    "group_2508":  ("DivII_g2508", "Accessory (Div II)",   "other",   "Full-length", "Division II intact TAA (32.8% Div II; 361 aa)"),
    "group_3767":  ("AT_g3767",    "Accessory (Atypical)", "fbpC-nCS2","Full-length","Atypical-specific TAA (4/4 Atypical; 675 aa)"),
    "group_3830":  ("AT_g3830",    "Accessory (Atypical)", "other",   "Full-length", "Atypical-specific TAA (3/4 Atypical; 208 aa)"),
}

def read_tsv(path: Path):
    with open(path) as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        return rdr.fieldnames, list(rdr)

def write_tsv(path: Path, fieldnames, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

# 1. Update cluster summary TSVs & build master yada_nomenclature_mapping.tsv
master_rows = []
for sp_name, fn, cmap in [
    ("Moraxella catarrhalis", "mcat_yada_pfam_clusters.tsv", MCAT_MAP),
    ("Haemophilus influenzae", "hflu_yada_pfam_clusters.tsv", HFLU_MAP),
]:
    p = YADA / fn
    flds, rows = read_tsv(p)
    extra = ["Assigned_Name", "Locus", "Flanking_Genes", "Status"]
    new_flds = [flds[0]] + extra + [c for c in flds[1:] if c not in extra]
    for r in rows:
        cl = r["Cluster"]
        if cl in cmap:
            aname, loc, flk, st, ref = cmap[cl]
        else:
            aname, loc, flk, st, ref = cl, "Accessory (rare)", "other", "Fragment" if r["N_genomes_anchor"] == "0" else "Variable", "Minor Panaroo cluster"
        r["Assigned_Name"] = aname
        r["Locus"] = loc
        r["Flanking_Genes"] = flk
        r["Status"] = st
        if cl in cmap:
            if sp_name == "Moraxella catarrhalis":
                prev = f"SR {r['Pct_any_Seroresistant']}%, SS {r['Pct_any_Serosensitive']}%, OG {r['Pct_any_Outgroup']}%"
            else:
                prev = f"Div I {r['Pct_any_Division_I']}%, Div II {r['Pct_any_Division_II']}%, AT {r['Pct_any_Atypical']}%"
            master_rows.append({
                "Species": sp_name,
                "Locus": loc,
                "Flanking_Genes": flk,
                "Assigned_Name": aname,
                "Panaroo_Cluster": cl,
                "Status": st,
                "N_Genomes": r["N_genomes_any"],
                "Prevalence": prev,
                "Median_AA": r["Median_AA"],
                "PF03895_Score": r["Median_anchor_score"],
                "Basis_and_Reference": ref,
            })
    write_tsv(p, new_flds, rows)
    print(f"Updated {fn} ({len(rows)} clusters)")

# Add UspA2H chimeric entry explicitly if not already present (group_2383 is present; note group_900 chimera in basis)
master_flds = [
    "Species", "Locus", "Flanking_Genes", "Assigned_Name", "Panaroo_Cluster",
    "Status", "N_Genomes", "Prevalence", "Median_AA", "PF03895_Score", "Basis_and_Reference",
]
write_tsv(YADA / "yada_nomenclature_mapping.tsv", master_flds, master_rows)
print(f"Wrote yada_nomenclature_mapping.tsv ({len(master_rows)} canonical alleles)")

# 2. Build per-genome cluster presence from Hflu_Mcat_yada_pfam_dna_nr_map.tsv
#    so we can add missing Locus 2/3 clusters (tapB_trunc2, tapC2..tapC5) into hflu_yada_per_genome.tsv & Hflu_microreact.csv!
genome_cl_state = {"Hflu": defaultdict(lambda: defaultdict(int)), "Mcat": defaultdict(lambda: defaultdict(int))}
with open(YADA / "Hflu_Mcat_yada_pfam_dna_nr_map.tsv") as fh:
    rdr = csv.DictReader(fh, delimiter="\t")
    for r in rdr:
        cls = [c.strip() for c in r["clusters"].split(",") if c.strip()]
        has_anc = "Anchor" in r["domains"]
        st_val = 2 if has_anc else 1
        for mem in r["member_ids"].split(";"):
            parts = mem.split("|")
            if len(parts) >= 2:
                sp_k, gid = parts[0], parts[1]
                for cl in cls:
                    if st_val > genome_cl_state[sp_k][gid][cl]:
                        genome_cl_state[sp_k][gid][cl] = st_val

# 3. Update mcat_yada_per_genome.tsv & hflu_yada_per_genome.tsv with Assigned_Name columns
mcat_pg_p = YADA / "mcat_yada_per_genome.tsv"
mflds, mrows = read_tsv(mcat_pg_p)
mcat_meta_cols = mflds[:8]
mcat_cl_order = [
    ("group_1145", "mid1"), ("group_887", "mid2"),
    ("uspA2~~~yadA", "uspA2"), ("group_1017", "uspA2V"), ("yadA", "uspA2a1"),
    ("group_2487", "uspA2a2"), ("group_2454", "uspA2a3"), ("group_2383", "uspA2H"),
    ("uspA1~~~yadA~~~hia", "uspA1"), ("group_900", "uspA1V1"), ("group_2258", "uspA1V2"),
    ("group_2334", "uspA1V3"), ("group_2424", "uspA1V4"), ("group_2501", "uspA1V5"),
    ("group_2498", "uspA1V6"),
]
new_m_rows = []
for r in mrows:
    gid = r["genome_id"]
    nr = {c: r[c] for c in mcat_meta_cols}
    for old_c, new_c in mcat_cl_order:
        if old_c in r:
            nr[new_c] = r[old_c]
        else:
            nr[new_c] = str(genome_cl_state["Mcat"][gid].get(old_c, 0))
    new_m_rows.append(nr)
write_tsv(mcat_pg_p, mcat_meta_cols + [nc for _, nc in mcat_cl_order], new_m_rows)
print(f"Updated mcat_yada_per_genome.tsv ({len(new_m_rows)} genomes, {len(mcat_cl_order)} named allele cols)")

hflu_pg_p = YADA / "hflu_yada_per_genome.tsv"
hflds, hrows = read_tsv(hflu_pg_p)
hflu_meta_cols = hflds[:8]
hflu_cl_order = [
    # Locus 1: hia / hsf
    ("yadA~~~hia", "hia"), ("group_1090", "hiaV1"), ("yadA~~~nhhA", "hiaV2"),
    ("yadA~~~hsf", "hsfV1"), ("group_1089", "hsfV2"), ("group_1088", "hsfV3"),
    # Locus 2: tapB
    ("group_1042", "tapB1"), ("group_2662", "tapB_trunc1"), ("group_1289", "tapB_trunc2"),
    # Locus 3: tapC
    ("group_2245", "tapC1"), ("yadA", "tapC2"), ("group_2244", "tapC3"),
    ("group_2744", "tapC4"), ("group_2243", "tapC5"),
    # Locus 4: tapD
    ("group_722", "tapD1"), ("group_727", "tapD_trunc1"), ("group_713", "tapD_trunc2"),
    # Accessory Div II / Atypical
    ("ehaG~~~yadA", "ehaG_yadA"), ("nhhA", "DivII_nhhA"), ("group_2600", "DivII_g2600"),
    ("group_2508", "DivII_g2508"), ("group_3767", "AT_g3767"), ("group_3830", "AT_g3830"),
]
new_h_rows = []
for r in hrows:
    gid = r["genome_id"]
    nr = {c: r[c] for c in hflu_meta_cols}
    for old_c, new_c in hflu_cl_order:
        if old_c in r:
            nr[new_c] = r[old_c]
        else:
            nr[new_c] = str(genome_cl_state["Hflu"][gid].get(old_c, 0))
    new_h_rows.append(nr)
write_tsv(hflu_pg_p, hflu_meta_cols + [nc for _, nc in hflu_cl_order], new_h_rows)
print(f"Updated hflu_yada_per_genome.tsv ({len(new_h_rows)} genomes, {len(hflu_cl_order)} named allele cols)")

# 4. Update Microreact CSVs (Mcat_microreact.csv & Hflu_microreact.csv)
mcat_pg_by_id = {r["genome_id"]: r for r in new_m_rows}
mcat_mr_p = MICRO / "Mcat_microreact.csv"
with open(mcat_mr_p) as fh:
    mrdr = csv.DictReader(fh)
    mm_flds = list(mrdr.fieldnames)
    mm_rows = list(mrdr)

# Rename YadA_Hag_MID -> YadA_mid and update allele strings cleanly
mm_new_flds = ["YadA_mid" if c == "YadA_Hag_MID" else c for c in mm_flds]
for r in mm_rows:
    gid = re.sub(r"_fa$", "", r["id"])
    pg = mcat_pg_by_id.get(gid, {})
    def fmt_alleles(names):
        pres = [n for n in names if int(pg.get(n, 0)) > 0]
        return "+".join(pres) if pres else "Absent"
    r["YadA_mid"] = fmt_alleles(["mid1", "mid2"])
    r.pop("YadA_Hag_MID", None)
    r["YadA_UspA2"] = fmt_alleles(["uspA2", "uspA2V", "uspA2H", "uspA2a1", "uspA2a2", "uspA2a3"])
    r["YadA_UspA1"] = fmt_alleles(["uspA1", "uspA1V1", "uspA1V2", "uspA1V3", "uspA1V4", "uspA1V5", "uspA1V6"])
with open(mcat_mr_p, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=mm_new_flds, lineterminator="\n")
    w.writeheader()
    w.writerows(mm_rows)
print(f"Updated Mcat_microreact.csv ({len(mm_rows)} rows)")

hflu_pg_by_id = {r["genome_id"]: r for r in new_h_rows}
hflu_mr_p = MICRO / "Hflu_microreact.csv"
with open(hflu_mr_p) as fh:
    hrdr = csv.DictReader(fh)
    hm_flds = list(hrdr.fieldnames)
    hm_rows = list(hrdr)

add_cols = ["YadA_Locus1_Hia_Hsf", "YadA_Locus2_tapB", "YadA_Locus3_tapC", "YadA_Locus4_tapD"]
hm_new_flds = [c for c in hm_flds if c not in add_cols]
# insert right after YadA_head_stalk_only (before YadA_Hia)
ins_idx = hm_new_flds.index("YadA_Hia") if "YadA_Hia" in hm_new_flds else len(hm_new_flds)
hm_new_flds = hm_new_flds[:ins_idx] + add_cols + hm_new_flds[ins_idx:]

for r in hm_rows:
    gid = re.sub(r"_fa$", "", r["id"])
    pg = hflu_pg_by_id.get(gid, {})
    def fmt_alleles(names):
        pres = [n for n in names if int(pg.get(n, 0)) > 0]
        return "+".join(pres) if pres else "Absent"
    r["YadA_Locus1_Hia_Hsf"] = fmt_alleles(["hia", "hiaV1", "hiaV2", "hsfV1", "hsfV2", "hsfV3"])
    r["YadA_Locus2_tapB"]    = fmt_alleles(["tapB1", "tapB_trunc1", "tapB_trunc2"])
    r["YadA_Locus3_tapC"]    = fmt_alleles(["tapC1", "tapC2", "tapC3", "tapC4", "tapC5"])
    r["YadA_Locus4_tapD"]    = fmt_alleles(["tapD1", "tapD_trunc1", "tapD_trunc2"])
with open(hflu_mr_p, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=hm_new_flds, lineterminator="\n")
    w.writeheader()
    w.writerows(hm_rows)
print(f"Updated Hflu_microreact.csv ({len(hm_rows)} rows)")

# 5. Update non-redundant FASTA headers and mapping TSV with canonical names
def map_cluster_list(sp_prefix: str, cl_str: str) -> str:
    cmap = MCAT_MAP if sp_prefix == "Mcat" else HFLU_MAP
    names = []
    for cl in [c.strip() for c in cl_str.split(",") if c.strip()]:
        names.append(cmap[cl][0] if cl in cmap else cl)
    return ",".join(dict.fromkeys(names))

for fa_name in ["Hflu_yada_pfam_dna_nr.fasta", "Mcat_yada_pfam_dna_nr.fasta", "Hflu_Mcat_yada_pfam_dna_nr.fasta"]:
    fp = YADA / fa_name
    out_lines = []
    for line in fp.read_text().splitlines():
        if line.startswith(">"):
            sp_p = line[1:].split("|")[0]
            # remove any existing name= token first for idempotency
            clean = re.sub(r"\s+name=\S+", "", line)
            m = re.search(r"cluster=(\S+)", clean)
            if m:
                nm = map_cluster_list(sp_p, m.group(1))
                clean = clean.replace(f"cluster={m.group(1)}", f"name={nm} cluster={m.group(1)}", 1)
            out_lines.append(clean)
        else:
            out_lines.append(line)
    fp.write_text("\n".join(out_lines) + "\n")
    print(f"Updated FASTA headers: {fa_name}")

map_p = YADA / "Hflu_Mcat_yada_pfam_dna_nr_map.tsv"
mf, mr = read_tsv(map_p)
if "assigned_names" not in mf:
    mf = [mf[0], "assigned_names"] + mf[1:]
for r in mr:
    sp_p = r["rep_id"].split("|")[0]
    r["assigned_names"] = map_cluster_list(sp_p, r["clusters"])
write_tsv(map_p, mf, mr)
print(f"Updated {map_p.name} ({len(mr)} nr representatives)")

# 6. Rename mcat_yada_hag_mid* -> mcat_yada_mid* in yada_pfam_analysis/loci/ and update target GFF gene= labels
for old_p in sorted(LOCI.glob("*mcat_yada_hag_mid*")):
    new_p = LOCI / old_p.name.replace("mcat_yada_hag_mid", "mcat_yada_mid")
    if old_p.suffix == ".paf":
        txt = old_p.read_text().replace("mcat_yada_hag_mid", "mcat_yada_mid")
        new_p.write_text(txt)
        old_p.unlink()
    elif old_p.suffix in (".fa", ".gff"):
        txt = old_p.read_text().replace("mcat_yada_hag_mid", "mcat_yada_mid")
        new_p.write_text(txt)
        old_p.unlink()
    else:
        old_p.rename(new_p)
print("Renamed mcat_yada_hag_mid* -> mcat_yada_mid* in yada_pfam_analysis/loci/")

# Also update gene= tag inside target CDS lines of all 7 locus GFFs to canonical names
GFF_GENE_RENAMES = {
    "46321_2_99_gene_01610":  "mid2",
    "46321_2_205_gene_01587": "mid1",
    "46321_1_243_gene_00823": "mid1",
    "46321_2_205_gene_01312": "uspA2",
    "46321_1_243_gene_01090": "uspA2V",
    "MOGICM_01008":           "uspA2a1",
    "CGEEJL_01070":           "uspA2a2",
    "46472_2_146_gene_00685": "uspA2a3",
    "PBNNMH_01737":           "uspA2H",
    "46321_2_205_gene_00381": "uspA1",
    "46321_1_243_gene_00284": "uspA1V1",
    "KEOGIO_00187":           "uspA1V2",
    "FMLJBO_00187":           "uspA1V3",
    "PBNNMH_00817":           "uspA1V4",
    "CGEEJL_00187":           "uspA1V5",
    "MOGICM_00188":           "uspA1V6",
    "KOFPIN_00015":           "hia",
    "DNELIC_00917":           "hiaV1",
    "FGGCOC_00229":           "hiaV2",
    "DOIBLL_01175":           "hsfV1",
    "DMFGDL_01180":           "hsfV2",
    "JDEAMH_00666":           "hsfV3",
    "FGGCOC_00760":           "tapB_trunc1",
    "IPNLIP_00514":           "tapB_trunc2",
    "DMFGDL_01526":           "tapB1",
    "KOFPIN_01377":           "tapC2",
    "DMFGDL_01238":           "tapC1",
    "KABNFO_01372":           "tapC3",
    "IPNLIP_01227":           "tapC4",
    "OPILPO_00694":           "tapC5",
    "GMMNJJ_00704":           "tapD_trunc2",
    "KABNFO_00869":           "tapD1",
    "OLFKCL_00074":           "tapD1",
    "KOFPIN_00221":           "tapD_trunc1",
}
n_gff_hits = 0
for gff in sorted(LOCI.glob("*.gff")):
    lines = gff.read_text().splitlines()
    changed = False
    new_lines = []
    for l in lines:
        if l.startswith("#") or "\t" not in l:
            new_lines.append(l)
            continue
        p = l.split("\t")
        if len(p) >= 9:
            m = re.search(r"ID=([^;]+)", p[8])
            if m and m.group(1) in GFF_GENE_RENAMES:
                gname = GFF_GENE_RENAMES[m.group(1)]
                if "gene=" in p[8]:
                    p[8] = re.sub(r"gene=[^;]+", f"gene={gname}", p[8])
                else:
                    p[8] = p[8] + f";gene={gname}"
                l = "\t".join(p)
                changed = True
                n_gff_hits += 1
        new_lines.append(l)
    if changed:
        gff.write_text("\n".join(new_lines) + "\n")
print(f"Updated gene= attributes for {n_gff_hits} target CDSs across locus GFFs")
