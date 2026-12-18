#!/usr/bin/env python3
import csv
import io
import os
import re
import tarfile
from collections import Counter, defaultdict

ONT_DIR = "/Users/nc3/Documents/NP_colonisation/ONT_data/comparisons"
SCOARY_GPA = "/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis/scoary_analysis/inputs/Mcat_gene_presence_absence.csv"
MICROREACT = "/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis/microreact_analysis/Mcat_microreact.csv"
GENE_DATA_TAR = "/Users/nc3/Documents/NP_colonisation/genomes/panaroo/Mcat_gene_data.csv.tar.gz"
TREE_FILE = "/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis/microreact_analysis/Mcat_seroClassification_viz_core_NJ.nwk"

# 1. Load Microreact metadata & inspect ID format
geno_grp = {}
geno_meta = {}
with open(MICROREACT) as fh:
    for row in csv.DictReader(fh):
        g = row["id"]
        geno_grp[g] = row["Classification"]
        geno_meta[g] = row

print("Sample Microreact IDs:", list(geno_grp.keys())[:5])

# 2. Load Scoary GPA target genes + check ID format
targets = {"group_882", "trmL", "xseA", "group_855", "group_1323", "yajL"}
ann_to_gene = {}
with open(SCOARY_GPA) as fh:
    r = csv.reader(fh)
    header = next(r)
    genomes = header[14:]
    print("Sample GPA genome IDs:", genomes[:5])
    for row in r:
        gname = row[0]
        if gname in targets:
            for i, g in enumerate(genomes):
                val = row[i + 14].strip()
                if val:
                    for a in val.split(";"):
                        ann_to_gene[a] = gname

# 3. Stream gene_data.csv.tar.gz once:
#    - get scaffold + idx for target genes across all genomes
#    - get all Bakta annotations in 46321_2#205 between trmL (idx 396) and xseA (idx 433)
#    - get DNA sequences of group_1323 and yajL from 46321_2#205 / 46321_1#243
genome_gene_pos = defaultdict(dict)
scaffold_idx = defaultdict(int)
ref_inv_genes = []
ont_1323_yajl_seqs = {}
sample_gff_files = set()

with tarfile.open(GENE_DATA_TAR, "r:gz") as tf:
    member = [m for m in tf.getmembers() if m.name.endswith("gene_data.csv")][0]
    f = tf.extractfile(member)
    reader = csv.reader(io.TextIOWrapper(f, encoding="utf-8"))
    next(reader)
    for row in reader:
        gff_file, scaffold, clust_id, ann_id, prot, dna, gn, desc = row
        if len(sample_gff_files) < 5:
            sample_gff_files.add(gff_file)
        idx = scaffold_idx[(gff_file, scaffold)]
        scaffold_idx[(gff_file, scaffold)] = idx + 1
        gname = ann_to_gene.get(ann_id)
        if gname is not None:
            genome_gene_pos[gff_file][gname] = (scaffold, idx)
            if gff_file == "46321_1#243" and gname in ("group_1323", "yajL"):
                ont_1323_yajl_seqs[gname] = (dna, gn, desc)
        if gff_file == "46321_2#205" and scaffold == "contig_1" and 394 <= idx <= 435:
            ref_inv_genes.append((idx, ann_id, gname or "", gn, len(dna), desc))

print("Sample gene_data gff_files:", list(sample_gff_files)[:5])
print("Overlap with Microreact IDs:", len(set(genome_gene_pos.keys()) & set(geno_grp.keys())))

# Map normalized IDs (strip _fa suffix)
id_map = {}
for g in geno_grp:
    cand = g[:-3] if g.endswith("_fa") else g
    if cand in genome_gene_pos:
        id_map[g] = cand
    elif g in genome_gene_pos:
        id_map[g] = g
    else:
        iso = geno_meta[g].get("Isolate", "")
        if iso in genome_gene_pos:
            id_map[g] = iso
        elif cand.replace("#", "_") in genome_gene_pos:
            id_map[g] = cand.replace("#", "_")
print("Matched Microreact -> gene_data:", len(id_map), "/", len(geno_grp))

print("\n=== BAKTA/PANAROO ANNOTATIONS ACROSS trmL..xseA IN 46321_2#205 (SR) ===")
for idx, aid, pg, gn, dlen, desc in ref_inv_genes:
    print(f"  idx={idx:<4} {dlen:>5}bp  pan={pg:<10} gn={gn:<10} {desc}")

# 4. Exact 2,462-genome counts for the 18.9 kb inversion
print("\n=== 18.9 kb INVERSION STATE ACROSS ALL 2,462 GENOMES ===")
by_grp = defaultdict(Counter)
ss_anc = []
sr_inv = []
at_states = []
for g, grp in geno_grp.items():
    gk = id_map.get(g)
    pos = genome_gene_pos.get(gk, {}) if gk else {}
    anc_votes = 0
    der_votes = 0
    # Junction 1: group_882 directly adjacent to trmL (ancestral: dist <= 6; inverted: dist >= 10 or diff contig)
    if "group_882" in pos and "trmL" in pos and pos["group_882"][0] == pos["trmL"][0]:
        if abs(pos["group_882"][1] - pos["trmL"][1]) <= 6:
            anc_votes += 1
    # Junction 2: group_882 directly near xseA (derived: dist <= 15)
    if "group_882" in pos and "xseA" in pos and pos["group_882"][0] == pos["xseA"][0]:
        if abs(pos["group_882"][1] - pos["xseA"][1]) <= 15:
            der_votes += 1
    # Relative order check when 3 genes on same contig:
    if all(x in pos for x in ("trmL", "group_855", "group_882")):
        if pos["trmL"][0] == pos["group_855"][0] == pos["group_882"][0]:
            iT, i855, i882 = pos["trmL"][1], pos["group_855"][1], pos["group_882"][1]
            if (iT < i855 < i882) or (i882 < i855 < iT):
                der_votes += 1
            elif (iT < i882 < i855) or (i855 < i882 < iT):
                anc_votes += 1
    if all(x in pos for x in ("xseA", "group_855", "group_882")):
        if pos["xseA"][0] == pos["group_855"][0] == pos["group_882"][0]:
            iX, i855, i882 = pos["xseA"][1], pos["group_855"][1], pos["group_882"][1]
            if (iX < i882 < i855) or (i855 < i882 < iX):
                der_votes += 1
            elif (iX < i855 < i882) or (i882 < i855 < iX):
                anc_votes += 1

    if anc_votes > 0 and der_votes == 0:
        state = "ancestral"
    elif der_votes > 0 and anc_votes == 0:
        state = "inverted"
    elif anc_votes > 0 and der_votes > 0:
        state = "conflict"
    else:
        state = "unresolved"
    by_grp[grp][state] += 1
    if grp == "Serosensitive" and state == "ancestral":
        ss_anc.append((g, geno_meta[g].get("Country", ""), geno_meta[g].get("Cluster", ""), geno_meta[g].get("Cohort", "")))
    if grp == "Seroresistant" and state == "inverted":
        sr_inv.append(g)
    if grp.startswith("Atypical"):
        at_states.append((grp, g, state))

for grp, cnts in sorted(by_grp.items()):
    tot = sum(cnts.values())
    res = cnts["ancestral"] + cnts["inverted"]
    pct_inv = (100.0 * cnts["inverted"] / res) if res else 0.0
    print(f"  {grp:<15} total={tot:>4}  ancestral={cnts['ancestral']:>4}  inverted={cnts['inverted']:>4} ({pct_inv:5.1f}% of {res} resolved)  unresolved={cnts['unresolved']:>3}  conflict={cnts['conflict']}")

print(f"\nAtypical breakdown: {at_states}")
print(f"SR inverted (n={len(sr_inv)}): {sr_inv}")
print(f"SS ancestral (n={len(ss_anc)}):")
for x in ss_anc:
    print(" ", x)

# Check tree positions of SS ancestral isolates
with open(TREE_FILE) as fh:
    nwk = fh.read()
tips = [t.strip("'\"") for t in re.findall(r'[(,]([^():,;]+):', nwk)]
tip_idx = {t: i for i, t in enumerate(tips)}
ss_tips = sorted((tip_idx[g], g) for g, grp in geno_grp.items() if grp == "Serosensitive" and g in tip_idx)
ss_anc_set = {x[0] for x in ss_anc}
print(f"\nSS tree span: {ss_tips[0][0]}..{ss_tips[-1][0]} (n={len(ss_tips)})")
print("SS ancestral tip indices on tree:", [(i, g) for i, g in ss_tips if g in ss_anc_set])
# Also check tree indices of Atypical
at_tips = sorted((tip_idx[g], grp, g) for g, grp in geno_grp.items() if grp.startswith("Atypical") and g in tip_idx)
print("Atypical tip indices on tree:", at_tips)

# 5. Locate group_1323 (thiF) and yajL on ONT 46321_2#205 (SR) vs 46321_1#243 (SS) vs 46321_2#81 (SS) vs 46472_2#146 (AT)
print("\n=== LOCATE group_1323 (thiF) AND yajL IN ONT GENOMES (BY EXACT/PREFIX MATCH) ===")
def rc(s):
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]

def read_fasta_main(fa):
    seqs = {}
    name = None
    buf = []
    with open(fa) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if name:
            seqs[name] = "".join(buf).upper()
    main = max(seqs, key=lambda k: len(seqs[k]))
    return main, seqs[main]

def find_kmer_pos(seq, query, k=30):
    q = query.upper()
    for qv, st in ((q, "+"), (rc(q), "-")):
        for off in range(0, min(len(qv) - k, 300), 25):
            pos = seq.find(qv[off:off+k])
            if pos != -1:
                return pos - off, st
    return None, None

def parse_gff_main(gff_path):
    feats = []
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 9 and p[2] in ("CDS", "rRNA", "tRNA"):
                ad = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
                feats.append((p[0], int(p[3]), int(p[4]), p[6], p[2], ad.get("gene", ""), ad.get("product", "")))
    mc = Counter(f[0] for f in feats).most_common(1)[0][0]
    return [f for f in feats if f[0] == mc]

for gid, grp in [("46321_2#205", "SR"), ("46321_1#243", "SS"), ("46321_2#81", "SS"), ("46472_2#146", "AT")]:
    _, seq = read_fasta_main(os.path.join(ONT_DIR, f"{gid}.fasta"))
    p1323, s1323 = find_kmer_pos(seq, ont_1323_yajl_seqs["group_1323"][0])
    pyajl, syajl = find_kmer_pos(seq, ont_1323_yajl_seqs["yajL"][0])
    print(f"\n[{grp}] {gid}: group_1323={p1323}({s1323}), yajL={pyajl}({syajl}), dist={abs(p1323-pyajl) if (p1323 and pyajl) else 'NA'} bp")
    if p1323 and pyajl:
        lo, hi = min(p1323, pyajl) - 1000, max(p1323, pyajl) + 2000
        feats = parse_gff_main(os.path.join(ONT_DIR, f"{gid}.gff"))
        sub = [f for f in feats if f[2] >= lo and f[1] <= hi]
        print(f"  {len(sub)} features between {lo} and {hi}:")
        for f in sub:
            print(f"    {f[1]:>7}-{f[2]:<7} ({f[2]-f[1]+1:>5}bp) {f[3]} {f[4]:<4} {f[5]:<12} {f[6][:60]}")
