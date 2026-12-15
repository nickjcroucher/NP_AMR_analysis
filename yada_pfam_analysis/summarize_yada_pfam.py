#!/usr/bin/env python3
"""
Summarise Pfam YadA HMM scan results (PF03895 YadA_anchor, PF05658 YadA_head, PF05662 YadA_stalk)
across H. influenzae (n=4,219) and M. catarrhalis (n=2,462), and compare directly against
the previous annotation-based Panaroo survey.
"""
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path

WS = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis")
WORK_DIR = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis")
OUT_DIR = WORK_DIR / "yada_pfam_analysis/hmmsearch_out"

# Previous annotation-based regex (for direct comparison)
OLD_TAA_RE = re.compile(
    r"(yada|trimeric autotransporter|hep/hag|hep_hag|\bhag\b|ubiquitous surface protein|\buspa1\b|\buspa2\w*|\bnhha\b|\bhia\b|\bhsf\b|coiled-coil adhesin)",
    re.IGNORECASE,
)


def old_is_taa(gene, nonuniq, annot):
    if "universal stress protein" in annot.lower():
        return False
    return bool(OLD_TAA_RE.search(f"{gene} | {nonuniq} | {annot}"))


def norm_id(s: str) -> str:
    return re.sub(r"(_fa|\.fa|\.gff)$", "", s.strip())


def load_hflu_meta():
    in_s = {norm_id(l) for l in (WS / "microreact_analysis/Hflu_ingroup.txt").read_text().splitlines() if l.strip()}
    o1_s = {norm_id(l) for l in (WS / "microreact_analysis/Hflu_outgroup_1.txt").read_text().splitlines() if l.strip()}
    o2_s = {norm_id(l) for l in (WS / "microreact_analysis/Hflu_outgroup_2.txt").read_text().splitlines() if l.strip()}
    pop, sero = {}, {}
    with (WS / "microreact_analysis/Hflu_microreact.csv").open() as f:
        for r in csv.DictReader(f):
            cid = norm_id(r["id"])
            pop[cid] = "Ingroup" if cid in in_s else ("Outgroup_1" if cid in o1_s else "Outgroup_2")
            s = (r.get("serotype", "") or "").strip()
            sero[cid] = s if s and s.lower() not in ("na", "none", "nt", "unencapsulated") else "NTHi"
    return pop, sero


def load_mcat_meta():
    pop = {}
    with (WS / "microreact_analysis/Mcat_microreact.csv").open() as f:
        for r in csv.DictReader(f):
            cid = norm_id(r["id"])
            c = r["Classification"].strip()
            pop[cid] = "Outgroup" if c.startswith("Atypical") else c
    return pop, None


def load_old_taa_clusters(gpa_path: Path):
    old_clusters = {}
    all_genomes = []
    with gpa_path.open("r", encoding="utf-8", errors="replace", newline="") as f:
        r = csv.reader(f)
        header = next(r)
        all_genomes = [norm_id(x) for x in header[3:]]
        for row in r:
            g, nu, an = row[0], row[1], row[2]
            if old_is_taa(g, nu, an):
                cnt = sum(1 for v in row[3:] if v.strip())
                old_clusters[g] = (an, cnt)
    return old_clusters, all_genomes


def stats_str(vals):
    s = sorted(vals)
    n = len(s)
    med = s[n // 2]
    q1 = s[n // 4]
    q3 = s[3 * n // 4]
    mean = sum(s) / n
    z = sum(1 for x in s if x == 0)
    return f"med={med} (IQR {q1}-{q3}, mean={mean:.2f}, range {s[0]}-{s[-1]}, 0={z} [{100*z/n:.1f}%])"


def analyze_species(sp_label, sp_key, gpa_path, pop_map, pop_order, sero_map=None):
    hits_path = OUT_DIR / f"{sp_key}_yada_pfam_hits.tsv"
    old_clusters, all_genomes = load_old_taa_clusters(gpa_path)
    pop_genomes = {p: [g for g in all_genomes if pop_map.get(g) == p] for p in pop_order}

    # Per-genome counts
    anc_cds = Counter()        # CDSs with PF03895 YadA_anchor
    any_cds = Counter()        # CDSs with any of PF03895/PF05658/PF05662
    intact_cds = Counter()     # CDSs with Anchor AND (Head or Stalk)
    anc_only_cds = Counter()   # CDSs with Anchor only
    no_anc_cds = Counter()     # CDSs with Head/Stalk only (no Anchor)
    anc_domains = Counter()    # Total PF03895 domain hits per genome

    # Architecture stats
    arch_counts = Counter()
    arch_lens = defaultdict(list)

    # Cluster-level stats
    cl_genomes_any = defaultdict(set)
    cl_genomes_anc = defaultdict(set)
    cl_cds_cnt = Counter()
    cl_anc_cnt = Counter()
    cl_stk_cnt = Counter()
    cl_hd_cnt = Counter()
    cl_lens = defaultdict(list)
    cl_annot = {}
    cl_gff_desc = defaultdict(Counter)

    total_hits = 0
    unmapped_hits = 0
    unmapped_anc = 0

    with hits_path.open("r", encoding="utf-8", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            total_hits += 1
            gid = row["genome_id"]
            plen = int(row["prot_len"])
            ha = int(row["has_anchor"])
            na = int(row["n_anchor"])
            hh = int(row["has_head"])
            hs = int(row["has_stalk"])
            pg = row["panaroo_gene"]
            pa = row["panaroo_annot"]
            gd = row["gff_description"]

            any_cds[gid] += 1
            if ha:
                anc_cds[gid] += 1
                anc_domains[gid] += na
                if hh or hs:
                    intact_cds[gid] += 1
                else:
                    anc_only_cds[gid] += 1
            else:
                no_anc_cds[gid] += 1

            arch = "+".join(
                name for flag, name in [(ha, "Anchor"), (hs, "Stalk"), (hh, "Head")] if flag
            )
            arch_counts[arch] += 1
            arch_lens[arch].append(plen)

            if pg == "UNMAPPED":
                unmapped_hits += 1
                if ha:
                    unmapped_anc += 1

            cl_genomes_any[pg].add(gid)
            if ha:
                cl_genomes_anc[pg].add(gid)
            cl_cds_cnt[pg] += 1
            cl_anc_cnt[pg] += ha
            cl_stk_cnt[pg] += hs
            cl_hd_cnt[pg] += hh
            cl_lens[pg].append(plen)
            if pg not in cl_annot and pa:
                cl_annot[pg] = pa
            if gd:
                cl_gff_desc[pg][gd] += 1

    print("=" * 115)
    print(f"{sp_label} (n={len(all_genomes):,} genomes) | Total Pfam-positive CDSs: {total_hits:,} (UNMAPPED={unmapped_hits:,}, w/ Anchor={unmapped_anc:,})")
    print("=" * 115)

    print("\n1) DOMAIN ARCHITECTURE ACROSS ALL PFAM-POSITIVE CDSs:")
    for arch, cnt in arch_counts.most_common():
        ls = sorted(arch_lens[arch])
        print(f"   {arch:<22s}: {cnt:6,d} CDSs ({100*cnt/total_hits:5.1f}%) | median len={ls[len(ls)//2]:4d} aa (IQR {ls[len(ls)//4]}-{ls[3*len(ls)//4]})")

    print("\n2) PER-GENOME BURDEN BY POPULATION:")
    for metric_name, counter in [
        ("PF03895 YadA_anchor CDSs", anc_cds),
        ("Intact (Anchor + Head/Stalk)", intact_cds),
        ("Anchor-only CDSs", anc_only_cds),
        ("Head/Stalk-only (no Anchor)", no_anc_cds),
        ("Any YadA Pfam CDSs", any_cds),
    ]:
        print(f"   [{metric_name}]")
        for p in pop_order:
            vals = [counter[g] for g in pop_genomes[p]]
            print(f"     {p:<14s} (n={len(vals):4d}): {stats_str(vals)}")

    # Compare Panaroo clusters: Pfam-positive vs old regex
    pfam_clusters_any = {g for g in cl_genomes_any if g != "UNMAPPED"}
    pfam_clusters_anc = {g for g in cl_genomes_anc if g != "UNMAPPED"}
    old_set = set(old_clusters.keys())

    novel_any = pfam_clusters_any - old_set
    novel_anc = pfam_clusters_anc - old_set
    old_no_pfam = old_set - pfam_clusters_any
    old_no_anc = old_set - pfam_clusters_anc

    print(f"\n3) PANAROO CLUSTER COMPARISON (PFAM vs ANNOTATION REGEX):")
    print(f"   Pfam-positive clusters (any YadA domain) : {len(pfam_clusters_any)} (of which {len(pfam_clusters_anc)} carry PF03895 YadA_anchor)")
    print(f"   Previous annotation-regex clusters       : {len(old_set)}")
    print(f"   Overlap (in both)                        : {len(pfam_clusters_any & old_set)} (Anchor overlap: {len(pfam_clusters_anc & old_set)})")
    print(f"   NOVEL (Pfam+, missed by annotation regex): {len(novel_any)} (of which {len(novel_anc)} have PF03895 YadA_anchor)")
    print(f"   Annotation-regex+ but NO YadA Pfam hit   : {len(old_no_pfam)} (no Anchor: {len(old_no_anc)})")

    print("\n4) TOP PANAROO CLUSTERS WITH PFAM YADA DOMAINS (sorted by genomes w/ any Pfam hit; * = NOVEL vs old regex):")
    pop_hdr = " | ".join(f"{p[:6]:>12s}" for p in pop_order)
    print(f"   {'Cluster':<22s} | {'N_any':>5s} | {'N_anc':>5s} | {pop_hdr} | {'Anc%':>4s} {'Stk%':>4s} {'Hd%':>4s} | {'MedAA':>5s} | Annotation")
    print("   " + "-" * 135)
    sorted_cl = sorted(cl_genomes_any.keys(), key=lambda x: (len(cl_genomes_anc[x]), len(cl_genomes_any[x])), reverse=True)
    for pg in sorted_cl:
        n_any = len(cl_genomes_any[pg])
        n_anc = len(cl_genomes_anc[pg])
        if n_any < 5 and pg != "UNMAPPED":
            # still show if present in >=2 Outgroup_2 or Outgroup
            og_p = pop_order[-1]
            og_cnt = sum(1 for g in pop_genomes[og_p] if g in cl_genomes_any[pg])
            if og_cnt < 2:
                continue
        flag = "*" if (pg != "UNMAPPED" and pg not in old_set) else " "
        pop_cells = []
        for p in pop_order:
            glist = pop_genomes[p]
            # Show anchor count (or any if no anchor in cluster)
            c_anc = sum(1 for g in glist if g in cl_genomes_anc[pg])
            c_any = sum(1 for g in glist if g in cl_genomes_any[pg])
            c_use = c_anc if n_anc > 0 else c_any
            pop_cells.append(f"{c_use:4d}({100*c_use/len(glist):5.1f}%)")
        n_cds = cl_cds_cnt[pg]
        ls = sorted(cl_lens[pg])
        ann = cl_annot.get(pg) or (cl_gff_desc[pg].most_common(1)[0][0] if cl_gff_desc[pg] else "")
        print(
            f"  {flag}{pg:<22s} | {n_any:5d} | {n_anc:5d} | {' | '.join(pop_cells)} | "
            f"{100*cl_anc_cnt[pg]/n_cds:4.0f} {100*cl_stk_cnt[pg]/n_cds:4.0f} {100*cl_hd_cnt[pg]/n_cds:4.0f} | "
            f"{ls[len(ls)//2]:5d} | {ann[:50]}"
        )

    if old_no_pfam:
        print("\n5) PREVIOUS ANNOTATION-REGEX CLUSTERS WITH ZERO PFAM YADA HITS:")
        for pg in sorted(old_no_pfam, key=lambda x: old_clusters[x][1], reverse=True):
            an, cnt = old_clusters[pg]
            print(f"   {pg:<22s} (n={cnt:4d} genomes in Panaroo) | {an[:75]}")

    if novel_any:
        print("\n6) ALL NOVEL PFAM-POSITIVE CLUSTERS MISSED BY ANNOTATION REGEX (sorted by genome count):")
        for pg in sorted(novel_any, key=lambda x: len(cl_genomes_any[x]), reverse=True)[:30]:
            n_any = len(cl_genomes_any[pg])
            n_anc = len(cl_genomes_anc[pg])
            ls = sorted(cl_lens[pg])
            ann = cl_annot.get(pg) or (cl_gff_desc[pg].most_common(1)[0][0] if cl_gff_desc[pg] else "")
            p_str = ", ".join(
                f"{p}={sum(1 for g in pop_genomes[p] if g in cl_genomes_any[pg])}"
                for p in pop_order
            )
            print(f"   {pg:<22s} | any={n_any:4d}, anc={n_anc:4d} | med={ls[len(ls)//2]:4d}aa | {p_str} | {ann[:55]}")

    if sero_map is not None:
        print("\n7) HFLU SEROTYPE BREAKDOWN OF PF03895-POSITIVE GENOMES (top anchor clusters):")
        for pg in sorted_cl[:15]:
            if pg == "UNMAPPED" or len(cl_genomes_anc[pg]) < 15:
                continue
            by_s = Counter(sero_map.get(g, "?") for g in cl_genomes_anc[pg])
            print(f"   {pg:<20s} (n_anc={len(cl_genomes_anc[pg]):4d}): {dict(by_s.most_common(6))}")

    if sp_key == "mcat":
        print("\n7) MCAT PF03895-ANCHOR CO-OCCURRENCE CHECK:")
        for p in pop_order:
            glist = pop_genomes[p]
            combos = Counter()
            for g in glist:
                present = tuple(sorted(pg for pg in pfam_clusters_anc if g in cl_genomes_anc[pg]))
                combos[present] += 1
            print(f"   Top anchor-cluster combinations in {p} (n={len(glist)}):")
            for combo, c in combos.most_common(8):
                print(f"     {c:4d} ({100*c/len(glist):5.1f}%): {', '.join(combo) if combo else '(none)'}")


def main():
    hflu_pop, hflu_sero = load_hflu_meta()
    analyze_species(
        "Haemophilus influenzae",
        "hflu",
        WORK_DIR / "scoary_analysis/inputs/Hflu_gene_presence_absence.csv",
        hflu_pop,
        ["Ingroup", "Outgroup_1", "Outgroup_2"],
        sero_map=hflu_sero,
    )
    mcat_pop, _ = load_mcat_meta()
    analyze_species(
        "Moraxella catarrhalis",
        "mcat",
        WORK_DIR / "scoary_analysis/inputs/Mcat_gene_presence_absence.csv",
        mcat_pop,
        ["Seroresistant", "Serosensitive", "Outgroup"],
    )


if __name__ == "__main__":
    main()
