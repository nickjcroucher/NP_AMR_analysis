#!/usr/bin/env python3
"""
Summarise which of Nick's yadA / trimeric autotransporter gene names and clusters the unitigs map to.

Inputs
  --map    output of map_unitigs_to_yada.py  (needs columns: unitig_id (or the first column), yada_gene)
  --names  Nick's Hflu_Mcat_yada_pfam_dna_nr_map.tsv (needs: rep_id, assigned_names, clusters)
  --out    output prefix

Outputs
  <out>_per_name.tsv     one row per assigned gene name + cluster: how many UNIQUE unitigs hit it
  <out>_per_unitig.tsv   one row per unitig: how many genes / names / clusters it maps to
A unitig is counted once per name (or cluster), however many representative sequences of that name it hits.
"""
import argparse
import csv
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--map", required=True)
    ap.add_argument("--names", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--id-col", default=None, help="unitig ID column in --map (default: unitig_id, else first column)")
    a = ap.parse_args()

    names = {}
    with open(a.names) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            names[r["rep_id"]] = (r.get("assigned_names") or "NA", r.get("clusters") or "NA")
    print(f"Read {len(names)} representative genes from {a.names}")

    per_unitig = defaultdict(lambda: {"genes": set(), "names": set(), "clusters": set()})
    unknown = set()
    all_ids = []
    with open(a.map) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        idc = a.id_col or ("unitig_id" if "unitig_id" in rd.fieldnames else rd.fieldnames[0])
        for r in rd:
            uid = r[idc]
            if uid not in per_unitig:
                all_ids.append(uid)
            d = per_unitig[uid]
            g = r["yada_gene"]
            if g == "NA":
                continue
            d["genes"].add(g)
            if g in names:
                d["names"].add(names[g][0])
                d["clusters"].add(names[g][1])
            else:
                unknown.add(g)

    mapped = [u for u in all_ids if per_unitig[u]["genes"]]
    print(f"{len(mapped)} of {len(all_ids)} unitigs map to at least one gene")
    if unknown:
        print(f"WARNING: {len(unknown)} hit genes are not in the names file (e.g. {sorted(unknown)[:3]})")

    by_name = defaultdict(set)
    for u in mapped:
        d = per_unitig[u]
        for g in d["genes"]:
            if g in names:
                by_name[names[g]].add(u)

    with open(a.out + "_per_name.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["assigned_name", "cluster", "n_unique_unitigs"])
        for (nm, cl), us in sorted(by_name.items(), key=lambda kv: -len(kv[1])):
            w.writerow([nm, cl, len(us)])

    with open(a.out + "_per_unitig.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["unitig_id", "n_genes", "n_names", "names", "n_clusters", "clusters"])
        for u in all_ids:
            d = per_unitig[u]
            w.writerow([u, len(d["genes"]), len(d["names"]), ";".join(sorted(d["names"])) or "NA",
                        len(d["clusters"]), ";".join(sorted(d["clusters"])) or "NA"])

    print("\nTop gene names / clusters by number of unique unitigs:")
    for (nm, cl), us in sorted(by_name.items(), key=lambda kv: -len(kv[1]))[:20]:
        print(f"  {len(us):4d}  {nm}  ({cl})")
    one = sum(1 for u in mapped if len(per_unitig[u]["names"]) == 1)
    print(f"\nUnitigs that map to exactly one gene name: {one} of {len(mapped)}")
    print(f"Wrote {a.out}_per_name.tsv and {a.out}_per_unitig.tsv")


if __name__ == "__main__":
    main()
