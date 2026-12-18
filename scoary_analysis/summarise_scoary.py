#!/usr/bin/env python3
"""
Summarise Scoary results across all 3 H. influenzae and 3 M. catarrhalis populations.
Writes a consolidated strong-association TSV to scoary_analysis/scoary_strong_associations_summary.tsv
and prints rich diagnostic tables to stdout.
"""
import csv
import math
from pathlib import Path

ws = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis")
scoary_dir = ws / "scoary_analysis"

runs = [
    ("H. influenzae", "Hflu_ingroup",           scoary_dir / "Hflu/Hflu_ingroup.results.csv",           3962, 257),
    ("H. influenzae", "Hflu_outgroup_1",        scoary_dir / "Hflu/Hflu_outgroup_1.results.csv",        253,  3966),
    ("H. influenzae", "Hflu_outgroup_2",        scoary_dir / "Hflu/Hflu_outgroup_2.results.csv",        4,    4215),
    ("H. influenzae", "Hflu_DivI_encapsulated", scoary_dir / "Hflu/Hflu_DivI_encapsulated.results.csv", 228,  3734),
    ("M. catarrhalis","Mcat_seroresistant",     scoary_dir / "Mcat/Mcat_seroresistant.results.csv",     2091, 371),
    ("M. catarrhalis","Mcat_serosensitive",     scoary_dir / "Mcat/Mcat_serosensitive.results.csv",     361,  2101),
    ("M. catarrhalis","Mcat_outgroup",          scoary_dir / "Mcat/Mcat_outgroup.results.csv",          10,   2452),
]

def to_float(x):
    if x in ("", "NA", "nan", "None"):
        return float("nan")
    if x == "inf":
        return float("inf")
    return float(x)

summary_rows = []

for sp, trait, path, n_pos, n_neg in runs:
    with path.open("r", encoding="utf-8", errors="replace", newline="") as f:
        rows = list(csv.DictReader(f))

    parsed = []
    for r in rows:
        pos_pres = int(r["Number_pos_present_in"])
        neg_pres = int(r["Number_neg_present_in"])
        pos_abs  = int(r["Number_pos_not_present_in"])
        neg_abs  = int(r["Number_neg_not_present_in"])
        sens = to_float(r["Sensitivity"])
        spec = to_float(r["Specificity"])
        odds = to_float(r["Odds_ratio"])
        naive_p = to_float(r["Naive_p"])
        bonf_p  = to_float(r["Bonferroni_p"])
        bh_p    = to_float(r["Benjamini_H_p"])
        pct_pos = 100.0 * pos_pres / n_pos
        pct_neg = 100.0 * neg_pres / n_neg
        diff    = pct_pos - pct_neg
        direction = "Enriched" if diff > 0 else "Depleted"
        parsed.append({
            "Species": sp,
            "Population": trait,
            "Gene": r["Gene"],
            "Non_unique_name": r["Non-unique Gene name"],
            "Annotation": r["Annotation"],
            "Direction": direction,
            "Pos_present": pos_pres,
            "Pos_total": n_pos,
            "Neg_present": neg_pres,
            "Neg_total": n_neg,
            "Pct_in_pop": pct_pos,
            "Pct_outside": pct_neg,
            "Pct_diff": diff,
            "Sensitivity": sens,
            "Specificity": spec,
            "Odds_ratio": odds,
            "Naive_p": naive_p,
            "Bonferroni_p": bonf_p,
            "Benjamini_H_p": bh_p,
        })

    n_bh = len(parsed)
    n_bonf = sum(1 for x in parsed if x["Bonferroni_p"] <= 0.05)
    enr = [x for x in parsed if x["Direction"] == "Enriched"]
    dep = [x for x in parsed if x["Direction"] == "Depleted"]
    # High-separation markers: |Pct_in_pop - Pct_outside| >= 70% (diagnostic!) and >= 50%
    enr_80 = [x for x in enr if x["Pct_in_pop"] >= 80 and x["Pct_outside"] <= 20 and x["Bonferroni_p"] <= 0.05]
    dep_80 = [x for x in dep if x["Pct_in_pop"] <= 20 and x["Pct_outside"] >= 80 and x["Bonferroni_p"] <= 0.05]
    enr_50 = [x for x in enr if x["Pct_diff"] >= 50 and x["Bonferroni_p"] <= 0.05]
    dep_50 = [x for x in dep if x["Pct_diff"] <= -50 and x["Bonferroni_p"] <= 0.05]

    print(f"\n{'='*90}")
    print(f"{sp} | {trait} (n={n_pos} vs {n_neg})")
    print(f"  BH<=0.05: {n_bh} (Enriched={len(enr)}, Depleted={len(dep)}) | Bonferroni<=0.05: {n_bonf}")
    print(f"  Strongly enriched (Bonf<=0.05, >=80% in & <=20% out): {len(enr_80)} | (delta >= +50%): {len(enr_50)}")
    print(f"  Strongly depleted (Bonf<=0.05, <=20% in & >=80% out): {len(dep_80)} | (delta <= -50%): {len(dep_50)}")

    # Sort enriched by (Bonferroni_p, -abs(Pct_diff)) -> actually by (-Pct_diff, Naive_p) for clarity of top markers, and also by Naive_p!
    enr_sorted = sorted(enr, key=lambda x: (x["Naive_p"], -x["Pct_diff"]))
    dep_sorted = sorted(dep, key=lambda x: (x["Naive_p"], x["Pct_diff"]))

    print("\n  Top 15 ENRICHED genes (ranked by Fisher p, then prevalence difference):")
    for x in enr_sorted[:15]:
        print(f"    {x['Gene']:<22s} | {x['Pos_present']:4d}/{n_pos:<4d} ({x['Pct_in_pop']:5.1f}%) vs {x['Neg_present']:4d}/{n_neg:<4d} ({x['Pct_outside']:5.1f}%) | OR={x['Odds_ratio']:>8.1f} | BH={x['Benjamini_H_p']:.2e} | {x['Annotation'][:55]}")

    enr_named = [x for x in enr_sorted if x["Bonferroni_p"] <= 0.05 and x["Pct_diff"] >= 50 and "hypothetical protein" not in x["Annotation"].lower() and x["Annotation"].strip() != ""]
    print(f"\n  Top 15 ANNOTATED ENRICHED genes (Bonf<=0.05, delta>=+50%, total={len(enr_named)}):")
    for x in enr_named[:15]:
        print(f"    {x['Gene']:<22s} | {x['Pos_present']:4d}/{n_pos:<4d} ({x['Pct_in_pop']:5.1f}%) vs {x['Neg_present']:4d}/{n_neg:<4d} ({x['Pct_outside']:5.1f}%) | OR={x['Odds_ratio']:>8.1f} | BH={x['Benjamini_H_p']:.2e} | {x['Annotation'][:55]}")

    print("\n  Top 10 DEPLETED genes (ranked by Fisher p):")
    for x in dep_sorted[:10]:
        print(f"    {x['Gene']:<22s} | {x['Pos_present']:4d}/{n_pos:<4d} ({x['Pct_in_pop']:5.1f}%) vs {x['Neg_present']:4d}/{n_neg:<4d} ({x['Pct_outside']:5.1f}%) | OR={x['Odds_ratio']:>8.4f} | BH={x['Benjamini_H_p']:.2e} | {x['Annotation'][:55]}")

    dep_named = [x for x in dep_sorted if x["Bonferroni_p"] <= 0.05 and x["Pct_diff"] <= -50 and "hypothetical protein" not in x["Annotation"].lower() and x["Annotation"].strip() != ""]
    print(f"\n  Top 10 ANNOTATED DEPLETED genes (Bonf<=0.05, delta<=-50%, total={len(dep_named)}):")
    for x in dep_named[:10]:
        print(f"    {x['Gene']:<22s} | {x['Pos_present']:4d}/{n_pos:<4d} ({x['Pct_in_pop']:5.1f}%) vs {x['Neg_present']:4d}/{n_neg:<4d} ({x['Pct_outside']:5.1f}%) | OR={x['Odds_ratio']:>8.4f} | BH={x['Benjamini_H_p']:.2e} | {x['Annotation'][:55]}")

    # Collect strong associations (Bonferroni <= 0.05 and |delta| >= 50%) into summary TSV
    for x in sorted(parsed, key=lambda z: (z["Naive_p"], -abs(z["Pct_diff"]))):
        if x["Bonferroni_p"] <= 0.05 and abs(x["Pct_diff"]) >= 50.0:
            summary_rows.append(x)

out_tsv = scoary_dir / "scoary_strong_associations_summary.tsv"
cols = [
    "Species", "Population", "Direction", "Gene", "Non_unique_name", "Annotation",
    "Pos_present", "Pos_total", "Pct_in_pop", "Neg_present", "Neg_total", "Pct_outside",
    "Pct_diff", "Sensitivity", "Specificity", "Odds_ratio", "Naive_p", "Bonferroni_p", "Benjamini_H_p"
]
with out_tsv.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for r in summary_rows:
        row_out = dict(r)
        for k in ("Pct_in_pop", "Pct_outside", "Pct_diff", "Sensitivity", "Specificity"):
            row_out[k] = f"{r[k]:.2f}"
        row_out["Odds_ratio"] = "inf" if math.isinf(r["Odds_ratio"]) else f"{r['Odds_ratio']:.4g}"
        for k in ("Naive_p", "Bonferroni_p", "Benjamini_H_p"):
            row_out[k] = f"{r[k]:.3e}"
        w.writerow(row_out)

print(f"\nWrote consolidated strong associations ({len(summary_rows)} rows, Bonferroni<=0.05 & |delta|>=50%) to {out_tsv}")
