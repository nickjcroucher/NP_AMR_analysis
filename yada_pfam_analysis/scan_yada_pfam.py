#!/usr/bin/env python3
"""
Stream Panaroo gene_data.csv.tar.gz, deduplicate all unique protein sequences,
scan with Pfam YadA HMMs (PF03895 YadA_anchor, PF05658 YadA_head, PF05662 YadA_stalk)
using hmmsearch --cut_ga, and map every hit CDS back to its genome, Panaroo cluster,
population, and serotype.
"""
import argparse
import csv
import hashlib
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

HMMSEARCH = "/Users/nc3/miniconda3/envs/comparisons/bin/hmmsearch"
HMM_DIR = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis/yada_pfam_analysis/pfam_hmms")
HMM_ANCHOR = HMM_DIR / "PF03895.hmm"
HMM_HEAD_STALK = HMM_DIR / "yada_head_stalk.hmm"
PANAROO_DIR = Path("/Users/nc3/Documents/NP_colonisation/genomes/panaroo")
WORK_DIR = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis")
WS = Path("/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis")


def norm_id(s: str) -> str:
    return re.sub(r"(_fa|\.fa|\.gff)$", "", s.strip())


def seq_hash(seq: str) -> bytes:
    return hashlib.blake2b(seq.encode("ascii", errors="ignore"), digest_size=8).digest()


def extract_unique_proteins(tar_path: Path, faa_path: Path):
    t0 = time.time()
    seen = set()
    total_rows = 0
    unique_rows = 0
    genomes = set()

    proc = subprocess.Popen(
        ["tar", "-xOzf", str(tar_path), "gene_data.csv"],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
        encoding="utf-8",
        errors="replace",
        bufsize=1 << 20,
    )
    assert proc.stdout is not None
    header = proc.stdout.readline()  # skip header

    with faa_path.open("w", encoding="ascii", errors="ignore", buffering=1 << 20) as out:
        for line in proc.stdout:
            parts = line.split(",", 6)
            if len(parts) < 6:
                continue
            total_rows += 1
            genomes.add(parts[0])
            prot = parts[4].strip().rstrip("*")
            if len(prot) < 15:
                continue
            h = seq_hash(prot)
            if h not in seen:
                seen.add(h)
                unique_rows += 1
                out.write(f">{h.hex()}\n{prot}\n")
    proc.wait()
    print(
        f"[Pass 1] {tar_path.name}: {total_rows:,} CDS rows across {len(genomes):,} genomes -> "
        f"{unique_rows:,} unique proteins ({time.time() - t0:.1f}s)",
        flush=True,
    )
    return total_rows, len(genomes), unique_rows


def parse_domtbl(domtbl_path: Path, hits: dict):
    with domtbl_path.open("r", encoding="utf-8") as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            cols = line.split()
            h_hex = cols[0]
            q_name = cols[3]
            dom_score = float(cols[13])
            ali_from = int(cols[17])
            ali_to = int(cols[18])
            hits[h_hex][q_name].append((dom_score, ali_from, ali_to))


def run_hmmsearch(faa_path: Path, domtbl_path: Path, cpus: int):
    t0 = time.time()
    anc_tbl = domtbl_path.with_suffix(".anchor.domtblout")
    hs_tbl = domtbl_path.with_suffix(".headstalk.domtblout")

    # PF03895 YadA_anchor with --nobias --cut_ga (prevents coiled-coil stalk bias from masking true beta-barrel anchors)
    subprocess.run(
        [
            HMMSEARCH, "--nobias", "--cut_ga", "--cpu", str(cpus), "--noali",
            "--domtblout", str(anc_tbl), str(HMM_ANCHOR), str(faa_path),
        ],
        stdout=subprocess.DEVNULL,
        check=True,
    )
    # PF05658 YadA_head + PF05662 YadA_stalk with default bias filter + --cut_ga
    subprocess.run(
        [
            HMMSEARCH, "--cut_ga", "--cpu", str(cpus), "--noali",
            "--domtblout", str(hs_tbl), str(HMM_HEAD_STALK), str(faa_path),
        ],
        stdout=subprocess.DEVNULL,
        check=True,
    )

    hits = defaultdict(lambda: defaultdict(list))
    parse_domtbl(anc_tbl, hits)
    parse_domtbl(hs_tbl, hits)
    print(
        f"[Pass 2] hmmsearch finished ({time.time() - t0:.1f}s): "
        f"{len(hits):,} unique proteins hit >=1 YadA Pfam domain",
        flush=True,
    )
    dom_counts = Counter()
    for h_hex, dmap in hits.items():
        for dn in dmap:
            dom_counts[dn] += 1
    print(f"         Unique proteins per domain: {dict(dom_counts)}", flush=True)
    return hits


def load_panaroo_cluster_map(gpa_path: Path):
    """Map (norm_genome_id, annotation_id) -> (panaroo_gene, non_unique_name, panaroo_annotation)."""
    t0 = time.time()
    annot_to_cluster = {}
    with gpa_path.open("r", encoding="utf-8", errors="replace", newline="") as f:
        r = csv.reader(f)
        header = next(r)
        isos = [norm_id(x) for x in header[3:]]
        for row in r:
            g, nu, an = row[0], row[1], row[2]
            info = (g, nu, an)
            for i, cell in enumerate(row[3:]):
                if not cell:
                    continue
                gid = isos[i]
                if ";" in cell:
                    for aid in cell.split(";"):
                        aid = aid.strip()
                        if aid:
                            annot_to_cluster[(gid, aid)] = info
                else:
                    annot_to_cluster[(gid, cell.strip())] = info
    print(
        f"[Panaroo map] Loaded {len(annot_to_cluster):,} (genome, annotation_id) mappings from {gpa_path.name} ({time.time() - t0:.1f}s)",
        flush=True,
    )
    return annot_to_cluster


def map_hits_back(tar_path: Path, hits: dict, annot_to_cluster: dict, out_tsv: Path):
    t0 = time.time()
    hit_bytes = {bytes.fromhex(h): h for h in hits}
    n_cds_hits = 0

    proc = subprocess.Popen(
        ["tar", "-xOzf", str(tar_path), "gene_data.csv"],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
        encoding="utf-8",
        errors="replace",
        bufsize=1 << 20,
    )
    assert proc.stdout is not None
    _ = proc.stdout.readline()

    with out_tsv.open("w", encoding="utf-8", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow([
            "genome_id", "scaffold_name", "clustering_id", "annotation_id", "prot_len",
            "has_anchor", "n_anchor", "anchor_score",
            "has_head", "n_head", "head_score",
            "has_stalk", "n_stalk", "stalk_score",
            "panaroo_gene", "panaroo_annot", "gff_gene_name", "gff_description", "seq_hash"
        ])
        for line in proc.stdout:
            parts = line.split(",", 6)
            if len(parts) < 6:
                continue
            prot = parts[4].strip().rstrip("*")
            if len(prot) < 15:
                continue
            h = seq_hash(prot)
            h_hex = hit_bytes.get(h)
            if h_hex is None:
                continue
            n_cds_hits += 1
            gid = norm_id(parts[0])
            scaf = parts[1]
            cid = parts[2]
            aid = parts[3]
            rest = parts[6].rstrip("\r\n")
            # parse gene_name,description using csv.reader on single line
            try:
                gn, desc = next(csv.reader([rest]))
            except Exception:
                gn, desc = "", rest
            dmap = hits[h_hex]
            anc = dmap.get("YadA_anchor", [])
            hd = dmap.get("YadA_head", [])
            stk = dmap.get("YadA_stalk", [])
            p_info = annot_to_cluster.get((gid, aid)) or annot_to_cluster.get((gid, cid)) or ("UNMAPPED", "", "")
            w.writerow([
                gid, scaf, cid, aid, len(prot),
                int(bool(anc)), len(anc), f"{max((x[0] for x in anc), default=0):.1f}",
                int(bool(hd)), len(hd), f"{max((x[0] for x in hd), default=0):.1f}",
                int(bool(stk)), len(stk), f"{max((x[0] for x in stk), default=0):.1f}",
                p_info[0], p_info[2], gn, desc, h_hex
            ])
    proc.wait()
    print(
        f"[Pass 3] Wrote {n_cds_hits:,} hit CDS rows to {out_tsv.name} ({time.time() - t0:.1f}s)",
        flush=True,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", choices=["hflu", "mcat"], required=True)
    ap.add_argument("--cpus", type=int, default=6)
    args = ap.parse_args()

    out_dir = WORK_DIR / "yada_pfam_analysis/hmmsearch_out"
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.species == "hflu":
        tar_path = PANAROO_DIR / "Hflu_gene_data.csv.tar.gz"
        gpa_path = WORK_DIR / "scoary_analysis/inputs/Hflu_gene_presence_absence.csv"
    else:
        tar_path = PANAROO_DIR / "Mcat_gene_data.csv.tar.gz"
        gpa_path = WORK_DIR / "scoary_analysis/inputs/Mcat_gene_presence_absence.csv"

    faa_path = out_dir / f"{args.species}_unique_prots.faa"
    domtbl_path = out_dir / f"{args.species}_yada.domtblout"
    out_tsv = out_dir / f"{args.species}_yada_pfam_hits.tsv"

    extract_unique_proteins(tar_path, faa_path)
    hits = run_hmmsearch(faa_path, domtbl_path, args.cpus)
    # Remove large temporary unique protein FASTA after hmmsearch
    faa_path.unlink(missing_ok=True)
    annot_to_cluster = load_panaroo_cluster_map(gpa_path)
    map_hits_back(tar_path, hits, annot_to_cluster, out_tsv)


if __name__ == "__main__":
    main()
