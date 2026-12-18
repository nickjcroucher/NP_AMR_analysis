#!/usr/bin/env python3
"""Extract strand-oriented upstream (promoter) sequences for a Panaroo gene cluster."""

import argparse
import csv
import gzip
import io
import os
import sys
import tarfile

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def open_text_stream(path, expected_suffix=".csv"):
    if path.endswith((".tar.gz", ".tgz")):
        tar = tarfile.open(path, mode="r:gz")
        members = [m for m in tar.getmembers() if m.isfile() and m.name.endswith(expected_suffix)]
        if len(members) != 1:
            tar.close()
            raise ValueError(f"Expected 1 '{expected_suffix}' file in {path}, found {len(members)}")
        return io.TextIOWrapper(tar.extractfile(members[0]), encoding="utf-8", newline=""), tar
    if path.endswith(".gz"):
        return gzip.open(path, mode="rt", encoding="utf-8", newline=""), None
    return open(path, mode="r", encoding="utf-8", newline=""), None


def read_panaroo_gene_pairs(presence_path, gene_name, header_path=None):
    header = None
    if header_path:
        fh, tar = open_text_stream(header_path)
        try:
            header = next(csv.reader(fh))
        finally:
            fh.close()
            if tar:
                tar.close()

    pairs = []
    fh, tar = open_text_stream(presence_path)
    try:
        rdr = csv.reader(fh)
        first = next(rdr)
        if header is None:
            header = first
        elif first[0].strip().lower() != "gene":
            rdr = [first] + list(rdr)
        genomes = [g.strip() for g in header[3:]]
        for row in rdr:
            if row and row[0].strip() == gene_name:
                for gid, cell in zip(genomes, row[3:]):
                    for ann in cell.split(";"):
                        ann = ann.strip()
                        if ann:
                            pairs.append((gid, ann))
    finally:
        fh.close()
        if tar:
            tar.close()
    return pairs


def find_file(directory, genome_id, exts):
    for stem in (genome_id, f"{genome_id}_fa"):
        for ext in exts:
            cand = os.path.join(directory, stem + ext)
            if os.path.isfile(cand):
                return cand
    return None


def parse_fasta_dict(fh):
    seqs, hdr, buf = {}, None, []
    for line in fh:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if hdr is not None:
                seqs[hdr] = "".join(buf)
            hdr = line[1:].split()[0]
            buf = []
        elif hdr is not None:
            buf.append(line)
    if hdr is not None:
        seqs[hdr] = "".join(buf)
    return seqs


def parse_gff_feature_and_optional_fasta(gff_path, target_id, need_fasta):
    opener = gzip.open if gff_path.endswith(".gz") else open
    hit = None
    seqs = {}
    with opener(gff_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                if need_fasta:
                    seqs = parse_fasta_dict(fh)
                break
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            attrs = {}
            for item in parts[8].split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    attrs[k] = v
            if attrs.get("ID") == target_id or attrs.get("locus_tag") == target_id:
                hit = (parts[0], int(parts[3]), int(parts[4]), parts[6])
                if not need_fasta:
                    break
    return hit, seqs


def extract_upstream(seq, start, end, strand, upstream_len, include_cds):
    L = len(seq)
    if strand == "+":
        lo = max(0, start - 1 - upstream_len)
        hi = min(L, start - 1 + include_cds)
        actual_up = (start - 1) - lo
        subseq = seq[lo:hi].upper()
    elif strand == "-":
        lo = max(0, end - include_cds)
        hi = min(L, end + upstream_len)
        actual_up = hi - end
        subseq = revcomp(seq[lo:hi]).upper()
    else:
        raise ValueError(f"Unsupported strand: {strand}")
    return subseq, actual_up, actual_up < upstream_len


def main():
    ap = argparse.ArgumentParser(description="Extract upstream sequences for a Panaroo gene.")
    ap.add_argument("-p", "--presence", required=True, help="Panaroo gene_presence_absence (.csv/.gz/.tar.gz)")
    ap.add_argument("-H", "--header", help="Optional Panaroo header CSV (if --presence has no header)")
    ap.add_argument("-g", "--gene", default="blaBRO~~~blaBRO1", help="Panaroo Gene column value")
    ap.add_argument("--gff-dir", required=True, help="Directory of per-genome GFF3 files")
    ap.add_argument("--fasta-dir", help="Optional directory of assemblies (omit if GFFs contain ##FASTA)")
    ap.add_argument("-u", "--upstream", type=int, default=250, help="Upstream length in bp (default: 250)")
    ap.add_argument("--include-cds", type=int, default=3, help="Coding bp to include at 3' end for anchoring (default: 3 = start codon)")
    ap.add_argument("-o", "--output", required=True, help="Output FASTA of upstream sequences")
    ap.add_argument("--summary", help="Optional TSV report (coords, strand, extracted length, truncation)")
    args = ap.parse_args()

    pairs = read_panaroo_gene_pairs(args.presence, args.gene, args.header)
    if not pairs:
        sys.exit(f"No entries found for gene '{args.gene}' in {args.presence}")

    gff_exts = (".gff", ".gff3", ".gff.gz", ".gff3.gz")
    fa_exts = (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz")

    summary_fh = open(args.summary, "w", encoding="utf-8", newline="") if args.summary else None
    summary_w = csv.writer(summary_fh, delimiter="\t") if summary_fh else None
    if summary_w:
        summary_w.writerow([
            "genome_id", "annotation_id", "contig", "cds_start", "cds_end",
            "strand", "upstream_bp", "total_bp", "truncated", "status"
        ])

    n_ok = n_trunc = n_miss = 0
    with open(args.output, "w", encoding="utf-8") as out_fh:
        for gid, ann_id in pairs:
            gff_path = find_file(args.gff_dir, gid, gff_exts)
            if not gff_path:
                n_miss += 1
                if summary_w:
                    summary_w.writerow([gid, ann_id, "", "", "", "", 0, 0, "", "missing_gff"])
                continue

            fa_path = find_file(args.fasta_dir, gid, fa_exts) if args.fasta_dir else None
            need_gff_fasta = fa_path is None
            hit, seqs = parse_gff_feature_and_optional_fasta(gff_path, ann_id, need_fasta=need_gff_fasta)

            if hit is None:
                n_miss += 1
                if summary_w:
                    summary_w.writerow([gid, ann_id, "", "", "", "", 0, 0, "", "cds_not_in_gff"])
                continue

            if not need_gff_fasta:
                opener = gzip.open if fa_path.endswith(".gz") else open
                with opener(fa_path, "rt", encoding="utf-8") as ffh:
                    seqs = parse_fasta_dict(ffh)

            contig, start, end, strand = hit
            if contig not in seqs:
                n_miss += 1
                if summary_w:
                    summary_w.writerow([gid, ann_id, contig, start, end, strand, 0, 0, "", "contig_not_in_fasta"])
                continue

            up_seq, actual_up, truncated = extract_upstream(
                seqs[contig], start, end, strand, args.upstream, args.include_cds
            )
            n_ok += 1
            if truncated:
                n_trunc += 1

            out_fh.write(
                f">{ann_id} {gid} {args.gene} {contig}:{start}-{end}({strand}) "
                f"up={actual_up}bp cds={args.include_cds}bp truncated={truncated}\n{up_seq}\n"
            )
            if summary_w:
                summary_w.writerow([gid, ann_id, contig, start, end, strand, actual_up, len(up_seq), truncated, "ok"])

    if summary_fh:
        summary_fh.close()
    print(f"Done: {n_ok}/{len(pairs)} extracted ({n_trunc} contig-edge truncated, {n_miss} missing).", file=sys.stderr)


if __name__ == "__main__":
    main()
