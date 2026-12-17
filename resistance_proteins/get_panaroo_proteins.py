#!/usr/bin/env python3
"""Extract protein and/or nucleotide sequences for Panaroo gene clusters.

Uses both the Panaroo presence/absence header (genome column order) and the
`gff_file` (genome of origin) + `annotation_id` columns of `gene_data.csv` so
that locus-tag collisions across different genomes never pull unrelated genes.
"""

import argparse
import csv
import gzip
import io
import os
import sys
import tarfile
from collections import Counter

# Allow very long protein/DNA sequences in gene_data.csv
csv.field_size_limit(min(sys.maxsize, 2**31 - 1))

PANAROO_META_COLS = 3  # Gene, Non-unique Gene name, Annotation


def open_text_stream(path, expected_suffix=".csv"):
    """Open a plain text, .gz, or .tar.gz CSV file as a text stream."""
    if path.endswith(".tar.gz") or path.endswith(".tgz"):
        tar = tarfile.open(path, mode="r:gz")
        members = [
            m for m in tar.getmembers()
            if m.isfile() and m.name.endswith(expected_suffix)
        ]
        if not members:
            tar.close()
            raise FileNotFoundError(
                f"No '{expected_suffix}' member found in archive: {path}"
            )
        if len(members) > 1:
            tar.close()
            raise ValueError(
                f"Multiple '{expected_suffix}' members found in archive: {path}"
            )
        raw = tar.extractfile(members[0])
        text_stream = io.TextIOWrapper(raw, encoding="utf-8", newline="")
        return text_stream, tar

    if path.endswith(".gz"):
        fh = gzip.open(path, mode="rt", encoding="utf-8", newline="")
        return fh, None

    fh = open(path, mode="r", encoding="utf-8", newline="")
    return fh, None


def read_panaroo_pairs(presence_path, header_path=None, gene_filter=None):
    """Return ordered list of (genome_id, annotation_id, gene_cluster) tuples."""
    header_row = None
    if header_path:
        fh, tar = open_text_stream(header_path)
        try:
            reader = csv.reader(fh)
            header_row = next(reader, None)
        finally:
            fh.close()
            if tar is not None:
                tar.close()
        if not header_row or len(header_row) <= PANAROO_META_COLS:
            raise ValueError(f"Invalid Panaroo header file: {header_path}")

    fh, tar = open_text_stream(presence_path)
    try:
        reader = csv.reader(fh)
        rows = [r for r in reader if any(cell.strip() for cell in r)]
    finally:
        fh.close()
        if tar is not None:
            tar.close()

    if not rows:
        raise ValueError(f"No data rows found in presence/absence file: {presence_path}")

    # Detect whether the first row of presence_path is itself a Panaroo header
    first_cell = rows[0][0].strip()
    has_embedded_header = first_cell.lower() == "gene"
    if header_row is None:
        if not has_embedded_header:
            raise ValueError(
                "Presence/absence file has no header row (first cell != 'Gene'); "
                "please provide the Panaroo header CSV via --header."
            )
        header_row = rows[0]
        data_rows = rows[1:]
    else:
        data_rows = rows[1:] if has_embedded_header else rows

    genome_names = [g.strip() for g in header_row[PANAROO_META_COLS:]]

    requested = []
    seen = set()
    for row_idx, row in enumerate(data_rows, start=1):
        if len(row) != len(header_row):
            raise ValueError(
                f"Column count mismatch on row {row_idx} of {presence_path}: "
                f"expected {len(header_row)} columns (from header), got {len(row)}."
            )
        gene_cluster = row[0].strip()
        if gene_filter and gene_cluster != gene_filter:
            continue

        for genome_id, cell in zip(genome_names, row[PANAROO_META_COLS:]):
            cell = cell.strip()
            if not cell:
                continue
            for raw_id in cell.split(";"):
                ann_id = raw_id.strip()
                if not ann_id:
                    continue
                key = (genome_id, ann_id)
                if key not in seen:
                    seen.add(key)
                    requested.append((genome_id, ann_id, gene_cluster))

    return requested


def format_fasta_header(rec, header_format, seq_type):
    """Build a FASTA header line (without leading '>')."""
    ann_id = rec["annotation_id"]
    gff_file = rec["gff_file"]
    gene_name = rec["gene_name"]
    desc = rec["description"]

    if header_format == "genome_annotation":
        primary = f"{gff_file}|{ann_id}"
    elif header_format == "genome":
        primary = f"{gff_file} {ann_id}"
    else:
        primary = f"{ann_id} {gff_file}"

    parts = [primary]
    if gene_name:
        parts.append(gene_name)
    header = " ".join(parts)
    if seq_type == "protein" and desc:
        header = f"{header} | {desc}"
    return header


def write_fasta(out_path, ordered_records, seq_col, header_format, seq_type):
    """Write matched records to FASTA in Panaroo genome order."""
    out_dir = os.path.dirname(os.path.abspath(out_path))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        for rec in ordered_records:
            hdr = format_fasta_header(rec, header_format, seq_type)
            fh.write(f">{hdr}\n{rec[seq_col]}\n")


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Extract protein and/or DNA sequences for a Panaroo gene cluster "
            "using both the Panaroo header (genome order) and gene_data.csv "
            "genome-of-origin (`gff_file`) + `annotation_id` matching."
        )
    )
    parser.add_argument(
        "-p", "--presence",
        required=True,
        help="Panaroo gene presence/absence CSV (single-gene subset or full table)."
    )
    parser.add_argument(
        "-H", "--header",
        default=None,
        help=(
            "Panaroo header CSV (e.g., Mcat_gene_presence_absence_header.csv) "
            "giving genome column order when --presence has no header row."
        )
    )
    parser.add_argument(
        "-g", "--gene-data",
        required=True,
        help="Panaroo gene_data.csv (.csv, .csv.gz, or .tar.gz)."
    )
    parser.add_argument(
        "-o", "--output",
        required=True,
        help="Output FASTA file path (protein sequences by default, or DNA with --seq-type dna)."
    )
    parser.add_argument(
        "--seq-type",
        choices=["protein", "dna"],
        default="protein",
        help="Sequence type written to --output (default: protein)."
    )
    parser.add_argument(
        "--output-dna",
        default=None,
        help="Optional separate FASTA output path for nucleotide sequences."
    )
    parser.add_argument(
        "--missing",
        default=None,
        help="Optional output TSV path for any requested (genome, annotation_id) pairs not found."
    )
    parser.add_argument(
        "--gene-name",
        default=None,
        help="Optional Panaroo 'Gene' cluster name to filter if --presence contains multiple rows."
    )
    parser.add_argument(
        "--header-format",
        choices=["annotation_id", "genome_annotation", "genome"],
        default="annotation_id",
        help=(
            "FASTA primary identifier format: "
            "'annotation_id' ('<annotation_id> <gff_file> ...', default), "
            "'genome_annotation' ('<gff_file>|<annotation_id> ...'), or "
            "'genome' ('<gff_file> <annotation_id> ...')."
        )
    )
    return parser.parse_args()


def main():
    args = parse_args()

    # 1. Collect ordered (genome_id, annotation_id) pairs from Panaroo presence/absence + header
    requested = read_panaroo_pairs(
        presence_path=args.presence,
        header_path=args.header,
        gene_filter=args.gene_name,
    )
    requested_keys = {(g, a) for g, a, _ in requested}
    requested_ann_only = {a for _, a, _ in requested}
    print(f"Requested (genome, annotation_id) pairs: {len(requested)}")

    # 2. Stream gene_data.csv matching strictly on (gff_file, annotation_id)
    matched_by_key = {}
    dup_exact_keys = Counter()
    skipped_wrong_genome = 0

    fh, tar = open_text_stream(args.gene_data)
    try:
        reader = csv.DictReader(fh)
        required_cols = {"gff_file", "annotation_id", "prot_sequence", "dna_sequence"}
        missing_cols = required_cols - set(reader.fieldnames or [])
        if missing_cols:
            raise ValueError(
                f"Missing required columns in {args.gene_data}: {sorted(missing_cols)}"
            )

        for row in reader:
            ann_id = (row.get("annotation_id") or "").strip()
            if ann_id not in requested_ann_only:
                continue
            gff_file = (row.get("gff_file") or "").strip()
            key = (gff_file, ann_id)
            if key not in requested_keys:
                skipped_wrong_genome += 1
                continue

            if key in matched_by_key:
                dup_exact_keys[key] += 1
                continue

            matched_by_key[key] = {
                "gff_file": gff_file,
                "scaffold_name": (row.get("scaffold_name") or "").strip(),
                "clustering_id": (row.get("clustering_id") or "").strip(),
                "annotation_id": ann_id,
                "prot_sequence": (row.get("prot_sequence") or "").strip(),
                "dna_sequence": (row.get("dna_sequence") or "").strip(),
                "gene_name": (row.get("gene_name") or "").strip(),
                "description": (row.get("description") or "").strip(),
            }
    finally:
        fh.close()
        if tar is not None:
            tar.close()

    # 3. Order matched records to match the Panaroo header genome order
    ordered_records = []
    missing_pairs = []
    for genome_id, ann_id, gene_cluster in requested:
        key = (genome_id, ann_id)
        if key in matched_by_key:
            ordered_records.append(matched_by_key[key])
        else:
            missing_pairs.append((genome_id, ann_id, gene_cluster))

    # 4. Write FASTA output(s)
    main_seq_col = "prot_sequence" if args.seq_type == "protein" else "dna_sequence"
    write_fasta(args.output, ordered_records, main_seq_col, args.header_format, args.seq_type)
    print(f"Wrote {len(ordered_records)} {args.seq_type} sequences to: {args.output}")

    if args.output_dna:
        if os.path.abspath(args.output_dna) == os.path.abspath(args.output):
            raise ValueError("--output-dna must be a different path from --output.")
        write_fasta(args.output_dna, ordered_records, "dna_sequence", args.header_format, "dna")
        print(f"Wrote {len(ordered_records)} dna sequences to: {args.output_dna}")

    # 5. Report diagnostics & optional missing pairs file
    print("\n--- DIAGNOSTICS ---")
    print(f"Requested pairs:                     {len(requested)}")
    print(f"Matched (gff_file, annotation_id):   {len(ordered_records)}")
    print(f"Missing pairs:                       {len(missing_pairs)}")
    print(f"Skipped locus-tag collisions (wrong genome): {skipped_wrong_genome}")
    print(f"Duplicate exact (gff_file, id) rows: {len(dup_exact_keys)}")

    gene_name_counts = Counter(r["gene_name"] or "<unannotated>" for r in ordered_records)
    print("Extracted gene_name breakdown:", dict(gene_name_counts.most_common(10)))

    if missing_pairs and args.missing:
        with open(args.missing, "w", encoding="utf-8", newline="") as mf:
            writer = csv.writer(mf, delimiter="\t")
            writer.writerow(["genome_id", "annotation_id", "gene_cluster"])
            writer.writerows(missing_pairs)
        print(f"Missing pairs saved to: {args.missing}")


if __name__ == "__main__":
    main()
