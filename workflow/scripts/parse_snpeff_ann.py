#!/usr/bin/env python3
"""
Parse snpEff ANN fields from bcftools-query output and join to a pangenome
gene family table.

Input (stdin or --bcf-query):
  Lines produced by:
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/ANN\\n' annotated.bcf

  The ANN field contains one or more annotations separated by commas; each
  annotation has pipe-separated sub-fields (snpEff ANN format):
    Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID |
    Feature_Type | Feature_ID | Transcript_BioType | Rank |
    HGVS.c | HGVS.p | cDNA_pos/len | CDS_pos/len | AA_pos/len | Distance | ERRORS

Output (TSV, gzip-able via redirect):
  chrom  pos  ref  alt  effect  impact  gene_id  family_id  [extra cols]

  One row per variant × annotation × matching gene family entry.
  Variants with no annotation (ANN='.') or no gene family match are still
  emitted with empty family_id (unless --drop-unannotated is set).

Pangenome gene family table (--pangenome-table):
  TSV with a header row. Must contain a column whose name matches --gene-id-col
  (default: 'gene_id'). All other columns are appended to the output.
"""

import argparse
import csv
import gzip
import sys
from collections import defaultdict


IMPACT_RANK = {"HIGH": 4, "MODERATE": 3, "LOW": 2, "MODIFIER": 1}


def load_pangenome_table(path, gene_id_col):
    """Return {gene_id: [row_dict, ...]} allowing multi-membership."""
    table = defaultdict(list)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if gene_id_col not in reader.fieldnames:
            sys.exit(
                f"ERROR: column '{gene_id_col}' not found in {path}.\n"
                f"Available columns: {reader.fieldnames}"
            )
        for row in reader:
            table[row[gene_id_col]].append(row)
    return table, [c for c in reader.fieldnames if c != gene_id_col]


def parse_ann_field(ann_str):
    """
    Parse a raw ANN field string into a list of dicts.
    Returns [] if the field is '.' or empty.
    """
    if ann_str in (".", "", "NA"):
        return []
    annotations = []
    for entry in ann_str.split(","):
        parts = entry.split("|")
        # Pad to at least 16 fields
        parts += [""] * (16 - len(parts))
        annotations.append({
            "allele":        parts[0],
            "effect":        parts[1],
            "impact":        parts[2],
            "gene_name":     parts[3],
            "gene_id":       parts[4],
            "feature_type":  parts[5],
            "feature_id":    parts[6],
            "hgvs_c":        parts[9],
            "hgvs_p":        parts[10],
        })
    return annotations


def passes_impact_filter(impact, min_impact):
    if min_impact is None:
        return True
    return IMPACT_RANK.get(impact, 0) >= IMPACT_RANK.get(min_impact, 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pangenome-table", required=True, metavar="TSV",
                    help="Pangenome gene family table (TSV, optionally gzipped)")
    ap.add_argument("--gene-id-col", default="gene_id", metavar="COL",
                    help="Column name for gene/locus IDs in pangenome table (default: gene_id)")
    ap.add_argument("--min-impact", choices=["HIGH", "MODERATE", "LOW", "MODIFIER"],
                    default=None,
                    help="Only emit annotations at this impact level or above")
    ap.add_argument("--drop-unannotated", action="store_true",
                    help="Omit variants with no ANN entry or no gene family match")
    ap.add_argument("--input", default="-", metavar="FILE",
                    help="Input file from bcftools query (default: stdin)")
    args = ap.parse_args()

    # Load pangenome table
    pan_table, extra_cols = load_pangenome_table(args.pangenome_table, args.gene_id_col)

    # Output header
    base_cols = ["chrom", "pos", "ref", "alt", "effect", "impact",
                 "gene_name", "gene_id", "hgvs_c", "hgvs_p"]
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(base_cols + extra_cols)

    inp = open(args.input) if args.input != "-" else sys.stdin

    try:
        for line in inp:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 5:
                continue
            chrom, pos, ref, alt, ann_str = parts[0], parts[1], parts[2], parts[3], parts[4]

            annotations = parse_ann_field(ann_str)

            if not annotations:
                if not args.drop_unannotated:
                    writer.writerow([chrom, pos, ref, alt, "", "", "", "", "", ""]
                                    + [""] * len(extra_cols))
                continue

            emitted = False
            for ann in annotations:
                if not passes_impact_filter(ann["impact"], args.min_impact):
                    continue

                gene_id = ann["gene_id"]
                rows = pan_table.get(gene_id)

                if rows:
                    for row in rows:
                        writer.writerow([
                            chrom, pos, ref, alt,
                            ann["effect"], ann["impact"],
                            ann["gene_name"], gene_id,
                            ann["hgvs_c"], ann["hgvs_p"],
                        ] + [row.get(c, "") for c in extra_cols])
                        emitted = True
                else:
                    if not args.drop_unannotated:
                        writer.writerow([
                            chrom, pos, ref, alt,
                            ann["effect"], ann["impact"],
                            ann["gene_name"], gene_id,
                            ann["hgvs_c"], ann["hgvs_p"],
                        ] + [""] * len(extra_cols))
                        emitted = True

            if not emitted and not args.drop_unannotated:
                writer.writerow([chrom, pos, ref, alt, "", "", "", "", "", ""]
                                 + [""] * len(extra_cols))
    finally:
        if args.input != "-":
            inp.close()


if __name__ == "__main__":
    main()
