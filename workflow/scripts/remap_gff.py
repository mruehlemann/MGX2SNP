#!/usr/bin/env python3
"""
Remap GFF3 seqids from MAG contig names to SGB contig names.

The renaming is number-based:
  {MAG_ID}_{N}  →  {SGB_ID}_contig_{N}

e.g.  GIBDr1MAG0131599_1   →  GIBDr1SGB000079_contig_1
      GIBDr1MAG0131599_100  →  GIBDr1SGB000079_contig_100

The SGB prefix is read from the first header of the SGB FASTA
(expected format: {SGB_ID}_contig_{N}).

Contigs present in the FASTA but absent from the GFF (no annotated genes)
are silently ignored — their seqids never appear in the GFF so nothing
needs to be remapped for them.

Usage:
  python remap_gff.py --gff prodigal.gff --sgb-fasta GIBDr1SGB000079.fna [-o out.gff]
"""

import argparse
import sys


def get_sgb_prefix(fasta_path):
    """Return the SGB prefix (e.g. 'GIBDr1SGB000079') from the first FASTA header."""
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                header = line[1:].split()[0]
                if "_contig_" in header:
                    return header.rsplit("_contig_", 1)[0]
                sys.exit(
                    f"ERROR: cannot parse SGB prefix from FASTA header '{header}'\n"
                    f"  expected format: {{SGB_ID}}_contig_{{N}}"
                )
    sys.exit(f"ERROR: no sequences found in {fasta_path}")


def fasta_id_set(fasta_path):
    ids = set()
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.add(line[1:].split()[0])
    return ids


def remap_seqid(seqid, sgb_prefix, valid_ids):
    """Translate MAG seqid to SGB seqid, validating the result exists in the FASTA."""
    parts = seqid.rsplit("_", 1)
    if len(parts) != 2 or not parts[1].isdigit():
        sys.exit(
            f"ERROR: cannot extract contig number from seqid '{seqid}'\n"
            f"  expected format: {{MAG_ID}}_{{N}}"
        )
    new_id = f"{sgb_prefix}_contig_{parts[1]}"
    if new_id not in valid_ids:
        sys.exit(
            f"ERROR: remapped seqid '{new_id}' not found in FASTA\n"
            f"  (from GFF seqid '{seqid}')"
        )
    return new_id


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gff",       required=True, metavar="GFF3",
                    help="Input Prodigal/Prokka GFF3 with MAG contig names")
    ap.add_argument("--sgb-fasta", required=True, metavar="FASTA",
                    help="SGB representative FASTA (headers: {SGB_ID}_contig_{N})")
    ap.add_argument("-o", "--out", default="-", metavar="GFF3",
                    help="Output GFF3 with remapped seqids (default: stdout)")
    args = ap.parse_args()

    sgb_prefix = get_sgb_prefix(args.sgb_fasta)
    valid_ids  = fasta_id_set(args.sgb_fasta)

    cache = {}  # memoize per-seqid to avoid repeated validation

    out = open(args.out, "w") if args.out != "-" else sys.stdout
    try:
        with open(args.gff) as fh:
            for line in fh:
                if line.startswith("#"):
                    out.write(line)
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 9:
                    out.write(line)
                    continue
                seqid = fields[0]
                if seqid not in cache:
                    cache[seqid] = remap_seqid(seqid, sgb_prefix, valid_ids)
                fields[0] = cache[seqid]
                out.write("\t".join(fields) + "\n")
    finally:
        if args.out != "-":
            out.close()


if __name__ == "__main__":
    main()
