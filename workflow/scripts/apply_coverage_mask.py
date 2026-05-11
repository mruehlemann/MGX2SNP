#!/usr/bin/env python3
"""Apply per-sample coverage BED masks to a merged BCF/VCF.

After bcftools merge --missing-to-ref, every absent site is filled as
reference (GT=0).  This script corrects that: for each sample, sites that
fall outside that sample's coverage BED are flipped back to missing (GT=.)
so that three distinct states are represented in the final BCF:

  GT=1  variant allele
  GT=0  covered, confirmed reference
  GT=.  not covered / unknown

Input BCF is read from stdin; corrected BCF is written to stdout as BCF.

BED files are loaded into memory (sorted interval arrays + bisect) rather than
kept open via tabix, so there is no file-descriptor limit at large sample counts.

Usage:
    bcftools merge --missing-to-ref ... \\
      | python apply_coverage_mask.py --beds S1:s1.bed.gz [S2:s2.bed.gz ...] \\
      | bcftools filter ...
"""
import argparse
import array
import bisect
import gzip
import sys

import cyvcf2


def load_intervals(bed_path):
    """
    Read a bgzipped sorted BED file and return
    {chrom: (array('i', starts), array('i', ends))} for O(log n) lookup.

    Returns an empty dict if the file is absent, empty, or truncated
    (= no coverage anywhere for this sample).
    Intervals are assumed sorted and non-overlapping (output of bedtools merge).
    """
    chrom_ivs = {}
    try:
        with gzip.open(bed_path, "rt") as fh:
            for line in fh:
                if not line or line[0] == "#":
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    continue
                chrom = parts[0]
                start, end = int(parts[1]), int(parts[2])
                if chrom not in chrom_ivs:
                    chrom_ivs[chrom] = (array.array("i"), array.array("i"))
                chrom_ivs[chrom][0].append(start)
                chrom_ivs[chrom][1].append(end)
    except FileNotFoundError:
        print(f"WARNING: BED file not found: {bed_path} — sample will be fully masked",
              file=sys.stderr)
    except (EOFError, gzip.BadGzipFile, OSError) as e:
        print(f"WARNING: could not read BED {bed_path} ({e}) — sample will be fully masked",
              file=sys.stderr)
    return chrom_ivs


def is_covered(chrom_ivs, chrom, pos0):
    """
    Return True if 0-based position pos0 falls inside any interval.
    Uses a single bisect_right call (O(log n)); works because intervals
    are non-overlapping and sorted by start.
    """
    ivs = chrom_ivs.get(chrom)
    if not ivs:
        return False
    starts, ends = ivs
    idx = bisect.bisect_right(starts, pos0) - 1
    if idx < 0:
        return False
    return ends[idx] > pos0


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--beds",
        nargs="+",
        metavar="SAMPLE:BED",
        required=True,
        help="Colon-separated sample:bed_gz pairs (bgzipped BED)",
    )
    return p.parse_args()


def main():
    args = parse_args()

    # Load all BED files into memory sequentially — avoids hitting the OS
    # open-file-descriptor limit when sample counts are in the thousands.
    print(f"Loading {len(args.beds)} coverage BEDs into memory...", file=sys.stderr)
    sample_ivs = {}
    for pair in args.beds:
        sample, bed_path = pair.split(":", 1)
        sample_ivs[sample] = load_intervals(bed_path)
    print("Done loading BEDs.", file=sys.stderr)

    vcf_in = cyvcf2.VCF("-")  # read BCF from stdin

    vcf_samples = list(vcf_in.samples)
    sample_idx = {s: i for i, s in enumerate(vcf_samples)}

    # Only process samples present in both the BCF and the BED list
    masked = [
        (sample_idx[s], ivs)
        for s, ivs in sample_ivs.items()
        if s in sample_idx
    ]

    vcf_out = cyvcf2.Writer("-", vcf_in, mode="wb")  # write BCF to stdout

    for variant in vcf_in:
        chrom = variant.CHROM
        pos0  = variant.start  # 0-based (cyvcf2 convention)

        gts = variant.genotypes
        modified = False

        for idx, ivs in masked:
            entry = gts[idx]
            # Only correct samples called as reference (first allele == 0)
            if entry[0] != 0:
                continue
            if not is_covered(ivs, chrom, pos0):
                n_alleles = len(entry) - 1
                gts[idx] = [-1] * n_alleles + [entry[-1]]
                modified = True

        if modified:
            variant.genotypes = gts

        vcf_out.write_record(variant)

    vcf_out.close()
    vcf_in.close()


if __name__ == "__main__":
    main()
