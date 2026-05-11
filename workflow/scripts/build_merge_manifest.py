#!/usr/bin/env python3
"""
Build a flat sample×SGB manifest for Snakefile_merge.

Runs the cohort discovery + sylph-file parsing that Snakefile_merge currently
does at every startup, and writes the result to a single TSV.  Subsequent
Snakefile_merge runs can read that TSV directly (config key: manifest) instead
of re-parsing thousands of sylph profiles.

Output TSV columns:
  sample  sgb  bcf  bed

Only rows whose BCF exists on disk are written (same filter as Snakefile_merge).

Usage:
  python workflow/scripts/build_merge_manifest.py \\
      --config config/merge_config.yaml \\
      --output config/merge_manifest.tsv

  # override specific settings on the CLI:
  python workflow/scripts/build_merge_manifest.py \\
      --config config/merge_config.yaml \\
      --base-dir /path/to/mgx2snp_out \\
      --calling-threshold 0.25 \\
      --include-cohorts KINDRED,METAHIT \\
      --min-sgb-samples 100 \\
      --output config/merge_manifest.tsv
"""

import argparse
import os
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
import yaml


def discover_cohorts(base_dir):
    found = {}
    for d in sorted(Path(base_dir).iterdir()):
        if not d.is_dir():
            continue
        tsv = d / f"{d.name}_mgx2snp_samples.tsv"
        if tsv.exists():
            found[d.name] = {"results_dir": str(d), "samples": str(tsv)}
    return found


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True, metavar="YAML",
                    help="merge_config.yaml (same file used by Snakefile_merge)")
    ap.add_argument("--output", required=True, metavar="TSV",
                    help="Output manifest TSV path")
    ap.add_argument("--calling-threshold", type=float, default=None,
                    help="Override calling_threshold from config")
    ap.add_argument("--include-cohorts", default=None,
                    help="Comma-separated cohort names to include (overrides config)")
    ap.add_argument("--exclude-cohorts", default=None,
                    help="Comma-separated cohort names to exclude")
    ap.add_argument("--base-dir", default=None,
                    help="Override base_dir from config")
    ap.add_argument("--results-dir", default=None,
                    help="Override results_dir for a single unnamed cohort "
                         "(shorthand when there is only one cohort directory)")
    ap.add_argument("--min-sgb-samples", type=int, default=None,
                    help="Override min_sgb_samples: exclude SGBs present in fewer "
                         "samples than this (default: no filter during manifest build)")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    if args.base_dir is not None:
        cfg["base_dir"] = args.base_dir

    calling_thr = args.calling_threshold if args.calling_threshold is not None \
        else cfg.get("calling_threshold", 1.0)

    min_sgb_samples = args.min_sgb_samples

    # ── Discover cohorts ──────────────────────────────────────────────────────
    cohorts = {}
    if "base_dir" in cfg:
        cohorts.update(discover_cohorts(cfg["base_dir"]))
    if "cohorts" in cfg:
        cohorts.update(cfg["cohorts"])
    if args.results_dir is not None:
        # Find the samples TSV inside the given directory
        d = Path(args.results_dir)
        tsv_candidates = list(d.glob("*_mgx2snp_samples.tsv"))
        if not tsv_candidates:
            sys.exit(f"ERROR: No *_mgx2snp_samples.tsv found in {args.results_dir}")
        if len(tsv_candidates) > 1:
            sys.exit(f"ERROR: Multiple *_mgx2snp_samples.tsv found in {args.results_dir}; "
                     f"use --base-dir instead")
        cohort_name = tsv_candidates[0].stem.replace("_mgx2snp_samples", "")
        cohorts[cohort_name] = {"results_dir": str(d), "samples": str(tsv_candidates[0])}

    if not cohorts:
        sys.exit("ERROR: No cohorts found. Set base_dir or cohorts in the config.")

    inc = args.include_cohorts or cfg.get("include_cohorts", None)
    if inc is not None:
        inc = inc.split(",") if isinstance(inc, str) else list(inc)
        missing = set(inc) - set(cohorts)
        if missing:
            sys.exit(f"ERROR: include_cohorts references unknown cohorts: {missing}")
        cohorts = {k: v for k, v in cohorts.items() if k in inc}

    exc = args.exclude_cohorts
    if exc is not None:
        exc = exc.split(",") if isinstance(exc, str) else list(exc)
        unknown = set(exc) - set(cohorts)
        if unknown:
            print(f"WARNING: --exclude-cohorts references unknown cohorts: {unknown}",
                  file=sys.stderr)
        cohorts = {k: v for k, v in cohorts.items() if k not in exc}

    # ── Parse sample manifests + sylph profiles ───────────────────────────────
    rows = []
    seen_samples = {}
    n_missing = 0

    for cohort, ccfg in cohorts.items():
        results_dir = ccfg["results_dir"].rstrip("/")
        df = pd.read_csv(ccfg["samples"], sep="\t", index_col="sample")

        for sample, row in df.iterrows():
            if sample in seen_samples:
                sys.exit(
                    f"ERROR: Duplicate sample '{sample}' in cohort '{cohort}' "
                    f"(already in '{seen_samples[sample]}')"
                )
            seen_samples[sample] = cohort

            sdf = pd.read_csv(
                row["sylph"], sep="\t",
                usecols=["Genome_file", "Taxonomic_abundance"],
            )
            sgbs = [
                Path(g).stem
                for g, a in zip(sdf["Genome_file"], sdf["Taxonomic_abundance"])
                if a >= calling_thr
            ]

            for sgb in sgbs:
                bcf = f"{results_dir}/calls/{sample}/{sgb}.bcf"
                bed = f"{results_dir}/calls/{sample}/{sgb}.bed.gz"
                if os.path.exists(bcf) and os.path.exists(bed):
                    rows.append({"sample": sample, "sgb": sgb,
                                 "bcf": bcf, "bed": bed})
                else:
                    n_missing += 1

        print(f"  {cohort}: {len(df)} samples", file=sys.stderr)

    if n_missing:
        print(f"WARNING: {n_missing} sample×SGB BCF(s) missing on disk — excluded.",
              file=sys.stderr)

    out = pd.DataFrame(rows, columns=["sample", "sgb", "bcf", "bed"])

    if min_sgb_samples is not None:
        counts = out.groupby("sgb")["sample"].nunique()
        keep = counts[counts >= min_sgb_samples].index
        n_before = out["sgb"].nunique()
        out = out[out["sgb"].isin(keep)]
        print(f"min_sgb_samples={min_sgb_samples}: kept {out['sgb'].nunique()} / {n_before} SGBs",
              file=sys.stderr)

    out.to_csv(args.output, sep="\t", index=False)

    n_samples = out["sample"].nunique()
    n_sgbs    = out["sgb"].nunique()
    print(f"Written {len(out):,} rows ({n_samples:,} samples × {n_sgbs:,} SGBs) "
          f"→ {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
