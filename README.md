# MGX2SNP

Snakemake pipeline for metagenomic SNP calling across many samples and species.
Maps shotgun reads to per-sample species-specific references, calls variants with
bcftools, and merges into per-species population BCFs with three-state genotype
encoding (variant / covered-ref / uncovered).

## Setup

```bash
conda env create -f environment.yaml
conda activate mgx2snp
```

## Input

**`config/samples.tsv`** — one row per sample:

```
sample	R1	R2	sylph
ERR123456	/data/reads/ERR123456_1.fastq.gz	/data/reads/ERR123456_2.fastq.gz	/data/sylph/ERR123456.tsv
```

**`config/config.yaml`** — set `references_dir` to the folder containing one
`{SGB}.fna` per species. All other parameters (filters, threads) are documented
inline.

**Sylph profiles** must be pre-generated per sample:

```bash
sylph sketch references/*.fna -o references.sylph.db
sylph profile references.sylph.db -1 R1.fastq.gz -2 R2.fastq.gz -o sample.tsv
```

## Run

Dry run (check DAG):
```bash
snakemake -n --cores 1
```

Per-sample calls (default target):
```bash
snakemake --cores 16
```

Merged per-species BCFs:
```bash
snakemake merge_all --cores 16
```

## Output

```
results/
├── calls/{sample}/{sgb}.bcf         # variants-only BCF
├── calls/{sample}/{sgb}.bed.gz      # covered intervals (depth ≥ min_depth)
└── merged/{sgb}.bcf                 # all-sample merge (snakemake merge_all)
```

In the merged BCF, genotypes encode three states:
- `GT=1` variant allele
- `GT=0` covered, confirmed reference
- `GT=.` not covered / unknown
