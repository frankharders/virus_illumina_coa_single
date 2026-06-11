# virus_illumina_coa_single

Illumina paired-end virus minority variant calling & Certificate of Analysis (CoA) reporting pipeline for **single-segment** viruses (e.g. SARS-CoV-2).

Developed at **Wageningen Bioveterinary Research (WBVR)** — Veterinary Integrative Data Analytics Department.

---

> ⚠️ **SINGLE-SEGMENT ONLY**
> This pipeline is designed for single-segment (non-segmented) virus genomes such as SARS-CoV-2.
> For segmented viruses (BTV, EHDV, NDV, SFTS, Avian Influenza) use the multi-segment version: `virus_illumina_coa_multi`.

---

## Overview

The pipeline takes raw Illumina paired-end shotgun/metagenomic reads and produces:

- Minority variant calls (down to 5% allele frequency) annotated with gene and amino-acid changes
- A CoA variant table suitable for diagnostic reporting
- An interactive, zoomable HTML report (genome coverage, per-gene coverage, IGV-style pileup snippets)
- A majority-rule consensus sequence (no IUPAC ambiguity codes)

All variant calling uses **VarScan2** with parameters tuned for Illumina base quality, consistent with the parallel ONT pipeline (`virus_ont_coa`).

## Pipeline steps

1. **fastp** — adapter trimming, quality filtering (Q20), length filtering (min 50 bp)
2. **bwa-mem2** — short-read alignment against the reference (with read group tagging)
3. **VarScan2** (`mpileup2snp`) — minority variant calling per position
4. **bcftools csq** — gene / amino-acid consequence annotation
5. **Table generation** — CoA table, full variant table, QC allele-frequency distribution

Visualization and consensus are separate scripts run after the main pipeline.

## Scripts

| Script | Purpose |
|--------|---------|
| `virus_illumina_variants_coa_single.sh` | Main pipeline: trimming → alignment → variant calling → annotation → tables |
| `virus_illumina_variants_coa_viz_single.sh` | Interactive HTML report (coverage, per-gene plots, IGV-style SNP pileup snippets) |
| `virus_consensus_majority.sh` | Majority-rule consensus FASTA (N below coverage threshold, no ambiguity codes) |

## Requirements

### Compute environment
- Host: `lelycompute-02.wur.nl` (hostname check is enforced in scripts)
- Conda/mamba environments (created with `mamba`)

### Conda environments

**`coa_illumina`** (variant calling + consensus):
```
mamba env create -f envs/coa_illumina_env.yml
```
Key tools: `bwa-mem2`, `bwa`, `samtools`, `fastp`, `varscan`, `bcftools`, `mosdepth`, `bedtools`, `htslib`

**`coa_viz`** (visualization + consensus):
```
mamba env create -f envs/coa_viz_env.yml
```
Key tools: `python`, `pysam`, `pandas`, `plotly`, `biopython`, `matplotlib`, `seaborn`

## Input

### Reads
Paired-end FASTQ files in a reads directory (default `RAWREADS/`):
```
<sample>_R1.fastq.gz
<sample>_R2.fastq.gz
```

### Reference
- A single-contig reference FASTA
- (Optional but recommended) a matching GFF3 annotation for gene / amino-acid consequence calling

Reference and GFF3 seqids may differ in naming — the pipeline normalizes the GFF3 seqid to match the FASTA. If the GFF3 lacks `mRNA`/`transcript` features, the pipeline synthesizes `gene`/`mRNA`/`exon` features from CDS records so that `bcftools csq` can annotate.

## Usage

### 1. Variant calling
```bash
mamba activate coa_illumina

bash scripts/virus_illumina_variants_coa_single.sh \
    -r references/OP603961.1.fasta \
    -g references/OP603961.1.gff3 \
    -i RAWREADS \
    -o results \
    -t 16
```

### 2. Visualization
```bash
mamba activate coa_viz

bash scripts/virus_illumina_variants_coa_viz_single.sh \
    -o results \
    -r references/OP603961.1.fasta \
    -g references/OP603961.1.gff3
```

### 3. Consensus sequence
```bash
mamba activate coa_viz   # or coa_illumina

bash scripts/virus_consensus_majority.sh \
    -o results \
    -r references/OP603961.1.fasta
```

## Parameters

### `virus_illumina_variants_coa_single.sh`

| Flag | Description | Default |
|------|-------------|---------|
| `-r` | Reference FASTA (**required**) | — |
| `-g` | GFF3 annotation | — |
| `-i` | Reads directory | `RAWREADS` |
| `-o` | Output directory | `results` |
| `-t` | Threads | `8` |
| `-d` | Minimum read depth | `10` |
| `-f` | Minimum allele frequency (variant calling) | `0.05` |
| `-m` | Minimum allele frequency (minorities / CoA) | `0.05` |
| `-q` | VarScan2 p-value | `0.001` |
| `-D` | Max read depth per position | `50000` |

### `virus_illumina_variants_coa_viz_single.sh`

| Flag | Description | Default |
|------|-------------|---------|
| `-o` | Results directory (**required**) | — |
| `-r` | Reference FASTA (**required**) | — |
| `-g` | GFF3 annotation | — |
| `-m` | Minimum AF for SNP snippets | `0.05` |
| `-c` | Context bp left/right of SNP | `10` |

### `virus_consensus_majority.sh`

| Flag | Description | Default |
|------|-------------|---------|
| `-o` | Results directory (**required**) | — |
| `-r` | Reference FASTA (**required**) | — |
| `-d` | Min coverage; below this → `N` | `1000` |
| `-f` | Min fraction for majority base (0 = always pick highest) | `0.0` |

## Illumina-specific settings (vs ONT)

The Illumina pipeline differs from the ONT pipeline in three quality-related parameters:

| Parameter | Illumina | ONT |
|-----------|----------|-----|
| `mpileup -Q` (min base quality) | 20 | 5 |
| VarScan `--min-avg-qual` | 20 | 5 |
| VarScan `--strand-filter` | 1 (on) | 0 (off) |

Illumina has higher per-base quality and meaningful strand information, so the strand-bias filter is enabled and quality thresholds are higher.

## Output structure

```
results/
├── trimmed/                          fastp-trimmed reads
├── alignments/
│   ├── <sample>.sorted.bam           sorted, indexed alignment
│   └── <sample>.sorted.bam.bai
├── variants/
│   ├── <sample>.raw.vcf.gz           VarScan2 calls
│   └── <sample>.csq.vcf.gz           annotated calls
├── tables/
│   ├── <sample>.coa.tsv              CoA variant table (≥ min AF)
│   ├── <sample>.variants.tsv         all variants
│   └── <sample>.varscan_qc.tsv       allele-frequency distribution (QC)
├── consensus/
│   ├── <sample>.consensus.fasta      majority-rule consensus
│   ├── <sample>.consensus_stats.tsv  N-count, %N, changes vs reference
│   └── all_consensus.fasta           all samples combined
├── viz/
│   └── <sample>_report.html          interactive report
└── logs/                             per-sample logs + fastp reports
```

## CoA table format

| Column | Description |
|--------|-------------|
| Variant Type | SNP or INDEL |
| Variant Position and Identified Alternative Base | e.g. `G8818C` |
| Coverage | read depth at position |
| Length of Variant | variant length |
| Frequency of Variant | allele frequency (%) |
| Gene (Region) | annotated gene, or `Intergenic` |
| Amino Acid Mutation | e.g. `2869L>2869F`, or `Untranslated` |

## Consensus calling

The consensus uses **pure majority rule**: at each position the most frequent base (A/C/G/T) is selected. IUPAC ambiguity codes (R/Y/W/S/K/M) are never produced. Positions with coverage below the threshold (default 1000×) are set to `N`. Only substitutions are considered (no indels).

## Notes & known issues

- **GFF gene-name parsing**: CDS features lacking an explicit `gene=` attribute may fall back to a malformed gene ID (`ID=ID=cds-...`) in synthesized annotations. This does not affect variant calling and only surfaces if a variant lands on such a feature. A fix is planned.
- The pipeline assumes **shotgun / metagenomic** data. For amplicon (e.g. ARTIC) data, primer clipping must be added before variant calling.

## Author

Frank Harders — Veterinary Integrative Data Analytics Department, Wageningen Bioveterinary Research
GitHub: [@frankharders](https://github.com/frankharders)

## Related pipelines

- `virus_ont_coa` — ONT (Nanopore) single-segment CoA pipeline
- `virus_ont_coa_multi` — ONT multi-segment CoA pipeline
- `virus_illumina_coa_multi` — Illumina multi-segment CoA pipeline (in development)
