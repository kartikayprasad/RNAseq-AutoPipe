# NGS RNA-seq Pipeline

**Author:** Dr. Kartikay Prasad
**Email:** kartikayprasad@gmail.com
**GitHub:** [kartikayprasad](https://github.com/kartikayprasad)

[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/kartikayprasad/RNAseq-AutoPipe/blob/main/LICENSE)
[![Docker Ready](https://img.shields.io/badge/docker-ready-brightgreen.svg)](https://github.com/kartikayprasad/RNAseq-AutoPipe/blob/main/Dockerfile)

---

A modular, end-to-end RNA-seq pipeline that takes NCBI SRA accession IDs and
produces a DESeq2 differential expression results table with publication-quality
plots — with a single command.

```
sample_list.txt  +  genome/  ──►  deseq2_final_results.csv
```

---

## Features

- Downloads raw reads directly from NCBI SRA
- Per-sample adaptive quality trimming (no one-size-fits-all parameters)
- Genome indexing built automatically — works with any organism
- Modular CLI: run the full pipeline or any single step
- Skippable steps: `--skip-qc`, `--skip-trim`
- Resume from any crashed step
- Fully Dockerized — no manual tool installation needed
- DESeq2 results with MA plot, volcano plot, and heatmap

---

## Pipeline Overview

```
sample_list.txt (SRA IDs)
        │
        ▼
1. Download          prefetch + fasterq-dump
        │
        ▼
2. Quality Control   FastQC per sample
        │
        ▼
3. Trim              Fastp (auto-adaptive per sample)
        │
        ▼
4. Index + Align     STAR genome index + RSEM quantification
        │
        ▼
5. Count Matrix      Merge all .genes.results → count matrix
        │
        ▼
6. DESeq2            Differential expression + plots
        │
        ▼
⭐ deseq2/deseq2_final_results.csv
```

---

## Output Folder Structure

```
project/
├── fastq/                          ← downloaded raw reads
│   ├── SRR001/SRR001_1.fastq
│   └── SRR001/SRR001_2.fastq
├── qc/                             ← FastQC HTML reports
│   └── SRR001/SRR001_1_fastqc.html
├── trimmed/                        ← trimmed reads + fastp reports
│   ├── SRR001_1_trimmed.fastq
│   └── SRR001_fastp.html
├── genome/
│   ├── genome.fa                   ← you provide this
│   ├── annotation.gtf              ← you provide this
│   ├── star_index/                 ← auto-built
│   └── rsem_ref/                   ← auto-built
├── rsem_results/
│   ├── SRR001.genes.results
│   └── SRR001.isoforms.results
├── counts/
│   ├── count_matrix.txt
│   └── round_count_matrix_for_deseq2.txt
└── deseq2/                         ← FINAL RESULTS
    ├── deseq2_final_results.csv    ⭐
    ├── MA_plot.png
    ├── volcano_plot.png
    └── heatmap.png
```

---

## Requirements

### Option A — Run with Docker (Recommended)

Only Docker is needed. All tools are pre-installed in the image.

### Option B — Run Locally

Install the following tools and ensure they are available in your `PATH`:

| Tool        | Version | Purpose                    |
| ----------- | ------- | -------------------------- |
| Python      | ≥ 3.8   | Pipeline script            |
| SRA Toolkit | ≥ 3.0   | `prefetch`, `fasterq-dump` |
| FastQC      | ≥ 0.12  | Quality control            |
| Fastp       | ≥ 0.23  | Adaptive trimming          |
| STAR        | ≥ 2.7   | Genome alignment           |
| RSEM        | ≥ 1.3   | Expression quantification  |
| R           | ≥ 4.0   | DESeq2 analysis            |
| R packages  | —       | DESeq2, ggplot2, pheatmap  |

---

## Quick Start

### 1. Prepare your project folder

```
project/
├── sample_list.txt
└── genome/
    ├── genome.fa
    └── annotation.gtf
```

`sample_list.txt` — one SRA accession ID per line:

```
SRR12345678
SRR12345679
SRR12345680
```

### 2. Run the full pipeline

```bash
python pipeline.py --all --threads 8
```

The pipeline will ask you at the DESeq2 step:

```
How many are CONTROL samples? 5
How many are TREATMENT samples? 5
```

---

## Usage

```bash
# Full pipeline
python pipeline.py --all

# Individual steps
python pipeline.py --download
python pipeline.py --qc
python pipeline.py --trim
python pipeline.py --align
python pipeline.py --counts
python pipeline.py --deseq2

# Combine steps
python pipeline.py --download --qc --trim

# Skip steps
python pipeline.py --all --skip-qc
python pipeline.py --all --skip-trim

# Set thread count
python pipeline.py --all --threads 16

# Verbose output
python pipeline.py --all --verbose
```

---

## Docker Usage

All tools (SRA Toolkit, FastQC, Fastp, STAR, RSEM, R + DESeq2) are pre-installed
inside the image — you only need Docker installed on your machine.

### 1. Clone and build the image

```bash
git clone https://github.com/kartikayprasad/RNAseq-AutoPipe.git
cd RNAseq-AutoPipe
docker build -t rnaseq-autopipe .
```

### 2. Prepare your project folder

The pipeline reads everything from a single folder that you mount to `/data`:

```
project/
├── sample_list.txt        # one SRA accession ID per line
└── genome/
    ├── genome.fa
    └── annotation.gtf
```

### 3. Run the full pipeline

The image's entrypoint is the pipeline itself, so you pass only pipeline flags.
Use an **absolute** path for the mount.

```bash
docker run --rm \
  -v /absolute/path/to/your/project:/data \
  rnaseq-autopipe \
  --all --threads 8
```

### 4. Run a single step

```bash
docker run --rm \
  -v /absolute/path/to/your/project:/data \
  rnaseq-autopipe \
  --download --threads 4
```

Any pipeline flag works the same way: `--qc`, `--trim`, `--align`, `--counts`,
`--deseq2`, `--skip-qc`, `--skip-trim`, `--verbose`.

### Note on the DESeq2 step

The DESeq2 step prompts for the number of control and treatment samples on
stdin. To run it inside Docker, attach an interactive terminal:

```bash
docker run --rm -it \
  -v /absolute/path/to/your/project:/data \
  rnaseq-autopipe \
  --all --threads 8
```

---

## Understanding the Output

### `deseq2_final_results.csv`

| Column           | Description                                      |
| ---------------- | ------------------------------------------------ |
| `gene_id`        | Ensembl gene ID                                  |
| `baseMean`       | Average expression across all samples            |
| `log2FoldChange` | Fold change (treated vs control), log2 scale     |
| `lfcSE`          | Standard error of log2FoldChange                 |
| `stat`           | Wald test statistic                              |
| `pvalue`         | Raw p-value                                      |
| `padj`           | Adjusted p-value (Benjamini-Hochberg) ← use this |

Genes with `padj < 0.05` and `|log2FoldChange| > 1` are considered significantly
differentially expressed.

---

## Citation

If you use this pipeline in your research, please cite:

```
Prasad, K. (2024). NGS RNA-seq Pipeline (v1.0.0).
GitHub: https://github.com/kartikayprasad/RNAseq-AutoPipe
```

---

## License

MIT License — see [LICENSE](https://github.com/kartikayprasad/RNAseq-AutoPipe/blob/main/LICENSE) for details.
