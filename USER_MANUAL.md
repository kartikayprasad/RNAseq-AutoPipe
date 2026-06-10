# USER MANUAL — NGS RNA-seq Pipeline

**Author:** Dr. Kartikay Prasad  
**Version:** 1.0.0  

---

## Table of Contents

1. [Overview](#1-overview)
2. [What You Need to Provide](#2-what-you-need-to-provide)
3. [Installation — Local Setup](#3-installation--local-setup)
4. [Installation — Docker Setup](#4-installation--docker-setup)
5. [Step-by-Step: Running the Full Pipeline](#5-step-by-step-running-the-full-pipeline)
6. [Running Individual Steps](#6-running-individual-steps)
7. [Skipping Steps](#7-skipping-steps)
8. [Understanding Each Output File](#8-understanding-each-output-file)
9. [Common Errors and Fixes](#9-common-errors-and-fixes)
10. [Docker: Complete Walkthrough](#10-docker-complete-walkthrough)

---

## 1. Overview

This pipeline automates the entire RNA-seq workflow:

```
NCBI SRA accession IDs
        ↓
Download raw FASTQ files
        ↓
Quality control (FastQC)
        ↓
Adaptive trimming per sample (Fastp)
        ↓
Genome indexing + alignment + quantification (STAR + RSEM)
        ↓
Count matrix generation
        ↓
Differential expression analysis (DESeq2)
        ↓
⭐ deseq2_final_results.csv + plots
```

---

## 2. What You Need to Provide

You only need to provide **3 things**:

### A. `sample_list.txt`

A plain text file with one SRA accession number per line. No headers. No spaces.

```
SRR12345678
SRR12345679
SRR12345680
SRR12345681
SRR12345682
SRR12345683
```

Get accession numbers from [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra) or
[NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/).

### B. `genome/genome.fa`

The reference genome for your organism in FASTA format. Examples:

- Human (hg38): download from [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/)
- Mouse (mm10): download from [Ensembl](https://www.ensembl.org/Mus_musculus/Info/Index)
- Any other organism: same format, any source

### C. `genome/annotation.gtf`

The gene annotation file in GTF format for the same organism.

- Human: [Ensembl GRCh38 GTF](https://ftp.ensembl.org/pub/release-109/gtf/homo_sapiens/)
- Mouse: [Ensembl GRCm38 GTF](https://ftp.ensembl.org/pub/release-109/gtf/mus_musculus/)

### Final folder structure before running:

```
your_project/
├── sample_list.txt      ← SRA IDs
├── pipeline.py          ← the pipeline script
├── utils/               ← helper modules
└── genome/
    ├── genome.fa        ← reference genome
    └── annotation.gtf   ← gene annotation
```

---

## 3. Installation — Local Setup

### Step 1: Install Python 3.8+

```bash
python3 --version   # should say 3.8 or higher
```

### Step 2: Install SRA Toolkit

```bash
# Linux
wget https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.0.10/sratoolkit.3.0.10-ubuntu64.tar.gz
tar -xzf sratoolkit.3.0.10-ubuntu64.tar.gz
export PATH=$PATH:$(pwd)/sratoolkit.3.0.10-ubuntu64/bin

# Verify
prefetch --version
fasterq-dump --version
```

### Step 3: Install FastQC

```bash
# Linux
wget https://www.bioinformatics.babraham.ac.uk/projects/fastqc/fastqc_v0.12.1.zip
unzip fastqc_v0.12.1.zip
chmod +x FastQC/fastqc
export PATH=$PATH:$(pwd)/FastQC

# Verify
fastqc --version
```

### Step 4: Install Fastp

```bash
# Linux
wget https://github.com/OpenGene/fastp/releases/download/v0.23.4/fastp
chmod +x fastp
mv fastp /usr/local/bin/

# Verify
fastp --version
```

### Step 5: Install STAR

```bash
wget https://github.com/alexdobin/STAR/releases/download/2.7.11a/STAR_2.7.11a.zip
unzip STAR_2.7.11a.zip
mv STAR_2.7.11a/Linux_x86_64_static/STAR /usr/local/bin/

# Verify
STAR --version
```

### Step 6: Install RSEM

```bash
wget https://github.com/deweylab/RSEM/archive/refs/tags/v1.3.3.tar.gz
tar -xzf v1.3.3.tar.gz
cd RSEM-1.3.3 && make && make install

# Verify
rsem-calculate-expression --version
```

### Step 7: Install R and DESeq2

```bash
# Install R (Ubuntu)
sudo apt install r-base r-base-dev

# Install R packages (run inside R)
R
> install.packages(c("ggplot2", "pheatmap", "BiocManager"))
> BiocManager::install("DESeq2")
> q()
```

### Step 8: Clone this repository

```bash
git clone https://github.com/kartikayprasad/ngs-pipeline.git
cd ngs-pipeline
```

---

## 4. Installation — Docker Setup

Docker bundles every tool. You do not need to install anything except Docker itself.

### Step 1: Install Docker

- [Docker Desktop for Mac/Windows](https://www.docker.com/products/docker-desktop/)
- Linux: `sudo apt install docker.io`

### Step 2: Pull the pipeline image

```bash
docker pull kartikayprasad/ngs-pipeline:latest
```

That is all. Every tool (SRA Toolkit, FastQC, Fastp, STAR, RSEM, R, DESeq2) is
pre-installed inside the image.

---

## 5. Step-by-Step: Running the Full Pipeline

### Step 1: Set up your project folder

```bash
mkdir my_rnaseq_project
cd my_rnaseq_project

# Copy pipeline files
cp /path/to/pipeline.py .
cp -r /path/to/utils .

# Create sample list
nano sample_list.txt
# → type your SRA IDs, one per line, save

# Create genome folder
mkdir genome
# → copy genome.fa and annotation.gtf into genome/
```

### Step 2: Run the pipeline

```bash
python pipeline.py --all --threads 8
```

### Step 3: Watch the progress

The pipeline prints color-coded progress:

```
[10:23:01] INFO  ╔══════════════════════════════════════════════════╗
[10:23:01] INFO  ║       NGS RNA-seq Pipeline  v1.0.0               ║
[10:23:01] INFO  ║       Dr. Kartikay Prasad                        ║
[10:23:01] INFO  ╚══════════════════════════════════════════════════╝

[10:23:01] INFO  ============================================================
[10:23:01] INFO  [STEP 1/6] Downloading samples from NCBI SRA
[10:23:01] INFO  ============================================================
[10:23:01] INFO    Loaded 6 samples: SRR001, SRR002, ...
[10:23:01] INFO    Prefetching SRR001...
```

### Step 4: Respond to the DESeq2 prompt

When the pipeline reaches Step 6, it will ask:

```
============================================================
  Sample Grouping for DESeq2
============================================================
  Total samples detected: 10
    1. SRR12345678
    2. SRR12345679
    ...
    10. SRR12345687

  How many are CONTROL samples? 5
  How many are TREATMENT samples? 5

  Control   (5): SRR12345678, SRR12345679, SRR12345680, SRR12345681, SRR12345682
  Treatment (5): SRR12345683, SRR12345684, SRR12345685, SRR12345686, SRR12345687

  Confirm grouping? [yes/no]: yes
```

Type `yes` and press Enter. DESeq2 will run automatically.

### Step 5: Find your results

```bash
ls deseq2/
# deseq2_final_results.csv   ← your main result
# MA_plot.png
# volcano_plot.png
# heatmap.png
```

---

## 6. Running Individual Steps

Run only the step you need — useful if you want to test or if a step fails
and you need to re-run just that part.

```bash
# Download only
python pipeline.py --download --threads 8

# QC only (needs fastq/ folder to exist)
python pipeline.py --qc

# Trim only (needs fastq/ folder)
python pipeline.py --trim --threads 8

# Align only (needs genome/ and trimmed/ or fastq/)
python pipeline.py --align --threads 16

# Count matrix only (needs rsem_results/)
python pipeline.py --counts

# DESeq2 only (needs counts/)
python pipeline.py --deseq2
```

---

## 7. Skipping Steps

```bash
# Skip QC (run everything else)
python pipeline.py --all --skip-qc

# Skip trimming (use raw reads for alignment)
python pipeline.py --all --skip-trim

# Skip both QC and trimming
python pipeline.py --all --skip-qc --skip-trim
```

When should you skip trimming?

- Your reads are already clean from a previous run
- You are using pre-trimmed data from a collaborator

When should you skip QC?

- You have already inspected the FastQC reports and are satisfied
- You want to save time on a re-run

---

## 8. Understanding Each Output File

### `qc/SRR001/SRR001_1_fastqc.html`
Open in any web browser. Shows read quality scores, adapter content, GC content.
Green = good, orange = warning, red = fail. Check this after QC to understand
your data quality before proceeding.

### `trimmed/SRR001_fastp.html`
Fastp trimming report. Shows how many reads were removed, adapter sequences
detected, and quality improvement after trimming.

### `rsem_results/SRR001.genes.results`
Tab-separated file with one row per gene. Key column: `expected_count` — the
raw read count used for DESeq2. Other columns include TPM and FPKM for
normalised comparisons.

### `counts/round_count_matrix_for_deseq2.txt`
The merged count matrix. Rows = genes, columns = samples. Values are
integer read counts. This is the input to DESeq2.

### `deseq2/deseq2_final_results.csv` ⭐

The main result. Open in Excel, R, or Python. Key columns:

| Column | Meaning | What to look for |
|---|---|---|
| `baseMean` | Mean expression | Low values → low-expressed gene |
| `log2FoldChange` | Direction + magnitude | Positive = higher in treated |
| `padj` | Adjusted p-value | **Use this.** < 0.05 = significant |

Filter for significant genes:
```R
res <- read.csv("deseq2/deseq2_final_results.csv")
sig <- res[!is.na(res$padj) & res$padj < 0.05 & abs(res$log2FoldChange) > 1, ]
```

### `deseq2/volcano_plot.png`
X-axis = log2FoldChange, Y-axis = -log10(pvalue). Red dots = upregulated,
blue = downregulated, grey = not significant.

### `deseq2/MA_plot.png`
X-axis = mean expression, Y-axis = log2FoldChange. Shows expression-dependent
bias. Points in red are significant.

### `deseq2/heatmap.png`
Top 50 differentially expressed genes across all samples. Good for visualising
sample clustering and gene expression patterns.

---

## 9. Common Errors and Fixes

| Error | Cause | Fix |
|---|---|---|
| `sample_list.txt not found` | File missing or wrong directory | Run from the project folder containing sample_list.txt |
| `prefetch: command not found` | SRA toolkit not in PATH | Add SRA toolkit bin to PATH |
| `fastqc: command not found` | FastQC not installed | Install FastQC and add to PATH |
| `No .fa file found in genome/` | Genome file missing or wrong extension | Ensure genome.fa is in genome/ folder |
| `No .gtf file found in genome/` | GTF file missing | Ensure annotation.gtf is in genome/ folder |
| `STAR genome index failed` | Insufficient RAM | STAR needs ~30 GB RAM for human genome |
| `DESeq2 error: counts not integers` | Rounding issue | Handled automatically; check round_count_matrix file |
| `Rscript: command not found` | R not installed | Install R and ensure Rscript is in PATH |

---

## 10. Docker: Complete Walkthrough

### Scenario: Running on human RNA-seq data for the first time

```bash
# 1. Create your project
mkdir ~/my_rnaseq && cd ~/my_rnaseq

# 2. Create sample list
cat > sample_list.txt << EOF
SRR12345678
SRR12345679
SRR12345680
SRR12345681
SRR12345682
SRR12345683
EOF

# 3. Download human reference genome (example — hg38 chr22 for testing)
mkdir genome && cd genome
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr22.fa.gz
gunzip chr22.fa.gz && mv chr22.fa genome.fa
wget https://ftp.ensembl.org/pub/release-109/gtf/homo_sapiens/Homo_sapiens.GRCh38.109.gtf.gz
gunzip Homo_sapiens.GRCh38.109.gtf.gz && mv Homo_sapiens.GRCh38.109.gtf annotation.gtf
cd ..

# 4. Pull Docker image
docker pull kartikayprasad/ngs-pipeline:latest

# 5. Run the full pipeline
docker run --rm \
  -v $(pwd):/data \
  kartikayprasad/ngs-pipeline:latest \
  --all --threads 8

# 6. Results are in your local folder (Docker mounts it to /data)
ls deseq2/
```

### Docker tips

```bash
# Increase memory for STAR genome indexing (human genome needs ~30 GB)
docker run --rm --memory=32g \
  -v $(pwd):/data \
  kartikayprasad/ngs-pipeline:latest \
  --align --threads 8

# Run interactively (for troubleshooting)
docker run -it --rm \
  -v $(pwd):/data \
  kartikayprasad/ngs-pipeline:latest \
  /bin/bash

# Check what tools are installed inside
docker run --rm kartikayprasad/ngs-pipeline:latest \
  /bin/bash -c "STAR --version && rsem-calculate-expression --version"
```

---

*Pipeline developed by Dr. Kartikay Prasad — Computational Biologist*  
*GitHub: https://github.com/kartikayprasad*
