#!/usr/bin/env python3
"""
================================================================================
  NGS RNA-seq Pipeline
  Author  : Dr. Kartikay Prasad
  Email   : kartikayprasad@gmail.com
  GitHub  : https://github.com/kartikayprasad
  Version : 1.0.0
  License : MIT

  Description:
      A modular, end-to-end RNA-seq pipeline that takes SRA accession IDs
      and produces a DESeq2-ready differential expression results table.

      Steps:
          1. Download raw reads from NCBI SRA (prefetch + fasterq-dump)
          2. Quality control (FastQC + auto-parse zip reports)
          3. Adaptive trimming per sample (Fastp)
          4. Genome indexing + alignment + quantification (STAR + RSEM)
          5. Count matrix generation from RSEM results
          6. Differential expression analysis (DESeq2 via R script)

  Usage:
      python pipeline.py --all                  # run full pipeline
      python pipeline.py --download             # only download
      python pipeline.py --qc                   # only QC
      python pipeline.py --trim                 # only trim
      python pipeline.py --align                # only align
      python pipeline.py --counts               # only build count matrix
      python pipeline.py --deseq2               # only run DESeq2
      python pipeline.py --all --skip-trim      # skip trimming step
      python pipeline.py --all --skip-qc        # skip QC step
      python pipeline.py --help                 # show help

================================================================================
"""

import argparse
import os
import sys
import subprocess
import logging
from pathlib import Path

from utils.logger import get_logger
from utils.validator import validate_step
from utils.fastqc_parser import parse_fastqc_results

# ── Globals ──────────────────────────────────────────────────────────────────
BASE_DIR       = Path(os.getcwd())
GENOME_DIR     = BASE_DIR / "genome"
STAR_INDEX_DIR = GENOME_DIR / "star_index"
RSEM_REF_DIR   = GENOME_DIR / "rsem_ref"
FASTQ_DIR      = BASE_DIR / "fastq"
QC_DIR         = BASE_DIR / "qc"
TRIMMED_DIR    = BASE_DIR / "trimmed"
RSEM_DIR       = BASE_DIR / "rsem_results"
COUNTS_DIR     = BASE_DIR / "counts"
DESEQ2_DIR     = BASE_DIR / "deseq2"
SAMPLE_LIST    = BASE_DIR / "sample_list.txt"

log = get_logger("NGS-Pipeline")


# ── Helpers ───────────────────────────────────────────────────────────────────

def run(cmd: str, step_name: str) -> None:
    """Run a shell command, logging output. Exits on failure."""
    log.info(f"  Running: {cmd}")
    result = subprocess.run(cmd, shell=True, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        log.error(f"Command failed in [{step_name}]:\n{result.stdout}")
        sys.exit(1)
    log.debug(result.stdout)


def load_samples() -> list:
    """Read SRA accession IDs from sample_list.txt."""
    if not SAMPLE_LIST.exists():
        log.error("sample_list.txt not found in the working directory.")
        sys.exit(1)
    samples = [line.strip() for line in SAMPLE_LIST.read_text().splitlines()
               if line.strip() and not line.startswith("#")]
    log.info(f"  Loaded {len(samples)} samples: {', '.join(samples)}")
    return samples


def ask_group_info(samples: list) -> tuple:
    """Interactively ask user how many samples are control vs treated."""
    print("\n" + "="*60)
    print("  Sample Grouping for DESeq2")
    print("="*60)
    print(f"  Total samples detected: {len(samples)}")
    for i, s in enumerate(samples, 1):
        print(f"    {i}. {s}")
    print()

    while True:
        try:
            n_ctrl = int(input("  How many are CONTROL samples? "))
            n_trt  = int(input("  How many are TREATMENT samples? "))
            if n_ctrl + n_trt != len(samples):
                print(f"  ⚠  {n_ctrl} + {n_trt} = {n_ctrl+n_trt}, "
                      f"but you have {len(samples)} samples. Try again.")
                continue
            break
        except ValueError:
            print("  Please enter a valid integer.")

    ctrl_samples = samples[:n_ctrl]
    trt_samples  = samples[n_ctrl:]

    print(f"\n  Control   ({n_ctrl}): {', '.join(ctrl_samples)}")
    print(f"  Treatment ({n_trt}): {', '.join(trt_samples)}")
    confirm = input("\n  Confirm grouping? [yes/no]: ").strip().lower()
    if confirm != "yes":
        log.info("Grouping not confirmed. Exiting.")
        sys.exit(0)
    return ctrl_samples, trt_samples


# ── Step 1 : Download ─────────────────────────────────────────────────────────

def step_download(args):
    log.info("=" * 60)
    log.info("[STEP 1/6] Downloading samples from NCBI SRA")
    log.info("=" * 60)
    validate_step("download", BASE_DIR)
    samples = load_samples()
    FASTQ_DIR.mkdir(exist_ok=True)

    for srr in samples:
        out = FASTQ_DIR / srr
        if out.exists() and any(out.iterdir()):
            log.info(f"  {srr} already downloaded, skipping.")
            continue
        out.mkdir(exist_ok=True)
        log.info(f"  Prefetching {srr}...")
        run(f"prefetch {srr} --output-directory {FASTQ_DIR}", "download")
        log.info(f"  Converting {srr} to FASTQ...")
        run(f"fasterq-dump {FASTQ_DIR}/{srr} --outdir {FASTQ_DIR}/{srr} "
            f"--threads {args.threads} --split-files", "download")

    log.info("  ✓  Download complete.\n")


# ── Step 2 : QC ───────────────────────────────────────────────────────────────

def step_qc(args):
    log.info("=" * 60)
    log.info("[STEP 2/6] Running FastQC quality control")
    log.info("=" * 60)
    validate_step("qc", FASTQ_DIR)
    samples = load_samples()
    QC_DIR.mkdir(exist_ok=True)

    for srr in samples:
        fq1 = FASTQ_DIR / srr / f"{srr}_1.fastq"
        fq2 = FASTQ_DIR / srr / f"{srr}_2.fastq"
        out = QC_DIR / srr
        out.mkdir(exist_ok=True)
        log.info(f"  FastQC on {srr}...")
        run(f"fastqc -o {out} -f fastq -t {args.threads} {fq1} {fq2}", "qc")

    log.info("  ✓  FastQC complete.\n")


# ── Step 3 : Trim ─────────────────────────────────────────────────────────────

def step_trim(args):
    log.info("=" * 60)
    log.info("[STEP 3/6] Adaptive trimming with Fastp")
    log.info("=" * 60)
    validate_step("trim", FASTQ_DIR)
    samples = load_samples()
    TRIMMED_DIR.mkdir(exist_ok=True)

    # Parse FastQC results if available (for logging/report purposes)
    qc_params = {}
    if QC_DIR.exists():
        log.info("  Parsing FastQC reports to detect per-sample quality...")
        qc_params = parse_fastqc_results(QC_DIR, samples)

    for srr in samples:
        fq1 = FASTQ_DIR / srr / f"{srr}_1.fastq"
        fq2 = FASTQ_DIR / srr / f"{srr}_2.fastq"
        out1 = TRIMMED_DIR / f"{srr}_1_trimmed.fastq"
        out2 = TRIMMED_DIR / f"{srr}_2_trimmed.fastq"
        json_report = TRIMMED_DIR / f"{srr}_fastp.json"
        html_report = TRIMMED_DIR / f"{srr}_fastp.html"

        if srr in qc_params:
            p = qc_params[srr]
            log.info(f"  {srr}: quality_phred={p.get('quality_phred', 20)}, "
                     f"headcrop={p.get('trim_front', 0)}")

        log.info(f"  Trimming {srr}...")
        run(
            f"fastp "
            f"--in1 {fq1} --in2 {fq2} "
            f"--out1 {out1} --out2 {out2} "
            f"--json {json_report} --html {html_report} "
            f"--thread {args.threads} "
            f"--detect_adapter_for_pe "     # auto-detect adapters
            f"--qualified_quality_phred 20 "
            f"--length_required 50 "
            f"--correction "               # overlap-based error correction
            f"--overrepresentation_analysis",
            "trim"
        )

    log.info("  ✓  Trimming complete.\n")


# ── Step 4 : Align ────────────────────────────────────────────────────────────

def step_align(args):
    log.info("=" * 60)
    log.info("[STEP 4/6] Genome indexing + STAR/RSEM alignment")
    log.info("=" * 60)
    validate_step("align", GENOME_DIR)
    samples = load_samples()

    # Locate genome files
    fa_files  = list(GENOME_DIR.glob("*.fa")) + list(GENOME_DIR.glob("*.fasta"))
    gtf_files = list(GENOME_DIR.glob("*.gtf"))
    if not fa_files:
        log.error("No .fa/.fasta genome file found in genome/")
        sys.exit(1)
    if not gtf_files:
        log.error("No .gtf annotation file found in genome/")
        sys.exit(1)
    genome_fa  = fa_files[0]
    genome_gtf = gtf_files[0]
    log.info(f"  Genome : {genome_fa.name}")
    log.info(f"  GTF    : {genome_gtf.name}")

    # Build STAR index if not present
    STAR_INDEX_DIR.mkdir(parents=True, exist_ok=True)
    if not any(STAR_INDEX_DIR.iterdir()):
        log.info("  Building STAR genome index (this may take a while)...")
        run(
            f"STAR --runMode genomeGenerate "
            f"--genomeDir {STAR_INDEX_DIR} "
            f"--genomeFastaFiles {genome_fa} "
            f"--sjdbGTFfile {genome_gtf} "
            f"--runThreadN {args.threads}",
            "align-index"
        )
    else:
        log.info("  STAR index already exists, skipping index build.")

    # Build RSEM reference if not present
    RSEM_REF_DIR.mkdir(parents=True, exist_ok=True)
    rsem_ref_prefix = RSEM_REF_DIR / "rsem_ref"
    if not any(RSEM_REF_DIR.iterdir()):
        log.info("  Preparing RSEM reference...")
        run(
            f"rsem-prepare-reference --gtf {genome_gtf} "
            f"--star --star-path $(which STAR) "
            f"{genome_fa} {rsem_ref_prefix}",
            "align-rsem-ref"
        )
    else:
        log.info("  RSEM reference already exists, skipping.")

    # Align each sample individually
    RSEM_DIR.mkdir(exist_ok=True)
    input_dir = TRIMMED_DIR if TRIMMED_DIR.exists() else FASTQ_DIR

    for srr in samples:
        out_prefix = RSEM_DIR / srr
        if (RSEM_DIR / f"{srr}.genes.results").exists():
            log.info(f"  {srr} already aligned, skipping.")
            continue

        if input_dir == TRIMMED_DIR:
            fq1 = TRIMMED_DIR / f"{srr}_1_trimmed.fastq"
            fq2 = TRIMMED_DIR / f"{srr}_2_trimmed.fastq"
        else:
            fq1 = FASTQ_DIR / srr / f"{srr}_1.fastq"
            fq2 = FASTQ_DIR / srr / f"{srr}_2.fastq"

        log.info(f"  Aligning {srr} with STAR + RSEM...")
        run(
            f"rsem-calculate-expression "
            f"--paired-end "
            f"--star "
            f"--star-path $(which STAR) "
            f"--star-gzipped-read-file "
            f"--num-threads {args.threads} "
            f"--star-output-genome-bam "
            f"--no-bam-output "
            f"{fq1} {fq2} "
            f"{rsem_ref_prefix} "
            f"{out_prefix}",
            "align"
        )

    log.info("  ✓  Alignment and quantification complete.\n")


# ── Step 5 : Count Matrix ─────────────────────────────────────────────────────

def step_counts(args):
    log.info("=" * 60)
    log.info("[STEP 5/6] Building count matrix from RSEM results")
    log.info("=" * 60)
    validate_step("counts", RSEM_DIR)
    samples = load_samples()
    COUNTS_DIR.mkdir(exist_ok=True)

    count_files = []
    for srr in samples:
        result_file = RSEM_DIR / f"{srr}.genes.results"
        if not result_file.exists():
            log.error(f"  Missing: {result_file}. Run --align first.")
            sys.exit(1)
        # Extract expected_count column (col 5) per sample
        out_file = COUNTS_DIR / f"{srr}_gene_counts.txt"
        run(f"cut -f5 {result_file} > {out_file}", "counts")
        count_files.append(out_file)

    # Merge all samples into one matrix
    joined = COUNTS_DIR / "count_matrix.txt"
    run(f"paste {' '.join(str(f) for f in count_files)} > {joined}", "counts")

    # Write header
    header = COUNTS_DIR / "header.txt"
    header.write_text("\t".join(samples) + "\n")

    # Round floats to integers and compute row sums (DESeq2 needs integers)
    rounded = COUNTS_DIR / "round_count_matrix_for_deseq2.txt"
    log.info("  Rounding float counts to integers for DESeq2...")
    with open(joined) as fin, open(rounded, "w") as fout:
        for line in fin:
            parts = line.strip().split("\t")
            if "expected_count" in line:
                fout.write(line)
            else:
                rounded_vals = [round(float(v)) for v in parts]
                row_sum = sum(rounded_vals)
                fout.write("\t".join(map(str, rounded_vals)) + f"\t{row_sum}\n")

    log.info(f"  ✓  Count matrix: {rounded}")
    log.info("  ✓  Count matrix complete.\n")


# ── Step 6 : DESeq2 ───────────────────────────────────────────────────────────

def step_deseq2(args):
    log.info("=" * 60)
    log.info("[STEP 6/6] Running DESeq2 differential expression analysis")
    log.info("=" * 60)
    validate_step("deseq2", COUNTS_DIR)
    samples = load_samples()
    ctrl_samples, trt_samples = ask_group_info(samples)
    DESEQ2_DIR.mkdir(exist_ok=True)

    count_matrix = COUNTS_DIR / "round_count_matrix_for_deseq2.txt"
    metadata_file = DESEQ2_DIR / "metadata.csv"

    # Write metadata CSV for R
    with open(metadata_file, "w") as f:
        f.write("sample,condition\n")
        for s in ctrl_samples:
            f.write(f"{s},control\n")
        for s in trt_samples:
            f.write(f"{s},treated\n")

    # Write the R script dynamically
    r_script = DESEQ2_DIR / "run_deseq2.R"
    r_code = f"""
# ============================================================
#  DESeq2 Analysis — generated by NGS Pipeline
#  Author: Dr. Kartikay Prasad
# ============================================================
library(DESeq2)
library(ggplot2)

count_file    <- "{count_matrix}"
metadata_file <- "{metadata_file}"
out_dir       <- "{DESEQ2_DIR}"

counts   <- read.table(count_file, header=TRUE, row.names=1, sep="\\t", check.names=FALSE)
metadata <- read.csv(metadata_file, row.names=1)

# Ensure column order matches metadata row order
counts <- counts[, rownames(metadata)]

dds <- DESeqDataSetFromMatrix(countData = round(counts),
                               colData   = metadata,
                               design    = ~ condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "treated", "control"))
res <- res[order(res$padj), ]

# Save full results
write.csv(as.data.frame(res), file.path(out_dir, "deseq2_final_results.csv"))

# MA plot
png(file.path(out_dir, "MA_plot.png"), width=800, height=600)
plotMA(res, main="MA Plot", ylim=c(-5,5)); dev.off()

# Volcano plot
res_df <- as.data.frame(res)
res_df$significance <- "Not significant"
res_df$significance[res_df$padj < 0.05 & res_df$log2FoldChange >  1] <- "Up-regulated"
res_df$significance[res_df$padj < 0.05 & res_df$log2FoldChange < -1] <- "Down-regulated"

p <- ggplot(res_df, aes(x=log2FoldChange, y=-log10(pvalue), color=significance)) +
  geom_point(alpha=0.6, size=1.2) +
  scale_color_manual(values=c("Not significant"="grey70",
                               "Up-regulated"="#D85A30",
                               "Down-regulated"="#185FA5")) +
  theme_classic() +
  labs(title="Volcano Plot", x="log2 Fold Change", y="-log10(p-value)")
ggsave(file.path(out_dir, "volcano_plot.png"), p, width=8, height=6, dpi=150)

# Heatmap (top 50 DE genes)
library(pheatmap)
sig_genes <- rownames(res_df[!is.na(res_df$padj) & res_df$padj < 0.05, ])[1:50]
vsd       <- vst(dds, blind=FALSE)
mat       <- assay(vsd)[sig_genes, ]
mat       <- mat - rowMeans(mat)
png(file.path(out_dir, "heatmap.png"), width=900, height=800)
pheatmap(mat, annotation_col=metadata, show_rownames=FALSE,
         main="Top 50 DE Genes Heatmap"); dev.off()

cat("\\n✓ DESeq2 analysis complete.\\n")
cat("  Results saved to:", out_dir, "\\n")
"""
    r_script.write_text(r_code)

    log.info("  Running R DESeq2 script...")
    run(f"Rscript {r_script}", "deseq2")
    log.info("  ✓  DESeq2 complete.\n")
    log.info(f"  ⭐ Final results: {DESEQ2_DIR / 'deseq2_final_results.csv'}")


# ── Argument Parser ───────────────────────────────────────────────────────────

def build_parser():
    parser = argparse.ArgumentParser(
        prog="pipeline.py",
        description=(
            "NGS RNA-seq Pipeline by Dr. Kartikay Prasad\n"
            "From SRA accession IDs to DESeq2 differential expression results."
        ),
        formatter_class=argparse.RawTextHelpFormatter
    )
    steps = parser.add_argument_group("Steps (pick one or more, or --all)")
    steps.add_argument("--all",      action="store_true", help="Run complete pipeline")
    steps.add_argument("--download", action="store_true", help="Download from NCBI SRA")
    steps.add_argument("--qc",       action="store_true", help="Run FastQC")
    steps.add_argument("--trim",     action="store_true", help="Run Fastp trimming")
    steps.add_argument("--align",    action="store_true", help="STAR index + RSEM alignment")
    steps.add_argument("--counts",   action="store_true", help="Build count matrix")
    steps.add_argument("--deseq2",   action="store_true", help="Run DESeq2")

    skip = parser.add_argument_group("Skip flags")
    skip.add_argument("--skip-qc",   action="store_true", help="Skip QC step")
    skip.add_argument("--skip-trim", action="store_true", help="Skip trimming step")

    opts = parser.add_argument_group("Options")
    opts.add_argument("--threads", type=int, default=4,
                      help="CPU threads to use (default: 4)")
    opts.add_argument("--verbose", action="store_true",
                      help="Enable verbose/debug logging")
    return parser


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    parser = build_parser()
    args   = parser.parse_args()

    if args.verbose:
        log.setLevel(logging.DEBUG)

    if not any([args.all, args.download, args.qc, args.trim,
                args.align, args.counts, args.deseq2]):
        parser.print_help()
        sys.exit(0)

    log.info("")
    log.info("╔══════════════════════════════════════════════════╗")
    log.info("║       NGS RNA-seq Pipeline  v1.0.0               ║")
    log.info("║       Dr. Kartikay Prasad                        ║")
    log.info("╚══════════════════════════════════════════════════╝")
    log.info("")

    if args.all or args.download:
        step_download(args)

    if (args.all or args.qc) and not args.skip_qc:
        step_qc(args)
    elif args.skip_qc:
        log.info("[STEP 2/6] FastQC — SKIPPED (--skip-qc)")

    if (args.all or args.trim) and not args.skip_trim:
        step_trim(args)
    elif args.skip_trim:
        log.info("[STEP 3/6] Trimming — SKIPPED (--skip-trim)")

    if args.all or args.align:
        step_align(args)

    if args.all or args.counts:
        step_counts(args)

    if args.all or args.deseq2:
        step_deseq2(args)

    log.info("")
    log.info("Pipeline finished successfully.")


if __name__ == "__main__":
    main()
