# ============================================================
#  Dockerfile — NGS RNA-seq Pipeline
#  Author : Dr. Kartikay Prasad
#  GitHub : https://github.com/kartikayprasad
# ============================================================

FROM ubuntu:22.04

LABEL maintainer="Dr. Kartikay Prasad <kartikayprasad@gmail.com>"
LABEL description="NGS RNA-seq Pipeline: SRA download → FastQC → Fastp → STAR/RSEM → DESeq2"
LABEL version="1.0.0"

# Prevent interactive prompts during apt installs
ENV DEBIAN_FRONTEND=noninteractive
ENV TZ=UTC

# ── System dependencies ───────────────────────────────────────────────────────
RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 \
    python3-pip \
    wget \
    curl \
    unzip \
    git \
    build-essential \
    zlib1g-dev \
    libncurses5-dev \
    libbz2-dev \
    liblzma-dev \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    r-base \
    r-base-dev \
    openjdk-11-jre-headless \
    && rm -rf /var/lib/apt/lists/*

# ── SRA Toolkit ───────────────────────────────────────────────────────────────
RUN wget -q https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.0.10/sratoolkit.3.0.10-ubuntu64.tar.gz \
    && tar -xzf sratoolkit.3.0.10-ubuntu64.tar.gz \
    && mv sratoolkit.3.0.10-ubuntu64 /opt/sratoolkit \
    && rm sratoolkit.3.0.10-ubuntu64.tar.gz
ENV PATH="/opt/sratoolkit/bin:${PATH}"

# ── FastQC ────────────────────────────────────────────────────────────────────
RUN wget -q https://www.bioinformatics.babraham.ac.uk/projects/fastqc/fastqc_v0.12.1.zip \
    && unzip -q fastqc_v0.12.1.zip \
    && mv FastQC /opt/fastqc \
    && chmod +x /opt/fastqc/fastqc \
    && rm fastqc_v0.12.1.zip
ENV PATH="/opt/fastqc:${PATH}"

# ── Fastp ─────────────────────────────────────────────────────────────────────
RUN wget -q https://github.com/OpenGene/fastp/releases/download/v0.23.4/fastp \
    -O /usr/local/bin/fastp \
    && chmod +x /usr/local/bin/fastp

# ── STAR ──────────────────────────────────────────────────────────────────────
RUN wget -q https://github.com/alexdobin/STAR/releases/download/2.7.11a/STAR_2.7.11a.zip \
    && unzip -q STAR_2.7.11a.zip \
    && mv STAR_2.7.11a/Linux_x86_64_static/STAR /usr/local/bin/STAR \
    && rm -rf STAR_2.7.11a*

# ── RSEM ──────────────────────────────────────────────────────────────────────
RUN wget -q https://github.com/deweylab/RSEM/archive/refs/tags/v1.3.3.tar.gz \
    && tar -xzf v1.3.3.tar.gz \
    && cd RSEM-1.3.3 && make -j4 && make install \
    && cd .. && rm -rf RSEM-1.3.3 v1.3.3.tar.gz

# ── R packages (DESeq2, ggplot2, pheatmap) ────────────────────────────────────
RUN Rscript -e "\
    install.packages(c('ggplot2', 'pheatmap', 'BiocManager'), \
                     repos='https://cloud.r-project.org', quiet=TRUE); \
    BiocManager::install(c('DESeq2'), ask=FALSE, quiet=TRUE)"

# ── Python dependencies ───────────────────────────────────────────────────────
COPY requirements.txt /tmp/requirements.txt
RUN pip3 install --no-cache-dir -r /tmp/requirements.txt

# ── Copy pipeline ─────────────────────────────────────────────────────────────
WORKDIR /pipeline
COPY pipeline.py .
COPY utils/ utils/

# ── Default volumes and entrypoint ───────────────────────────────────────────
VOLUME ["/data"]
WORKDIR /data

ENTRYPOINT ["python3", "/pipeline/pipeline.py"]
CMD ["--help"]
