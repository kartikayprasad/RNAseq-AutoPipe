"""
================================================================================
  utils/validator.py
  Author : Dr. Kartikay Prasad
  Part of NGS RNA-seq Pipeline

  Validates that required files and folders exist before each step runs.
================================================================================
"""

import sys
from pathlib import Path
from utils.logger import get_logger

log = get_logger("Validator")


REQUIREMENTS = {
    "download": {
        "files": ["sample_list.txt"],
        "msg":   "sample_list.txt must be present in the working directory."
    },
    "qc": {
        "dirs": ["fastq"],
        "msg":  "fastq/ folder not found. Run --download first."
    },
    "trim": {
        "dirs": ["fastq"],
        "msg":  "fastq/ folder not found. Run --download first."
    },
    "align": {
        "dirs": ["genome"],
        "msg":  "genome/ folder not found. Place genome.fa and annotation.gtf inside it."
    },
    "counts": {
        "dirs": ["rsem_results"],
        "msg":  "rsem_results/ folder not found. Run --align first."
    },
    "deseq2": {
        "dirs": ["counts"],
        "msg":  "counts/ folder not found. Run --counts first."
    },
}


def validate_step(step: str, base_or_path: Path) -> None:
    """Check that all required files/folders exist for a given step."""
    req = REQUIREMENTS.get(step, {})
    base = Path(base_or_path).parent if base_or_path.is_file() else Path(base_or_path)

    for fname in req.get("files", []):
        if not (base / fname).exists():
            log.error(req["msg"])
            sys.exit(1)

    for dname in req.get("dirs", []):
        candidate = base / dname
        # Allow absolute path (already correct) or relative
        if not candidate.exists() and not base_or_path.exists():
            log.error(req["msg"])
            sys.exit(1)
