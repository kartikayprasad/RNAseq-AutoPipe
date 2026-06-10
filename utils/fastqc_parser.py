"""
================================================================================
  utils/fastqc_parser.py
  Author : Dr. Kartikay Prasad
  Part of NGS RNA-seq Pipeline

  Parses FastQC zip output files to extract per-sample quality metrics.
  Used to adaptively configure Fastp trimming parameters per sample.
================================================================================
"""

import zipfile
import re
from pathlib import Path
from utils.logger import get_logger

log = get_logger("FastQC-Parser")


def parse_fastqc_zip(zip_path: Path) -> dict:
    """
    Parse a single FastQC zip file and return quality metrics as a dict.

    Returns keys:
        quality_phred  : int — quality floor (20 if PASS/WARN, 15 if FAIL)
        trim_front     : int — bases to remove from start (HEADCROP)
        adapter_found  : bool
        min_length     : int — recommended minimum read length after trimming
    """
    params = {
        "quality_phred": 20,
        "trim_front":    0,
        "adapter_found": False,
        "min_length":    50,
    }

    try:
        with zipfile.ZipFile(zip_path) as zf:
            data_file = [n for n in zf.namelist() if n.endswith("fastqc_data.txt")]
            if not data_file:
                return params

            content = zf.read(data_file[0]).decode("utf-8")
            sections = content.split(">>")

            for section in sections:
                lines = section.strip().splitlines()
                if not lines:
                    continue
                header = lines[0]

                # Per-base sequence quality
                if "Per base sequence quality" in header:
                    status = header.split("\t")[-1].strip() if "\t" in header else "pass"
                    if status.lower() == "fail":
                        params["quality_phred"] = 15

                    # Find where quality first drops below 28
                    for line in lines[1:]:
                        if line.startswith("#"):
                            continue
                        parts = line.split("\t")
                        if len(parts) >= 2:
                            try:
                                pos   = parts[0]
                                mean  = float(parts[1])
                                if mean < 28 and "-" not in pos:
                                    base_pos = int(pos)
                                    if base_pos < 15:
                                        params["trim_front"] = base_pos
                                    break
                            except ValueError:
                                continue

                # Adapter content
                if "Adapter Content" in header:
                    status = header.split("\t")[-1].strip() if "\t" in header else "pass"
                    if status.lower() in ("warn", "fail"):
                        params["adapter_found"] = True

                # Per sequence quality scores
                if "Per sequence quality scores" in header:
                    status = header.split("\t")[-1].strip() if "\t" in header else "pass"
                    if status.lower() == "fail":
                        params["min_length"] = 36

    except Exception as exc:
        log.warning(f"  Could not parse {zip_path.name}: {exc}")

    return params


def parse_fastqc_results(qc_dir: Path, samples: list) -> dict:
    """
    Parse FastQC output for all samples.

    Returns:
        dict mapping sample_id -> quality param dict
    """
    results = {}
    for srr in samples:
        sample_dir = qc_dir / srr
        if not sample_dir.exists():
            continue

        # FastQC produces one zip per read (R1 and R2)
        zips = list(sample_dir.glob("*.zip"))
        if not zips:
            continue

        merged = {
            "quality_phred": 20,
            "trim_front":    0,
            "adapter_found": False,
            "min_length":    50,
        }
        for z in zips:
            p = parse_fastqc_zip(z)
            # Take the more conservative value across R1 and R2
            merged["quality_phred"] = min(merged["quality_phred"], p["quality_phred"])
            merged["trim_front"]    = max(merged["trim_front"],    p["trim_front"])
            merged["adapter_found"] = merged["adapter_found"] or p["adapter_found"]
            merged["min_length"]    = min(merged["min_length"],    p["min_length"])

        results[srr] = merged
        log.info(f"  {srr}: phred_floor={merged['quality_phred']}, "
                 f"trim_front={merged['trim_front']}, "
                 f"adapter={merged['adapter_found']}")

    return results
