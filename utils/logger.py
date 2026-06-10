"""
================================================================================
  utils/logger.py
  Author : Dr. Kartikay Prasad
  Part of NGS RNA-seq Pipeline
================================================================================
"""

import logging
import sys


class ColorFormatter(logging.Formatter):
    """Colored terminal logging formatter."""
    COLORS = {
        logging.DEBUG:    "\033[36m",   # cyan
        logging.INFO:     "\033[32m",   # green
        logging.WARNING:  "\033[33m",   # yellow
        logging.ERROR:    "\033[31m",   # red
        logging.CRITICAL: "\033[35m",   # magenta
    }
    RESET = "\033[0m"

    def format(self, record):
        color = self.COLORS.get(record.levelno, self.RESET)
        record.levelname = f"{color}{record.levelname}{self.RESET}"
        return super().format(record)


def get_logger(name: str) -> logging.Logger:
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)

    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(
        ColorFormatter("[%(asctime)s] %(levelname)s  %(message)s",
                       datefmt="%H:%M:%S")
    )
    logger.addHandler(handler)
    return logger
