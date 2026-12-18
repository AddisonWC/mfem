#!/usr/bin/env python3
"""Format the optional filled-cantilever stress study.

Usage: cantilever_table.py results.csv > cantilever_table.tex
"""
import sys
from inclusion_table import main


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
