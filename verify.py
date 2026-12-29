#!/usr/bin/env python3
"""Reproduce the calculations using only the Python 3.10+ standard library."""
import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SCRIPTS = (
    "critical_series", "quartic", "tilt", "realization",
    "null_gradient", "gradients", "converse", "cosmological",
    "exterior_algebra", "scales", "black_holes", "dilaton",
)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=["b"], help="compatible with the joint archive")
    parser.parse_args()
    if sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10 or later.")
    for script in SCRIPTS:
        print(f"\nChecking {script}", flush=True)
        subprocess.run([sys.executable, "-EB", str(HERE/"checks"/(script + ".py"))],
                       check=True, cwd=HERE)
    print(f"All {len(SCRIPTS)} checks passed.")

if __name__ == "__main__":
    main()
