#!/usr/bin/env python3

'''
Every time we sync with upstream MP-SPDZ fork, git brings in any new files
committed to MP-SPDZ/Programs/Source. These files are often irrelevant
and clutter the directory. This script implements a program whitelist that only
keeps files listed in ALLOWED_FILES.

Please keep ALLOWED_FILES up to date if you use this script...
'''

import argparse
import subprocess
from pathlib import Path

SOURCE_DIR = Path(__file__).resolve().parents[1] / "Programs" / "Source"

# Paths are relative to SOURCE_DIR.
# Please keep in alphabetical order
# Please keep updated
ALLOWED_FILES = {
    "lrpss.py",
    "lrss_key_gen.py",
    "lrss.py",
    "robust_lrpss.py",
    "robust_lrss.py",
    "robust_lrss_key_gen.py",
    "shamir.py",
    "shamir_key_gen.py",
    "shamir_pss.py",
    "share_io.py",
    "tutorial.mpc",
    "utils.py",
}

for path in SOURCE_DIR.rglob("*"):
    if path.is_file() and path.relative_to(SOURCE_DIR).as_posix() not in ALLOWED_FILES:
        print(f"Deleting {path}")
        path.unlink()
