#!/usr/bin/env python3
# Copyright (c) 2026 Nenad Mićić
# SPDX-License-Identifier: Apache-2.0
"""Verify the two first-kind CC18s in the 19 March 2026 gzip with PARI/GP."""

import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path
import subprocess
import sys


SHA256 = "eb52d19ed39acb1c3eb0e10e9918cd5cf2cdc518184a9d73ea3169d5d5c18a44"
ROOTS = [106103983461039119546815109, 214325014495971624590189129]


def read_roots(path):
    # Check the precise compressed bytes before decompressing or invoking GP.
    with path.open("rb") as source:
        payload = source.read(19_218_777 + 1)
    if hashlib.sha256(payload).hexdigest() != SHA256:
        raise ValueError("SHA-256 mismatch. Use the original 19 March 2026 .csv.gz")

    with gzip.open(io.BytesIO(payload), "rt", encoding="ascii", newline="") as stream:
        rows = csv.reader(stream, strict=True)
        if next(rows, None) != ["cc", "root_hex", "digits", "bits"]:
            raise ValueError("unexpected CSV header")
        roots = sorted(int(p, 16) for cc, p, _, _ in rows if cc == "18")
    if roots != ROOTS:
        raise ValueError("expected exactly the two published CC18 roots")
    return roots


def verify(root):
    # A maximal first-kind chain must also stop in both directions.
    terms = [(root - 1) // 2]
    p = root
    for _ in range(18):
        terms.append(p)
        p = 2 * p + 1
    terms.append(p)

    # Pass only computed integers to GP. Disable user startup files with -f.
    program = "".join(f"print(isprime({n}))\n" for n in terms)
    result = subprocess.run(
        ["gp", "-fq"], input=program, text=True, capture_output=True, timeout=60
    )
    # GP can report errors while exiting successfully. Check every answer.
    if result.returncode or result.stderr.strip():
        raise ValueError(f"gp exited {result.returncode} {result.stderr.strip()}")
    if result.stdout.splitlines() != ["0"] + ["1"] * 18 + ["0"]:
        raise ValueError(
            f"unexpected isprime results for root {root}: {result.stdout!r}"
        )
    print(f"CC18 {root} OK (18 primes, composite boundaries {terms[0]} and {p})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "snapshot", nargs="?", type=Path, help="original .csv.gz snapshot"
    )
    source.add_argument(
        "--roots-only",
        action="store_true",
        help="prove the two known starts without checking archive membership",
    )
    args = parser.parse_args()
    try:
        for root in ROOTS if args.roots_only else read_roots(args.snapshot):
            verify(root)
    except (OSError, ValueError, csv.Error, subprocess.TimeoutExpired) as error:
        sys.exit(f"Verification failed: {error}")
    print("Verified both CC18s. 36 primes and 4 composite boundaries.")


if __name__ == "__main__":
    main()
