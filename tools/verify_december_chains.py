#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Prove the terms and check both boundaries of December's CC16–20 records."""

import argparse
import csv
import subprocess
import sys
from collections import Counter
from pathlib import Path


def load(path):
    with path.open(encoding="ascii", newline="") as stream:
        rows = csv.DictReader(stream, strict=True)
        if not rows.fieldnames or len(set(rows.fieldnames)) != len(rows.fieldnames):
            raise ValueError("Missing or repeated column name")
        highlights = "largest_exact_start" in rows.fieldnames
        if highlights == ("starting_prime" in rows.fieldnames):
            raise ValueError("Expected one starting-prime column")
        chains = []
        for row in rows:
            if None in row or None in row.values():
                raise ValueError(f"Bad column count on line {rows.line_num}")
            length, kind = int(row["length"]), int(row["kind"])
            value = row.get("largest_exact_start", row.get("starting_prime"))
            if not (16 <= length <= 20 and kind in (1, 2)):
                raise ValueError(f"Bad group on line {rows.line_num}")
            if not value or not value.isdecimal() or len(value) != int(row["digits"]):
                raise ValueError(f"Bad start on line {rows.line_num}")
            chains.append((length, kind, int(value)))
    return chains, highlights


def prove(batch):
    # GP reads only the integers computed here. Check output even after a zero exit.
    tests = []
    for length, kind, root in batch:
        sign = 1 if kind == 1 else -1
        if root <= 3 or root % 2 == 0:
            raise ValueError(f"Invalid starting prime {root}")
        tests.append(((root - sign) // 2, 0))
        p = root
        for _ in range(length):
            tests.append((p, 1))
            p = 2 * p + sign
        tests.append((p, 0))
    answers = subprocess.run(
        ["gp", "-fq"],
        input="".join(f"print(isprime({p}))\n" for p, _ in tests),
        capture_output=True,
        text=True,
        timeout=180,
    )
    lines = answers.stdout.splitlines()
    if answers.returncode or answers.stderr.strip() or len(lines) != len(tests):
        raise ValueError(
            f"PARI/GP did not return a complete result. {answers.stderr.strip()}"
        )
    for (p, expected), actual in zip(tests, lines):
        if actual != str(expected):
            raise ValueError(f"isprime({p}) returned {actual}, expected {expected}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "csv", type=Path, help="CC-2026-12-records.csv or CC-2026-12.csv"
    )
    args = parser.parse_args()
    chains, highlights = load(args.csv)
    groups = Counter((length, kind) for length, kind, _ in chains)
    expected = {(length, k): 1 for length in range(16, 21) for k in (1, 2)}
    if not highlights:
        for i, count in enumerate([(723, 875), (119, 151), (34, 31), (2, 1), (2, 1)]):
            for k, n in enumerate(count, 1):
                expected[16 + i, k] = n
    if groups != expected or len({(k, p) for _, k, p in chains}) != len(chains):
        raise ValueError("Incomplete or duplicate groups")
    for start in range(0, len(chains), 100):
        prove(chains[start : start + 100])
    n = len(chains)
    terms = sum(length for length, _, _ in chains)
    print(
        f"Verified {n:,} chains, {terms:,} prime terms and {2 * n:,} composite boundaries."
    )


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, csv.Error, subprocess.TimeoutExpired) as exc:
        sys.exit(f"Verification failed. {exc}")
