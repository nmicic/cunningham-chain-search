"""Refresh the embedded December aggregates from the two neighboring CSVs."""
import argparse
import csv
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
BITS = ["0_79", "80_84", "85_86", "87_87", "88_88", "89_89", "90_90", "91_99", "100_999"]
PRIMES = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]
DAYS = [f"2026-12-{day}" for day in range(22, 31)]


def rows(filename):
    with (HERE / filename).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def data():
    groups = []
    for row in rows("cc10-statistics.csv"):
        if row["dataset"] != "2026-12-maximal":
            continue

        def values(prefix, keys):
            return [int(row[f"{prefix}_{key}"]) for key in keys]

        length, kind, n = map(int, (row["length"], row["kind"], row["count"]))
        bits = values("bits", BITS)
        days = values("day", DAYS)
        multiples = values("first_19_term", range(11, 19))
        factors = values("divisible", PRIMES)
        msg = f"Inconsistent counts for CC{length}, kind {kind}"
        require(0 < n == sum(bits) == sum(days), msg)
        require(all(0 <= v <= n for v in bits + days + multiples + factors), msg)
        require(sum(multiples) + factors[PRIMES.index(19)] == n, msg)
        require(not any(multiples[:length-10]), msg)
        require(all(factors[PRIMES.index(q)] == n for q in (3, 5, 11)), msg)
        groups.append(dict(length=length, kind=kind, n=n, bits=bits, days=days,
                           factors=factors, multiples=multiples))
    index = {(g["length"], g["kind"]): g["n"] for g in groups}
    require(len(groups) == len(index) == 22 and sum(index.values()) == 33_292_915, "December totals")
    for row in rows("cc10-statistics.csv"):
        if row["dataset"] == "2026-12-maximal":
            k = int(row["kind"])
            total = sum(index[length, k] for length in range(int(row["length"]), 21))
            require(total == int(row["at_least_this_length"]), "Cumulative count mismatch")
    require(sum(sum(g["bits"][3:7]) for g in groups) == 22_490_326, "Width totals")
    require(sum(sum(g["multiples"]) for g in groups) == 1_254_785, "Residue totals")
    records = []
    for row in rows("CC-2026-12-records.csv"):
        length, kind = int(row["length"]), int(row["kind"])
        prime = row["largest_exact_start"]
        require(length >= 16 and int(row["chains"]) == index[length, kind], "Record category")
        require(re.fullmatch(r"[1-9][0-9]*", prime) and len(prime) == int(row["digits"]), "Record digits")
        require(int(prime) > int(row["previous_listed_start"]), "Prior high")
        require(row["found_utc"] in DAYS, "Record date")
        records.append(dict(length=length, kind=kind, p=prime, day=int(row["found_utc"][-2:]),
                            above=int(row["above_previous"])))
    require(len(records) == len({(r["length"], r["kind"]) for r in records}) == 10, "Record count")
    require(sum(r["above"] for r in records) == 43, "Records above prior highs")
    records.sort(key=lambda r: (-r["length"], r["kind"]))
    groups.sort(key=lambda g: (g["length"], g["kind"]))
    return dict(groups=groups, primes=PRIMES, records=records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail if HTML is out of date")
    args = parser.parse_args()
    page = HERE / "index.html"
    source = page.read_text(encoding="utf-8")
    payload = json.dumps(data(), separators=(",", ":"), ensure_ascii=True)
    pattern = r'(<script id="snapshot" type="application/json">).*?(</script>)'
    output, changes = re.subn(pattern, lambda m: m[1] + payload + m[2], source, flags=re.S)
    require(changes == 1, "Expected one embedded data block")
    if args.check:
        require(output == source, "Run python3 refresh.py to update the explorer")
    elif output != source:
        page.write_text(output, encoding="utf-8")
    print("Verified 22 December groups, 33,292,915 chains and 10 record categories.")


if __name__ == "__main__":
    main()
