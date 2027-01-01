#!/usr/bin/env bash
# bench_vs_v34.sh - cc_gmp_v40 against cc_gmp_v34 on the same sweeps.
#
# Both programs receive the same first-kind --prefix requests. The archived
# v34 can skip the top of a range. Matching records alone cannot demonstrate
# complete coverage. For each case the script prints the median of REPEAT runs
# and checks every run: it must exit with status 0, print its completion line
# (v40: "SEARCH COMPLETE"; v34, run without --quiet: "*** SEARCH COMPLETE ***")
# and write its output file, which must pass cc_ref --verify. Every run must
# give the same set of in-range roots with length >= D as the first run, both
# programs the same set, and the set must hold the number of roots the case
# expects (and the public roots it names). A failed check marks the case; the
# table is printed all the same and the exit status is 1.
#
# At a given candidate, v34 --line-depth D-1 sieves the same D chain terms
# as v40 --depth D, and both log from D. v34 runs twice per case: with its
# default sieve and with --deep-sieve 20000 (v40's default sieve limit).
#
# Usage: bench_vs_v34.sh V34_BINARY [V40_BINARY] [CC_REF_BINARY]
#        environment: THREADS (default: all cores), REPEAT (default 3)
set -u
# Bash's time keyword measures the child without an external timing utility.
export LC_ALL=C
TIMEFORMAT='%R'
V34=${1:?usage: bench_vs_v34.sh V34_BINARY [V40_BINARY] [CC_REF_BINARY]}
V40=${2:-./cc_gmp_v40}
REF=${3:-./cc_ref}
T=${THREADS:-$(nproc 2> /dev/null || getconf _NPROCESSORS_ONLN)}
REPEAT=${REPEAT:-3}
[ "$REPEAT" -ge 1 ] 2> /dev/null || { echo "bench_vs_v34: REPEAT must be at least 1" >&2; exit 2; }
W=$(mktemp -d) || exit 1
trap 'rm -rf "$W"' EXIT

zeros() { printf '0%.0s' $(seq 1 "$1"); }
# prefix_of ROOT W: the prefix that leaves a 2^W window around ROOT (hex)
prefix_of() { python3 -c "import sys; r = int(sys.argv[1], 16); print('0b' + bin(r)[2:2 + r.bit_length() - int(sys.argv[2])])" "$1" "$2"; }
R18=0xb149165114f43bf4f72249                # public CC18a, 88 bits
R15=0x5062b474874cd337fe0f061aaef7c442d1    # public CC15a, 135 bits
# name bits prefix depth roots [root...]
# roots: the number of in-range roots with length >= depth. The last two
# windows (2^58 and 2^54 numbers) hold exactly one public root each, which
# both programs must report.
CASES=(
    "52-bit-full 52 0b1 11 77"
    "89-bit-CC18 89 0b1$(zeros 29) 18 0"
    "153-bit-CC15 153 0b1$(zeros 98) 15 0"
    "88-bit-CC18a 88 $(prefix_of $R18 58) 18 1 $R18"
    "135-bit-CC15a 135 $(prefix_of $R15 54) 15 1 $R15"
)

median() { sort -n | awk '{a[NR]=$1} END {print (NR % 2) ? a[(NR+1)/2] : (a[NR/2] + a[NR/2+1]) / 2}'; }

# run LABEL CMD... : runs CMD --output FILE REPEAT times and prints the median
# time. Every run must exit with 0, print its completion line and write FILE;
# FILE must pass cc_ref --verify (arguments in V) and give the same roots as
# the first run, which are kept in $W/LABEL.roots. Returns 1 if a run fails.
run() {
    local label=$1
    shift
    local marker="SEARCH COMPLETE" trailer="" times=() bad=0 r rc elapsed why
    if [ "$label" != v40 ]; then
        # v34 prints its completion line only without --quiet, and ends its
        # output file with a run summary in plain text
        marker="*** SEARCH COMPLETE ***"
        trailer='/^=== CC[0-9]+ SEARCH \(/d; /^Bits: [0-9]+, Threads: [0-9]+, Time: /d; /^Wheel: [0-9]+, L2: [0-9]+, ExtL2: /d'
    fi
    rm -f "$W/$label.roots"
    for ((r = 1; r <= REPEAT; r++)); do
        rm -f "$W/tmp.txt"
        elapsed=$({ time "$@" --output "$W/tmp.txt" > "$W/run.log" 2>&1; } 2>&1)
        rc=$?
        times+=("$elapsed")
        why=
        if [ $rc -ne 0 ]; then
            why="exited with status $rc"
        elif ! grep -qxF "$marker" "$W/run.log"; then
            why="no \"$marker\" line"
        elif [ ! -f "$W/tmp.txt" ]; then
            why="no output file"
        elif ! sed -E "$trailer" "$W/tmp.txt" > "$W/tmp.chk"; then
            why="cannot read the output file"
        elif ! "$REF" --verify "$W/tmp.chk" "${V[@]}" > "$W/tmp.roots" 2> "$W/verify.err"; then
            why="cc_ref --verify failed"
            tail -20 "$W/verify.err" >&2
        elif [ $r -eq 1 ]; then
            cp "$W/tmp.roots" "$W/$label.roots"
        elif ! cmp -s "$W/tmp.roots" "$W/$label.roots"; then
            why="other roots than run 1"
            diff "$W/$label.roots" "$W/tmp.roots" | head >&2
        fi
        if [ -n "$why" ]; then
            echo "$label run $r: $why" >&2
            tail -5 "$W/run.log" >&2
            bad=1
        fi
    done
    printf '%s\n' "${times[@]}" | median
    return $bad
}

fail=0
printf "%-14s %9s %12s %12s %9s %7s  %s\n" "case" "v34 s" "v34 deep s" "v40 s" "speedup" "roots" "check"
for c in "${CASES[@]}"; do
    set -- $c
    name=$1 bits=$2 pfx=$3 d=$4 want=$5
    shift 5
    V=(--kind 1 --bits "$bits" --prefix "$pfx" --target "$d")
    common=(--bits "$bits" --prefix "$pfx" --target "$d" --log "$d" --sequential --threads "$T")
    bad=
    t34=$(run v34 "$V34" "${common[@]}" --line-depth $((d - 1))) || bad="$bad, v34 failed"
    t34d=$(run v34d "$V34" "${common[@]}" --line-depth $((d - 1)) --deep-sieve 20000) || bad="$bad, v34 deep failed"
    t40=$(run v40 "$V40" "${common[@]}" --kind 1 --depth "$d" --report 0 --quiet) || bad="$bad, v40 failed"
    n=$(cat "$W/v40.roots" 2> /dev/null | wc -l)
    if [ -z "$bad" ]; then
        if ! cmp -s "$W/v34.roots" "$W/v40.roots" || ! cmp -s "$W/v34d.roots" "$W/v40.roots"; then
            bad="$bad, DIFFERENT sets"
            diff "$W/v34.roots" "$W/v40.roots" | head
            diff "$W/v34d.roots" "$W/v40.roots" | head
        fi
        [ "$n" -eq "$want" ] || bad="$bad, $n roots, expected $want"
        for root in "$@"; do
            grep -q " $root\$" "$W/v40.roots" || bad="$bad, $root missing"
        done
    fi
    check=ok
    [ -z "$bad" ] || { check=${bad#, }; fail=1; }
    best34=$(printf '%s\n%s\n' "$t34" "$t34d" | sort -n | head -1)
    printf "%-14s %9.2f %12.2f %12.2f %8.2fx %7d  %s\n" "$name" "$t34" "$t34d" "$t40" \
        "$(awk -v a="$best34" -v b="$t40" 'BEGIN { print (b > 0 ? a / b : 0) }')" "$n" "$check"
done
echo "speedup = faster of the two v34 runs / v40 (median of $REPEAT runs, $T threads)"
if [ $fail -eq 0 ]; then echo "bench_vs_v34: all cases ok"; else echo "bench_vs_v34: FAILED"; fi
exit $fail
