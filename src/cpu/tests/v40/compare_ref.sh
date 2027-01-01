#!/usr/bin/env bash
# compare_ref.sh - complete sweeps with cc_gmp_v40 against brute force.
#
# For each case cc_gmp_v40 sweeps a whole range (--sequential) and cc_ref
# enumerates the same range on its own (wheel, trial division, GMP). The
# chain roots of length >= target that lie in the range must be the same
# set, and every chain line cc_gmp_v40 writes must be a true root of the
# length it states (cc_ref --verify). A case fails as well when cc_ref exits
# with an error, or when it names a root (only=0x...) and the range does not
# hold exactly that root.
#
# Usage: compare_ref.sh [V40_BINARY] [CC_REF_BINARY]
#        environment: THREADS (default: all cores)
set -u
# Bash's time keyword measures the child without an external timing utility.
export LC_ALL=C
TIMEFORMAT='%R'
V40=${1:-./cc_gmp_v40}
REF=${2:-./cc_ref}
T=${THREADS:-$(nproc 2> /dev/null || getconf _NPROCESSORS_ONLN)}
W=$(mktemp -d) || exit 1
trap 'rm -rf "$W"' EXIT

zeros() { printf '0%.0s' $(seq 1 "$1"); }
ones() { printf '1%.0s' $(seq 1 "$1"); }
# prefix_of ROOT W: the prefix that leaves a 2^W window around ROOT (hex)
prefix_of() { python3 -c "import sys; r = int(sys.argv[1], 16); print('0b' + bin(r)[2:2 + r.bit_length() - int(sys.argv[2])])" "$1" "$2"; }
R18=0xb149165114f43bf4f72249        # public CC18a, 88 bits

# kind bits prefix target depth [more cc_gmp_v40 options] [only=ROOT]
# Each case holds a few to a few hundred roots; above 64 bits the ranges are
# 2^36..2^40 windows. 127 bits is the top of the 128-bit (narrow) mode, 128
# bits the first band of the GMP (wide) mode.
CASES=(
    "1 36 0b1 8 8"
    "2 36 0b1 8 8"
    "1 40 0b1 10 10"
    "2 40 0b1 9 9"
    "1 44 0b1011 9 9"
    "2 44 0b1101 9 9"
    "1 48 0b10010 10 8"
    "2 48 0b11100 10 8"
    "1 42 0b101 9 9 --seg-words 64 --lattice-max-prime 13"
    "2 42 0b110 9 9 --seg-words 64 --lattice-max-prime 13 --stamp-limit 0"
    "1 42 0b1111 9 7 --deep-sieve 128"
    "2 50 0b100101 10 10 --stamp-limit 2000 --seg-words 256"
    "1 64 0b1$(zeros 23) 8 8"
    "2 65 0b1$(ones 24) 8 8"
    "1 80 0b1$(zeros 43) 6 6"
    "1 100 0b1$(zeros 63) 6 6"
    "2 120 0b11$(zeros 82) 6 6"
    "1 125 0b1$(ones 88) 5 5"
    "1 127 0b1$(ones 90) 5 5"
    "2 127 0b1$(ones 90) 5 5"
    "1 128 0b1$(zeros 91) 5 5"
    "2 128 0b1$(ones 91) 5 5 --min-line-bits 8"
    # 2^12, 4 and 2 integers around R18: these guard the upper end of narrow prefixes
    "1 88 $(prefix_of $R18 12) 18 18 only=$R18"
    "1 88 $(prefix_of $R18 2) 18 18 only=$R18"
    "1 88 $(prefix_of $R18 1) 18 18 only=$R18"
)

fail=0
printf "%-62s %7s %7s %8s %8s\n" "case" "chains" "ref" "v40 s" "ref s"
for c in "${CASES[@]}"; do
    set -- $c
    kind=$1 bits=$2 pfx=$3 tgt=$4 dep=$5
    shift 5
    extra="" only=""
    for o in "$@"; do
        case $o in
            only=*) only=${o#only=} ;;
            *) extra="${extra:+$extra }$o" ;;
        esac
    done
    rm -f "$W/out.txt"
    v40_s=$({ time "$V40" --kind "$kind" --bits "$bits" --prefix "$pfx" --target "$tgt" --depth "$dep" --log "$tgt" \
        --sequential --threads "$T" --report 0 --quiet --output "$W/out.txt" $extra > "$W/run.log" 2>&1; } 2>&1)
    rc=$?
    ref_s=$({ time "$REF" --kind "$kind" --bits "$bits" --prefix "$pfx" --target "$tgt" --threads "$T" > "$W/ref.roots" 2> "$W/ref.err"; } 2>&1)
    rrc=$?
    "$REF" --verify "$W/out.txt" --kind "$kind" --bits "$bits" --prefix "$pfx" --target "$tgt" \
        > "$W/v40.roots" 2> "$W/verify.err"
    vrc=$?
    shown=$pfx
    [ ${#pfx} -gt 14 ] && shown="${pfx:0:8}..($(( ${#pfx} - 2 )) bits)"
    name="kind $kind bits $bits prefix $shown target $tgt depth $dep $extra"
    status=ok
    if [ $rc -ne 0 ] || ! grep -q "SEARCH COMPLETE" "$W/run.log"; then
        status="FAIL: sweep did not complete (rc=$rc)"
    elif [ $rrc -ne 0 ]; then
        status="FAIL: cc_ref enumeration exited with an error (rc=$rrc)"
        cat "$W/ref.err"
    elif [ $vrc -ne 0 ]; then
        status="FAIL: wrong chain lines"
        cat "$W/verify.err"
    elif ! diff -q "$W/v40.roots" "$W/ref.roots" > /dev/null; then
        status="FAIL: different roots"
        diff "$W/v40.roots" "$W/ref.roots" | head -20
    elif [ -n "$only" ] && [ "$(cut -d' ' -f2 "$W/v40.roots")" != "$only" ]; then
        status="FAIL: the range must hold exactly the root $only"
    fi
    printf "%-62s %7d %7d %8.2f %8.2f  %s\n" "$name" "$(wc -l < "$W/v40.roots")" "$(wc -l < "$W/ref.roots")" \
        "$v40_s" "$ref_s" "$status"
    [ "$status" = ok ] || fail=1
done
if [ $fail -eq 0 ]; then echo "compare_ref: all cases match"; else echo "compare_ref: FAILED"; fi
exit $fail
