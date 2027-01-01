#!/usr/bin/env bash
# hunt_check.sh - checks of the hunt mode (random units, no --sequential).
#
#   1. A hunt in a small window around a public root must find that root
#      (a hunt has no "exactly once" rule: it may report it more than once)
#      and must say in its banner that it revisits units of a small range.
#   2. A hunt over several bands writes only true chain roots (cc_ref
#      --verify) and covers every band.
#   3. Hunts over whole wide bands start and stop cleanly: 89 bits at depth
#      18, and 160 bits (GMP candidates, more than 2^62 groups, which a hunt
#      draws digit by digit) at depth 15.
#   4. --sieve-only runs, says so, and refuses a checkpoint.
#   5. Seeds: decimal only (08, 09, bad are refused), printed in the banner
#      and the file header; two hunts without --seed get different seeds.
#
# Usage: hunt_check.sh [V40_BINARY] [CC_REF_BINARY]
#        environment: THREADS (default: all cores)
set -u
V40=${1:-./cc_gmp_v40}
REF=${2:-./cc_ref}
T=${THREADS:-$(nproc 2> /dev/null || getconf _NPROCESSORS_ONLN)}
W=$(mktemp -d) || exit 1
trap 'rm -rf "$W"' EXIT
fail=0
bad() { echo "  FAIL: $*"; fail=1; }

# 1. CC16b 0x13f270a58a653628c3 (public) in a 2^30 window.
"$V40" --kind 2 --bits 69 --prefix 0b100111111001001110000101001011000101001 --target 16 --log 16 \
    --time 2 --threads "$T" --report 0 -o "$W/h1.txt" > "$W/h1.log" 2>&1 || bad "hunt 1 exited with an error"
n=$(grep -c "^CC16b 0x13f270a58a653628c3$" "$W/h1.txt")
[ "$n" -ge 1 ] || bad "hunt 1 did not find CC16b 0x13f270a58a653628c3"
"$REF" --verify "$W/h1.txt" > /dev/null 2> "$W/v1.err" || { cat "$W/v1.err"; bad "hunt 1 wrote a wrong line"; }
grep -q "^Note: a hunt draws units at random" "$W/h1.log" || bad "hunt 1 did not print the note on small ranges"
echo "1. window hunt: CC16b 0x13f270a58a653628c3 reported $n time(s) in 2 s"

# 2. Bands 40..44, CC8 and longer, second kind.
"$V40" --kind 2 --bits-min 40 --bits-max 44 --target 8 --log 8 --time 3 --threads "$T" --report 0 --quiet \
    -o "$W/h2.txt" > "$W/h2.log" 2>&1 || bad "hunt 2 exited with an error"
"$REF" --verify "$W/h2.txt" --kind 2 > "$W/h2.roots" 2> "$W/v2.err" || { cat "$W/v2.err"; bad "hunt 2 wrote a wrong line"; }
bands=$(python3 -c "
import sys
seen = {}
for line in open(sys.argv[1]):
    f = line.split()
    if len(f) == 2 and f[0].startswith('CC'):
        b = int(f[1], 16).bit_length()
        seen[b] = seen.get(b, 0) + 1
print(' '.join('%d:%d' % kv for kv in sorted(seen.items())))
" "$W/h2.roots")
echo "2. band hunt 40..44: distinct roots per band: $bands"
for b in 40 41 42 43 44; do
    echo " $bands" | grep -q " $b:" || bad "hunt 2 found nothing in band $b"
done

# 3. Whole bands: must start, run and stop.
for args in "--kind 1 --bits 89 --target 18" "--kind 2 --bits 160 --target 15"; do
    if "$V40" $args --time 2 --threads "$T" --report 0 --quiet > "$W/h3.log" 2>&1 &&
        grep -q "=== SUMMARY" "$W/h3.log"; then
        echo "3. whole-band hunt $args: $(grep '^Positions' "$W/h3.log")"
    else
        bad "whole-band hunt $args"
        tail -3 "$W/h3.log"
    fi
done

# 4. Sieve only.
if "$V40" --kind 1 --bits 60 --prefix 0b1011 --target 12 --sequential --sieve-only --threads "$T" --report 0 \
    --quiet > "$W/h4.log" 2>&1 && grep -q "SIEVE-ONLY RUN COMPLETE" "$W/h4.log" \
    && ! grep -q "SEARCH COMPLETE" "$W/h4.log"; then
    echo "4. --sieve-only sweep: $(grep '^Positions' "$W/h4.log")"
else
    bad "--sieve-only sweep"
fi
if "$V40" --kind 1 --bits 40 --target 8 --sequential --sieve-only --checkpoint "$W/h4.ck" --report 0 --quiet \
    > "$W/h4b.log" 2>&1 || ! grep -q "sieve-only" "$W/h4b.log" || [ -e "$W/h4.ck" ]; then
    bad "--sieve-only with --checkpoint was not refused"
fi

# 5. Seeds.
H5=(--kind 1 --bits 48 --target 8 --threads 1 --report 0 --time 0.3)
for s in 08 09 bad -1; do
    "$V40" "${H5[@]}" --seed "$s" > "$W/h5.log" 2>&1 && bad "--seed $s was accepted"
done
"$V40" "${H5[@]}" --seed 12345 -o "$W/h5a.txt" > "$W/h5.log" 2>&1 || bad "--seed 12345 failed"
grep -q "^Seed: 12345 " "$W/h5.log" && head -1 "$W/h5a.txt" | grep -q " seed=12345 " \
    || bad "the seed is not printed in the banner and the file header"
"$V40" "${H5[@]}" -o "$W/h5b.txt" > /dev/null 2>&1 || bad "a hunt without --seed failed"
"$V40" "${H5[@]}" -o "$W/h5c.txt" > /dev/null 2>&1 || bad "a hunt without --seed failed"
s1=$(head -1 "$W/h5b.txt" | grep -o ' seed=[0-9]*') s2=$(head -1 "$W/h5c.txt" | grep -o ' seed=[0-9]*')
if [ -z "$s1" ] || [ -z "$s2" ] || [ "$s1" = "$s2" ]; then bad "two hunts without --seed got the seeds '$s1' and '$s2'"; fi
[ $fail -eq 0 ] && echo "5. seeds: bad values refused, printed, default seeds differ"

if [ $fail -eq 0 ]; then echo "hunt_check: ok"; else echo "hunt_check: FAILED"; fi
exit $fail
