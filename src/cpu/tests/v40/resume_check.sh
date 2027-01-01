#!/usr/bin/env bash
# resume_check.sh - a sweep that is stopped and resumed writes exactly the
# records of one uninterrupted sweep, and bad state is refused.
#
# The range is swept into separate output files:
#   full     one run from start to end
#   timed    stopped by --time without a checkpoint: every chain it reports
#            must be in its file
#   legs     leg 1 stopped by --time, leg 2 by SIGINT, leg 3 resumes to the
#            end; one checkpoint, one output file
#   crash    killed with SIGKILL while running, after a partial checkpoint,
#            then resumed to the end
#   limit    a write fails in the middle of the run (file size limit): the run
#            must fail with status 3 after a partial checkpoint, and resuming
#            must complete it (reported as SKIPPED if the failure came before
#            the first checkpoint)
# legs, crash and limit must hold the same record lines as full, each as
# often, and cc_ref --verify must accept every line. Then bad state must be
# refused, leaving the files as they were: damaged checkpoints, one for other
# parameters, a changed output, a foreign line or another kind's record after
# the checkpoint, --output naming the checkpoint or a symbolic link,
# --checkpoint without --output, --sieve-only with a checkpoint, a second run
# on the same files, and (where /dev/full exists) an unwritable output.
#
# Usage: resume_check.sh [V40_BINARY] [CC_REF_BINARY]
#        environment: THREADS (default: all cores), BITS (default 56; the GPU
#        engine needs about 60, so that the sweep runs long enough to be interrupted)
set -u
V40=${1:-./cc_gmp_v40}
REF=${2:-./cc_ref}
T=${THREADS:-$(nproc 2> /dev/null || getconf _NPROCESSORS_ONLN)}
W=$(mktemp -d) || exit 1
trap 'rm -rf "$W"' EXIT

KIND=2 BITS=${BITS:-56} PREFIX=0b1011 TARGET=11
ARGS=(--kind "$KIND" --bits "$BITS" --prefix "$PREFIX" --target "$TARGET" --log "$TARGET" --sequential
      --threads "$T" --report 0 --quiet --ckpt-interval 0.2)
fail=0
die() { echo "resume_check: FAILED: $*"; exit 1; }
bad() { echo "resume_check: $*"; fail=1; }
now() { python3 -c 'import time; print(time.time())'; }
records() { grep '^CC' "$1" | sort; }
next_unit() { sed -n 's/^next_unit //p' "$1" 2> /dev/null; }
partial() { local n; n=$(next_unit "$1"); [ -n "$n" ] && [ "$n" -gt 0 ] && [ "$n" -lt "$total" ]; }

t0=$(now)
"$V40" "${ARGS[@]}" -o "$W/full.txt" > "$W/full.log" 2>&1 || die "full run exited with an error"
t1=$(now)
grep -q "SEARCH COMPLETE" "$W/full.log" || die "full run did not complete"
full=$(python3 -c "print(round($t1 - $t0, 3))")
records "$W/full.txt" > "$W/full.rec"
[ -s "$W/full.rec" ] || die "the full sweep wrote no record; use a larger range"
echo "full sweep: $full s, $(wc -l < "$W/full.rec") records"
leg=$(python3 -c "print($full / 4)")

# Timed stop without a checkpoint: nothing reported may be missing from the file.
"$V40" "${ARGS[@]}" -o "$W/timed.txt" --time "$leg" > "$W/timed.log" 2>&1 || die "the timed run exited with an error"
rep=$(sed -n 's/^Chains reported: //p' "$W/timed.log")
got=$(grep -c '^CC' "$W/timed.txt")
if [ "$rep" = "$got" ] && [ "$got" -gt 0 ]; then
    echo "timed stop without a checkpoint: all $got reported chains are in the file"
else
    bad "timed stop without a checkpoint: $rep chains reported, $got in the file"
fi

# Leg 1: stop on time after about a quarter of the full run.
"$V40" "${ARGS[@]}" -o "$W/legs.txt" --checkpoint "$W/ck" --time "$leg" > "$W/leg1.log" 2>&1 \
    || die "leg 1 exited with an error"
grep -q "SEARCH COMPLETE" "$W/leg1.log" && die "leg 1 finished the sweep; use a larger range"
total=$(sed -n 's/^total_units //p' "$W/ck")
partial "$W/ck" || die "leg 1 left no partial checkpoint"
n1=$(next_unit "$W/ck")
echo "leg 1 stopped by --time at unit $n1 of $total"

# Leg 2: stop with SIGINT, as a user pressing Ctrl-C.
"$V40" "${ARGS[@]}" -o "$W/legs.txt" --checkpoint "$W/ck" --resume > "$W/leg2.log" 2>&1 &
pid=$!
sleep "$leg"
kill -INT $pid 2> /dev/null
wait $pid || die "leg 2 exited with an error after SIGINT"
n2=$(next_unit "$W/ck")
grep -q "SEARCH COMPLETE" "$W/leg2.log" && echo "note: leg 2 finished before SIGINT" \
    || echo "leg 2 stopped by SIGINT at unit $n2 of $total"
[ "$n2" -ge "$n1" ] || die "checkpoint went back from $n1 to $n2"

# Leg 3: resume to the end.
"$V40" "${ARGS[@]}" -o "$W/legs.txt" --checkpoint "$W/ck" --resume > "$W/leg3.log" 2>&1 \
    || die "leg 3 exited with an error"
grep -q "SEARCH COMPLETE" "$W/leg3.log" || die "leg 3 did not complete"
echo "leg 3 completed the sweep"

# Crash: SIGKILL while running, after a partial checkpoint; the file may hold
# finds of later units, which the resume must not repeat.
"$V40" "${ARGS[@]}" -o "$W/crash.txt" --checkpoint "$W/ck2" > "$W/crash1.log" 2>&1 &
pid=$!
for _ in $(seq 1 400); do
    partial "$W/ck2" && break
    sleep 0.025
done
sleep 0.1
kill -KILL $pid 2> /dev/null
wait $pid 2> /dev/null
st=$?
[ $st -eq 137 ] || die "the crash run was not killed while running (status $st); use a larger range"
partial "$W/ck2" || die "no partial checkpoint before SIGKILL"
echo "crash: SIGKILL with the checkpoint at unit $(next_unit "$W/ck2") of $total," \
     "$(grep -c '^CC' "$W/crash.txt") records in the file"
"$V40" "${ARGS[@]}" -o "$W/crash.txt" --checkpoint "$W/ck2" --resume > "$W/crash2.log" 2>&1 \
    || die "the resume after SIGKILL exited with an error"
grep -q "SEARCH COMPLETE" "$W/crash2.log" || die "the resume after SIGKILL did not complete"

# Limit: writes fail once the file reaches about three quarters of the full output.
kb=$(( $(wc -c < "$W/full.txt") * 3 / 4096 ))
[ $kb -ge 1 ] || kb=1
( ulimit -f $kb; trap '' XFSZ; exec "$V40" "${ARGS[@]}" -o "$W/limit.txt" --checkpoint "$W/ck3" ) \
    > "$W/limit1.log" 2>&1
rc=$?
compare="legs crash"
if [ $rc -ne 3 ] || grep -q "SEARCH COMPLETE" "$W/limit1.log"; then
    bad "a failed write did not end the run with status 3 (status $rc)"
elif ! partial "$W/ck3"; then
    echo "limit: SKIPPED, the write failed before the first partial checkpoint (status $rc)"
else
    echo "limit: the run failed with status 3, checkpoint at unit $(next_unit "$W/ck3") of $total"
    if "$V40" "${ARGS[@]}" -o "$W/limit.txt" --checkpoint "$W/ck3" --resume > "$W/limit2.log" 2>&1 \
        && grep -q "SEARCH COMPLETE" "$W/limit2.log"; then
        compare="legs crash limit"
    else
        bad "the resume after the failed write did not complete"
    fi
fi

V=(--kind "$KIND" --bits "$BITS" --prefix "$PREFIX" --target "$TARGET")
"$REF" --verify "$W/full.txt" "${V[@]}" > /dev/null 2> "$W/full.err" || { cat "$W/full.err"; bad "full: bad lines"; }
for f in $compare; do
    records "$W/$f.txt" > "$W/$f.rec"
    if cmp -s "$W/full.rec" "$W/$f.rec"; then
        echo "$f: the same $(wc -l < "$W/$f.rec") records as the full sweep"
    else
        bad "$f: the records differ from the full sweep (< missing, > extra):"
        diff "$W/full.rec" "$W/$f.rec" | grep '^[<>]' | head -5
    fi
    "$REF" --verify "$W/$f.txt" "${V[@]}" > /dev/null 2> "$W/$f.err" || { cat "$W/$f.err"; bad "$f: bad lines"; }
done

# Refusals: each must fail, say why, and leave the output file unchanged.
# refused NAME TEXT_IN_MESSAGE OUTPUT_FILE COMMAND...
refused() {
    local name=$1 want=$2 out=$3
    shift 3
    local keep
    keep=$(sum_of "$out")
    if "$@" > "$W/r.log" 2>&1; then
        bad "$name was accepted"
    elif ! grep -q -- "$want" "$W/r.log"; then
        bad "$name: unexpected message:"
        cat "$W/r.log"
    elif [ "$(sum_of "$out")" != "$keep" ]; then
        bad "$name: the output file was changed"
    else
        echo "refused: $name"
    fi
}
sum_of() { [ -e "$1" ] && cksum < "$1"; }
# A valid partial state for the refusals (a sweep stopped by --time), restored
# under the same names before each case.
"$V40" "${ARGS[@]}" -o "$W/outr" --checkpoint "$W/ckr" --time "$leg" > /dev/null 2>&1
partial "$W/ckr" || die "no partial checkpoint for the refusal tests"
cp "$W/outr" "$W/outr.orig"
cp "$W/ckr" "$W/ckr.orig"
fresh() { cp "$W/ckr.orig" "$W/ckr"; cp "$W/outr.orig" "$W/outr"; }
R=("$V40" "${ARGS[@]}" -o "$W/outr" --checkpoint "$W/ckr" --resume)
fresh
refused "a checkpoint for another range" "different parameters" "$W/outr" \
    "$V40" "${ARGS[@]/$PREFIX/0b1001}" -o "$W/outr" --checkpoint "$W/ckr" --resume
for v in -1 999999999999 1oops 18446744073709551616 01 '' 0 "$total"; do
    fresh
    sed -i.bak "s/^next_unit .*/next_unit $v/" "$W/ckr"
    refused "next_unit '$v' (edited)" "damaged" "$W/outr" "${R[@]}"
done
fresh
sed -i.bak 's/^output_bytes .*/output_bytes 100/' "$W/ckr"
refused "output_bytes edited" "damaged" "$W/outr" "${R[@]}"
fresh
awk '{ print } /^next_unit / { print }' "$W/ckr.orig" > "$W/ckr"
refused "a repeated field" "damaged" "$W/outr" "${R[@]}"
fresh
python3 -c "import sys; d = open(sys.argv[1], 'rb').read(); open(sys.argv[1], 'wb').write(d[:-1])" "$W/ckr"
refused "a cut-off checkpoint" "cut off" "$W/outr" "${R[@]}"
fresh
python3 - "$W/outr" << 'PY'
import sys
p = sys.argv[1]
lines = open(p).read().split('\n')
i = next((k for k, l in enumerate(lines) if l.startswith('CC')), 0)
l = lines[i]
lines[i] = l[:-1] + ('0' if l[-1] != '0' else '1')      # same length, other root
open(p, 'w').write('\n'.join(lines))
PY
refused "a changed record before the checkpoint" "do not match" "$W/outr" "${R[@]}"
fresh
echo "# a line from another program" >> "$W/outr"
refused "a foreign line after the checkpoint" "did not write" "$W/outr" "${R[@]}"
fresh
echo "CC7a 0x112163" >> "$W/outr"
refused "another kind's record after the checkpoint" "did not write" "$W/outr" "${R[@]}"
fresh
refused "a resume with another output file" "belongs to output" "$W/other.txt" \
    "$V40" "${ARGS[@]}" -o "$W/other.txt" --checkpoint "$W/ckr" --resume
[ -e "$W/other.txt" ] && bad "the refused resume created the other output file"
cp "$W/full.txt" "$W/out.txt"
refused "--output naming the checkpoint" "same file" "$W/out.txt" \
    "$V40" "${ARGS[@]}" -o "$W/out.txt" --checkpoint "$W/out.txt"
refused "--output naming the checkpoint through ./" "same file" "$W/out.txt" \
    "$V40" "${ARGS[@]}" -o "$W/out.txt" --checkpoint "$W/./out.txt"
ln -s "$W/dangling.ck" "$W/link.txt"
refused "--output as a link to the checkpoint" "link" "$W/out.txt" \
    "$V40" "${ARGS[@]}" -o "$W/link.txt" --checkpoint "$W/dangling.ck"
[ -e "$W/dangling.ck" ] && bad "the refused run created the checkpoint behind the link"
ln -s "$W/out.txt" "$W/link2.txt"
refused "--output as a link to a file" "link" "$W/out.txt" \
    "$V40" "${ARGS[@]}" -o "$W/link2.txt" --checkpoint "$W/ck7"
refused "--checkpoint without --output" "needs --output" "$W/out.txt" "$V40" "${ARGS[@]}" --checkpoint "$W/ck8"
refused "--sieve-only with --checkpoint" "sieve-only" "$W/out.txt" \
    "$V40" "${ARGS[@]}" --sieve-only -o "$W/out.txt" --checkpoint "$W/ck4"
# A longer sweep (16 times the range) holds the checkpoint while a second run tries it.
"$V40" --kind $KIND --bits $((BITS + 4)) --prefix $PREFIX --target $TARGET --log $TARGET --sequential \
    --threads "$T" --report 0 --quiet -o "$W/busy.txt" --checkpoint "$W/ck9" > /dev/null 2>&1 &
pid=$!
sleep 0.5
refused "a second run on the same checkpoint" "in use" "$W/busy2.txt" \
    "$V40" "${ARGS[@]}" -o "$W/busy2.txt" --checkpoint "$W/ck9"
kill -INT $pid 2> /dev/null
wait $pid 2> /dev/null
if [ -e /dev/null ]; then
    refused "--checkpoint with a device as output" "regular file" "$W/out.txt" \
        "$V40" "${ARGS[@]}" -o /dev/null --checkpoint "$W/ck10"
fi
if [ -w /dev/full ]; then
    if "$V40" "${ARGS[@]}" -o /dev/full > "$W/r.log" 2>&1 || grep -q "SEARCH COMPLETE" "$W/r.log"; then
        bad "an output to /dev/full did not fail"
    else
        echo "failed as it should: output to /dev/full"
    fi
fi

if [ $fail -eq 0 ]; then echo "resume_check: ok"; else echo "resume_check: FAILED"; fi
exit $fail
