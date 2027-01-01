#!/usr/bin/env bash
# run_tests.sh - build cc_gmp_v40 (or cc_cuda_v40) and cc_ref, then run
# every v40 check.
#
#   1. --test                     built-in self-tests
#   2. compare_ref.sh             complete sweeps against brute force, both kinds
#   3. known_roots.py             public roots found again (pzk_table.txt and,
#                                 if given, more root lists)
#   4. resume_check.sh            stop, resume, refuse a wrong checkpoint
#   5. hunt_check.sh              random-unit hunts: finds, bands, wide bands
#
# Usage: run_tests.sh [EXTRA_ROOT_LIST...]
#        environment: THREADS (default: all cores), CC (default: cc),
#        ENGINE=cuda to test ../../../cuda/cc_cuda_v40.cu instead (NVCC
#        default nvcc, ARCH default sm_120)
# Run from anywhere; binaries are built in a temporary directory.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=$HERE/../../cc_gmp_v40.c
CC=${CC:-cc}
THREADS=${THREADS:-$(nproc 2> /dev/null || getconf _NPROCESSORS_ONLN)}
export THREADS
ENGINE=${ENGINE:-cpu}
B=$(mktemp -d) || exit 1
trap 'rm -rf "$B"' EXIT

# Prefer pkg-config for GMP installed outside the default compiler paths.
GMP=(-lgmp)
if flags=$(pkg-config --cflags --libs gmp 2> /dev/null); then
    read -r -a GMP <<< "$flags"
fi
echo "== build"
if [ "$ENGINE" = cuda ]; then
    V40=$B/cc_cuda_v40
    ${NVCC:-nvcc} -O3 -arch="${ARCH:-sm_120}" -std=c++17 -Xcompiler -O3,-march=native \
        -o "$V40" "$HERE/../../../cuda/cc_cuda_v40.cu" "${GMP[@]}" -lpthread || exit 1
    RBITS=60                        # a sweep the GPU does not finish at once
elif [ "$ENGINE" = cpu ]; then
    V40=$B/cc_gmp_v40
    $CC -O3 -march=native -Wall -Wextra -o "$V40" "$SRC" "${GMP[@]}" -lpthread -lm || exit 1
    RBITS=56
else
    echo "run_tests: ENGINE must be cpu or cuda" >&2
    exit 2
fi
$CC -O2 -Wall -Wextra -o "$B/cc_ref" "$HERE/cc_ref.c" "${GMP[@]}" -lpthread || exit 1

fail=0
step() {
    echo
    echo "== $1"
    shift
    "$@" || fail=1
}
step "self-tests" "$V40" --test
step "sweeps against brute force" "$HERE/compare_ref.sh" "$V40" "$B/cc_ref"
EXPECT=()
[ $# -eq 0 ] && EXPECT=(--expect 29)            # pzk_table.txt alone: all 29 rows must be read
step "public roots" python3 "$HERE/known_roots.py" --bin "$V40" --threads "$THREADS" ${EXPECT[@]+"${EXPECT[@]}"} "$HERE/pzk_table.txt" "$@"
step "stop and resume" env BITS=$RBITS "$HERE/resume_check.sh" "$V40" "$B/cc_ref"
step "hunt mode" "$HERE/hunt_check.sh" "$V40" "$B/cc_ref"

echo
if [ $fail -eq 0 ]; then echo "run_tests: ALL PASSED"; else echo "run_tests: FAILURES (see above)"; fi
exit $fail
