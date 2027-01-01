#!/usr/bin/env python3
"""Find public chain roots again with cc_gmp_v40.

For each row (case), cc_gmp_v40 sweeps a small window that contains the root:
--bits is the bit length of the root and --prefix is made of its top bits,
leaving a window of 2^W integers (W = --window, at most bits - 8). The root
must be reported exactly once, with its full length.

Input lines (empty lines and lines starting with '#' are skipped; any other
line must be a row in one of these formats):
  CC<len><a|b> 0x<root>
      for example pzk_table.txt. --target and --log are len, --depth is len
      minus --depth-slack (at least 1).
  <id> <len> 0x<root> <bits> <target> [--line-depth N | --depth N]
      root list format, kind from --kind. <bits> must be the bit length of
      the root and <target> 1..len. --target and --log are <target>; --depth
      is N+1 for --line-depth N, N for --depth N, otherwise <target> minus
      --depth-slack (at least 1), and it may not exceed <target>.
A malformed row, a file without rows, or a number of cases other than
--expect N stops the script before anything runs. The summary counts cases
and distinct roots (kind and root).

Usage: known_roots.py [--bin ./cc_gmp_v40] [--window 34] [--depth-slack 0]
                      [--threads N] [--kind 1] [--expect N] [--verbose] FILE...
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
import time

ROW_CC = re.compile(r'^CC(\d+)([ab])\s+0x([0-9a-fA-F]+)\s*$')
ROW_LIST = re.compile(r'^\S+\s+(\d+)\s+0x([0-9a-fA-F]+)\s+(\d+)\s+(\d+)(\s.*)?$')


def depth_of(flags):
    """Depth set by the extra flags of a root-list row, or None."""
    depth = None
    for i in range(0, len(flags), 2):
        flag, value = flags[i], flags[i + 1] if i + 1 < len(flags) else ''
        if flag not in ('--line-depth', '--depth') or not re.fullmatch(r'\d+', value):
            raise ValueError('unknown flag or missing value: %s' % ' '.join(flags[i:i + 2]))
        if depth is not None:
            raise ValueError('depth given twice')
        depth = int(value) + 1 if flag == '--line-depth' else int(value)
    return depth


def read_rows(path, list_kind):
    """Rows of one file as (len, kind, root, target, depth or None), and the errors."""
    rows, errors = [], []
    with open(path) as f:
        for num, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            try:
                m = ROW_CC.match(line)
                if m:
                    length = int(m.group(1))
                    if length < 1:
                        raise ValueError('length must be at least 1')
                    kind = 1 if m.group(2) == 'a' else 2
                    rows.append((length, kind, int(m.group(3), 16), length, None))
                    continue
                m = ROW_LIST.match(line)
                if not m:
                    raise ValueError('malformed row')
                length, root = int(m.group(1)), int(m.group(2), 16)
                bits, target = int(m.group(3)), int(m.group(4))
                depth = depth_of((m.group(5) or '').split())
                if bits != root.bit_length():
                    raise ValueError('bits %d, but the root has %d bits' % (bits, root.bit_length()))
                if not 1 <= target <= length:
                    raise ValueError('target %d is not in 1..%d' % (target, length))
                if depth is not None and not 1 <= depth <= target:
                    raise ValueError('depth %d is not in 1..%d (target)' % (depth, target))
                rows.append((length, list_kind, root, target, depth))
            except ValueError as e:
                errors.append('%s:%d: %s: %s' % (path, num, e, line))
    if not rows:
        errors.append('%s: no rows' % path)
    return rows, errors


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('files', nargs='+')
    ap.add_argument('--bin', default='./cc_gmp_v40')
    ap.add_argument('--window', type=int, default=34)
    ap.add_argument('--depth-slack', type=int, default=0)
    ap.add_argument('--threads', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--kind', type=int, default=1, choices=(1, 2))
    ap.add_argument('--expect', type=int, metavar='N', help='number of cases the files must hold')
    ap.add_argument('--verbose', action='store_true')
    args = ap.parse_args()
    if args.depth_slack < 0:
        ap.error('--depth-slack must not be negative')

    cases, errors = [], []
    for path in args.files:
        rows, errs = read_rows(path, args.kind)
        cases += rows
        errors += errs
    if errors:
        for e in errors:
            print('known_roots: ' + e, file=sys.stderr)
        sys.exit('known_roots: %d error(s) in the input files, nothing run' % len(errors))
    if args.expect is not None and len(cases) != args.expect:
        sys.exit('known_roots: %d case(s) in the input files, --expect %d; nothing run'
                 % (len(cases), args.expect))
    distinct = len({(kind, root) for _, kind, root, _, _ in cases})

    failed = 0
    t_start = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, 'out.txt')
        for length, kind, root, target, depth in cases:
            bits = root.bit_length()
            window = min(args.window, bits - 8)
            prefix = '0b' + bin(root)[2:2 + bits - window]
            if depth is None:
                depth = max(1, target - args.depth_slack)
            letter = 'a' if kind == 1 else 'b'
            if os.path.exists(out):
                os.remove(out)
            cmd = [args.bin, '--kind', str(kind), '--bits', str(bits), '--prefix', prefix,
                   '--target', str(target), '--depth', str(depth), '--log', str(target),
                   '--sequential', '--threads', str(args.threads), '--report', '0', '--quiet',
                   '--output', out]
            t0 = time.time()
            run = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            dt = time.time() - t0
            reports = []
            if os.path.exists(out):
                with open(out) as f:
                    for line in f:
                        m = ROW_CC.match(line.strip())
                        if m and int(m.group(3), 16) == root:
                            reports.append((int(m.group(1)), m.group(2)))
            ok = (run.returncode == 0 and 'SEARCH COMPLETE' in run.stdout
                  and reports == [(length, letter)])
            if not ok:
                failed += 1
            if args.verbose or not ok:
                print('%s CC%d%c 0x%x (%d bits, window 2^%d, target %d, depth %d): reports %s, %.2fs'
                      % ('ok  ' if ok else 'FAIL', length, letter, root, bits, window, target, depth,
                         reports, dt))
                if run.returncode != 0:
                    print(run.stdout[-2000:])
    print('known_roots: %d case(s), %d distinct root(s), %d found, %d failed, window 2^%d, depth slack %d, %.1fs'
          % (len(cases), distinct, len(cases) - failed, failed, args.window, args.depth_slack,
             time.time() - t_start))
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
