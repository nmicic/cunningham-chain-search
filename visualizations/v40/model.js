/* Independent teaching model. No CUDA runtime or network required. */
const V40 = (() => {
  'use strict';
  const range = n => Array.from({length: n}, (_, i) => i);
  const sum = a => a.reduce((x, y) => x + y, 0);
  const primes = range(1501).filter(n => n > 1 && !range(Math.floor(Math.sqrt(n)) - 1).some(i => n % (i + 2) === 0));
  const mod = (x, q) => (x % q + q) % q;
  const terms = (p, sign, d) => range(d).map(i => (p + sign) * 2 ** i - sign);
  // Return the index of the first divisible term, or -1. Here p > q.
  function hit(p, sign, depth, q) {
    let r = mod(p, q);
    for (let t = 0; t < depth; t++) {
      if (!r) return t;
      r = mod(2 * r + sign, q);
    }
    return -1;
  }
  function residues(sign, depth, q) {
    return range(q).filter(r => hit(r, sign, depth, q) === -1);
  }
  function toyLines(sign, depth) {
    return range(30).filter(a => [2,3,5].every(q => hit(a, sign, depth, q) < 0));
  }
  // Bits are stored in increasing Q order. Index zero is the LSB.
  function masks(p, depth, qs, width = 64) {
    let keep = range(width).map(() => 1);
    const layers = qs.map(q => {
      const row = range(width).map(i => +(hit(p + i * 30, 1, depth, q) < 0));
      keep = row.map((b, i) => keep[i] & b);
      return row;
    });
    return {layers, keep};
  }
  const hex = bits => '0x' + BigInt('0b' + [...bits].reverse().join('')).toString(16).padStart(Math.ceil(bits.length / 4), '0');
  // Coordinates from the 88-bit sweep. Recompute the primorial, lattice coordinates
  // and chunk start using integers only. Keep the 88-bit values as BigInt.
  const root = 0xb149165114f43bf4f72249n;
  const lo = root >> 66n << 66n;
  const M = primes.filter(q => q <= 41).reduce((m,q) => m * BigInt(q), 1n);
  const Q = Number(root / M - lo / M);
  const seg = 121280;
  const local = Q % seg;
  const offset = local % 4096;
  const first = root - M * BigInt(offset);
  const sieve = primes.filter(q => q > 41);
  function chunkSteps() {
    // Direct residue checks instead of device pattern tables. Keep snapshots at
    // pair boundaries and actual sparse pass boundaries for this one chunk.
    const bits = new Uint8Array(4096).fill(1);
    const steps = [];
    function snapshot(i, phase) {
      const counts = range(128).map(w => sum(bits.subarray(w*32, w*32+32)));
      steps.push({q:sieve[i-1] || 41, used:i, phase, bits:bits.slice(), counts,
                  alive:sum(counts), words:counts.filter(Boolean).length});
    }
    snapshot(0,'Clipped line');
    let i = 0;
    while (i < sieve.length && steps.at(-1).words) {
      const n = steps.at(-1).words;
      const lanes = n > 16 ? 1 : 32 / 2 ** Math.ceil(Math.log2(n));
      const stamping = i < 48;
      const stop = Math.min(sieve.length, i + (stamping ? 2 : 4 * lanes));
      for (; i < stop; i++) {
        const q = sieve[i], step = Number(M % BigInt(q));
        let r = Number(first % BigInt(q));
        const ok = range(q).map(x => hit(x, 1, 18, q) < 0);
        for (let j = 0; j < bits.length; j++) {
          if (!ok[r]) bits[j] = 0;
          r = (r + step) % q;
        }
      }
      snapshot(i, stamping ? 'Stamp pair' : n > 16 ? 'Wide pass' : 'Narrow pass');
    }
    return steps;
  }
  function ballot(counts, word) {
    const row = word >> 5, lane = word & 31;
    const mask = counts.slice(row*32, row*32+32).map(n => +(n > 0));
    const prior = counts.slice(0, row*32).filter(Boolean).length;
    const before = sum(mask.slice(0, lane));
    return {row, lane, mask, prior, before, rank:counts[word] ? prior + before : null};
  }
  // Small demonstration numbers only. Trial division supplies ground truth here.
  function divisor(n) {
    for (let i=2; i*i<=n; i++) if (n%i===0) return i;
    return n;
  }
  function checks(n) {
    let d=n-1, s=0;
    while (d%2===0) { d/=2; s++; }
    let v=1;
    for (let j=0; j<d; j++) v=v*2%n;
    const squares=[v];
    for (let j=0; j<s; j++) squares.push(squares[j]**2 % n);
    return {d, s, squares, fermat:squares[s]===1, strong:v===1 || squares.slice(0,s).includes(n-1),
            prime:divisor(n)===n};
  }
  // Reported wall times in seconds from src/cuda/README_v40.md, in table order.
  const runs = [
    ['88 bits · first kind · 2⁶⁶ integers',18,500.98,86.30,5.00,1],
    ['88 bits · first kind · 2⁶² integers',18,31.18,8.48,0.77,1],
    ['69 bits · second kind · 2⁶⁰ integers',16,32.42,10.79,0.76,1],
    ['64 bits · first kind · 2⁵⁸ integers',12,164.91,42.85,1.44,51],
    ['64 bits · second kind · 2⁵⁸ integers',12,175.59,42.93,1.44,40]
  ];
  // Median seconds and reported ratios, Ryzen 7 7700 with 16 threads.
  const cpuRuns = [
    ['52-bit band · D = 11',15.98,11.22,2.97,3.78,77],
    ['89 bits · first 2⁵⁹ · D = 18',14.16,14.16,2.23,6.36,0],
    ['153 bits · first 2⁵⁴ · D = 15',8.69,6.68,0.92,7.26,0],
    ['88 bits · CC18a · D = 18',7.16,7.16,1.23,5.84,1],
    ['135 bits · CC15a · D = 15',8.68,6.69,0.92,7.23,1]
  ];
  return {cpuRuns, range, sum, primes, mod, terms, hit, residues, toyLines, masks, hex,
          root, lo, M, Q, local, offset, first, sieve, chunkSteps, ballot, divisor, checks, runs};
})();
if (typeof module !== 'undefined') module.exports = V40;
