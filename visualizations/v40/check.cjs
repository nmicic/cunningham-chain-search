// From the repository root, run node visualizations/v40/check.cjs.
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const m = require('./model.js');

// Check the lattice without the model's modular recurrence.
for (const sign of [-1,1]) {
  for (let d=1; d<=6; d++) {
    for (const q of [2,3,5,7,11,13]) {
      const expected = m.range(q).filter(r =>
        m.range(d).every(i=>(2**i*(r+sign)-sign)%q!==0));
      assert.deepEqual(m.residues(sign,d,q),expected);
    }
    const starts=m.range(30).filter(r=>m.range(d).every(i=>
      [2,3,5].every(q=>(2**i*(r+sign)-sign)%q!==0)));
    assert.deepEqual(m.toyLines(sign,d),starts);
  }
}
assert.deepEqual(m.toyLines(1,4),[29]);
for (const d of [4,6]) {
  for (const end of [13,23,41,59]) {
    const qs=m.primes.filter(q=>q>5 && q<=end);
    for (let j=0; j<8; j++) {
      const base=89+j*64*30;
      const {keep}=m.masks(base,d,qs);
      for (let b=0;b<64;b++) {
        const p=base+b*30;
        const expected=m.range(d).every(i=>qs.every(q=>(2**i*(p+1)-1)%q!==0));
        assert.equal(keep[b],+expected);
      }
    }
  }
}
assert.equal(m.hex(m.masks(89,4,[7,11,13]).keep),'0x81321440c2814e09');
assert.equal(m.Q,140464);
assert.equal(m.offset,2800);
assert.equal(m.first+2800n*m.M,m.root);
assert.equal(m.root % m.M,48601248700289n);
assert.equal(m.lo,0xb149140000000000000000n);
assert.equal(m.M,304250263527210n);
// Independently factor-screen absolute chain terms. Check the first killing
// prime for every position against every intermediate mask in the replay.
const steps=m.chunkSteps();
const primes=[];
for (let q=2;q<=1500;q++) if (primes.every(r=>q%r)) primes.push(q);
assert.deepEqual(primes,m.primes);
for (let j=0;j<4096;j++) {
  const x = m.first + BigInt(j)*m.M;
  const terms=m.range(18).map(i=>((x+1n)<<BigInt(i))-1n);
  const killed=primes.find(q=>terms.some(t=>t%BigInt(q)===0n)) ?? Infinity;
  for (const s of steps) assert.equal(s.bits[j],+(s.q<killed));
}
for (const s of steps) {
  let slot=0;
  for (let w=0;w<128;w++) {
    const b=m.ballot(s.counts,w);
    assert.equal(b.rank,s.counts[w]?slot++:null);
  }
  assert.equal(s.words,slot);
}
assert.deepEqual(steps.slice(24).map(s=>[s.q,s.words,s.alive]),
  [[283,7,7],[389,3,3],[599,1,1],[1489,1,1],[1499,1,1]]);
assert.equal(m.ballot(steps[24].counts,87).rank,2);
assert.equal(m.hex(steps.at(-1).bits.slice(87*32,88*32)),'0x00010000');
assert.equal(m.checks(341).fermat,true);
assert.equal(m.checks(341).strong,false);
assert.equal(m.checks(2047).strong,true);
assert.equal(m.checks(2047).prime,false);
assert.deepEqual(m.terms(89,1,7),[89,179,359,719,1439,2879,5759]);
for (const t of m.terms(89,1,6)) assert.equal(m.divisor(t),t);
assert.equal(13*443,5759);
// Catch transcription drift between the sweep selector and engine documentation.
const docs=fs.readFileSync(path.resolve(__dirname,'../../src/cuda/README_v40.md'),'utf8');
const rows=docs.split('\n').filter(l=>l.startsWith('| kind ') && l.includes('prefix 0b'));
assert.equal(rows.length,m.runs.length);
rows.forEach((row,i)=>{
  const cells=row.split('|');
  assert.deepEqual(cells.slice(2,7).map(s=>parseFloat(s)),m.runs[i].slice(1));
});
const cpuDocs=fs.readFileSync(path.resolve(__dirname,'../../src/cpu/README_v40.md'),'utf8');
const cpuRows=cpuDocs.split('\n').filter(l=>/^\| (52-bit-full|\d+-bit-CC)/.test(l));
assert.equal(cpuRows.length,m.cpuRuns.length);
cpuRows.forEach((row,i)=>{
  assert.deepEqual(row.split('|').slice(4,9).map(s=>parseFloat(s)),m.cpuRuns[i].slice(1));
});
console.log('Passed both kinds, 64-bit masks, every bit at all 29 warp states, primality examples and ten benchmark rows.');
