/* A lesson lives in the URL fragment. All navigation also works under file://. */
(() => {
'use strict';
const $ = id => document.getElementById(id);
const {range, sum, hit, residues, terms, toyLines, primes, masks, hex, ballot, root, checks, runs} = V40;
const fmt = n => n.toLocaleString('en-US');
const index = n => String(n).padStart(2, '0');
const selected = (val, target) => `aria-pressed="${val === target}"`;
const tag = (s,cl='') => `<span class="${cl}">${s}</span>`;
const title = (h,p) => `<h1>${h}</h1><p class="lede">${p}</p>`;
const stat = (name,val) => `<div><small>${name}</small><strong>${val}</strong></div>`;
const pills = (labels,i) => labels.map((l,j)=>`<button data-index="${j}" ${selected(j,i)}>${l}</button>`).join('');
const choose = (id,callback) => {
  $(id).onclick = e => {
    const b = e.target.closest('button[data-index]');
    if (b) callback(+b.dataset.index);
  };
};
function mark(id,i) {
  $(id).querySelectorAll('button[data-index]').forEach(b=>b.setAttribute('aria-pressed',+b.dataset.index === i));
}
// A dense word grid gets a single tab stop. Vertical moves follow its actual
// column count, including after a resize or a change in device orientation.
function arrowGrid(id) {
  $(id).onkeydown=e=>{
    const b=e.target.closest('button[data-index]');
    if (!b) return;
    const cols=getComputedStyle(b.parentElement).gridTemplateColumns.split(' ').length;
    const moves={ArrowLeft:-1, ArrowRight:1, ArrowUp:-cols, ArrowDown:cols};
    if (!(e.key in moves)) return;
    e.preventDefault();
    const buttons=$(id).querySelectorAll('button');
    const next=buttons[+b.dataset.index+moves[e.key]];
    if (next) next.click();
  };
}
const lines = [
  ['search','Search path','Overview','README',search],
  ['lattice','Residue lattice','Mathematics','math',lattice],
  ['cpu','CPU bit masks','CPU','cpu',cpu],
  ['cuda','CUDA warp','GPU','cuda',cuda],
  ['checks','Chain checks','Verification','math',verify],
  ['schedule','Scheduling','Concurrency','cuda',schedule],
  ['speed','Speedup','Benchmarks','performance',speed]
];
const page = $('lesson');
const nav = i => `#${lines[i][0]}`;
$('chapters').innerHTML = lines.map((c,i)=>`<a href="${nav(i)}"><span>${index(i+1)}</span>${c[1]}</a>`).join('');
$('mobile').innerHTML = lines.map((c,i)=>`<option value="${nav(i)}">${index(i+1)} · ${c[1]}</option>`).join('');
$('mobile').onchange = e => {location.hash=e.target.value;};
function mount() {
  const i = Math.max(0,lines.findIndex(c=>c[0]===location.hash.slice(1)));
  $('chapters').querySelectorAll('a').forEach((a,j)=>j===i?a.setAttribute('aria-current','page'):a.removeAttribute('aria-current'));
  $('mobile').value = nav(i);
  $('notes').href = `../../docs/v40/${lines[i][3]}.md`;
  $('chapter').textContent = `${index(i+1)} / 07  ·  ${lines[i][2]}`;
  document.title=`${lines[i][1]} · Inside v40`;
  $('turn').innerHTML = (i?`<a href="${nav(i-1)}">← ${lines[i-1][1]}</a>`:'')+
    (i===6?'<a href="#search">Back to the start ↑</a>':`<a href="${nav(i+1)}">Next · ${lines[i+1][1]} →</a>`);
  lines[i][4]();
  window.scrollTo(0,0);
}
window.addEventListener('hashchange',()=>{mount();page.focus({preventScroll:true});});
function search() {
  const stages = [
    ['Integer window','2⁶⁶',66,'Choose an interval','The first 22 bits of the 88-bit candidate are fixed. The remaining 66 bits describe 73,786,976,294,838,206,464 consecutive integers. A sweep must account for every possible start in that window.','--bits 88 --prefix 0b1011000101001001000101'],
    ['Lattice positions','13,094,230,080,242',Math.log2(13094230080242),'Skip impossible starts','Every term exceeds the sieve limit. A small prime dividing any of the first 18 terms rules out the start. Combine the allowed residues for primes through 41. Only about one position per 5.64 million integers remains to sieve.','p = P₀ + a + Q × 41#'],
    ['Sieve survivors','88,046,441',Math.log2(88046441),'Clear bits in parallel','The GPU uses periodic masks for primes 43 through 283, then visits nonempty words for the remaining primes through 1,499. About 6.72 positions per million survive this stage.','k_sieve → g_sieve_chunk'],
    ['Fermat passes','19,002,263',Math.log2(19002263),'Spend more on fewer','Reconstruct each surviving p and test whether 2 raised to p − 1 has remainder 1 modulo p. All odd primes pass. Some composites also pass, so this is still a filter.','k_prp → g_fermat'],
    ['Reported root','1',0,'Check both directions','A second GPU filter tests possible chain links. Host workers recover the start, repeat the stronger tests with GMP and report the full length. The 19 million figure counts passes before chain filtering.','k_chain → gpu_analyze → analyze_candidate']
  ];
  const widths=stages.map(s=>s[2]*1.4);
  const funnel = stages.map((s,i)=>{
    const a=widths[i]/2, b=(widths[i+1]||0)/2, y=i*56+28;
    return `<polygon points="${50-a},${y} ${50+a},${y} ${50+b},${y+56} ${50-b},${y+56}" fill="${['#bdebd5','#92d5bc','#62b99d','#258c77','#096854'][i]}"/>`;
  }).join('');
  page.innerHTML = title('From 2⁶⁶ integers to one chain','How did an RTX 5090 search this window in about five seconds? Start with a real 88-bit search. Select a stage to see which work disappears and why.')+`
  <div class="stack">
    <div class="intro">
      <section class="panel">
        <div class="between"><h2>First kind · depth 18</h2><span class="eyebrow">Measured sweep</span></div>
        <div class="funnel" id="funnel">
          <svg aria-hidden="true" viewBox="0 0 100 280" preserveAspectRatio="none">${funnel}<circle cx="50" cy="252" r="1.7" fill="#096854"/></svg>
          ${stages.map((s,i)=>`<button data-index="${i}" ${selected(i,1)}><span>${s[0]}</span><span class="mono">${s[1]}</span></button>`).join('')}
        </div>
        <div class="small">Width follows log₂(count). The dot marks the final root.</div>
      </section>
      <section class="dark" id="stageInfo" aria-live="polite">
        <div id="step" class="eyebrow"></div><h2 id="explain"></h2>
        <p id="reason"></p><code id="call"></code>
        <button id="advance"></button>
      </section>
    </div>
    <section class="panel">
      <h2>Same mathematics, two ways to run it</h2>
      <div class="flow"><b>CPU</b><span><strong>Build</strong>Lattice lines</span><span><strong>Sieve</strong>64-bit words</span><span><strong>Test</strong>Strong base 2</span><span><strong>Confirm</strong>GMP &amp; output</span></div>
      <div class="flow"><b>CUDA</b><span><strong>Host</strong>Batch lines</span><span class="device"><strong>GPU sieve</strong>32-bit words</span><span class="device"><strong>GPU filters</strong>Fermat &amp; links</span><span><strong>Host</strong>Strong test &amp; GMP</span></div>
      <div class="legend"><span><b class="allowed">CPU</b> host work</span><span><b style="background:#e8f1fb;color:#244e7b">GPU</b> device work</span></div>
    </section>
    <details><summary>Inspect all 18 terms of the public chain</summary>
      <p>Start at the recorded root. Double and add one at each step. The list uses exact integer arithmetic.</p>
      <ol class="mono">${range(18).map(i=>`<li>${((root+1n)<<BigInt(i))-1n}</li>`).join('')}</ol>
      <p class="small">The repository’s <a href="../../tools/verify_cc18.py">independent verification script</a> checks primality and both boundaries using PARI/GP.</p>
    </details>
    <small>Counts from the <a href="../../docs/v40/performance.md">CC18a case study</a>. The interactive examples run locally in your browser.</small>
  </div>`;
  let stage;
  function show(i) {
    stage=i;
    mark('funnel',i);
    $('step').textContent=`Stage ${index(i+1)} / 05`;
    ['explain','reason','call'].forEach((id,j)=>$(id).textContent=stages[i][j+3]);
    $('advance').textContent=i===4?'Start again ↺':'Next stage →';
  }
  choose('funnel',show);
  $('advance').onclick=()=>show((stage+1)%5);
  show(1);
}

function lattice() {
  page.innerHTML=title('Which starts are impossible?','A small factor in any required term kills the entire start. Test all residues at once, then combine the safe choices into lines of candidates.')+`
  <div class="stack">
    <div class="tools">
      <div id="kind" class="buttons">${pills(['First kind · +1','Second kind · −1'],0)}</div>
      <label>Depth D <input id="depth" type="range" min="1" max="6" value="4"><output id="depthValue"></output></label>
    </div>
    <section class="panel stack">
      <div class="between"><h2>Follow a candidate</h2><div class="buttons" id="samples"></div></div>
      <div id="example" aria-live="polite"></div>
      <div class="rule"></div>
      <div class="between"><h2>One prime at a time</h2>
      <label>Prime q <select id="q">${[3,5,7,11,13].map(q=>`<option ${q===5?'selected':''}>${q}</option>`).join('')}</select></label></div>
      <p class="small">Each column assumes a different starting remainder r. Read down to see the chain remainders modulo q. A zero rules out the whole column.</p>
      <div id="matrix" class="matrix"></div>
      <div class="legend"><span><b class="killed">0</b> divisible</span><span><b class="allowed">✓</b> allowed</span><span>× forbidden</span></div>
      <div id="residueInfo" class="box"></div>
    </section>
    <section class="panel stack">
      <div class="between"><h2>Combine primes 2, 3 and 5</h2><span class="eyebrow">M = 30</span></div>
      <div class="residues" id="lines"></div>
      <p id="crt"></p>
      <div id="formula" class="formula"></div>
      <small>Teaching range starts at 60, so no tested prime equals a term. The row above always uses 2, 3 and 5. Larger primes act in the next sieve. The actual engine requires a larger sieve limit.</small>
    </section>
  </div>`;
  let sign=1, sample=0;
  function draw(){
    const d=+$('depth').value, q=+$('q').value;
    $('depthValue').value=d;
    const p=(sign===1?[89,119,149]:[79,91,109])[sample];
    const chain=terms(p,sign,d), ok=residues(sign,d,q), a=toyLines(sign,d);
    const killed = hit(p,sign,d,q);
    $('example').innerHTML=`<div class="formula">tᵢ = 2ⁱ(p ${sign===1?'+ 1) − 1':'− 1) + 1'}</div>
      <div class="termLine">${chain.map(t=>`<b class="${t%q?'allowed':'killed'}"><small>mod ${q} = ${t%q}</small>${fmt(t)}</b>`).join(tag('→'))}</div>
      <p class="hint">${killed===-1?`All ${d} terms avoid divisibility by ${q}. Other factors can still rule out ${p}.`:`Term t<sub>${killed}</sub> is ${chain[killed]} = ${q} × ${chain[killed]/q}. This prime rules out ${p}.`}</p>`;
    $('matrix').style.setProperty('--q',q);
    $('matrix').innerHTML=tag('r')+range(q).map(r=>tag(r,r===p%q?'allowed':'off')).join('')+
      range(d).map(i=>tag(`t<sub>${i}</sub>`)+range(q).map(r=>{
        const m=terms(r,sign,d)[i]%q;
        return tag(m,!m?'killed':r===p%q?'allowed':'off');
      }).join('')).join('')+tag('')+range(q).map(r=>ok.includes(r)?tag('✓','allowed'):tag('×','killed')).join('');
    $('residueInfo').innerHTML=`<b>${ok.length} of ${q} remainders allowed</b> · <code>{${ok.join(', ')}}</code>. The selected candidate starts in column ${p%q}. Repeated zeros in one column exclude that residue only once.`;
    $('lines').innerHTML=range(30).map(i=>tag(i,a.includes(i)?'allowed':'off')).join('');
    $('crt').innerHTML=`The Chinese remainder theorem gives <strong>${a.length} line${a.length===1?'':'s'} per 30 integers</strong>. Multiply the allowed counts for each prime, ${[2,3,5].map(m=>residues(sign,d,m).length).join(' × ')}. ${p} has remainder ${p%30} modulo 30 and ${a.includes(p%30)?'lies on a green line.':'fails the lattice.'}`;
    $('formula').textContent=`a = ${a[0]}    →    `+range(5).map(j=>60+a[0]+30*j).join(' · ')+' · …';
  }
  function preset(i) {
    sign=i?-1:1;
    sample=0;
    mark('kind',i);
    $('depth').value=i?3:4;
    $('samples').innerHTML=pills(i?[79,91,109]:[89,119,149],0);
    draw();
  }
  choose('kind',preset);
  choose('samples',i=>{sample=i;mark('samples',i);draw();});
  $('depth').oninput=draw;
  $('q').onchange=draw;
  preset(0);
}
function bitstrip(bits,label,chosen,interactive=false) {
  return `<div class="bits">${bits.map((b,i)=>{
    const cl=(b?'allowed':'off')+(i===chosen?' hit':'');
    const tip=`${label}, bit ${i} = ${b}`;
    return interactive?`<button class="${cl}" data-index="${i}" tabindex="${i===chosen?0:-1}" aria-label="${tip}" title="${tip}">${b}</button>`:`<span class="${cl}" title="${tip}">${b}</span>`;
  }).join('')}</div>`;
}
function cpu() {
  page.innerHTML = title('Replace 64 tests with one AND','On the first-kind line p = 89 + 30Q, every start already avoids 2, 3 and 5 for the required terms. A bit represents one Q. A zero in any mask removes that position.')+`
  <div class="stack">
    <div class="tools"><div id="cpuDepth" class="buttons">${pills(['D = 4','D = 6'],0)}</div>
      <label>Inspect bit <input id="bit" type="range" min="0" max="63" value="2"><output id="bitNo"></output></label></div>
    <section class="panel">
      <div class="between"><h2>Word 0 · Q = 0…63</h2><span class="eyebrow">Teaching model</span></div>
      <p class="hint">Read low to high, left to right across rows. The hexadecimal form has the usual most significant digit first. Select any bit in the result.</p>
      <div id="patterns"></div>
      <div id="and"></div>
      <div id="examine" class="box" style="margin-top:16px" aria-live="polite"></div>
    </section>
    <section class="panel stack">
      <div class="between"><h2>Drop empty words</h2>
      <div class="buttons" id="list">${pills(['13','23','41','59'],2)}</div></div>
      <p class="small">Choose the last sieve prime above. Each cell below represents 64 consecutive positions and shows the number of set bits. Try depth 6, then extend the sieve from 13 to 59.</p>
      <div class="units" id="wordList"></div>
      <div id="sparse" class="formula"></div>
      <small>The CPU applies periodic masks first, then visits only the word indices that remain on the list. This miniature uses three stamped primes through 13 and treats larger primes as listed.</small>
    </section>
    <details><summary>How can you reuse this pattern on the next word?</summary><p>For a prime q, a bit repeats after q positions. Shifting by 64 positions advances a fixed phase modulo q. The phase returns after q words because 64 is coprime to odd q. The CPU precomputes this cycle, starts at a phase determined by the line and segment, and wraps around. In the actual <a href="../../docs/v40/cpu.md">21-bit CPU trace</a>, bit 37 of word 38 survives 2,259 such prime filters.</p></details>
  </div>`;
  let d=4, lim=41;
  function show() {
    const bit=+$('bit').value, p=89+30*bit, qs=[7,11,13];
    const {layers,keep}=masks(89,d,qs);
    $('bitNo').value=bit;
    const label=(s,b)=>`<div class="masklabel"><b>${s}</b><span>${hex(b)}</span></div>`;
    $('patterns').innerHTML=layers.map((b,i)=>label('q = '+qs[i],b)+bitstrip(b,'q = '+qs[i],bit)).join('')+'<hr class="rule" style="border:0;margin:16px 0">';
    $('and').innerHTML=label(`AND · ${sum(keep)} live`,keep)+bitstrip(keep,'result',bit,true);
    const factors=qs.map(q=>[q,hit(p,1,d,q)]).filter(x=>x[1]!==-1);
    $('examine').innerHTML=`<strong>Bit ${bit} represents ${fmt(p)}.</strong> `+(keep[bit]?
      'All three masks retain it. A later prime or a primality test may still remove it.':
      factors.map(([q,i])=>`Prime ${q} divides t<sub>${i}</sub> = ${fmt(terms(p,1,d)[i])}.`).join(' '));
    const counts=range(8).map(i=>sum(masks(89+1920*i,d,primes.filter(q=>q>5&&q<=lim)).keep));
    const live=range(8).filter(i=>counts[i]);
    $('wordList').innerHTML=counts.map((n,i)=>`<div class="center ${n?'allowed':'off'}" style="padding:8px 0;border-radius:6px"><small>W${i}</small><br><b>${n}</b></div>`).join('');
    $('sparse').textContent=`list = [${live.join(', ')}] · ${sum(counts)} bits set out of 512`;
  }
  $('bit').oninput=show;
  arrowGrid('and');
  choose('cpuDepth',i=>{d=[4,6][i];mark('cpuDepth',i);show();});
  choose('list',i=>{lim=[13,23,41,59][i];mark('list',i);show();});
  choose('and',i=>{$('bit').value=i;show();$('and').querySelectorAll('button')[i].focus({preventScroll:true});});
  show();
}

function cuda() {
  const steps=V40.chunkSteps(), target=V40.offset>>5;
  let w=target;
  page.innerHTML=title('Inside a CUDA warp','A warp has 32 threads, called lanes. Each lane holds four 32-bit words. Together they sieve 4,096 positions. Replay the actual chunk containing the 88-bit CC18a root.')+`
  <div class="stack">
    <div class="buttons" id="jump">${pills(['Start','After 12 primes','All 48 stamps','Final sieve'],2)}</div>
    <section class="panel stack">
      <div class="between"><h2 id="pass"></h2><span class="eyebrow">Computed replay</span></div>
      <label class="controls broad">Sieve step <input id="primeStep" type="range" min="0" max="${steps.length-1}" value="24"><output id="stepNo"></output></label>
      <div class="statrow" id="stats"></div>
      <div>
        <div class="wordMap" id="map"></div>
        <p class="hint">Each cell is one word. Its number counts live bits. Words 0–31 form the first group, then 32–63 and so on. Narrow screens wrap each group onto two rows.</p>
      </div>
      <div class="between">
        <div class="legend"><span><b class="off">0</b> empty</span><span><b class="allowed">1–4</b> sparse</span><span><b style="background:var(--jade);color:white">5+</b> dense</span><span>◩ root word</span></div>
        <button id="locate">Find the CC18a bit</button>
      </div>
      <div class="rule"></div>
      <div id="rank" aria-live="polite"></div>
      <div id="inside"></div>
      <div id="warpNote" class="box"></div>
    </section>
    <details><summary>Locate the root without rounding an 88-bit integer</summary>
      <p>Use the first-kind depth-18 window from chapter 1. Its lattice step is 41# = ${fmt(V40.M)}. The root has Q = ${fmt(V40.Q)}. In the second segment of size 121,280 this gives local position ${fmt(V40.local)}. Subtract four complete 4,096-position chunks and we land on bit ${fmt(V40.offset)} within chunk 4.</p>
      <p><code>2,800 = (23 + 32 × 2) × 32 + 16</code>. Lane 23 holds this bit during stamping. Compaction may assign the word to different lanes later.</p>
      <p>To reproduce the figure, <a href="model.js">the model</a> checks the modular recurrence directly with exact integer starting coordinates. It reconstructs the live bits and pass boundaries from the recorded configuration. The replay has no device timing data.</p>
    </details>
  </div>`;
  function draw() {
    const i=+$('primeStep').value, s=steps[i], after=i>24;
    const b=ballot(s.counts,w), targetBit=w===target?V40.offset%32:-1;
    mark('jump',[0,6,24,steps.length-1].indexOf(i));
    $('stepNo').value=`${i} / ${steps.length-1}`;
    $('pass').textContent=`${s.phase} · through ${s.q}`;
    $('stats').innerHTML=stat('Primes after 41#',s.used+' / 226')+stat('Live words',s.words+' / 128')+stat('Live positions',fmt(s.alive)+' / 4,096');
    $('map').innerHTML=range(32).map(l=>tag(l,'axis')).join('')+
      s.counts.map((n,j)=>`<button data-index="${j}" tabindex="${w===j?0:-1}" class="${n===0?'off':n<5?'live':'dense'} ${j===w?'hit':''}" title="Word ${j} · ${n} bits" aria-label="Word ${j}, ${n} live bits${j===target?', contains CC18a':''}" aria-pressed="${w===j}">${j===target?'<span class="marker"></span>':''}${n}</button>`).join('');
    $('rank').innerHTML=`<h3>Word ${w} · stamping lane ${b.lane} · register ${b.row}</h3>
      <div class="hint">Word = lane + 32 × register. ${w===target?'Bit 16 is the known CC18a root.':'Select a word or jump back to the root.'}</div>`;
    const bits=Array.from(s.bits.slice(w*32,w*32+32));
    $('inside').innerHTML=`<div class="masklabel"><b>Word bits · low first</b><span>${hex(bits)}</span></div>`+bitstrip(bits,'word',targetBit)+
      `<div class="masklabel"><b>${after?'Live original words':'Ballot for this group'}</b><span>${hex(b.mask)}</span></div>`+bitstrip(b.mask,'word occupancy',b.lane);
    const pos=b.rank===null?'This word is empty and needs no slot.':`Slot ${b.rank} = ${b.prior} live words in previous groups + ${b.before} earlier live lanes here.`;
    const next=s.words>16?'A wide pass assigns one word to each lane slot.':`A narrow pass can give ${32/2**Math.ceil(Math.log2(s.words))} lanes to each surviving word.`;
    $('warpNote').innerHTML=after?`<strong>Listed primes.</strong> The grid keeps original word indices for reference. The kernel now works on a packed list. ${i===steps.length-1?'One bit reaches the Fermat kernel.':next}`:
      `<strong>${i<24?'If we compacted now':'Compaction after stamping'}</strong> · ${pos} ${i<24?'Each set ballot bit identifies one nonempty word. The actual kernel waits for all 48 primes.':next}`;
  }
  $('primeStep').oninput=draw;
  arrowGrid('map');
  choose('jump',i=>{$('primeStep').value=[0,6,24,steps.length-1][i];draw();});
  choose('map',i=>{w=i;draw();$('map').querySelectorAll('button')[w].focus({preventScroll:true});});
  $('locate').onclick=()=>{w=target;draw();};
  draw();
}
function verify() {
  const cases=[89,179,341,2047,119];
  page.innerHTML=title('Why check the same number twice?','A fast filter may let a composite through. Test small numbers in isolation to see why the GPU and host use different checks, then recover a chain from the middle.')+`
  <div class="stack">
    <div class="buttons" id="cases">${pills(cases,2)}</div>
    <div class="cols">
      <section class="panel stack">
        <h2>Repeated squaring</h2>
        <div id="power"></div>
        <p class="small">Write n − 1 as an odd d times a power of two. Start with 2<sup>d</sup> mod n and square repeatedly. The last remainder is the Fermat result. The host can reject a composite earlier.</p>
      </section>
      <section class="panel stack" aria-live="polite">
        <h2>Compare the decisions</h2>
        <div id="verdict"></div>
        <p class="small">The first two decisions model the individual base-2 tests. Small factors would already remove these composites during a real sweep. For these small values trial division supplies the answer.</p>
      </section>
    </div>
    <section class="panel stack">
      <div class="between"><h2>Where is the root?</h2><div class="buttons" id="start">${pills(['Start at 89','Start at 179','Start at 359'],1)}</div></div>
      <div id="chain"></div>
      <label class="tools"><input type="checkbox" id="window"> Move the lower bound from 80 to 150</label>
      <div id="rootResult" class="box"></div>
      <small>First kind, D = 4, minimum report length 4, upper bound 400. Each selectable member has four prime terms from there. The engine can follow a chain beyond the search interval.</small>
    </section>
    <details><summary>What does v40 actually confirm?</summary><p>The device also tests potential chain links to reach the report threshold. The host checks a candidate with a strong base-2 test and, for a promising chain, uses <code>mpz_probab_prime_p(n, 25)</code> on the walk in both directions. That gives probable primes. A publishable proof can check all terms and both composite boundaries independently.</p></details>
  </div>`;
  function show(i) {
    mark('cases',i);
    const n=cases[i], t=checks(n);
    $('power').innerHTML=`<div class="formula">${n} − 1 = ${t.d} × 2<sup>${t.s}</sup></div>
      <div class="termLine">${t.squares.map((v,j)=>`<b class="${v===n-1?'allowed':v===1?'off':'killed'}"><small>2<sup>${t.d*2**j}</sup> mod ${n}</small>${v}</b>`).join(tag('→'))}</div>
      <p class="hint">A strong pass requires the first value to be 1 or a value before the last square to equal n − 1 = ${n-1}.</p>`;
    const line=(name,ok,why)=>`<div class="box between"><b>${name}</b><span class="${ok?'allowed':'killed'}" style="padding:2px 6px">${why}</span></div>`;
    $('verdict').innerHTML=line('GPU · Fermat',t.fermat,t.fermat?'Pass':'Reject')+
      line('Host · strong base 2',t.strong,t.strong?'Pass':'Reject')+
      line('Trial division',t.prime,t.prime?'Prime':`${V40.divisor(n)} × ${n/V40.divisor(n)}`);
  }
  let start=1;
  function walk() {
    const low=$('window').checked?150:80, a=[89,179,359,719,1439,2879];
    const current=a[start];
    $('chain').innerHTML=`<div class="termLine"><b class="killed"><small>composite</small>44</b> → ${a.map((v,j)=>`<b class="${j===start?'allowed':'off'}"><small>${j===start?'candidate':j===0?'root':'prime'}</small>${v}</b>`).join(tag('→'))} → <b class="killed"><small>13 × 443</small>5759</b></div>`;
    $('rootResult').innerHTML=current<low?'89 lies outside this interval. Select 179 to see how an in-range member can still report it.':
      `From ${current} the host walks back ${start} link${start===1?'':'s'} and counts ${6-start} terms forward, including ${current}. <strong>${start===(low===80?0:1)?'Report CC6a with root 89.':'Suppress the duplicate.'}</strong> `+
      (low===80?'The root itself is in the sweep.':'179 is the first in-range member with enough prime terms. It reports the below-range root.');
  }
  choose('cases',show);
  choose('start',i=>{start=i;mark('start',i);walk();});
  $('window').onchange=walk;
  show(2);walk();
}

function schedule() {
  page.innerHTML=title('Keep work moving and results ordered','On a GPU, the CPU can prepare a new batch while an earlier batch runs. On a CPU sweep, workers can finish out of order. Both engines have to know which results are safe to save.')+`
  <div class="stack">
    <section class="panel stack">
      <div class="between"><h2>Two CUDA streams</h2><span class="eyebrow">Illustrative timeline</span></div>
      <p class="small">Read across the rows. A and C reuse one slot. B uses the other. The host can reuse a slot after copying its candidates to a separate job. The columns show a possible order of events, with arbitrary durations.</p>
      <div id="timeline" class="timeline"></div>
      <div class="legend"><span><b class="allowed">P</b> prepare</span><span><b style="background:var(--sea)">S</b> sieve</span><span>F · Fermat</span><span>L · links</span><span>V · collect &amp; verify</span></div>
      <label class="controls broad">Step <input type="range" min="0" max="8" value="4" id="tick"><output id="tickNo"></output></label>
      <div id="timeMsg" class="box"></div>
    </section>
    <section class="panel stack">
      <div class="between"><h2>How far can a sweep commit?</h2><button id="restart">Reset example</button></div>
      <p class="small">Select unfinished units in any order. Units 2 and 3 have finished ahead of unit 1. Watch the safe boundary jump when you fill a gap.</p>
      <div id="units" class="units"></div>
      <div class="legend"><span><b style="background:var(--jade);color:white">✓</b> safe prefix</span><span><b style="background:#ffdfaf">○</b> finished, waiting</span><span>· unfinished</span></div>
      <div id="committed" class="box" aria-live="polite"></div>
      <p class="small">A safe prefix can advance the checkpoint only after its records are written and synced. In the actual implementation CPU batches and CUDA jobs can keep the boundary farther back. This model tracks individual units.</p>
    </section>
    <section class="panel stack">
      <div class="between"><h2>Sweep or random hunt?</h2><span class="eyebrow">Expected coverage</span></div>
      <label class="controls broad">Visits <input type="range" min="0" max="300" value="100" step="5" id="visits"><output id="nVisits"></output></label>
      <div id="coverage"></div>
      <small>For 100 equally likely units, each independent random draw misses a given unit with probability 0.99. After k draws the expected fraction seen is 1 − 0.99<sup>k</sup>. A sweep visits each unit once and stops. Different seeds cannot guarantee disjoint coverage. Use separate prefixes for that.</small>
    </section>
  </div>`;
  const rows=[['Prepare','A...B.C..'],['Stream 0','.SSFL..SS'],['Stream 1','.....SFL.'],['Check','.....AA.B']];
  // The host can prepare C once the candidate list for A has been copied.
  const text=[
    'Prepare compact descriptions of the lines and segment offsets for batch A.',
    'Launch A on stream 0. A sieve block takes pieces of a unit.',
    'A is still sieving. The device marks small-prime failures in parallel.',
    'A reconstructs sieve survivors and applies the first Fermat filter.',
    'The device checks A’s links. In a hunt the host can draw B’s units before waiting.',
    'B begins sieving. The host collects A’s candidate list. Its analysts begin rechecking the chains.',
    'Stream 1 tests B. The driver prepares C while the analysts finish A in their own memory.',
    'The device can accept C on stream 0 while B is queued or running on stream 1. Concurrent execution depends on resources.',
    'The host collects and checks B as C continues. A backlog can make the driver help with verification.'
  ];
  function time() {
    const i=+$('tick').value;
    $('tickNo').value=i+1;
    $('timeline').innerHTML=rows.map(([name,pattern],r)=>`<b>${name}</b>`+[...pattern].map((ch,j)=>
      tag(ch==='.'?'·':r===0?'P'+ch:r===3?'V'+ch:ch+(r===2?'B':j<6?'A':'C'),
        (ch==='.'?'':r===0||r===3?'host':'device')+(j===i?' lit':''))).join('')).join('');
    $('timeMsg').textContent=text[i];
  }
  let done;
  function draw() {
    const next=done.indexOf(false)<0?done.length:done.indexOf(false);
    $('units').innerHTML=done.map((v,j)=>`<button data-index="${j}" class="${j<next?'saved':v?'waiting':''}" aria-label="Unit ${j}, ${j<next?'safe':v?'waiting':'unfinished'}" aria-disabled="${v}">${j} ${j<next?'✓':v?'○':'·'}</button>`).join('');
    const pending=done.filter(Boolean).length-next;
    $('committed').innerHTML=`<strong>next_unit = ${next}</strong> · ${pending} finished beyond the boundary. ${next===8?'All eight units are safe to commit.':`Resume would restart at ${next} if this boundary was saved.`}`;
  }
  function reset(){done=[true,false,true,true,false,true,false,false];draw();}
  choose('units',i=>{done[i]=true;draw();$('units').querySelectorAll('button')[i].focus({preventScroll:true});});
  $('restart').onclick=reset;
  $('tick').oninput=time;
  function visits(){
    const n=+$('visits').value;
    $('nVisits').value=n;
    $('coverage').innerHTML=['Sweep','Random hunt'].map((l,i)=>{
      const x=i?100*(1-.99**n):Math.min(n,100);
      return bar(l,x,x.toFixed(1)+'%',i?'#4173a1':'var(--jade)');
    }).join('');
  }
  $('visits').oninput=visits;
  reset();time();visits();
}
function bar(label,pct,val,color) {
  return `<div class="barLabel"><span>${label}</span><strong>${val}</strong></div><div class="bar"><div style="width:${pct}%;background:${color}"></div></div>`;
}
function speed() {
  page.innerHTML=title('Where the hundredfold gain came from','Compare complete searches over identical intervals. Separate the number of positions the engine visits from the time it spends per position. Both changed in v40.')+`
  <div class="stack">
    <div class="tools"><label>Window <select id="run">${runs.map(([name,d],i)=>`<option value="${i}">${name} · D = ${d}</option>`).join('')}</select></label></div>
    <section class="intro">
      <div class="panel">
        <div class="between"><h2>Elapsed time</h2><span class="eyebrow">Linear scale · seconds</span></div>
        <div id="times"></div>
        <p class="hint">Benchmark hardware included a Ryzen 9 7950X and an RTX 5090. CPU v40 used 30 threads. CUDA v40 used eight host threads. Timings include process startup.</p>
      </div>
      <div class="dark stack" id="ratio" aria-live="polite"></div>
    </section>
    <section class="dark stack">
      <div class="between"><h2>Decompose the 2⁶⁶ case</h2><span class="eyebrow">Fixed example</span></div>
      <div class="factor" id="factors"></div>
      <p>Moving primes 37 and 41 into the lattice keeps 19 of 37 and 23 of 41 residues. That accounts for the first factor. The second compares whole pipelines, including very different sieve and primality work.</p>
      <small>Here both rates use the same end-to-end wall times as the first row. The CUDA engine’s internal rate omits startup. Mixing those clocks gives a different answer.</small>
    </section>
    <section class="panel stack">
      <div class="between"><h2>Does size matter?</h2><span class="eyebrow">Depth 12 · hunts</span></div>
      <div class="buttons" id="metric">${pills(['Fixed 2⁸⁰ window','Expanding windows'],0)}</div>
      <div id="scaling"></div>
      <p id="interpret"></p>
      <small>Equivalent integers per second = positions per second × lattice modulus / number of allowed lines. Each chart scales its longest bar to the available width. Repeated hunt visits count again.</small>
    </section>
    <section class="panel stack">
      <div class="between"><h2>CPU improvements over v34</h2><span class="eyebrow">Ryzen 7 7700 · 16 threads</span></div>
      <div class="tools"><label>CPU window <select id="cpuRun">${V40.cpuRuns.map(([name],i)=>`<option value="${i}">${name}</option>`).join('')}</select></label></div>
      <div id="cpuBars"></div>
      <div id="cpuResult" aria-live="polite" class="box"></div>
      <small>Median wall time over three sweeps. The deeper v34 setting uses primes through 20,000, matching v40’s default CPU sieve. The published ratios use times before rounding.</small>
    </section>
    <p class="small">Data from <a href="../../src/cuda/README_v40.md">CUDA</a> and <a href="../../src/cpu/README_v40.md">CPU measurements</a>. See the <a href="../../docs/v40/performance.md">performance chapter</a> for coverage checks and a benchmarking protocol.</p>
  </div>`;
  function compare() {
    const i=+$('run').value;
    const [,d,old,cpuTime,gpuTime,count]=runs[i];
    $('times').innerHTML=[old,cpuTime,gpuTime].map((t,j)=>bar(
      [i===2||i===4?'GPU v15b':'GPU v15','CPU v40','GPU v40'][j],100*t/old,t.toFixed(2)+' s',
      ['#8ca5a1','#4173a1','var(--jade)'][j])).join('');
    $('ratio').innerHTML=`<div class="eyebrow">GPU v40 vs ${i===2||i===4?'v15b':'v15'}</div><div class="big">${(old/gpuTime).toFixed(1)}×</div>
      <p>${(cpuTime/gpuTime).toFixed(1)}× the speed of CPU v40. All three returned ${count===1?'the same in-range root':'the same '+count+' in-range roots'} at depth ${d}.</p>
      <small>${i===0?'A long sweep makes startup a smaller fraction of the total.':'About 0.35 s of GPU startup matters on this short sweep.'}</small>`;
  }
  const factor=45455256372240/13094230080242, ratio=runs[0][2]/runs[0][4];
  $('factors').innerHTML=`<span><b>${factor.toFixed(2)}×</b>fewer positions</span>×<span><b>${(ratio/factor).toFixed(2)}×</b>positions / second</span>≈<span><b>${ratio.toFixed(1)}×</b>wall speedup</span>`;
  function cpuCompare() {
    const [,base,deep,v40,ratio,count]=V40.cpuRuns[+$('cpuRun').value];
    $('cpuBars').innerHTML=[base,deep,v40].map((t,j)=>bar(
      ['v34 default','v34 deep','v40'][j],100*t/Math.max(base,deep),t.toFixed(2)+' s',
      ['#8ca5a1','#4173a1','var(--jade)'][j])).join('');
    $('cpuResult').innerHTML=`<strong>${ratio.toFixed(2)}×</strong> against the faster v34 run. ${count?'All three settings found '+count+' in-range root'+(count===1?'':'s')+'.':'All three returned zero in-range roots. Use a known-positive window to test for missing chains too.'}`;
  }
  $('cpuRun').onchange=cpuCompare;
  cpuCompare();
  $('run').onchange=compare;
  function scaling(i){
    mark('metric',i);
    const v=i?[58.50,58.87,58.09]:[461,391,279];
    $('scaling').innerHTML=v.map((x,j)=>bar([89,160,256][j]+' bits',100*(i?2**(x-Math.max(...v)):x/Math.max(...v)),i?`2<sup>${x.toFixed(2)}</sup> integers/s`:x+' B positions/s','var(--jade)')).join('');
    $('interpret').textContent=i?'The windows have 2⁸⁸, 2¹⁵⁹ and 2¹⁶⁰ integers. The lattice grows from 59# to 97#, removing more positions per integer. This offsets part of the cost of wider arithmetic.':'Hold the lattice at 53# and the width constant. At 256 bits the device handles about 39% fewer positions per second than at 89 bits. Here B means billion.';
  }
  choose('metric',scaling);scaling(0);compare();
}
mount();
})();
