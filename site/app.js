// The pages of the site. The data and the search are in search.js.
import {DB, KINDS, NORM8_PAIRS, PIECE, PRIMES, fingerprint, identifyInput, piecesOf} from './search.js';
import {MATH, TEXT} from './text.js';

const V = document.getElementById('v'), $ = id => document.getElementById(id);
// ROOT: the site; BASE: the pages in the language of the document, ROOT or ROOT + 'ja/'
const ROOT = new URL('.', import.meta.url), BASE = new URL('.', document.baseURI), DATA = new URL(`data/${document.body.dataset.version}/`, ROOT), FILES = new URL(`files/${document.body.dataset.version}/`, ROOT);
const T = TEXT[document.documentElement.lang], DEF = T.def;
const TITLE = document.title;
const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'}[c]));
const num = n => String(n).replace(/\B(?=(\d{3})+(?!\d))/g, ',');
const mb = b => b < 1e5 ? '<0.1 MB' : (b / 1e6).toFixed(1) + ' MB';
const NUMBER = 1000000; // the example of a number
const link = label => `<a class="mono" href="L/${label}">${label}</a>`;
const icon = name => `<svg class="i" aria-hidden="true"><use href="${ROOT.pathname}icons.svg#${name}"></use></svg>`;
const term = (key, html) => `<button type="button" class="term" popovertarget="pop" data-def="${key}">${html}</button>`; // html without its own link; opens DEF[key]
const h2 = (id, html) => `<h2 id="${id}">${html}</h2>`;
const struct = s => esc(s).replace(/ x /g, ' × ').replace(/\^(?:\(([0-9+\-]+)\)|([0-9+\-]+))/g, '<sup>$1$2</sup>').replace(/_(?:\(([0-9A-Za-z+\-]+)\)|([0-9A-Za-z+\-]+))/g, '<sub>$1$2</sub>');
let db, gs; // gs: groups.json, facts on the groups Aut L that are not in the rows, by [order,number] or the earlier label
const groups = () => gs ||= fetch(new URL('groups.json', ROOT)).then(r => { if (!r.ok) throw new Error(`groups.json: HTTP ${r.status}`); return r.json(); }).catch(e => { gs = null; throw e; });

async function get(name, {from, length, progress} = {}) {
  if (length) {
    const ps = piecesOf(from, length), bs = await Promise.all(ps.map(i => get(`${name}/${i}.bin`))), z = new Uint8Array(await new Blob(bs).arrayBuffer());
    if (z.length < from - ps[0] * PIECE + length) throw new Error(`${name}: incomplete`);
    return z.slice(from - ps[0] * PIECE, from - ps[0] * PIECE + length).buffer;
  }
  const r = await fetch(new URL(name, FILES));
  if (!r.ok) throw new Error(`${name}: HTTP ${r.status}`);
  if (!progress) return r.arrayBuffer();
  const parts = [], rd = r.body.getReader(); let n = 0;
  for (;;) { const {done, value} = await rd.read(); if (done) break; parts.push(value); n += value.length; progress(name, n); }
  return new Blob(parts).arrayBuffer();
}

// ---- definitions: one popover, filled before it opens (its place is set in theme.js)
document.body.insertAdjacentHTML('beforeend', '<div id="pop" popover role="dialog" aria-labelledby="pop-h" tabindex="-1"></div><div id="live" class="vh" role="status"></div>');
addEventListener('click', e => { const b = e.target.closest?.('[data-def]'); if (b) $('pop').innerHTML = `<h2 id="pop-h">${DEF[b.dataset.def][0]}</h2><p>${DEF[b.dataset.def][1]}</p>`; }, true);
const announce = t => { $('live').textContent = t; };

// ---- conditions of the search. They are a list fs of [type, values]; F gives for each type the query for DB.search, the
// parameter of the address (?aut=48-200&k_max=13&a12=60-) and the text of the condition in force
const span = (a, b) => a === b ? a : `${a}-${b}`;
const unspan = s => { const m = /^(\d*)(-?)(\d*)$/.exec(s); return m && (m[2] ? [m[1], m[3]] : [m[1], m[1]]); };
const between = (a, b) => a === b ? `= ${num(a)}` : !b ? `≥ ${num(a)}` : !a ? `≤ ${num(b)}` : `${num(a)}–${num(b)}`;
const YES = new Set(['0', '1']);
const REPO = 'https://github.com/roiban1344/dim32-extremal-even-unimodular-lattices', KIT = REPO + '/tree/main/verify', RELEASE = REPO + '/releases/tag/v2026-12-29', HEXAGON = '2612.11235'; // RELEASE has the PDF files of the paper, HEXAGON is the number of the paper on Hexagon
const doi = d => `<a href="https://doi.org/${d}">doi:${d}</a>`, DATASET = '10.5281/zenodo.25716020', RECORD = '10.5281/zenodo.25716515';
const F = { // many: the type can occur more than once
  aut: {q: (q, v) => { if (v[0]) q.autMin = BigInt(v[0]); if (v[1]) q.autMax = BigInt(v[1]); }, out: v => ['aut', span(...v)], read: (k, s) => k === 'aut' && unspan(s), chip: v => `${MATH.order} ${between(...v)}`},
  group: {q: (q, v) => { if (v[0]) q.group = v[0]; }, out: v => ['group', v[0]], read: (k, s) => k === 'group' && [s], chip: v => /^\s*\[\s*\d+\s*,\s*\d+\s*\]\s*$/.test(v[0]) ? `${MATH.aut} ≅ ${esc(v[0])}` : T.chip.group(esc(v[0]))},
  prime: {many: true, q: (q, v) => { (q.primes ||= []).push(Number(v[0])); }, out: v => ['prime', v[0]], read: (k, s) => k === 'prime' && /^\d+$/.test(s) && PRIMES.includes(Number(s)) && [String(Number(s))], chip: v => T.chip.prime(v[0])},
  rank: {q: (q, v) => { if (v[0]) q.rankMin = Number(v[0]); if (v[1]) q.rankMax = Number(v[1]); }, out: v => ['two_rank', span(...v)], read: (k, s) => k === 'two_rank' && unspan(s), chip: v => T.chip.rank(between(...v))},
  trivial: {q: (q, v) => { q.trivial = v[0] === '1'; }, out: v => ['trivial', v[0]], read: (k, s) => k === 'trivial' && YES.has(s) && [s], chip: v => v[0] === '1' ? MATH.trivial : MATH.nontrivial},
  two: {q: (q, v) => { q.two = v[0] === '1'; }, out: v => ['two_group', v[0]], read: (k, s) => k === 'two_group' && YES.has(s) && [s], chip: v => T.chip.two(v[0] === '1')},
  has: {many: true, q: (q, v) => { q.kinds = (q.kinds || 0) | KINDS[v[0]]; }, out: v => ['has', v[0]], read: (k, s) => k === 'has' && Object.hasOwn(KINDS, s) && [s], chip: v => T.has[v[0]]},
  kmax: {q: (q, v) => { if (v[0]) q.kMin = Number(v[0]); if (v[1]) q.kMax = Number(v[1]); }, out: v => ['k_max', span(...v)], read: (k, s) => k === 'k_max' && unspan(s), chip: v => `${MATH.k} ${between(...v)}`},
  a: {many: true, q: (q, v) => { if (v[1] || v[2]) (q.a ||= []).push({k: Number(v[0]), min: Number(v[1]), max: v[2] ? Number(v[2]) : Infinity}); }, out: v => ['a' + v[0], span(v[1], v[2])], read: (k, s) => { const m = /^a(9|[12]\d|3[0-2])$/.exec(k), r = m && unspan(s); return r && [m[1], ...r]; }, chip: v => `${MATH.ak(v[0])} ${between(v[1], v[2])}`},
  literature: {q: q => { q.literature = true; }, out: () => ['literature', '1'], read: (k, s) => k === 'literature' && s === '1' && [], chip: () => T.chip.literature},
};
// the primes of the form: the odd ones that occur, and those that the address asks for
const usedPrimes = () => PRIMES.filter(p => p > 2 && db.groups.some(g => g.primes.includes(p)) || fs.some(([t, v]) => t === 'prime' && Number(v[0]) === p));

const FP = 'cf099a0bc0f1c1d126beef7ed8a879bd'; // the fingerprint of 32.2.11.224.1, an example
const PER = 50, EXTRA = [11, 12, 13, 14, 15, 16];
let fs = [], page = 0, desc = false, extra = [], res = null, seq = 0;
const query = () => { const q = {}; for (const [t, v] of fs) F[t].q(q, v); return q; };
function address() {
  const p = new URLSearchParams();
  for (const [t, v] of fs) { const [k, s] = F[t].out(v); if (s !== '') p.append(k, s); }
  if (desc) p.set('order', 'desc'); if (page) p.set('page', page + 1);
  const s = p.toString().replace(/%2C/g, ','); return './' + (s ? '?' + s : '');
}
function readAddress() {
  fs = []; page = 0; desc = false;
  for (const [k, s] of new URLSearchParams(location.search)) {
    if (k === 'order') desc = s === 'desc'; else if (k === 'page') page = Math.max(0, (parseInt(s, 10) || 1) - 1);
    else for (const [t, f] of Object.entries(F)) { const v = f.read(k, s); if (v && F[t].out(v)[1] !== '') { fs = fs.filter(x => x[0] !== t || f.many && x[1].join() !== v.join()); fs.push([t, v]); } }
  }
}

function searchPage() {
  readAddress();
  const way = (href, i, [name, text]) => `<li><a href="${href}">${icon(i)}<span><b>${name}</b><small>${text}</small></span>${icon('arrow-right')}</a></li>`, narrow = matchMedia('(max-width:940px)').matches;
  V.innerHTML = `<div class="intro${fs.length ? ' short' : ''}"><div><h1 tabindex="-1">${T.home}</h1><p>${T.searchIntro(num(db.total), (html, k = 'lattice') => term(k, html))}</p>
  <form class="open" id="go"><label for="go-q">${T.openLabel}</label><div><input id="go-q" placeholder="${T.goHint}" aria-describedby="go-e go-m" autocomplete="off" autocapitalize="off" spellcheck="false"><button class="pri">${T.go}</button></div>
  <dl class="examples" id="go-e"><dt>${T.example(T.label)}</dt><dd>${link(db.label(0))}</dd><dt>${T.example(term('number', DEF.number[0]))}</dt><dd><a class="mono" href="L/${NUMBER}">${NUMBER}</a></dd><dt>${T.example(T.name)}</dt><dd><a href="L/${db.label([...db.names].find(([, n]) => n.includes('BW32'))[0])}">BW32</a></dd><dt>${T.example(term('fp', DEF.fp[0]))}</dt><dd><a class="mono" href="F/${FP}">${FP}</a></dd></dl><p class="error" id="go-m" role="alert"></p><section id="go-r" role="status"></section></form></div>
  <ul class="ways" aria-label="${T.ways}">${way('identify', 'scan-search', T.way.identify)}${way('tables', 'table-2', T.way.tables)}${way('data', 'download', T.way.data)}${way('about#video', 'play', T.way.video)}</ul></div>
  <div class="finder"><details id="fp" ${narrow ? '' : 'open'}><summary>${icon('sliders-horizontal')}<span>${T.conditions}</span></summary><form id="ff" autocomplete="off"></form></details>
  <section aria-label="${T.search}"><div class="head"><div id="cnt" role="status"></div><div><button id="ord" title="${T.reverse}"></button><button id="cols" popovertarget="cd">${icon('columns-3')}${T.columns}</button><button id="csv" title="${T.csvTitle}">${icon('download')}<span>${T.csv}</span></button></div></div>
  <fieldset id="cd" class="menu" popover data-align="end"><legend>${T.form.number}</legend>${EXTRA.map(k => `<label><input type="checkbox" value="${k}" ${extra.includes(k) ? 'checked' : ''}><span>${MATH.ak(k)}</span></label>`).join('')}</fieldset>
  <div class="chips" id="fl"></div><div id="tb"></div><div class="head"><div id="pr" class="note"></div><div id="pg"></div></div><p class="note" style="margin-top:var(--s4)">${T.csvNote(`<a href="data">${T.page.data}</a>`)}</p></section></div>`;
  $('go').addEventListener('submit', async e => {
    e.preventDefault(); clearGo();
    const i = $('go-q'), t = i.value, now = () => i.isConnected && i.value === t; // not if another page or another input came meanwhile
    try { const r = await find(t.trim()); if (!now()) return; if (r.length === 1) go('L/' + db.label(r[0])); else if (r.length) $('go-r').innerHTML = candidates(r); else $('go-m').textContent = T.goNone; } catch (x) { if (now()) $('go-m').textContent = T.error + x.message; }
  });
  const clearGo = () => { $('go-m').textContent = $('go-r').textContent = ''; };
  $('go-q').addEventListener('input', clearGo);
  $('ord').addEventListener('click', () => { desc = !desc; page = 0; remember(); show().catch(failed); });
  $('csv').addEventListener('click', csv);
  $('cd').addEventListener('change', () => { extra = [...$('cd').querySelectorAll(':checked')].map(x => Number(x.value)); show().catch(failed); });
  $('ff').addEventListener('change', () => { if (readForm()) changed(); });
  $('ff').addEventListener('submit', e => { e.preventDefault(); if (!readForm()) return $('ff').querySelector('[aria-invalid="true"]').focus(); if (matchMedia('(max-width:940px)').matches) { $('fp').open = false; $('cnt').scrollIntoView(); } });
  drawForm(); drawChips(); run();
}
const remember = () => { history.replaceState(null, '', new URL(address(), BASE)); otherLanguage(); };
function changed() { page = 0; remember(); drawChips(); run(); }

const box = (t, v, name, text) => `<input data-t="${t}" value="${esc(v)}" aria-label="${name}" placeholder="${name}" ${text ? '' : 'inputmode="numeric"'}>`;
const range = (t, v, name, more = '') => `<span class="range${more ? ' k' : ''}" role="group" aria-label="${name}">${more}${box(t, v.at(-2), T.from)}<span aria-hidden="true">–</span>${box(t, v.at(-1), T.to)}</span>`;
const sizes = v => range('a', v, 'a_k', `<select data-t="a" aria-label="k">${Array.from({length: 24}, (_, i) => `<option ${String(i + 9) === v[0] ? 'selected' : ''}>${i + 9}</option>`).join('')}</select>`);
function drawForm() {
  const all = t => fs.filter(x => x[0] === t).map(x => x[1]), one = (t, d) => all(t)[0] || d, L = T.form;
  const field = (label, html, hint) => `<div class="field"><span>${label}</span>${html}${hint ? `<span class="hint">${hint}</span>` : ''}</div>`;
  const choice = (t, name, o) => `<select data-t="${t}" aria-label="${name}"><option value="">${T.any}</option>${o.map(([k, x]) => `<option value="${k}" ${one(t, [''])[0] === k ? 'selected' : ''}>${x}</option>`).join('')}</select>`;
  const checks = (t, o) => `<span class="checks">${o.map(([k, x]) => `<label class="check"><input type="checkbox" data-t="${t}" value="${k}" ${all(t).some(v => v[0] === k) ? 'checked' : ''}><span>${x}</span></label>`).join('')}</span>`;
  const A = all('a');
  $('ff').innerHTML = `<fieldset><legend>${term('aut', DEF.aut[0])} ${MATH.aut}</legend>
  ${field(L.order, range('aut', one('aut', ['', '']), '|Aut L|'))}
  ${field(L.trivial, choice('trivial', L.trivial, [['1', 'Aut L = {±1}'], ['0', 'Aut L ≠ {±1}']]))}
  ${field(term('group', L.group), box('group', one('group', [''])[0], L.groupHint, true))}
  ${field(L.primes, checks('prime', usedPrimes().map(p => [String(p), p])))}
  ${field(L.two, choice('two', L.two, [['1', T.isTwo], ['0', T.notTwo]]))}
  ${field(term('rank', L.rank), range('rank', one('rank', ['', '']), L.rank))}
  ${field(L.has, checks('has', Object.entries(T.has)))}</fieldset>
  <fieldset><legend>${term('frame', L.frames)}</legend>
  ${field(`${term('kmax', DEF.kmax[0])} ${MATH.k}`, range('kmax', one('kmax', ['', '']), 'k_max'))}
  ${field(L.number, `<span id="as">${(A.length ? A : [['12', '', '']]).map(sizes).join('')}</span><button type="button" class="quiet" id="more">${icon('plus')}${L.addSize}</button>`)}</fieldset>
  <fieldset><legend>${L.other}</legend>${checks('literature', [['1', L.literature]]).replace('value="1" ', all('literature').length ? 'value="1" checked' : 'value="1"')}</fieldset>
  <p class="error" id="fe" role="alert"></p><button class="pri" id="apply"></button>`;
  $('more').addEventListener('click', () => {
    const used = [...$('as').querySelectorAll('select')].map(x => Number(x.value)), k = [12, 13, 14, 15, 16, 11, 10, 9].find(x => !used.includes(x)) || 17;
    $('as').insertAdjacentHTML('beforeend', sizes([String(k), '', ''])); $('as').lastElementChild.querySelector('input').focus();
  });
}
function readForm() { // the form -> fs; false and a message if a number is not one
  const out = [], f = $('ff'); let ok = true;
  for (const x of f.querySelectorAll('input[inputmode]')) { x.value = x.value.replace(/[,\s]/g, ''); const good = /^\d*$/.test(x.value); x.toggleAttribute('aria-invalid', !good); if (!good) { x.setAttribute('aria-invalid', 'true'); ok = false; } }
  $('fe').textContent = ok ? '' : T.notNumber; if (!ok) return false;
  const values = (t, root = f) => [...root.querySelectorAll(`[data-t="${t}"]`)].map(x => x.value.trim());
  for (const t of Object.keys(F)) {
    if (t === 'a') for (const g of $('as').children) { const v = values('a', g); if (v[1] || v[2]) out.push([t, v]); }
    else if (['prime', 'has', 'literature'].includes(t)) for (const x of f.querySelectorAll(`[data-t="${t}"]:checked`)) out.push([t, t === 'literature' ? [] : [x.value]]);
    else { const v = values(t); if (v.some(Boolean)) out.push([t, v]); }
  }
  fs = out; return true;
}
function drawChips() {
  $('fl').innerHTML = fs.map(([t, v], i) => `<button type="button" class="chip" data-f="${i}" title="${T.removeFilter}"><span class="vh">${T.removeFilter}: </span><span>${F[t].chip(v)}</span>${icon('x')}</button>`).join('') + (fs.length ? `<button type="button" class="quiet" id="clr">${T.clear}</button>` : '');
  const drop = f => { fs = f; drawForm(); changed(); ($('fl').querySelector('button') || $('ord')).focus(); };
  for (const b of $('fl').querySelectorAll('.chip')) b.addEventListener('click', () => drop(fs.filter((_, i) => i !== Number(b.dataset.f))));
  $('clr')?.addEventListener('click', () => drop([]));
}
// No list and no CSV of earlier conditions beside the present ones: a search starts with res = null, and show() sets the
// controls again; the table is cleared if files must be loaded or if something fails.
function clearList() { for (const id of ['tb', 'pr', 'pg']) $(id).textContent = ''; }
function failed(e) {
  if (!$('tb')) return;
  res = null; clearList(); $('ord').disabled = $('csv').disabled = $('cols').disabled = true;
  $('cnt').textContent = T.error + e.message; $('apply').textContent = T.search;
  $('tb').innerHTML = `<div class="empty"><button type="button" id="again">${T.again}</button></div>`; $('again').addEventListener('click', () => run());
}
async function run() {
  const me = ++seq, q = query(), need = db.needs(q).filter(n => n[0] === 't'), got = {};
  const all = need.reduce((s, n) => s + db.meta.cols[n.slice(1)][1], 0);
  const say = t => { if (me === seq && $('cnt')) $('cnt').textContent = t; };
  res = null; $('ord').disabled = $('csv').disabled = $('cols').disabled = true; $('apply').textContent = T.search;
  for (const b of $('pg').querySelectorAll('button')) b.disabled = true;
  if (need.length) clearList();
  $('tb').setAttribute('aria-busy', 'true');
  if (all > 1e6) say(T.loading(mb(all)));
  try {
    const r = await db.search(q, (n, b) => { got[n] = b; if (all > 1e6) say(T.loading(mb(all), mb(Object.values(got).reduce((a, x) => a + x, 0)))); });
    if (me !== seq || !$('tb')) return;
    res = r; page = Math.min(page, Math.max(0, Math.ceil(r.count / PER) - 1)); await show();
  } catch (e) { if (me === seq) failed(e); }
  finally { if (me === seq) $('tb')?.setAttribute('aria-busy', 'false'); }
}
const columns = (ks, rows) => { // the data of the table columns ks for these rows
  const m = new Set(rows.map(r => db.groupOf(r)).filter(g => g.trivial).map(g => g.k)), rest = rows.some(r => r >= db.T);
  return Promise.all([rest && db.attributes(), rest && groups(), rest && ks.length && db.frames(), ...ks.flatMap(k => [...m].filter(x => x > k).map(x => db.column(`${k}-${x}`)))]);
};
async function show() {
  if (!res) return;
  const me = seq, n = res.count, from = page * PER, last = Math.max(0, Math.ceil(n / PER) - 1), len = Math.min(PER, n - from);
  const rows = desc ? DB.page(res, n - from - len, len).reverse() : DB.page(res, from, len);
  const info = (await columns(extra, rows))[1];
  if (me !== seq || !$('tb')) return;
  $('cnt').textContent = T.results(num(n)); $('apply').textContent = T.apply(num(n));
  $('ord').innerHTML = `${icon(desc ? 'arrow-down' : 'arrow-up')}${T.label}`; $('ord').disabled = $('csv').disabled = $('cols').disabled = !n;
  // a heading: [name, symbol, narrow]; a narrow screen shows only the last one that is given ('': none)
  const head = [[term('number', DEF.number[0]), '', DEF.number[0]], [term('label', T.label), '', ''], [term('aut', DEF.aut[0]), MATH.aut], [term('kmax', DEF.kmax[0]), MATH.k], [term('akmax', DEF.akmax[0]), MATH.a], ...extra.map(k => ['', MATH.ak(k)]), [T.nameOrRef]];
  $('tb').innerHTML = n ? stack(head, rows.map(r => { const g = db.groupOf(r);
    return [num(r + 1), link(db.label(r)), autName(r, g, info), g.k, num(g.a), ...extra.map(k => num(db.ak(r, k))), esc(db.names.get(r)?.[0] || db.literature.get(r)?.[0] || '')]; }), i => i === 0 || i > 2 && i < head.length - 1) : `<div class="empty"><p><b>${T.noResults}</b></p><p class="note">${T.noResultsHint}</p></div>`;
  for (const tr of $('tb').querySelectorAll('tbody tr')) { // the whole row opens the lattice, as the label does; text can still be selected
    const a = tr.querySelector('a'), open = e => { if (e.target.closest('a') || e.button > 1 || String(getSelection())) return; if (e.button || e.ctrlKey || e.metaKey || e.shiftKey) window.open(a.href, '_blank', 'noopener'); else a.click(); };
    tr.addEventListener('click', open); tr.addEventListener('auxclick', open);
  }
  const to = [[T.first, 0, page > 0, 'chevrons-left'], [T.previous, page - 1, page > 0, 'chevron-left'], [T.next, page + 1, page < last, 'chevron-right'], [T.last, last, page < last, 'chevrons-right']];
  $('pr').textContent = n ? T.range(num(from + 1), num(from + len), num(n)) : '';
  $('pg').innerHTML = n > PER ? to.map(([t, p, on, i], j) => `<button data-p="${p}" ${on ? '' : 'disabled'}>${j < 2 ? icon(i) + t : t + icon(i)}</button>`).join('') : '';
  for (const b of $('pg').querySelectorAll('button')) b.addEventListener('click', async () => { page = Number(b.dataset.p); remember(); try { await show(); } catch (e) { return failed(e); } $('cnt').scrollIntoView({block: 'start'}); $('tb').querySelector('a')?.focus({preventScroll: true}); announce($('pr').textContent); });
}
// a table that becomes one block per row on a narrow screen: the first cell on its own line, the others with their heading
const stack = (head, rows, right, name = i => head[i][2] ?? (i ? head[i][1] || head[i][0] : '')) => `<div class="scroll"><table class="stack full"><thead><tr>${head.map(([name, symbol], i) => `<th scope="col"${right(i) ? ' class="n"' : ''}>${name}${symbol ? `${name && '<br>'}${symbol}` : ''}</th>`).join('')}</tr></thead><tbody>${rows.map(r => `<tr>${r.map((c, i) => `<td class="${right(i) ? 'n' : ''}${c === '' ? ' none' : ''}">${name(i) ? `<span class="h">${name(i)}</span>` : ''}${c}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
// by the number in the Small Groups Library, which determines the group; a name alone does not
const groupLink = (id, name, html) => `<a href="./?group=${encodeURIComponent(id ? `[${id}]` : name)}" title="${id ? T.sameGroup : T.sameName}">${html}</a>`;
function autName(r, g, info) {
  if (g.trivial) return '<span class="m">{±1}</span>';
  const [id, s] = db.groupName(r, info);
  return s ? struct(s) : `[${id}]`;
}
function abelian(v) { // an abelian group from the orders of cyclic factors, prime powers: [2,2,3] -> C2 × C6
  const by = {}; for (const n of [...v].sort((a, b) => b - a)) (by[[2, 3, 5, 7].find(p => n % p === 0)] ||= []).push(n);
  const c = []; for (const l of Object.values(by)) l.forEach((n, i) => { c[i] = (c[i] || 1) * n; });
  return struct([...new Set(c)].reverse().map(n => { const e = c.filter(x => x === n).length; return `C${n}${e > 1 ? '^' + e : ''}`; }).join(' x ')) || T.trivialGroup;
}
function groupRows(e, row) { // e: an entry of groups.json
  const [size, cls, centre, quotient] = e.core, two = quotient === '1', ab = e.center.reduce((a, n) => a * n, 1) === e.classes;
  const kind = ab ? T.kind.abelian : e.nilpotent ? (two ? T.kind.two(cls) : T.kind.nilpotent) : e.factors.every(([f]) => /^C\d+$/.test(f)) ? T.kind.solvable : e.abelianization.length ? T.kind.insoluble : T.kind.perfect;
  return row(T.groupKind, kind) + (ab ? '' : row(T.center, abelian(e.center)) + row(term('abel', DEF.abel[0]), abelian(e.abelianization)))
    + row(term('factors', DEF.factors[0]), e.factors.map(([f, n]) => struct(f) + (n > 1 ? ` (${n})` : '')).join(', '))
    + (two || ab ? '' : row(`${term('core', DEF.core[0])} ${MATH.core}`, size === 2 ? '{±1}' : T.coreText(size === 4 ? 4 : `2<sup>${Math.log2(size)}</sup>`, cls, abelian(centre))) + row(MATH.quotient, struct(quotient)))
    + row(T.classes, num(e.classes)) + row(term('exponent', DEF.exponent[0]), num(e.exponent));
}
const copy = (id, text, more = '') => `<button type="button" id="${id}" ${more}>${icon('copy')}<span>${text}</span></button>`;
function copyButton(b, text) { // text: a function
  const s = b.querySelector('span'), use = b.querySelector('use'), name = s.textContent, i = use.getAttribute('href');
  b.addEventListener('click', async () => {
    try { await navigator.clipboard.writeText(text()); s.textContent = T.copied; use.setAttribute('href', i.replace('#copy', '#check')); } catch { s.textContent = T.copyFailed; use.setAttribute('href', i.replace('#copy', '#circle-alert')); }
    announce(s.textContent); setTimeout(() => { s.textContent = name; use.setAttribute('href', i); announce(''); }, 2000);
  });
}
const cell = s => /[",\n]/.test(s) ? `"${s.replaceAll('"', '""')}"` : s; // of a CSV file
async function csv() { // in parts, so that the whole text is never one string
  const r = res, down = desc, ks = [...extra], b = $('csv'), s0 = b.querySelector('span'), parts = [], STEP = 200000;
  b.disabled = true;
  try {
    let s = ['label', 'number', 'aut_order', 'group', 'k_max', 'a_kmax', ...ks.map(k => 'a' + k), 'names', 'literature'].join(',') + '\n';
    for (let i = 0; i < r.count; i += STEP) {
      const len = Math.min(STEP, r.count - i), rows = down ? DB.page(r, r.count - i - len, len).reverse() : DB.page(r, i, len);
      const info = (await columns(ks, rows))[1];
      let g;
      for (const x of rows) {
        if (!g || x < g.start || x >= g.end) g = db.groupOf(x);
        s += `32.${g.aut}.${g.k}.${g.a}.${x - g.start + 1},${x + 1},${g.aut},`;
        if (g.trivial) s += 'C2'; else { const [id, name] = db.groupName(x, info); s += cell(name || `[${id}]`); }
        s += `,${g.k},${g.a}`; for (const k of ks) s += ',' + db.ak(x, k);
        s += `,${cell((db.names.get(x) || []).join('; '))},${cell((db.literature.get(x) || []).join('; '))}\n`;
      }
      parts.push(new Blob([s])); s = '';
      s0.textContent = `${Math.round(100 * (i + len) / r.count)}%`; await new Promise(f => setTimeout(f));
    }
    save(new Blob(parts, {type: 'text/csv'}), 'lattices.csv');
  } catch (e) { failed(e); }
  finally { b.disabled = !res?.count; s0.textContent = T.csv; }
}
function save(blob, name) { const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 60000); }

async function find(t) { // label, number (also as 1,000,000), earlier label, fingerprint or name -> rows; several only for a name
  t = t.replace(/\s+/g, ' ');
  const r = db.row(/^\d{1,3}(,\d{3})+$/.test(t) ? t.replaceAll(',', '') : t), one = r => r < 0 ? [] : [r]; if (r >= 0) return [r];
  if (/^32\.\d+\.\d+$/.test(t)) return one(await db.oldLabel(t));
  if (/^[0-9a-f]{32}$/i.test(t)) return one(await db.byFingerprint(t.toLowerCase()));
  return t ? [...db.names].filter(([k, n]) => [...n, ...db.literature.get(k)].some(x => x.toLowerCase() === t.toLowerCase())).map(([k]) => k) : [];
}
const candidates = rows => `<p>${T.several(rows.length)}</p><ul>${rows.map(r => `<li>${link(db.label(r))}${db.names.get(r)?.length ? ` ${esc(db.names.get(r)[0])}` : ''}<br><small>${MATH.order} = ${num(db.groupOf(r).aut)}</small></li>`).join('')}</ul>`;

async function latticePage(text) {
  const here = location.pathname, r = db.row(text);
  if (r < 0) {
    const s = await find(text); if (here !== location.pathname) return;
    if (s.length === 1) return go('L/' + db.label(s[0]) + location.hash, true);
    document.title = T.notFound;
    V.innerHTML = `<h1 tabindex="-1">${T.notFound}</h1><p>${T.notFoundText(`<span class="mono">${esc(text)}</span>`)}</p><p><a class="button" href="./">${icon('search')}${T.search}</a></p>`; return;
  }
  if (text !== db.label(r)) return go('L/' + db.label(r) + location.hash, true); // opened by its number
  const g = db.groupOf(r), [raw, info] = await Promise.all([db.rowText(r), g.trivial || groups()]); if (here !== location.pathname) return;
  const d = JSON.parse(raw), e = !g.trivial && info[d.small_group_id?.join() || d.label_v2], label = db.label(r), name = d.group_name || e?.name; // |Aut L| from g: JSON.parse rounds it for BW32
  if (d.label !== label) throw new Error(`the data file has ${d.label} in the place of ${label}`);
  if (d.number !== r + 1) throw new Error(`the data file has number ${d.number} in the place of ${r + 1}`);
  const row = (a, b) => `<dt>${a}</dt><dd>${b}</dd>`;
  document.title = label; canonical('L/' + label);
  const json = new URL(`L/${label}.json`, ROOT).pathname, back = history.state?.from;
  withSections(`<p class="crumb"><a href="${esc(back || './')}">${icon('arrow-left')}${back ? T.backToResults : T.search}</a><span>${r ? `<a href="L/${db.label(r - 1)}">${icon('chevron-left')}${T.previous}</a>` : ''}${r < db.total - 1 ? `<a href="L/${db.label(r + 1)}">${T.next}${icon('chevron-right')}</a>` : ''}</span></p>
  <div class="title"><h1 class="lab" tabindex="-1">${label}</h1>${copy('cl', T.copyLabel)}</div>${d.names.length ? `<p class="sub">${esc(d.names.join('; '))}</p>` : ''}`, `
  ${h2('invariants', T.invariants)}<dl>
  ${row(term('label', DEF.label[0]), `<span class="mono">${label}</span>`)}${row(term('number', DEF.number[0]), num(r + 1))}
  ${row(`${term('kmax', DEF.kmax[0])} ${MATH.k}`, g.k)}${row(`${term('akmax', DEF.akmax[0])} ${MATH.a}`, num(g.a))}${row(term('fp', DEF.fp[0]), `<span class="mono">${esc(d.fingerprint)}</span>`)}
  ${row(T.common, T.commonText)}</dl>
  ${h2('group', term('aut', DEF.aut[0]))}<dl>
  ${row(`${T.autOrder} ${MATH.order}`, num(g.aut) + (g.trivial ? '' : ' = ' + factor(g)))}${row(term('group', T.structure), g.trivial ? '<span class="m">{±1}</span>' : groupLink(d.small_group_id, name, struct(name)) + (/[_^]/.test(name) ? ` <span class="mono note">${esc(name)}</span>` : ''))}
  ${d.small_group_id || g.trivial ? row(term('sgl', DEF.sgl[0]), `<span class="mono">[${(d.small_group_id || [2, 1]).join(', ')}]</span>`) : ''}
  ${row(term('rank', DEF.rank[0]), d.two_rank ?? T.notComputed)}${d.element_types.length ? row(T.elements, d.element_types.map(t => T.has[t]).join('<br>')) : ''}${e ? groupRows(e, row) : ''}</dl>
  ${h2('frames', term('dist', DEF.dist[0]))}<p class="note">${T.frameNote}</p><dl class="ak">${d.a.map((n, i) => `<div${n ? '' : ' class="zero"'}><dt>${MATH.ak(i + 1)}</dt><dd>${num(n)}</dd></div>`).join('')}</dl><div class="row">${copy('fc', T.copyAll)}</div>
  ${h2('gram', term('gram', DEF.gram[0]))}<div class="row"><select id="fmt" aria-label="${T.format}"><option value="text">${T.plain}</option><option value="sage">Sage</option><option value="magma">Magma</option><option value="gp">PARI/GP</option><option value="json">${T.jsonRow}</option></select>${copy('cp', T.copy)}<a class="button" href="${json}" download>${icon('download')}${T.jsonFile}</a></div><pre id="gm" tabindex="0" aria-label="${DEF.gram[0]}"></pre>
  ${d.generators ? `${h2('generators', T.generators)}<p class="note">${T.generatorsNote}</p><div class="row"><button id="gb"></button></div><pre id="gn" tabindex="0" aria-label="${T.generators}" hidden></pre>` : ''}
  ${d.literature.length ? `${h2('literature', T.literature)}<dl>${d.literature.map(cite).join('')}</dl>` : ''}
  ${h2('source', T.sourceTitle)}<dl>${row(T.computation, T.source[d.source] || esc(d.source))}</dl>`, `<a href="${json}" download>${icon('download')}${T.jsonFile}</a><a href="about#citation">${icon('info')}${T.cite}</a>`);
  const M = Array.from({length: 32}, (_, i) => Array.from({length: 32}, (_, j) => { const a = Math.max(i, j), b = Math.min(i, j); return d.gram_lower[a * (a + 1) / 2 + b]; }));
  const lines = m => { const w = Math.max(...m.flat().map(n => String(n).length)) + 1; return m.map(x => x.map(n => String(n).padStart(w)).join('')).join('\n'); };
  const fm = {text: () => lines(M), sage: () => `matrix(ZZ, 32, 32, [${M.flat().join(', ')}])`, magma: () => `SymmetricMatrix(Integers(), [${d.gram_lower.join(', ')}])`, gp: () => `[${M.map(x => x.join(', ')).join('; ')}]`, json: () => raw};
  const put = () => { const t = $('fmt').value; $('gm').textContent = fm[t](); $('gm').className = t === 'text' ? '' : 'wrapped'; };
  $('fmt').addEventListener('change', put); put(); toSection(); // again: the page is longer now
  copyButton($('cl'), () => label); copyButton($('cp'), () => fm[$('fmt').value]()); copyButton($('fc'), () => `[${d.a.join(', ')}]`);
  if (d.generators) {
    const n = d.generators.length;
    $('gb').textContent = T.toggle(false, n);
    $('gb').addEventListener('click', () => { const o = $('gn').hidden; $('gn').hidden = !o; $('gb').textContent = T.toggle(o, n); if (o) $('gn').textContent = d.generators.map(lines).join('\n\n'); });
  }
}
// Pages of the Catalogue of Lattices (source NS): the rows name one page of each lattice, SAME_PAGES has the other pages of the same lattice (compared by the fingerprints of their Gram matrices).
const CATALOGUE = 'https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/', SAME_PAGES = {BW32: ['KV32RM', 'BN32r', 'BN32s', 'dim32f1'], BN32q: ['dim32f3'], 'L_32.2': ['dim32f6']};
const catalogued = n => `<a href="${CATALOGUE}${n}.html">${n}</a>`;
const cite = s => {
  const i = s.indexOf(': '), key = s.slice(0, i), c = db.meta.sources[key], n = key === 'NS' && /^page ([\w.]+)$/.exec(s.slice(i + 2))?.[1];
  const object = n ? `page ${catalogued(n)}${SAME_PAGES[n] ? `<br>${T.samePages(SAME_PAGES[n].map(catalogued).join(', '))}` : ''}` : esc(s.slice(i + 2));
  return `<dt>${esc(key)}</dt><dd>${object}${c ? `<span class="note">${esc(c).replace(/https:\/\/[^\s,<]+/g, u => `<a href="${u}">${u}</a>`)}</span>` : ''}</dd>`;
};
function factor(g) { let n = g.aut; return g.primes.map(p => { let e = 0; while (n % BigInt(p) === 0n) { n /= BigInt(p); e++; } return e > 1 ? `${p}<sup>${e}</sup>` : p; }).join(' · '); }

function tables() {
  const by = new Map(), kk = new Map();
  for (const g of db.groups) { const n = g.end - g.start; by.set(g.aut, (by.get(g.aut) || 0) + n); const x = kk.get(g.k) || [0, 0]; x[g.trivial ? 0 : 1] += n; kk.set(g.k, x); }
  const table = (head, rows) => `<div class="scroll"><table class="full"><thead><tr>${head.map(h => `<th scope="col" class="n">${h}</th>`).join('')}</tr></thead><tbody>${rows.join('')}</tbody></table></div>`, cell = x => `<td class="n">${x}</td>`;
  V.innerHTML = `<h1 tabindex="-1">${T.page.tables}</h1><p>${T.tablesIntro}</p><div class="two"><section>${h2('k', T.byK)}
  ${table([term('kmax', MATH.k), MATH.trivial, MATH.nontrivial], [...kk].sort((a, b) => a[0] - b[0]).map(([k, x]) => `<tr>${cell(k)}${x.map((n, j) => cell(n ? `<a href="./?trivial=${1 - j}&k_max=${k}">${num(n)}</a>` : 0)).join('')}</tr>`))}</section>
  <section>${h2('aut', T.byAut)}${table([term('aut', MATH.order), T.lattices], [...by].map(([a, n]) => `<tr>${cell(num(a))}${cell(`<a href="./?aut=${a}">${num(n)}</a>`)}</tr>`))}</section></div>`;
}
function identify() {
  withSections(`<h1 tabindex="-1">${T.identifyTitle}</h1><p>${T.identifyIntro((html, k) => term(k, html))}</p>`, `<div class="steps">
  ${h2('compute', T.step1)}<p>${T.step1Text(`<a href="${KIT}">${T.kit}</a>`, doi(DATASET))}</p>
  <pre class="wrapped">python3 verify/identify.py &lt; gram.txt</pre>
  <p>${T.outputLine}</p><pre class="wrapped">${FP} [749125496, 419660751, …, 224]</pre>
  <p class="note">${T.gramFile(`<a href="L/${db.label(0)}#gram">${T.anyLattice}</a>`)}</p>
  ${h2('look-up', T.step2)}<p><label for="fd"><b>${T.identifyHint}</b></label></p><textarea id="fd" aria-describedby="fh" autocomplete="off" spellcheck="false"></textarea><p class="note" id="fh" style="margin-top:var(--s2)">${T.identifyHelp}</p>
  <div class="row"><button class="pri" id="id">${icon('scan-search')}${T.page.identify}</button><button class="quiet" id="ex">${T.fill}</button></div><p id="im" class="result" role="status"></p></div>`);
  // An answer belongs to the input it was computed from: a new input clears it, and an answer or an example that comes later is dropped.
  const fd = $('fd'), im = $('im'); let turn = 0;
  const say = (h, ok) => { im.innerHTML = h; im.classList.toggle('error', !ok); }, fresh = () => { say('', true); return ++turn; };
  fd.addEventListener('input', fresh);
  $('ex').addEventListener('click', async () => {
    const me = fresh(), current = () => me === turn && fd.isConnected;
    try { const a = JSON.parse(await db.rowText(0)).a.join(', '); if (current()) { fd.value = a; fd.focus(); } } catch { if (current()) say(T.exampleFailed); }
  });
  $('id').addEventListener('click', async () => {
    const me = fresh(), tell = (h, ok) => { if (me === turn) say(h, ok); }, x = identifyInput(fd.value);
    try {
      if (!x) return tell(T.badInput);
      let fp = x.fp;
      if (x.a) {
        const s = x.a.reduce((x, n, i) => x + n * (i + 1), 0);
        if (s !== NORM8_PAIRS) return tell(T.notFrame(num(s), num(NORM8_PAIRS)));
        fp = await fingerprint(x.a);
        if (x.fp && x.fp !== fp) return tell(T.mismatch);
      }
      const r = await db.byFingerprint(fp);
      if (r >= 0) tell(`${T.found} ${link(db.label(r))}`, true); else tell(T.noFingerprint(`<span class="mono">${esc(fp)}</span>`));
    } catch (e) { tell(esc(T.error + e.message)); }
  });
}
function data() {
  const ex = db.label(0), u = name => new URL(name, DATA).href, csv = db.meta.csv, files = db.meta.files;
  const fetchAll = `base=${new URL('.', u(files[0].name)).href.slice(0, -1)}
for f in ${files.map(f => f.name).join(' ')}; do
  curl -fO "$base/$f"
done
sha256sum -c <<'END'
${files.map(f => `${f.sha256}  ${f.name}`).join('\n')}
END`;
  const start = i => i < files.length ? files[i].first * db.meta.member : db.total; // the first row of a file
  const file = name => `<a class="mono" href="${esc(u(name))}" download>${esc(name)}</a>`, field = (k, text) => `<dt class="mono">${k}</dt><dd>${text}</dd>`;
  const total = T.parts(files.length, (files.reduce((s, f) => s + f.size, 0) / 1e9).toFixed(1)), pick = (id, name, text) => `<tr><td><a href="data#${id}">${name}</a></td><td>${text}</td></tr>`;
  withSections(`<h1 tabindex="-1">${T.page.data}</h1><p>${T.dataIntro(doi(DATASET), '<a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>')}</p>`, `
  ${h2('choose', T.choose)}<table class="full"><tbody>${pick('complete', T.choice.whole, 'JSON, gzip; ' + total)}${pick('table', T.choice.table, 'CSV, gzip; ' + mb(csv.size))}${pick('program', T.choice.one, T.choiceOne)}</tbody></table>
  ${h2('complete', T.complete)}<p>${T.completeText(files.length, num(db.total), (files.reduce((s, f) => s + f.size, 0) / 1e9).toFixed(1))} ${T.mirror(doi(DATASET))}</p>
  ${stack([[T.file], [T.labels], [T.lattices], [T.size], ['SHA-256']], files.map((f, i) => [file(f.name), `<span class="ends">${link(db.label(start(i)))} –<br>${link(db.label(start(i + 1) - 1))}</span>`, num(start(i + 1) - start(i)), `<span class="nb">${mb(f.size)}</span>`, `<span class="sha"><span class="mono sha">${esc(f.sha256.slice(0, 16))}…</span> ${copy('sha' + i, T.copy, `class="quiet" data-sha="${i}" aria-label="${T.copy}: SHA-256, ${esc(f.name)}"`)}</span>`]), i => i === 2 || i === 3)}
  <h3>${T.fetchAll}</h3><p>${T.fetchAllText(files.length)}</p><pre tabindex="0" aria-label="${T.fetchAll}" style="max-height:18rem">${esc(fetchAll)}</pre><div class="row">${copy('fa', T.copy)}</div>
  ${h2('table', T.allTable)}<p>${T.allTableText(file(csv.name), mb(csv.size), `<span class="mono">${esc(csv.sha256)}</span>`)}</p>
  ${h2('program', T.byProgram)}<p>${T.byProgramText}</p>
  <pre class="wrapped">import json, urllib.request
url = "${esc(new URL(`L/${ex}.json`, ROOT).href)}"
row = json.load(urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python"})))
g = row["gram_lower"]
G = [[g[max(i,j)*(max(i,j)+1)//2 + min(i,j)] for j in range(32)] for i in range(32)]</pre>
  ${h2('fields', T.fields)}<dl>${field('label', DEF.label[1])}${field('number', DEF.number[1])}${field('aut_order', T.field.aut_order)}${field('two_rank', T.field.two_rank(db.meta.noRank))}${field('element_types', T.field.element_types)}${field('k_max, a', T.field.a)}${field('fingerprint', DEF.fp[1])}${field('source', T.field.source('<span class="mono">database-v2, walk, cleanup, frame-13, frame-12</span>'))}${field('names', T.field.names)}${field('literature', T.field.literature)}${field('gram_lower', T.field.gram_lower)}${field('small_group_id, group_name, generators', T.field.nontrivial)}${field('label_v2', T.field.label_v2('https://github.com/roiban1344/rank-32-extremal-even-unimodular-lattices'))}</dl>`);
  copyButton($('fa'), () => fetchAll); for (const b of V.querySelectorAll('[data-sha]')) copyButton(b, () => files[b.dataset.sha].sha256);
}
function about() {
  const cited = (title, d) => `<i>${title}</i>, ${T.version}, Zenodo, 2026, ${doi(d)}`;
  const v = T.video, watch = (id, s) => `https://www.youtube.com/watch?v=${id}${s ? `&t=${s}s` : ''}`, clock = s => `${Math.floor(s / 60)}:${String(s % 60).padStart(2, '0')}`;
  withSections(`<h1 tabindex="-1">${T.page.about}</h1>`, `${h2('video', v.name)}<p>${v.text}</p>
  <div class="video"><button type="button" id="play" aria-label="${v.play}: ${v.title}"><img src="${ROOT.pathname}video-${document.documentElement.lang}.webp" width="1280" height="720" alt=""><span>${icon('play')}${v.play}</span></button></div>
  <p class="note"><a href="${watch(v.id)}">${v.watch}</a> · <a href="${watch(v.other[1])}" hreflang="${v.other[2]}">${v.other[0]}</a></p>
  <h3 id="chapters">${v.chapters}</h3><ol class="chapters" aria-labelledby="chapters">${v.list.map(([s, name]) => `<li><a href="${watch(v.id, s)}" data-s="${s}"><time>${clock(s)}</time><span>${name}</span></a></li>`).join('')}</ol>
  ${h2('content', T.content)}<p>${T.contentText(num(db.total))}</p>
  ${h2('completeness', T.completeness)}<p>${T.completenessText}</p>
  ${h2('definitions', T.definitions)}<dl>${Object.values(DEF).map(x => `<dt>${x[0]}</dt><dd>${x[1]}</dd>`).join('')}</dl>${h2('citation', T.citation)}<p>${T.citationText(db.label(0))}</p><dl><dt>${T.paper}</dt><dd><i>Classification of the extremal even unimodular lattices of dimension 32</i>, 2026: <a href="https://hexagonmath.org/${HEXAGON}">hexagon:${HEXAGON}</a>, <a href="${RELEASE}">${T.paperPdf}</a>, <a href="${REPO}/tree/main/paper">${T.paperSource}</a></dd><dt>${T.dataSet}</dt><dd>${cited('The extremal even unimodular lattices of dimension 32', DATASET)}</dd><dt>${T.computations}</dt><dd>${cited('Computation record: the classification of the extremal even unimodular lattices of dimension 32', RECORD)}</dd></dl>${h2('code', T.code)}<p>${T.codeText(`<a href="${REPO}">${REPO.slice(8)}</a>`)}</p>`);
  const start = s => { // nothing is loaded from YouTube before this
    const f = document.createElement('iframe');
    Object.assign(f, {src: `https://www.youtube-nocookie.com/embed/${v.id}?autoplay=1&hl=${document.documentElement.lang}&start=${s}`, title: v.title, allow: 'autoplay; encrypted-media; fullscreen; picture-in-picture', allowFullscreen: true, referrerPolicy: 'strict-origin-when-cross-origin'});
    V.querySelector('.video').replaceChildren(f); f.focus({preventScroll: true}); f.scrollIntoView({block: 'nearest'});
  };
  $('play').addEventListener('click', () => start(0));
  V.querySelector('.chapters').addEventListener('click', e => { // with a key held down: the link, in a new tab
    const l = e.target.closest('a'); if (!l || e.button || e.metaKey || e.ctrlKey || e.shiftKey || e.altKey) return;
    e.preventDefault(); start(l.dataset.s);
  });
}

// ---- pages by address
function withSections(top, body, more) { // a page with the list of its sections at the side; more: links below the list
  V.innerHTML = `<div class="page"><div>${top}${body}</div><nav class="side" aria-label="${T.onThisPage}"><h2>${T.onThisPage}</h2></nav></div>`;
  const side = V.querySelector('.side'), here = location.pathname + location.search;
  side.insertAdjacentHTML('beforeend', [...V.querySelectorAll('.page h2[id]')].map(h => `<a href="${esc(here)}#${h.id}">${esc(h.textContent)}</a>`).join('') + (more ? `<div>${more}</div>` : ''));
  toSection();
}
// The address for search engines and citation tools: that of the label for a lattice, also if it was opened by its number
// or fingerprint; no conditions for a search. null: none, while a lattice is looked up or if there is none.
function canonical(to) {
  let l = document.querySelector('link[rel=canonical]');
  if (to === null) return l?.remove();
  if (!l) { l = document.createElement('link'); l.rel = 'canonical'; document.head.append(l); }
  l.href = new URL(to, BASE);
}
const toSection = () => { if (location.hash) document.getElementById(location.hash.slice(1))?.scrollIntoView(); };
function otherLanguage() { // the link to the same page in the other language
  const a = $('lang'); a.href = new URL((a.hreflang === 'en' ? './' : a.hreflang + '/') + location.pathname.slice(BASE.pathname.length) + location.search + location.hash, ROOT);
}
// A history entry of a lattice keeps the search that led to it (state.from), also over Previous and Next.
const searchAddress = () => location.pathname === BASE.pathname ? './' + location.search : /\/[LF]\/[^/]+$/.test(location.pathname) ? history.state?.from : undefined;
// The other language is a new document: its history entry gets state.from through the storage of the tab.
const FROM = 'lattices32-from';
function keepSearch(a) { try { if (history.state?.from) sessionStorage.setItem(FROM, JSON.stringify([a.pathname, history.state.from])); else sessionStorage.removeItem(FROM); } catch { /* no storage: the link leads to the search page */ } }
function takeSearch() {
  try { const [path, from] = JSON.parse(sessionStorage.getItem(FROM)) || []; sessionStorage.removeItem(FROM); if (path === location.pathname && !history.state) history.replaceState({from}, ''); } catch { /* no storage */ }
}
function go(to, replace) { history[replace ? 'replaceState' : 'pushState']({from: searchAddress()}, '', new URL(to, BASE)); route(true, true); }
function route(top, focus) {
  const p = location.pathname.slice(BASE.pathname.length), P = {tables, identify, data, about}, m = /^[LF]\/(.+)$/.exec(p);
  for (const a of document.querySelectorAll('header nav a')) if (a.pathname === location.pathname || a.pathname === BASE.pathname && !P[p]) a.setAttribute('aria-current', m ? 'true' : 'page'); else a.removeAttribute('aria-current');
  if ($('pop').matches(':popover-open')) $('pop').hidePopover();
  document.title = P[p] ? `${T.page[p]} – ${TITLE}` : TITLE; canonical(m ? null : P[p] ? p : ''); seq++;
  otherLanguage(); if (top) scrollTo(0, 0);
  const done = () => { if (focus) (V.querySelector('h1') || V).focus({preventScroll: true}); }; // a screen reader reads the new page from its title
  if (m) latticePage(m[1]).then(done).catch(e => { V.textContent = T.error + e.message; });
  else { if (P[p]) P[p](); else searchPage(); done(); }
}
addEventListener('click', e => {
  const a = e.target.closest?.('a[href]');
  if (a?.id === 'lang') keepSearch(a);
  if (a?.id === 'skip') { e.preventDefault(); V.focus(); return; }
  if (!a || a.id === 'lang' || a.hasAttribute('download') || e.defaultPrevented || e.button || e.metaKey || e.ctrlKey || e.shiftKey || e.altKey || a.origin !== BASE.origin || !a.pathname.startsWith(BASE.pathname)) return;
  e.preventDefault();
  if (a.hash && a.pathname === location.pathname) { history.replaceState(history.state, '', a.href); otherLanguage(); toSection(); } else go(a.href);
});
addEventListener('popstate', () => route(false));
get('meta.json').then(b => { db = new DB(JSON.parse(new TextDecoder().decode(b)), get, groups); if (db.meta.noRank) DEF.rank[1] += T.noRank; takeSearch(); route(true); }).catch(e => { V.textContent = T.error + e.message; });
