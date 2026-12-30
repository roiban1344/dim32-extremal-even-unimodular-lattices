// node test/browser.cjs [ADDRESS] [SCREENSHOT_DIR]   (needs playwright; the site running, see serve.mjs)
// Opens every page at desktop and phone width: no script error, no sideways scroll, and the main actions work.
// The same for the Japanese pages, with the links between the languages and a check that no English sentence is left.
const assert = require('node:assert/strict'), fs = require('node:fs');
const {chromium, devices} = require('playwright');
const U = process.argv[2] || 'http://localhost:8032/extremal32/', DIR = process.argv[3];

async function run(browser, name, options) {
  const context = await browser.newContext({...options, acceptDownloads: true, permissions: ['clipboard-read', 'clipboard-write']}), p = await context.newPage(), errors = [];
  p.on('pageerror', e => errors.push(e.message));
  const ready = () => p.waitForFunction(() => !/Loading/.test(document.getElementById('v').innerText));
  const shot = async n => {
    await ready();
    assert.ok(await p.evaluate(() => document.documentElement.scrollWidth <= innerWidth), `${name} ${n}: sideways scroll`);
    assert.equal(await p.getByRole('banner').getByRole('link', {name: 'GitHub', exact: true}).getAttribute('href'), 'https://github.com/roiban1344/dim32-extremal-even-unimodular-lattices');
    if (name === 'phone') assert.deepEqual(await p.$$eval('table.stack', ts => ts.map(t => t.scrollWidth > t.parentElement.clientWidth)).then(x => x.filter(Boolean)), [], `${n}: a table wider than the screen`);
    if (DIR) await p.screenshot({path: `${DIR}/${name}-${n}.png`});
  };
  const text = (id, t) => p.waitForFunction(([id, t]) => document.getElementById(id)?.textContent === t, [id, t]);
  const count = n => text('cnt', n + ' lattices'), range = t => text('pr', t);
  const form = async () => { if (!await p.evaluate(() => document.getElementById('fp').open)) await p.click('#fp summary'); }; // closed at first on a narrow screen
  const enter = async (t, i, s) => { await form(); await p.locator(`#ff input[data-t="${t}"]`).nth(i).fill(s); await p.locator(`#ff input[data-t="${t}"]`).nth(i).press('Tab'); };

  await p.goto(U); await count('11,044,268'); await range('1–50 of 11,044,268'); await shot('search');
  await enter('kmax', 0, '13'); await enter('kmax', 1, '13'); await p.selectOption('#ff select[data-t="trivial"]', '1'); await enter('a', 0, '60');
  await count('276,712'); assert.equal(new URL(p.url()).search, '?trivial=1&k_max=13&a12=60-'); assert.equal(await p.locator('.chip').count(), 3); await shot('filters');
  await enter('kmax', 0, '1x'); await p.waitForSelector('#fe:text-is("Enter a whole number.")'); await count('276,712'); await enter('kmax', 0, '13'); // a wrong number changes nothing
  await p.click('.chip:has-text("60")'); await count('7,384,749'); await p.goto(U + '?trivial=1&k_max=13&a12=60-'); await count('276,712');
  await p.click('#pg button:text("Next")'); await range('51–100 of 276,712'); const place = await p.innerText('#tb tbody tr:first-child td:first-child'); const first = await p.innerText('#tb a');
  await p.click('#tb a'); await p.waitForSelector('h1.lab'); assert.equal(await p.innerText('h1'), first); assert.equal(await p.innerText('dt:has-text("Number") + dd >> nth=0'), place.replace(/^Number\s*/, '')); await shot('lattice');
  await p.goBack(); await range('51–100 of 276,712'); await p.reload(); await range('51–100 of 276,712');
  // both ways to a lattice lead back to the search they started from, also after Next and after a reload
  const back = async s => { await p.waitForSelector('h1.lab'); await p.click('.crumb a:text("Next")'); await p.reload(); await p.waitForSelector('h1.lab'); await p.click('a:text("Search results")'); await p.waitForSelector('#tb a'); assert.equal(new URL(p.url()).search, s); };
  await p.goto(U + '?k_max=14&order=desc&page=2'); await p.waitForSelector('#tb a'); await p.click('#tb a[href^="L/"]'); await back('?k_max=14&order=desc&page=2');
  assert.equal(await p.locator('#go-e dd a').count(), 4); for (const t of await p.locator('#go-e dd a').allInnerTexts()) { await p.goto(U); await p.fill('#go-q', t); await p.click('#go button'); await p.waitForSelector(t === 'BW32' ? 'h1:text("32.48126558103142400.")' : t === '1000000' ? '#invariants + dl:has-text("1,000,000")' : 'h1:text-is("32.2.11.224.1")'); } // a label, a number, a name, a fingerprint
  for (const [t, label] of [['1', '32.2.11.224.1'], ['11,044,268', '32.48126558103142400.32.2295.1']]) { await p.goto(U); await p.fill('#go-q', t); await p.click('#go button'); await p.waitForSelector(`h1:text-is("${label}")`); assert.ok(p.url().endsWith('/L/' + label)); }
  await p.goto(U + 'L/11044268'); await p.waitForSelector('h1:text-is("32.48126558103142400.32.2295.1")'); assert.ok(p.url().endsWith('.2295.1')); await p.goto(U + 'L/11044269'); await p.waitForSelector('h1:text("not found")');
  assert.equal((await (await context.request.get(U + 'L/1.json')).json()).label, '32.2.11.224.1'); assert.equal((await context.request.get(U + 'L/0.json')).status(), 404);
  await p.goto(U + '?k_max=14&order=desc&page=2'); await p.waitForSelector('#tb a');
  await p.fill('#go-q', '32.2.13.1.1'); await p.click('#go button'); await back('?k_max=14&order=desc&page=2');
  await p.goto(U + '?k_max=0'); await count('0'); await p.waitForSelector('.empty'); await p.goto(U + '?two_rank=0'); await count('0');
  await enter('rank', 1, '1'); await count('10,967,197'); await enter('rank', 0, '0'); await enter('rank', 1, '0'); await count('0'); await p.click('#clr'); await count('11,044,268');
  await p.goto(U + '?literature=1&trivial=0'); await p.waitForSelector('#tb a'); await p.click('#cols'); for (const k of [11, 12, 16]) await p.check(`#cd input[value="${k}"]`); await p.waitForFunction(() => document.querySelectorAll('#tb thead th').length === 9); await p.waitForSelector('#tb .h:has-text("a16")', {state: 'attached'}); await p.keyboard.press('Escape'); await shot('literature-columns');
  await p.goto(U + '?literature=1'); await count('105'); await shot('literature');
  await p.goto(U + '?group=' + encodeURIComponent('C2 × C2')); await count('67,284'); await shot('group');
  const top = await p.innerText('#tb tbody tr:first-child a'), [tab] = await Promise.all([context.waitForEvent('page'), p.click('#tb tbody tr:first-child td:nth-child(3)', {modifiers: ['Control']})]); await tab.waitForSelector(`h1:text-is("${top}")`); await tab.close(); // the whole row is a link
  await p.click('#tb tbody tr:first-child td:first-child'); await p.waitForSelector(`h1:text-is("${top}")`); await p.click('#group + dl a[href*="group="]'); await count('67,284');
  await p.goto(U + '?group=Q8'); await count('793');
  const [d] = await Promise.all([p.waitForEvent('download'), p.click('#csv')]);
  const csv = fs.readFileSync(await d.path(), 'utf8').trim().split('\n'); assert.equal(csv.length, 794); assert.match(csv[1], /^32\.8\.\d+\.\d+\.\d+,\d+,8,Q8,\d+,\d+,/);
  await p.fill('#go-q', 'bw32'); await p.press('#go-q', 'Enter'); await p.waitForSelector('h1.lab');
  assert.equal(await p.innerText('h1'), '32.48126558103142400.32.2295.1'); assert.match(await p.innerText('#v'), /48,126,558,103,142,400/); assert.match(await p.innerText('#v'), /2-rank\s+(\d+|not yet computed)/); assert.match(await p.innerText('#v'), /Koch, B\. B\. Venkov/); await shot('bw32');
  assert.equal(await p.locator('#source + dl dt').count(), 1); // the computation only
  const pages = () => p.$$eval('#literature + dl dd > a', as => as.map(a => a.getAttribute('href').replace(/.*LATTICES\//, ''))); // the catalogue of Nebe and Sloane
  assert.deepEqual(await pages(), ['BW32', 'KV32RM', 'BN32r', 'BN32s', 'dim32f1'].map(n => n + '.html'));
  assert.ok(await p.evaluate(() => { const a = document.querySelector('.ak'); return a.children.length === 32 && a.scrollWidth <= a.clientWidth; }), 'frame distribution'); await p.click('#fc'); await p.waitForSelector('#fc:has-text("Copied")');
  assert.match(await p.evaluate(() => navigator.clipboard.readText()), /^\[\d+, 1165639680, .*, 2295\]$/);
  await p.selectOption('#fmt', 'gp'); assert.match(await p.innerText('#gm'), /^\[4, 2,/); await p.click('#gb'); assert.ok(await p.isVisible('#gn'));
  const group = () => p.innerText('#group + dl');
  assert.match(await group(), /2.*\. Ω.*\(10,2\)[\s\S]*perfect[\s\S]*Conjugacy classes\s+399\s+Exponent\s+2,656,080/);
  await p.goto(U + '?aut=196608'); await count('2'); assert.match(await p.innerText('#tb tbody'), /\. S3/); await p.click('#tb tbody a'); await p.waitForSelector('h1.lab'); assert.match(await group(), /nilpotency class 6, center[\s\S]*Conjugacy classes\s+134\s+Exponent\s+48/); await shot('group-largest');
  await p.goto(U + 'L/32.4.1'); await p.waitForSelector('h1.lab'); assert.match(p.url(), /\/L\/32\.4\.14\.5\.\d+$/); await p.click('#v [data-def="sgl"]'); await p.waitForSelector('#pop:popover-open #pop-h:text-is("Small Groups Library")'); await p.keyboard.press('Escape');
  await p.goto(U + 'F/cf099a0bc0f1c1d126beef7ed8a879bd'); await p.waitForSelector('h1.lab'); assert.match(p.url(), /\/L\/32\.2\.11\.224\.1$/);
  const canonical = () => p.locator('link[rel=canonical]').evaluateAll(l => l.map(x => x.href)); assert.deepEqual(await canonical(), [U + 'L/32.2.11.224.1']);
  for (const l of ['', 'ja/']) { await p.goto(U + l + 'L/1000000'); await p.waitForSelector('h1.lab'); const label = await p.innerText('h1.lab'); assert.equal(p.url(), `${U}${l}L/${label}`); assert.deepEqual(await canonical(), [p.url()]); assert.match(await p.innerText('main'), /1,000,000/); }
  await p.goto(U + 'L/11044269'); await p.waitForSelector('h1:text-is("Lattice not found")'); assert.deepEqual(await canonical(), []);
  await p.goto(U + '?k_max=32'); await p.waitForSelector('#tb a'); assert.deepEqual(await canonical(), [U]); await p.goto(U + 'about'); await p.waitForSelector('h1:text("About")'); assert.deepEqual(await canonical(), [U + 'about']); await p.goto(U + 'L/32.2.11.224.1'); await p.waitForSelector('h1.lab');
  for (const [key, want] of [['kmax', 'Size of the largest frames'], ['akmax', 'Number of the largest frames'], ['fp', 'Fingerprint']]) { // a term opens its definition, inside the window; Escape closes it and returns to the term
    await p.click(`#v [data-def="${key}"]`); await p.waitForSelector(`#pop:popover-open #pop-h:text-is("${want}")`);
    assert.ok(await p.evaluate(() => { const r = document.getElementById('pop').getBoundingClientRect(); return r.left >= 0 && r.right <= innerWidth && r.top >= 0; }), 'place of a definition');
    if (key === 'akmax' && DIR) await p.screenshot({path: `${DIR}/${name}-definition.png`});
    await p.keyboard.press('Escape'); assert.equal(await p.evaluate(() => document.activeElement.dataset.def), key);
  }
  await p.goto(U + 'L/32.2.13.1.99999999'); await p.waitForSelector('h1:text("not found")'); await shot('missing');
  await p.click('header nav a:has-text("Identify")'); await p.fill('#fd', '1, 2, 3'); await p.click('#id'); await p.waitForSelector('#im:has-text("Not a frame")');
  await p.fill('#fd', '[749125496, 419660751, 169894576, 55177794, 15127400, 3581110, 741504, 132269, 19856, 2299, 224]'); await p.click('#id'); await p.waitForSelector('#im a'); assert.equal(await p.innerText('#im a'), '32.2.11.224.1'); await shot('identify');
  await p.fill('#fd', '[749125496, -419660751, 169894576, 55177794, 15127400, 3581110, 741504, 132269, 19856, 2299, 224]'); await p.click('#id'); await p.waitForSelector('#im:has-text("integers ≥ 0")');
  for (const t of ['Tables', 'Data', 'About']) { await p.click(`header nav a:has-text("${t}")`); await p.waitForSelector(`h1:text("${t}")`); await shot(t.toLowerCase()); if (t !== 'Tables') assert.ok(await p.locator('#v a[href="https://doi.org/10.5281/zenodo.25716020"]').count()); }
  await p.goto(U + 'data'); await p.waitForSelector('.ends'); assert.match(await p.innerText('dt:text-is("label_v2") + dd'), /^\(deprecated\)/); const ends = await p.locator('.ends').allInnerTexts(); assert.equal(ends.length, 14); assert.match(ends[0], /^32\.2\.11\.224\.1\s–/); assert.match(ends[13], /–\s+32\.48126558103142400\.32\.2295\.1$/);
  // a condition whose file cannot be loaded: no earlier list and no CSV; the same conditions again after a retry
  await p.goto(U + '?literature=1'); await count('105'); await p.route('**/t9-*', r => r.abort()); await form(); await p.selectOption('#ff select[data-t="a"]', '9'); await enter('a', 0, '1');
  await p.waitForSelector('#again'); assert.match(await p.innerText('#cnt'), /^Error/); assert.equal(await p.locator('#tb a, #pg button').count(), 0); assert.ok(await p.isDisabled('#csv')); await shot('failed');
  await p.unroute('**/t9-*'); await p.click('#again'); await p.waitForSelector('#tb a'); assert.ok(await p.isEnabled('#csv')); assert.equal(new URL(p.url()).search, '?a9=1-&literature=1');
  // a wrong number keeps the form open, also when it is sent
  await p.goto(U + '?k_max=32'); await p.waitForSelector('#tb a'); const send = () => name === 'phone' ? p.click('#apply') : p.press('#ff input[data-t="kmax"] >> nth=0', 'Enter'); await enter('kmax', 0, 'xx'); await send(); assert.ok(await p.isVisible('#fe:text-is("Enter a whole number.")')); assert.equal(await p.evaluate(() => document.activeElement.dataset.t), 'kmax');
  await enter('kmax', 0, '32'); await send(); assert.equal(await p.isVisible('#ff'), name === 'desktop');
  // a prime of the address is in the form, and stays with another condition
  await p.goto(U + '?prime=11'); await count('0'); await form(); assert.ok(await p.isChecked('#ff [data-t="prime"][value="11"]')); await p.selectOption('#ff select[data-t="trivial"]', '1'); await p.waitForFunction(() => location.search === '?prime=11&trivial=1'); await count('0');
  await p.goto(U + '?prime=03&prime=3'); await p.waitForSelector('#tb a'); assert.equal(await p.locator('.chip').count(), 1); await form(); assert.ok(await p.isChecked('#ff [data-t="prime"][value="3"]')); await p.goto(U + '?prime=2'); await count('11,044,268');
  // two groups with the name (C4 x C2) : C2: the link of a lattice goes by the number, the search by name says so
  await p.goto(U + '?group=' + encodeURIComponent('[16,3]')); await p.waitForSelector('#tb a'); const n3 = await p.innerText('#cnt'); assert.match(await p.innerText('.chip'), /≅ \[16,3\]/); await p.click('#tb a'); await p.waitForSelector('h1.lab');
  await p.click('#group + dl a[href*="group="]'); await p.waitForSelector('#tb a'); assert.equal(await p.innerText('#cnt'), n3); assert.equal(new URL(p.url()).searchParams.get('group'), '[16,3]');
  await p.goto(U + '?group=' + encodeURIComponent('(C4 x C2) : C2')); await p.waitForSelector('#tb a'); assert.notEqual(await p.innerText('#cnt'), n3); assert.match(await p.innerText('.chip'), /group name/);
  // the other language keeps the search that led to a lattice, and the section of a page
  await p.goto(U + '?k_max=32'); await p.click('#tb a'); await p.waitForSelector('h1.lab'); await p.click('#lang'); await p.waitForSelector('.crumb a:text("検索結果")'); await p.click('#lang'); await p.waitForSelector('.crumb a:text("Search results")'); await p.click('.crumb a:text("Search results")'); await p.waitForSelector('#tb a'); assert.equal(p.url(), U + '?k_max=32');
  for (const at of ['', 'ja/']) { await p.goto(U + at + 'data'); await p.click('#v a[href="data#table"]'); await p.click('#v .side a[href$="#program"], #v a[href="data#program"]'); await p.click('#v a[href="data#table"]'); await p.click('#lang'); await p.waitForSelector('#table'); assert.equal(p.url(), U + (at ? '' : 'ja/') + 'data#table'); assert.ok(await p.evaluate(() => Math.abs(document.getElementById('table').getBoundingClientRect().top) < 200)); }
  assert.deepEqual(errors, []); console.log(`${name}: ok`); await context.close();
}
async function inputs(browser, at) { // at: '' or 'ja/'. What is entered, pasted or linked leads to the right lattice, and no earlier answer stays
  const context = await browser.newContext({acceptDownloads: true}), p = await context.newPage(), errors = [], B = U + at, BW = '32.48126558103142400.32.2295.1', ONE = '32.2.11.224.1';
  p.on('pageerror', e => errors.push(e.message));
  const FP = 'cf099a0bc0f1c1d126beef7ed8a879bd', A = '[749125496, 419660751, 169894576, 55177794, 15127400, 3581110, 741504, 132269, 19856, 2299, 224]';
  // identify: the line of identify.py, its parts, a line whose parts do not fit
  await p.goto(B + 'identify'); await p.waitForSelector('#fd');
  const ask = async (t, label) => { await p.fill('#fd', t); assert.equal(await p.innerText('#im'), ''); await p.click('#id'); if (label) await p.waitForSelector(`#im a:text-is("${label}")`); else { await p.waitForSelector('#im.error:not(:empty)'); assert.equal(await p.locator('#im a').count(), 0); } };
  for (const t of [`${FP} ${A}`, `  ${FP.toUpperCase()}\t${A}\n`, FP, A]) await ask(t, ONE);
  for (const t of [`8e79cd916c2c53508c9d6a093599047a ${A}`, `${FP} [1, 2, 3]`, `${FP} ${A} ${A}`, `${FP.slice(1)} ${A}`]) await ask(t);
  await ask('8e79cd916c2c53508c9d6a093599047a', BW); await p.click('#ex'); await p.waitForFunction(() => document.getElementById('fd').value.startsWith('749125496')); assert.equal(await p.innerText('#im'), '');
  // an answer that comes after the input was changed is dropped, and so is an example
  const hold = async glob => { let free; const wait = new Promise(f => { free = f; }), seen = new Promise(f => p.route(glob, async r => { f(); await wait; await r.continue().catch(() => {}); })); return {seen, free: async () => { free(); await p.waitForTimeout(400); await p.unroute(glob); }}; };
  await p.goto(B + 'identify'); await p.waitForSelector('#fd'); let h = await hold('**/fp.bin/*.bin'); await p.fill('#fd', FP); await p.click('#id'); await h.seen; await p.fill('#fd', '1'); await h.free(); assert.equal(await p.innerText('#im'), '');
  await p.goto(B + 'identify'); await p.waitForSelector('#fd'); h = await hold('**/members.bin/*.bin'); await p.click('#ex'); await h.seen; await p.fill('#fd', '1'); await h.free(); assert.equal(await p.inputValue('#fd'), '1');
  await p.goto(B + 'identify'); await p.waitForSelector('#fd'); await p.route('**/members.bin/*.bin', r => r.abort()); await p.click('#ex'); await p.waitForSelector('#im.error:not(:empty)'); assert.equal(await p.inputValue('#fd'), ''); await p.unroute('**/members.bin/*.bin'); await p.click('#ex'); await p.waitForFunction(() => document.getElementById('fd').value); assert.equal(await p.innerText('#im'), '');
  // a name of several lattices gives a choice, a name of one opens it
  const QUE = 'Que92: extremal lattice with a Z[zeta_68]-structure', three = ['32.19584.10.7344.1', '32.58752.10.7344.1', BW];
  await p.goto(B); await p.fill('#go-q', QUE); await p.press('#go-q', 'Enter'); await p.waitForSelector('#go-r li'); assert.deepEqual(await p.locator('#go-r a').allInnerTexts(), three); if (DIR) await p.screenshot({path: `${DIR}/several-${at ? 'ja' : 'en'}.png`});
  await p.fill('#go-q', 'BW3'); assert.equal(await p.innerText('#go-r'), ''); await p.fill('#go-q', 'BW32'); await p.press('#go-q', 'Enter'); await p.waitForSelector(`h1:text-is("${BW}")`);
  // the section of an address stays when the address becomes that of the label
  for (const [t, label] of [['L/1', ONE], ['L/11044268', BW], ['F/' + FP, ONE], ['L/32.4.1', null]]) { await p.goto(B + t + '#gram'); await p.waitForSelector('h1.lab'); if (label) assert.equal(p.url(), `${B}L/${label}#gram`); else assert.match(p.url(), /#gram$/); assert.ok(await p.evaluate(() => Math.abs(document.getElementById('gram').getBoundingClientRect().top) < 200), t); }
  // every name of a group that a page shows finds the lattice
  await p.goto(B + 'L/' + BW); await p.waitForSelector('h1.lab'); assert.match(await p.innerText('#group + dl'), /2\^\(1\+10\)_\+ \. Ω\^\+\(10,2\)/); await p.click('#group + dl a[href*="group="]'); await p.waitForSelector(`#tb a:text-is("${BW}")`); assert.equal(await p.locator('#tb tbody tr').count(), 1);
  await p.goto(B + '?aut=196608'); await p.click('#tb a'); await p.waitForSelector('h1.lab'); await p.click('#group + dl a[href*="group="]'); await p.waitForSelector('#tb a'); assert.ok(!(await p.innerText('.chip')).includes('≅')); // [2^15] . S3 is a name, not a number
  // the CSV has the names and the groups of the table
  await p.goto(B + '?literature=1'); await p.waitForSelector('#tb a'); const [d] = await Promise.all([p.waitForEvent('download'), p.click('#csv')]), csv = fs.readFileSync(await d.path(), 'utf8').trim().split('\n');
  assert.equal(csv.length, 106); assert.equal(csv[0], 'label,number,aut_order,group,k_max,a_kmax,names,literature');
  assert.ok(csv.at(-1).startsWith(`${BW},11044268,48126558103142400,"2^(1+10)_+ . Ω^+(10,2)",32,2295,BW32; Lambda''32,"KV89: `)); assert.ok(csv.every(l => (l.replace(/"([^"]|"")*"/g, '').match(/,/g) || []).length === 7));
  for (const t of ['hexagonmath.org/2612.11235', '/releases/tag/v2026-12-29', '/tree/main/paper']) { await p.goto(B + 'about'); await p.waitForSelector('#citation'); assert.equal(await p.locator(`#citation ~ dl a[href$="${t}"]`).count(), 1); }
  assert.deepEqual(errors, []); console.log(`inputs ${at || 'en'}: ok`); await context.close();
}
async function theme(browser) { // the choice is applied, kept on other pages and in the other language, and "system" follows the system
  const context = await browser.newContext({colorScheme: 'light'}), p = await context.newPage();
  const dark = () => p.evaluate(() => { const [r] = getComputedStyle(document.body).backgroundColor.match(/\d+/g); return Number(r) < 128; });
  const choose = async t => { await p.click('#theme'); await p.click(`#theme-menu label:has([value="${t}"])`); await p.keyboard.press('Escape'); }, chosen = () => p.evaluate(() => document.querySelector('#theme-menu :checked').value);
  await p.goto(U + 'about'); await p.waitForSelector('h1'); assert.equal(await dark(), false);
  await p.emulateMedia({colorScheme: 'dark'}); assert.equal(await dark(), true);
  await choose('light'); assert.equal(await dark(), false);
  await choose('dark'); await p.emulateMedia({colorScheme: 'light'}); assert.equal(await dark(), true);
  await p.goto(U + 'ja/tables'); assert.equal(await dark(), true); assert.equal(await chosen(), 'dark');
  await choose('system'); assert.equal(await dark(), false); await p.reload(); assert.equal(await chosen(), 'system'); assert.equal(await dark(), false);
  console.log('theme: ok'); await context.close();
}
async function japanese(browser, name, options) {
  const context = await browser.newContext(options), p = await context.newPage(), errors = [];
  p.on('pageerror', e => errors.push(e.message));
  const J = U + 'ja/', count = t => p.waitForFunction(t => document.getElementById('pr')?.textContent === t, t);
  const shot = async n => {
    await p.waitForFunction(() => !/読み込み中/.test(document.getElementById('v').innerText));
    assert.ok(await p.evaluate(() => document.documentElement.scrollWidth <= innerWidth), `${name} ${n}: sideways scroll`);
    assert.equal(await p.getByRole('banner').getByRole('link', {name: 'GitHub', exact: true}).getAttribute('href'), 'https://github.com/roiban1344/dim32-extremal-even-unimodular-lattices');
    const left = await p.evaluate(() => { // elements with several English words and no Japanese; data, titles and citations are English
      const v = document.getElementById('v').cloneNode(true); v.querySelectorAll('pre, i, #tb, .mono').forEach(x => x.remove());
      for (const h of v.querySelectorAll('h2')) if (h.textContent === '文献') h.nextElementSibling.remove(); // quoted from the sources
      return [...v.querySelectorAll('h1, h2, p, dt, dd, th, button, option, label, summary, a')].map(x => x.textContent.trim()).filter(t => /[a-z]{3,} [a-z]{2,}/i.test(t) && !/[ぁ-んァ-ヶ一-龥]/.test(t));
    });
    const allowed = /^Small Groups Library$|^C2 x C2$/;
    assert.deepEqual(left.filter(t => !allowed.test(t) && !/^, version 1, Zenodo/.test(t)), [], `${name} ${n}: English text`);
    if (DIR) await p.screenshot({path: `${DIR}/ja-${name}-${n}.png`, fullPage: n !== 'search'});
  };
  await p.goto(U.replace(/\/$/, '') + '/ja?k_max=13'); assert.equal(p.url(), J + '?k_max=13'); // without the slash
  await p.goto(J); await count('11,044,268 件中 1–50 件'); assert.equal(await p.title(), '32次元極値偶ユニモジュラー格子'); await shot('search');
  await p.goto(J + '?aut=2-9&group=C2&prime=3&two_rank=1&trivial=1&two_group=0&has=involution&k_max=12-&a12=-9&literature=1'); await p.waitForSelector('.empty'); assert.equal(await p.locator('.chip').count(), 10); await shot('all-filters'); await p.click('#clr');
  await p.goto(J + '?k_max=13&trivial=1&a12=60-'); await count('276,712 件中 1–50 件'); await p.click('#pg button:text("次へ")'); await count('276,712 件中 51–100 件'); await shot('filters');
  await p.click('#lang'); await p.waitForFunction(() => document.getElementById('pr')?.textContent === '51–100 of 276,712'); // the same search in English
  assert.equal(p.url(), U + '?k_max=13&trivial=1&a12=60-&page=2'); await p.click('#tb a'); await p.waitForSelector('h1.lab'); const label = await p.innerText('h1');
  await p.click('#lang'); await p.waitForSelector('h2:text("不変量")'); assert.equal(p.url(), `${J}L/${label}`); assert.equal(await p.innerText('h1'), label); await shot('lattice');
  await p.goto(J + 'L/32.48126558103142400.32.2295.1'); await p.waitForSelector('h1.lab'); await p.click('#gb'); assert.match(await p.innerText('#gb'), /非表示/); await shot('bw32');
  const file = await p.getAttribute('a[download]', 'href'); assert.equal(JSON.parse(await (await context.request.get(new URL(file, U).href)).text()).label, '32.48126558103142400.32.2295.1');
  assert.equal((await context.request.get(J + 'L/32.2.13.1.9.json')).status(), 200);
  await p.goto(J + 'F/cf099a0bc0f1c1d126beef7ed8a879bd'); await p.waitForSelector('h1.lab'); assert.equal(p.url(), J + 'L/32.2.11.224.1');
  await p.goto(J + 'L/32.2.13.1.99999999'); await p.waitForSelector('h1:text("該当する格子なし")'); await shot('missing');
  await p.click('header nav a:has-text("同定")'); await p.fill('#fd', '1, 2, 3'); await p.click('#id'); await p.waitForSelector('#im:has-text("フレームの分布ではない入力")'); await shot('identify');
  for (const t of ['集計表', 'データ', '概要']) { await p.click(`header nav a:has-text("${t}")`); await p.waitForSelector(`h1:text("${t}")`); await shot({集計表: 'tables', データ: 'data', 概要: 'about'}[t]); }
  // the video: nothing from YouTube before the button is pressed, then the one in the language of the page
  const outside = []; await context.route(/youtube/, r => { outside.push(r.request().url()); return r.fulfill({contentType: 'text/html', body: 'player'}); });
  for (const [at, id] of [[J, '0HsS9OmGbMU'], [U, 'LCGTOqqLnXg']]) {
    outside.length = 0; await p.goto(at); await p.waitForSelector('.ways'); await p.click('.ways a[href="about#video"]'); await p.waitForSelector('#play img'); assert.equal(p.url(), at + 'about#video');
    assert.ok(await p.$eval('#play img', i => i.decode().then(() => i.naturalWidth === 1280))); assert.deepEqual(outside, []);
    await p.click('#play'); await p.waitForSelector('.video iframe'); await p.waitForTimeout(200); assert.equal(outside.length, 1); assert.ok(outside[0].startsWith(`https://www.youtube-nocookie.com/embed/${id}?`));
    const lines = await p.$$eval('.chapters a', l => l.map(x => x.getClientRects()[0].height)); assert.ok(name === 'phone' || Math.max(...lines) < 1.3 * Math.min(...lines), `chapters: ${lines}`); // one line each
    assert.ok((await p.$$eval('.chapters a', l => l.map(x => x.children.length === 2 && x.childNodes.length === 2))).every(Boolean));
    const chapter = p.locator('.chapters a').nth(6), s = await chapter.getAttribute('data-s'); assert.ok(Number(s) > 1000); await chapter.click(); await p.waitForFunction(s => new URL(document.querySelector('.video iframe').src).searchParams.get('start') === s, s); assert.equal(p.url(), at + 'about#video');
  }
  await p.goto(J + 'about'); await p.waitForSelector('h1:text("概要")');
  assert.equal(p.url(), J + 'about'); await p.click('#lang'); await p.waitForSelector('h1:text("About")'); assert.equal(p.url(), U + 'about');
  assert.deepEqual(errors, []); console.log(`ja ${name}: ok`); await context.close();
}
(async () => {
  const browser = await chromium.launch(), {defaultBrowserType, ...phone} = devices['iPhone 13'];
  try { await Promise.all([run(browser, 'desktop', {viewport: {width: 1200, height: 850}}), run(browser, 'phone', phone), japanese(browser, 'desktop', {viewport: {width: 1200, height: 850}}), japanese(browser, 'phone', phone), theme(browser), inputs(browser, ''), inputs(browser, 'ja/')]); } finally { await browser.close(); }
})().catch(e => { console.error(e); process.exit(1); });
