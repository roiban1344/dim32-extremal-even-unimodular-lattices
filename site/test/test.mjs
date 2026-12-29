// node test/test.mjs SEARCH_FILES ROWS COUNTS [SAMPLE]
// Compares the counts of the queries of queries.json with COUNTS (from reference.py); for SAMPLE rows at random and the
// first and last rows checks label -> row -> published row, the fingerprint computed from a, and fingerprint -> row;
// checks the earlier label of the sampled rows that have one.
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {open} from 'node:fs/promises';
import path from 'node:path';
import {DB, fingerprint, frameDistribution, identifyInput} from '../search.js';

const [search, rows, counts, sample = '300'] = process.argv.slice(2);
const get = async (name, {from = 0, length} = {}) => {
  const f = [search, rows].map(d => path.join(d, name)).find(p => fs.existsSync(p)), h = await open(f);
  try { const b = Buffer.alloc(length ?? (await h.stat()).size); await h.read(b, 0, b.length, from); return b.buffer.slice(b.byteOffset, b.byteOffset + b.length); } finally { await h.close(); }
};
const facts = JSON.parse(fs.readFileSync(new URL('../groups.json', import.meta.url)));
const db = new DB(JSON.parse(fs.readFileSync(path.join(search, 'meta.json'))), get, async () => facts);
const queries = JSON.parse(fs.readFileSync(new URL('queries.json', import.meta.url))), want = JSON.parse(fs.readFileSync(counts));
for (const [i, q0] of queries.entries()) {
  const q = {...q0}; for (const k of ['autMin', 'autMax']) if (k in q) q[k] = BigInt(q[k]);
  q.a &&= q.a.map(c => ({max: Infinity, ...c}));
  await db.search(q); // loads the columns
  const t = performance.now(), r = await db.search(q), ms = Math.round(performance.now() - t);
  assert.equal(r.count, want[i], JSON.stringify(q0));
  const all = DB.page(r, 0, r.count); assert.equal(all.length, r.count); assert.ok(all.every((x, j) => !j || x > all[j - 1]));
  if (r.count > 7) assert.deepEqual(DB.page(r, r.count - 7, 50), all.slice(-7));
  console.log(`${r.count} rows, ${ms} ms: ${JSON.stringify(q0)}`);
}
const pick = new Set([0, 63, 64, db.T - 1, db.T, db.total - 1]);
for (const f of db.meta.files.slice(1)) { pick.add(64 * f.first - 1); pick.add(64 * f.first); } // both sides of every file border
for (let i = 0; i < Number(sample); i++) { pick.add(Math.floor(Math.random() * db.total)); if (i % 3 === 0) pick.add(db.T + Math.floor(Math.random() * db.N)); }
let old = 0;
for (const r of pick) {
  const label = db.label(r), d = JSON.parse(await db.rowText(r));
  assert.equal(db.row(label), r); assert.equal(d.label, label); assert.equal(d.number, r + 1); assert.equal(db.row(String(d.number)), r);
  assert.equal(await fingerprint(d.a), d.fingerprint); assert.equal(await db.byFingerprint(d.fingerprint), r);
  if (d.label_v2) { assert.equal(await db.oldLabel(d.label_v2), r); old++; }
}
for (const x of ['32.2.13.1.0', '32.2.13.1.99999999', '32.2.13.1', '31.2.13.1.1', '32.02.13.1.1', '', '0', '01', '-1', String(db.total + 1)]) assert.equal(db.row(x), -1);
assert.equal(await db.byFingerprint('0'.repeat(32)), -1);
for (const x of ['1, 2,3', '[1,2,3]', ' [ 1 2 3 ] ', '1\n2\t3']) assert.deepEqual(frameDistribution(x), [1, 2, 3], x);
for (const x of ['', '[]', '1, -2, 3', '-1 2 3', '1.5, 2', '1, 2,', '1,,2', '[1, 2', 'a1 2', '1e3', Array(33).fill(1).join(' ')]) assert.equal(frameDistribution(x), null, x);
for (const [name, x] of [['C2 x C2', 'C2 × C2'], ['C2 x C2', 'c2xc2'], ['C2^4 : A5', 'C2⁴ : A5'], ['C2^4 : A5', 'C2^(4):A5']]) assert.ok(db.testName([null, name], x), x);
assert.ok(!db.testName([null, 'C24'], 'C2⁴')); assert.ok(db.testName([[4, 2], 'C2 x C2'], '[4, 2]'));
const line = 'cf099a0bc0f1c1d126beef7ed8a879bd'; assert.deepEqual(identifyInput(` ${line.toUpperCase()}  [1, 2]\n`), {fp: line, a: [1, 2]}); assert.deepEqual(identifyInput(line), {fp: line, a: null}); assert.deepEqual(identifyInput('1 2'), {fp: null, a: [1, 2]});
for (const x of ['', line + ' ', line + ' 1, 2', line + ' [1, x]', line + ' [1] [2]', line.slice(1) + ' [1]']) assert.equal(identifyInput(x)?.a ?? null, null, x);
// the lattices whose group has neither a name nor a number in the rows: the name of the page finds them, and only lattices with that name
await db.attributes(); let named = 0;
for (let r = db.T; r < db.total; r++) if (!db.meta.groupNames[db.at.group[r - db.T]].some(Boolean)) {
  const [, name] = db.groupName(r, facts), q = await db.search({group: name}), all = DB.page(q, 0, q.count); named++;
  assert.ok(name && all.includes(r), db.label(r)); for (const x of all) assert.equal(db.groupName(x, facts)[1], name);
}
assert.equal(named, 19);
console.log(`${pick.size} rows by label and fingerprint, ${old} by earlier label: ok`);
