// node test/text.mjs: both languages have the same keys and the same kinds of values, and app.js uses no other key.
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {TEXT} from '../text.js';

const shape = x => typeof x === 'function' ? `function/${x.length}` : Array.isArray(x) ? x.map(shape) : typeof x === 'object' ? Object.fromEntries(Object.entries(x).map(([k, v]) => [k, shape(v)])) : typeof x;
assert.deepEqual(shape(TEXT.ja), shape(TEXT.en));
const app = fs.readFileSync(new URL('../app.js', import.meta.url), 'utf8'), used = new Set([...app.matchAll(/\bT\.(\w+)/g)].map(m => m[1]));
assert.deepEqual([...used].sort(), Object.keys(TEXT.en).sort());
const html = f => fs.readFileSync(new URL(`../${f}`, import.meta.url), 'utf8').match(/<nav.*<\/nav>/)[0].match(/<span>[^<]+</g).map(s => s.slice(6, -1));
for (const [f, t] of [['index.html', TEXT.en], ['index-ja.html', TEXT.ja]]) assert.deepEqual(html(f), [t.search, t.page.tables, t.page.identify, t.page.data, t.page.about], f);
for (const f of ['index.html', 'index-ja.html']) assert.match(fs.readFileSync(new URL(`../${f}`, import.meta.url), 'utf8'), /format-detection" content="telephone=no/, f); // the numbers are not telephone numbers
console.log('text: ok');
