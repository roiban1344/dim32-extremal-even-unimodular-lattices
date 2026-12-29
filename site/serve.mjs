// Runs the site from files, without Cloudflare (Node 20 or later):
//   node serve.mjs SEARCH_FILES ROWS [PORT]
// SEARCH_FILES is the output of build.py; ROWS holds lattices-NN.jsonl.gz.
import fs from 'node:fs';
import http from 'node:http';
import path from 'node:path';
import {Readable} from 'node:stream';
import {fileURLToPath} from 'node:url';
import {handle} from './worker.js';

const [search, rows, port = '8032'] = process.argv.slice(2);
if (!rows) { console.error('usage: node serve.mjs SEARCH_FILES ROWS [PORT]'); process.exit(2); }
const here = path.dirname(fileURLToPath(import.meta.url));
const find = key => {
  const [kind, name] = key.split(/\/(?=[^/]*$)/);
  return (kind === 'data/local' ? [search, rows] : [here]).map(d => path.join(d, name)).find(f => fs.existsSync(f));
};
const bucket = { // the part of the R2 interface that worker.js uses
  async head(key) { const f = find(key); if (!f) return null; const s = fs.statSync(f); return {size: s.size, httpEtag: `"${s.size}-${Math.floor(s.mtimeMs)}"`}; },
  async get(key, {range} = {}) {
    const f = find(key); if (!f) return null;
    const stream = () => fs.createReadStream(f, range ? {start: range.offset, end: range.offset + range.length - 1} : {});
    return {get body() { return Readable.toWeb(stream()); }, arrayBuffer: () => new Response(Readable.toWeb(stream())).arrayBuffer()};
  },
};
const env = {DB: bucket, BASE: '/extremal32', VERSION: 'local', PAGES: 'pages/', DATA: 'data/'};
http.createServer(async (q, s) => {
  try {
    const r = await handle(new Request(`http://localhost:${port}${q.url}`, {method: q.method, headers: q.headers}), env) || Response.redirect(`http://localhost:${port}/extremal32/`, 302);
    s.writeHead(r.status, Object.fromEntries(r.headers));
    if (r.body) Readable.fromWeb(r.body).on('error', () => s.destroy()).pipe(s); else s.end();
  } catch (e) { console.error(e); s.writeHead(500).end(); }
}).listen(Number(port), '127.0.0.1', () => console.log(`http://localhost:${port}/extremal32/`));
