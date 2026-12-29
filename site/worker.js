// The server of the site, as a Cloudflare Worker with an R2 bucket bound as DB. serve.mjs runs the same code on files.
//
//   BASE/, BASE/tables, BASE/L/<label>, ...   index.html; app.js draws the page
//   BASE/ja/, BASE/ja/tables, ...             index-ja.html: the same pages in Japanese
//   BASE/app.js, search.js, text.js, theme.js, style.css, icons.svg, ...  the same files
//   BASE/L/<label>.json, BASE/L/<number>.json one row, byte for byte as in the published files
//   BASE/data/<version>/<file>                files of build.py and the published rows, with range requests
//   BASE/files/<version>/<file>               the same for the pages, without range requests, and
//   BASE/files/<version>/<file>/<i>.bin       piece i of the file (PIECE bytes); static files can replace these two
//
// Settings (vars): BASE, for example /extremal32; VERSION of the data; PAGES and DATA, the prefixes of the keys in the
// bucket: PAGES + <file> and DATA + <version>/<file>.
import {DB, PIECE} from './search.js';

const TYPES = {html: 'text/html; charset=utf-8', js: 'text/javascript; charset=utf-8', css: 'text/css; charset=utf-8', json: 'application/json; charset=utf-8', tsv: 'text/tab-separated-values; charset=utf-8', gz: 'application/gzip', svg: 'image/svg+xml', webp: 'image/webp'};
const VIEWS = /^\/(ja\/)?(?:|tables|identify|data|about|L\/[0-9.]+|F\/[0-9a-f]{32})$/;
const FILES = ['app.js', 'search.js', 'text.js', 'theme.js', 'style.css', 'icons.svg', 'favicon.svg', 'groups.json', 'video-en.webp', 'video-ja.webp'];
const text = (body, status) => new Response(body + '\n', {status, headers: {'content-type': 'text/plain; charset=utf-8'}});

let db; // {version, promise}: the groups of rows, kept while the Worker is alive
function database(env) {
  if (db?.version !== env.VERSION) {
    const get = async (name, {from, length} = {}) => {
      const o = await env.DB.get(`${env.DATA}${env.VERSION}/${name}`, length ? {range: {offset: from, length}} : undefined);
      if (!o) throw new Error('missing data file ' + name);
      return o.arrayBuffer();
    };
    const promise = get('meta.json').then(b => new DB(JSON.parse(new TextDecoder().decode(b)), get));
    db = {version: env.VERSION, promise};
    promise.catch(() => { db = undefined; });
  }
  return db.promise;
}

// "bytes=a-b", "bytes=a-" or "bytes=-n" -> range of R2; undefined: send the whole file (also for several ranges)
function parseRange(h) {
  const m = /^bytes=(\d*)-(\d*)$/.exec(h || '');
  if (!m || !m[1] && !m[2]) return undefined;
  if (!m[1]) return {suffix: Number(m[2])};
  const offset = Number(m[1]);
  return m[2] ? (Number(m[2]) >= offset ? {offset, length: Number(m[2]) - offset + 1} : undefined) : {offset};
}

async function object(req, env, key, cache) {
  const range = parseRange(req.headers.get('range')), head = await env.DB.head(key);
  if (!head) return text('Not found', 404);
  const h = new Headers({'content-type': TYPES[key.split('.').pop()] || 'application/octet-stream', 'cache-control': cache, etag: head.httpEtag, 'accept-ranges': 'bytes', 'access-control-allow-origin': '*'});
  if (req.headers.get('if-none-match') === head.httpEtag) return new Response(null, {status: 304, headers: h});
  let status = 200, from = 0, length = head.size;
  if (range) {
    from = range.suffix !== undefined ? Math.max(0, head.size - range.suffix) : range.offset;
    if (from >= head.size || range.suffix === 0) { h.set('content-range', `bytes */${head.size}`); return new Response(null, {status: 416, headers: h}); }
    length = Math.min(range.length ?? Infinity, head.size - from);
    status = 206; h.set('content-range', `bytes ${from}-${from + length - 1}/${head.size}`);
  }
  h.set('content-length', String(length));
  if (req.method === 'HEAD') return new Response(null, {status, headers: h});
  const o = await env.DB.get(key, range ? {range: {offset: from, length}} : undefined);
  return o ? new Response(o.body, {status, headers: h}) : text('Not found', 404);
}

export async function handle(req, env) { // null: the address does not belong to this site
  const url = new URL(req.url), base = env.BASE;
  if (url.pathname === base) return Response.redirect(url.origin + base + '/' + url.search, 301);
  if (!url.pathname.startsWith(base + '/')) return null;
  if (req.method !== 'GET' && req.method !== 'HEAD') return text('Method not allowed', 405);
  const path = url.pathname.slice(base.length);
  if (FILES.includes(path.slice(1))) return object(req, env, env.PAGES + path.slice(1), 'public, max-age=300');
  if (path === '/ja') return Response.redirect(url.origin + base + '/ja/' + url.search, 301);
  let m = VIEWS.exec(path);
  if (m) return object(req, env, env.PAGES + (m[1] ? 'index-ja.html' : 'index.html'), 'public, max-age=300');
  m = /^\/(?:ja\/)?L\/([0-9.]+)\.json$/.exec(path);
  if (m) {
    const d = await database(env), row = d.row(m[1]);
    if (row < 0) return text('No lattice has this label or number', 404);
    const body = await d.rowText(row) + '\n';
    return new Response(req.method === 'HEAD' ? null : body, {headers: {'content-type': TYPES.json, 'cache-control': 'public, max-age=86400', 'access-control-allow-origin': '*'}});
  }
  m = /^\/data\/([A-Za-z0-9.-]+)\/([A-Za-z0-9.-]+)$/.exec(path);
  if (m && !m[1].startsWith('.')) return object(req, env, `${env.DATA}${m[1]}/${m[2]}`, 'public, max-age=31536000, immutable');
  m = /^\/files\/([A-Za-z0-9.-]+)\/([A-Za-z0-9.-]+)(?:\/(0|[1-9]\d{0,5})\.bin)?$/.exec(path);
  if (m && !m[1].startsWith('.')) {
    const h = m[3] && {range: `bytes=${m[3] * PIECE}-${m[3] * PIECE + PIECE - 1}`}, r = await object(new Request(req.url, {method: req.method, headers: h || {}}), env, `${env.DATA}${m[1]}/${m[2]}`, 'public, max-age=31536000, immutable');
    if (r.status === 416) return text('Not found', 404);
    if (r.status !== 206) return r;
    r.headers.delete('content-range'); r.headers.delete('accept-ranges'); r.headers.delete('etag'); // the piece is a file of its own
    return new Response(r.body, {headers: r.headers});
  }
  return text('Not found', 404);
}

export default {async fetch(req, env) { return await handle(req, env) || text('Not found', 404); }};
