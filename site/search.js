// The database in the browser (and in worker.js and the tests): search over all rows, rows by label or fingerprint.
// The files are written by build.py. Rows are counted from 0 in label order (the published number of a lattice is its row + 1), so the rows with the same
// (|Aut L|, k_max, a_kmax) are one contiguous group and a label gives its row number without an index.

export const PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31];
export const KINDS = {'odd-prime': 1, 'involution': 2, 'square-minus-1': 4};
export const NORM8_PAIRS = 2422418400;

async function gunzip(buf) {
  return new Uint8Array(await new Response(new Blob([buf]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer());
}
function unplane(b, n, w) { // byte planes -> integers of w bytes
  if (w === 1) return b.subarray(0, n);
  const o = w === 2 ? new Uint16Array(n) : new Uint32Array(n);
  for (let i = 0; i < n; i++) { let x = 0; for (let j = w - 1; j >= 0; j--) x = x * 256 + b[j * n + i]; o[i] = x; }
  return o;
}
const u32 = (buf, i) => new DataView(buf).getUint32(4 * i, true);

// [a_1, ..., a_kmax] -> 32 hexadecimal digits, as in the published rows
export async function fingerprint(a) {
  const p = []; a.forEach((n, i) => { const k = i + 1; if (k >= 2 && n) p.push([k * (k - 1) / 2, n]); });
  const h = new Uint8Array(await crypto.subtle.digest('SHA-256', new TextEncoder().encode(JSON.stringify(p))));
  return [...h.subarray(0, 16)].map(x => x.toString(16).padStart(2, '0')).join('');
}

// a_1, ..., a_kmax as text: integers >= 0 separated by commas or spaces, with or without [ ] -> numbers, or null
export function frameDistribution(text) {
  const t = text.trim().replace(/^\[([^\[\]]*)\]$/, '$1').trim(), a = t.split(/\s*,\s*|\s+/);
  return a.length <= 32 && a.every(x => /^\d{1,10}$/.test(x)) ? a.map(Number) : null;
}

// What a user enters to find a lattice: 32 hexadecimal digits, a frame distribution, or a line of identify.py, which has both
// -> {fp, a}, each null if it is not there; null if the text is none of these
export function identifyInput(text) {
  const t = text.trim(), [, fp, rest] = /^([0-9a-f]{32})(?:\s+(\[[^\[\]]*\]))?$/i.exec(t) || [null, null, t], a = rest === undefined ? null : frameDistribution(rest);
  return rest !== undefined && !a ? null : {fp: fp && fp.toLowerCase(), a};
}

// Files that are read in parts are also stored cut into pieces of PIECE bytes, <name>/0.bin, <name>/1.bin, ...: a server of
// static files need not support range requests. piecesOf: the pieces that hold the bytes from, ..., from + length - 1.
export const PIECE = 1 << 18;
export const piecesOf = (from, length) => Array.from({length: Math.floor((from + length - 1) / PIECE) - Math.floor(from / PIECE) + 1}, (_, i) => Math.floor(from / PIECE) + i);

export class DB {
  // get(name, {from, length, progress}) -> ArrayBuffer: a file of build.py or of the published rows, or a part of it
  // facts() -> the content of groups.json, which names the groups that have neither a name nor a number in the rows
  constructor(meta, get, facts) {
    Object.assign(this, {meta, get, facts, total: meta.total, T: meta.trivial, N: meta.total - meta.trivial, cols: {}, wait: {}});
    const g = meta.groups;
    this.groups = g.map(([aut, k, a, start], i) => {
      let r = BigInt(aut); const primes = [];
      for (const p of PRIMES) if (r % BigInt(p) === 0n) { primes.push(p); while (r % BigInt(p) === 0n) r /= BigInt(p); }
      if (r !== 1n) throw new Error('unexpected prime factor in ' + aut);
      return {aut: BigInt(aut), k, a, start, end: i + 1 < g.length ? g[i + 1][3] : this.total, primes, trivial: aut === '2'};
    });
    this.byKey = new Map(this.groups.map(x => [`${x.aut}.${x.k}.${x.a}`, x]));
    this.names = new Map(meta.names.map(([r, n]) => [r, n])); this.literature = new Map(meta.names.map(([r, , l]) => [r, l]));
  }

  // ---- labels
  groupOf(row) { let lo = 0, hi = this.groups.length - 1; while (lo < hi) { const m = (lo + hi + 1) >> 1; if (this.groups[m].start <= row) lo = m; else hi = m - 1; } return this.groups[lo]; }
  label(row) { const g = this.groupOf(row); return `32.${g.aut}.${g.k}.${g.a}.${row - g.start + 1}`; }
  row(label) { // a label or a number 1, 2, ...; -1 if there is no such lattice
    if (/^[1-9]\d{0,8}$/.test(label)) return Number(label) <= this.total ? Number(label) - 1 : -1;
    const m = /^32\.([1-9]\d*)\.([1-9]\d*)\.([1-9]\d*)\.([1-9]\d*)$/.exec(label); if (!m) return -1;
    const g = this.byKey.get(`${m[1]}.${m[2]}.${m[3]}`), i = Number(m[4]);
    return g && i <= g.end - g.start ? g.start + i - 1 : -1;
  }
  async oldLabel(label) { // 32.|Aut L|.i of the earlier database -> row or -1
    const m = /^32\.([1-9]\d*)\.([1-9]\d*)$/.exec(label); if (!m) return -1;
    await this.attributes();
    const a = BigInt(m[1]), i = Number(m[2]);
    for (const g of this.groups) if (!g.trivial && g.aut === a) for (let r = g.start; r < g.end; r++) if (this.at.old[r - this.T] === i) return r;
    return -1;
  }

  // ---- files
  load(name, make, progress) { return this.wait[name] ||= this.get(name + '.bin', {progress}).then(gunzip).then(make).catch(e => { delete this.wait[name]; throw e; }); }
  column(c, progress) { // c = 'k-m': a_k of the rows with |Aut L| = 2 and k_max = m
    const [w, , start, n] = this.meta.cols[c];
    return this.load('t' + c, b => { this.cols[c] = {d: unplane(b, n, w), start}; }, progress);
  }
  frames() { return this.load('n-frames', b => { this.nf = unplane(b, 24 * this.N, 4); }); }
  attributes() {
    return this.load('n-attr', b => {
      const N = this.N;
      this.at = {group: unplane(b.subarray(0, 2 * N), N, 2), kinds: b.subarray(2 * N, 3 * N), old: unplane(b.subarray(3 * N, 7 * N), N, 4), rank: b.subarray(7 * N, 8 * N)};
    });
  }
  // a_k of one row, k >= 9, from the loaded columns
  ak(row, k) {
    const g = this.groupOf(row);
    if (k > g.k) return 0; if (k === g.k) return g.a;
    if (row < this.T) { const c = this.cols[`${k}-${g.k}`]; return c.d[row - c.start]; }
    return this.nf[(k - 9) * this.N + row - this.T];
  }
  async rowText(row) { // the row as in the published file
    const j = Math.floor(row / this.meta.member), F = this.meta.files;
    let f = F.length - 1; while (F[f].first > j) f--;
    const last = j + 1 === (f + 1 < F.length ? F[f + 1].first : Math.ceil(this.total / this.meta.member));
    const b = await this.get('members.bin', {from: 4 * j, length: last ? 4 : 8});
    const from = u32(b, 0), end = last ? F[f].size : u32(b, 1);
    const z = await this.get(F[f].name, {from, length: end - from});
    return new TextDecoder().decode(await gunzip(z)).split('\n')[row % this.meta.member];
  }
  async byFingerprint(hex) { // -> row or -1
    if (!/^[0-9a-f]{32}$/.test(hex)) return -1;
    const b = await this.get('fp-index.bin', {from: 4 * parseInt(hex.slice(0, 4), 16), length: 8}), from = u32(b, 0), n = u32(b, 1) - from;
    if (!n) return -1;
    const r = new Uint8Array(await this.get('fp.bin', {from: 10 * from, length: 10 * n})), want = hex.slice(4, 16).match(/../g).map(h => parseInt(h, 16));
    for (let i = 0; i < n; i++) if (want.every((x, j) => r[10 * i + j] === x)) {
      const row = new DataView(r.buffer).getUint32(10 * i + 6, true);
      return JSON.parse(await this.rowText(row)).fingerprint === hex ? row : -1;
    }
    return -1;
  }

  groupName(row, facts) { // [number or null, name or null] of Aut L for a row with |Aut L| > 2, as the pages show it; needs attributes()
    const n = this.meta.groupNames[this.at.group[row - this.T]];
    return n[0] || n[1] ? n : [null, facts?.[`32.${this.groupOf(row).aut}.${this.at.old[row - this.T]}`]?.name || null];
  }

  // ---- search
  // q: {autMin, autMax: BigInt; trivial, two: boolean (Aut L = {+-1}; 2-group); primes: [p]; kinds: sum of KINDS;
  //     rankMin, rankMax (rows whose 2-rank is not computed never match); group: 'Q8' or '[8,4]'; kMin, kMax;
  //     a: [{k, min, max}], k >= 9; literature: boolean}. All conditions must hold.
  uses(q) { // files with per-row data that the query reads
    const s = new Set();
    for (const g of this.groups) if (this.testGroup(g, q)) {
      for (const c of q.a || []) if (c.k < g.k) s.add(g.trivial ? `t${c.k}-${g.k}` : 'n-frames');
      if (!g.trivial && (q.group || q.kinds || q.rankMin !== undefined || q.rankMax !== undefined)) s.add('n-attr');
    }
    return [...s];
  }
  needs(q) { return this.uses(q).filter(n => !this.wait[n]); } // those not requested yet
  testGroup(g, q) {
    if (q.autMin !== undefined && g.aut < q.autMin || q.autMax !== undefined && g.aut > q.autMax) return false;
    if (g.k < q.kMin || g.k > q.kMax) return false; // false if the bound is undefined; 0 is a bound
    if (q.trivial !== undefined && g.trivial !== q.trivial) return false;
    if (q.primes && !q.primes.every(p => g.primes.includes(p))) return false;
    if (q.two !== undefined && (g.primes.length === 1) !== q.two) return false;
    if (g.trivial && (q.kinds || q.rankMin > 1 || q.rankMax < 1 || q.group && !this.testName([[2, 1], 'C2'], q.group))) return false;
    for (const c of q.a || []) if (c.k >= g.k) { const v = c.k === g.k ? g.a : 0; if (v < c.min || v > c.max) return false; }
    return true;
  }
  testName([id, name], text) { // 'C2 x C2' = 'C2 × C2' = 'c2xc2' and 'C2^4' = 'C2⁴' = 'C2^(4)'
    const digits = s => s.replace(/[⁰¹²³⁴-⁹]+|[₀-₉]+/g, m => (m[0] >= '₀' ? '_' : '^') + m.normalize('NFKC'));
    const t = s => digits(s || '').replace(/\s+/g, '').toLowerCase().replace(/×/g, 'x').replace(/([_^])\((\d+)\)/g, '$1$2');
    return /^\[\d+,\d+\]$/.test(t(text)) ? !!id && `[${id}]` === t(text) : t(name) === t(text); // [2^15] . S3 is a name
  }
  async search(q, progress) { // -> {count, seg: [[start, end] | Uint32Array of rows]}, in label order
    await Promise.all(this.uses(q).map(n => n === 'n-frames' ? this.frames() : n === 'n-attr' ? this.attributes() : this.column(n.slice(1), progress)));
    const facts = q.group && this.facts ? await this.facts() : null, okGroup = q.group ? this.meta.groupNames.map(g => this.testName(g, q.group)) : null;
    const rank = q.rankMin !== undefined || q.rankMax !== undefined, seg = []; let count = 0, buf = null;
    for (const g of this.groups) {
      if (!this.testGroup(g, q)) continue;
      const cs = (q.a || []).filter(c => c.k < g.k), n = g.end - g.start, perRow = !g.trivial && (rank || q.kinds || okGroup) || q.literature;
      if (!cs.length && !perRow) { seg.push([g.start, g.end]); count += n; continue; }
      if (!buf || buf.length < n) buf = new Uint32Array(n);
      let m = 0;
      if (cs.length) cs.forEach((c, j) => {
        const t = g.trivial && this.cols[`${c.k}-${g.k}`], [d, off] = t ? [t.d, -t.start] : [this.nf, (c.k - 9) * this.N - this.T], {min, max} = c;
        if (j === 0) for (let r = g.start; r < g.end; r++) { const v = d[r + off]; buf[m] = r; m += (v >= min && v <= max) ? 1 : 0; }
        else { const e = m; m = 0; for (let i = 0; i < e; i++) { const r = buf[i], v = d[r + off]; buf[m] = r; m += (v >= min && v <= max) ? 1 : 0; } }
      });
      else for (let r = g.start; r < g.end; r++) buf[m++] = r;
      if (perRow) {
        const e = m; m = 0;
        for (let i = 0; i < e; i++) {
          const r = buf[i], j = r - this.T;
          if (q.literature && !this.literature.get(r)?.length) continue;
          if (!g.trivial) {
            if (q.kinds && (this.at.kinds[j] & q.kinds) !== q.kinds || okGroup && !okGroup[this.at.group[j]] && !(facts && this.testName(this.groupName(r, facts), q.group))) continue;
            if (rank && !(this.at.rank[j] && this.at.rank[j] >= (q.rankMin ?? 1) && this.at.rank[j] <= (q.rankMax ?? 255))) continue;
          }
          buf[m++] = r;
        }
      }
      if (m) { seg.push(buf.slice(0, m)); count += m; }
    }
    return {count, seg};
  }
  static page(res, from, n) { // rows from, ..., from + n - 1 of a result
    const out = []; let p = 0;
    for (const s of res.seg) {
      const range = Array.isArray(s), len = range ? s[1] - s[0] : s.length;
      if (from + out.length < p + len) for (let i = from + out.length - p; i < len && out.length < n; i++) out.push(range ? s[0] + i : s[i]);
      p += len; if (out.length >= n) break;
    }
    return out;
  }
}
