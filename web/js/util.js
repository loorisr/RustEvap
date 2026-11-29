// Utilities: CSV (";" separator, "." decimal), formatting, download.

/** Splits a CSV (";" or "," detected from the header) into an array of objects. */
export function parseCsv(text) {
  const lines = text.replace(/\r/g, '').split('\n').filter((l) => l.trim() !== '');
  if (!lines.length) return [];
  const sep = lines[0].includes(';') ? ';' : ',';
  const split = (line) => {
    const out = [];
    let cur = '';
    let q = false;
    for (let i = 0; i < line.length; i++) {
      const ch = line[i];
      if (q) {
        if (ch === '"' && line[i + 1] === '"') { cur += '"'; i++; }
        else if (ch === '"') q = false;
        else cur += ch;
      } else if (ch === '"') q = true;
      else if (ch === sep) { out.push(cur); cur = ''; }
      else cur += ch;
    }
    out.push(cur);
    return out.map((s) => s.trim());
  };
  const head = split(lines[0]).map((h) => h.toLowerCase());
  return lines.slice(1).map((l) => {
    const f = split(l);
    const o = {};
    head.forEach((h, i) => { o[h] = f[i] ?? ''; });
    return o;
  });
}

/** Number in English or French format; NaN if empty. */
export function num(s) {
  if (s === undefined || s === null) return NaN;
  const t = String(s).trim().replace(',', '.');
  return t === '' ? NaN : Number(t);
}

/** First field present among several column names. */
export function pick(row, ...names) {
  for (const n of names) if (row[n] !== undefined && row[n] !== '') return row[n];
  return undefined;
}

const nf = new Map();
/** English format with `d` decimals (dash if not finite). */
export function fmt(v, d = 1) {
  if (v === null || v === undefined || !Number.isFinite(v)) return '–';
  if (!nf.has(d)) nf.set(d, new Intl.NumberFormat('en-US', { minimumFractionDigits: d, maximumFractionDigits: d }));
  return nf.get(d).format(v);
}

/** For CSV export: point decimal, no thousands separator. */
export function csvNum(v, d) {
  if (!Number.isFinite(v)) return '';
  return v.toFixed(d);
}

export function download(name, text, type = 'text/plain') {
  const blob = new Blob([text], { type: `${type};charset=utf-8` });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = name;
  document.body.appendChild(a);
  a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000);
}

export function readFile(file) {
  return new Promise((res, rej) => {
    const r = new FileReader();
    r.onload = () => res(String(r.result));
    r.onerror = () => rej(r.error);
    r.readAsText(file, 'utf-8');
  });
}

/** Small element-creation helper. */
export function h(tag, attrs = {}, ...children) {
  const el = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v === undefined || v === null || v === false) continue;
    if (k === 'class') el.className = v;
    else if (k.startsWith('on')) el.addEventListener(k.slice(2), v);
    else if (k === 'html') el.innerHTML = v;
    else el.setAttribute(k, v === true ? '' : v);
  }
  for (const c of children.flat()) {
    if (c === null || c === undefined || c === false) continue;
    el.append(c instanceof Node ? c : document.createTextNode(String(c)));
  }
  return el;
}

export const store = {
  get(k, def) {
    try { const v = localStorage.getItem('rustevap.' + k); return v ? JSON.parse(v) : def; } catch { return def; }
  },
  set(k, v) {
    try { localStorage.setItem('rustevap.' + k, JSON.stringify(v)); } catch { /* storage unavailable */ }
  },
};

/** Continuous palette (cold blue -> hot red), t in [0,1]. */
export function ramp(t) {
  const stops = [
    [0.0, [49, 54, 149]], [0.25, [69, 117, 180]], [0.45, [171, 217, 233]],
    [0.55, [254, 224, 144]], [0.75, [244, 109, 67]], [1.0, [165, 0, 38]],
  ];
  t = Math.min(1, Math.max(0, Number.isFinite(t) ? t : 0));
  for (let i = 1; i < stops.length; i++) {
    if (t <= stops[i][0]) {
      const [t0, c0] = stops[i - 1];
      const [t1, c1] = stops[i];
      const u = (t - t0) / (t1 - t0);
      return `rgb(${c0.map((c, k) => Math.round(c + u * (c1[k] - c))).join(',')})`;
    }
  }
  return 'rgb(165,0,38)';
}

/** Categorical colors (series, circuits). */
export const CAT = ['#2a6fdb', '#e8590c', '#2b9348', '#c2255c', '#7048e8', '#0c8599', '#b08900', '#5c677d', '#d6336c', '#37b24d'];
