// Lightweight SVG chart (scatter / curves), no dependencies.
import { fmt } from './util.js';

const NS = 'http://www.w3.org/2000/svg';
const s = (tag, attrs = {}, text) => {
  const el = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) if (v !== undefined && v !== null) el.setAttribute(k, v);
  if (text !== undefined) el.textContent = text;
  return el;
};

function niceTicks(lo, hi, n = 6) {
  if (!Number.isFinite(lo) || !Number.isFinite(hi)) return [0, 1];
  if (lo === hi) { lo -= 1; hi += 1; }
  const step0 = (hi - lo) / n;
  const mag = 10 ** Math.floor(Math.log10(step0));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((m) => m >= step0) || 10 * mag;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(+v.toFixed(12));
  return out;
}
const decimalsFor = (ticks) => {
  const st = ticks.length > 1 ? Math.abs(ticks[1] - ticks[0]) : 1;
  let d = 0;
  while (d < 6 && Math.abs(st * 10 ** d - Math.round(st * 10 ** d)) > 1e-6) d++;
  return d;
};

/** Adds a shared tooltip to the container. */
function tooltip(container) {
  let tip = container.querySelector('.chart-tip');
  if (!tip) {
    tip = document.createElement('div');
    tip.className = 'chart-tip';
    container.appendChild(tip);
  }
  return {
    show(ev, html) {
      tip.innerHTML = html;
      tip.style.display = 'block';
      const r = container.getBoundingClientRect();
      let x = ev.clientX - r.left + 12;
      const y = ev.clientY - r.top + 12;
      if (x + tip.offsetWidth > r.width) x = ev.clientX - r.left - tip.offsetWidth - 12;
      tip.style.left = `${x}px`;
      tip.style.top = `${y}px`;
    },
    hide() { tip.style.display = 'none'; },
  };
}

/**
 * Scatter / curves.
 * opts = { series:[{name,color,points:[{x,y,label?,data?}],line?,hollow?,dash?}],
 *          xLabel, yLabel, refLines:[{type:'diag'|'h'|'v', k?, value?, dash?, label?}],
 *          equal?: bool, onClick?(point) , height? }
 */
export function xyChart(container, opts) {
  container.innerHTML = '';
  container.classList.add('chart');
  const W = Math.max(320, container.clientWidth || 600);
  const H = opts.height || 340;
  const m = { l: 62, r: 16, t: 14, b: 46 };
  const pts = opts.series.flatMap((se) => se.points).filter((p) => Number.isFinite(p.x) && Number.isFinite(p.y));
  if (!pts.length) {
    container.append(Object.assign(document.createElement('p'), { className: 'muted', textContent: 'No data.' }));
    return;
  }
  let [x0, x1] = [Math.min(...pts.map((p) => p.x)), Math.max(...pts.map((p) => p.x))];
  let [y0, y1] = [Math.min(...pts.map((p) => p.y)), Math.max(...pts.map((p) => p.y))];
  if (opts.equal) { x0 = y0 = Math.min(x0, y0); x1 = y1 = Math.max(x1, y1); }
  const padX = (x1 - x0 || 1) * 0.04;
  const padY = (y1 - y0 || 1) * 0.06;
  x0 -= padX; x1 += padX; y0 -= padY; y1 += padY;
  const xt = niceTicks(x0, x1, Math.max(3, Math.floor(W / 90)));
  const yt = niceTicks(y0, y1, 6);
  const X = (v) => m.l + ((v - x0) / (x1 - x0)) * (W - m.l - m.r);
  const Y = (v) => H - m.b - ((v - y0) / (y1 - y0)) * (H - m.t - m.b);

  const svg = s('svg', { viewBox: `0 0 ${W} ${H}`, width: '100%', height: H, role: 'img' });
  const clipId = `clip${Math.random().toString(36).slice(2)}`;
  const defs = s('defs');
  const cp = s('clipPath', { id: clipId });
  cp.append(s('rect', { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b }));
  defs.append(cp);
  svg.append(defs);

  const g = s('g', { class: 'axis' });
  const xd = decimalsFor(xt);
  const yd = decimalsFor(yt);
  for (const v of xt) {
    g.append(s('line', { x1: X(v), x2: X(v), y1: m.t, y2: H - m.b, class: 'grid' }));
    g.append(s('text', { x: X(v), y: H - m.b + 16, 'text-anchor': 'middle' }, fmt(v, xd)));
  }
  for (const v of yt) {
    g.append(s('line', { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), class: 'grid' }));
    g.append(s('text', { x: m.l - 6, y: Y(v) + 4, 'text-anchor': 'end' }, fmt(v, yd)));
  }
  g.append(s('text', { x: (m.l + W - m.r) / 2, y: H - 8, 'text-anchor': 'middle', class: 'label' }, opts.xLabel || ''));
  g.append(s('text', { x: 14, y: (m.t + H - m.b) / 2, 'text-anchor': 'middle', class: 'label', transform: `rotate(-90 14 ${(m.t + H - m.b) / 2})` }, opts.yLabel || ''));
  svg.append(g);

  const plot = s('g', { 'clip-path': `url(#${clipId})` });
  for (const rl of opts.refLines || []) {
    let a; let b;
    if (rl.type === 'diag') { const k = rl.k ?? 1; a = [x0, x0 * k]; b = [x1, x1 * k]; }
    else if (rl.type === 'h') { a = [x0, rl.value]; b = [x1, rl.value]; }
    else { a = [rl.value, y0]; b = [rl.value, y1]; }
    plot.append(s('line', { x1: X(a[0]), y1: Y(a[1]), x2: X(b[0]), y2: Y(b[1]), class: 'ref', 'stroke-dasharray': rl.dash || null }));
  }
  const tip = tooltip(container);
  opts.series.forEach((se) => {
    const p = se.points.filter((q) => Number.isFinite(q.x) && Number.isFinite(q.y));
    if (se.line && p.length > 1) {
      const sorted = se.sortX === false ? p : [...p].sort((a, b) => a.x - b.x);
      plot.append(s('polyline', {
        points: sorted.map((q) => `${X(q.x)},${Y(q.y)}`).join(' '),
        fill: 'none', stroke: se.color, 'stroke-width': 2, 'stroke-dasharray': se.dash || null,
      }));
    }
    if (se.markers === false) return;
    for (const q of p) {
      const c = s('circle', {
        cx: X(q.x), cy: Y(q.y), r: se.r || 3.5,
        fill: se.hollow ? 'var(--surface)' : se.color, stroke: se.color, 'stroke-width': se.hollow ? 1.6 : 0.8,
        class: 'pt',
      });
      c.addEventListener('mousemove', (ev) => tip.show(ev, q.label || `<b>${se.name}</b><br>${fmt(q.x, 2)} ; ${fmt(q.y, 2)}`));
      c.addEventListener('mouseleave', () => tip.hide());
      if (opts.onClick && q.data !== undefined) {
        c.style.cursor = 'pointer';
        c.addEventListener('click', () => opts.onClick(q));
      }
      plot.append(c);
    }
  });
  svg.append(plot);
  container.append(svg);

  if (opts.legend !== false && opts.series.length > 1) {
    const lg = document.createElement('div');
    lg.className = 'legend';
    for (const se of opts.series) {
      if (se.legend === false) continue;
      const it = document.createElement('span');
      it.innerHTML = `<i style="background:${se.hollow ? 'transparent' : se.color};border-color:${se.color}"></i>${se.name}`;
      lg.append(it);
    }
    container.append(lg);
  }
}
