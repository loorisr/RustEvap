// SVG coil schematic: rows side by side, staggered tubes,
// circuits arrowed in the refrigerant flow direction. Used for editing and
// for the tube-by-tube heat map.
import { CAT } from './util.js';

const NS = 'http://www.w3.org/2000/svg';
const s = (tag, attrs = {}, text) => {
  const el = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) if (v !== undefined && v !== null) el.setAttribute(k, v);
  if (text !== undefined) el.textContent = text;
  return el;
};

/**
 * opts = {
 *   nRows, nTubesRow, circuits (refrigerant flow direction),
 *   selected?: selected tube no.,
 *   fill?: (tube) => couleur, label?: (tube) => texte infobulle,
 *   onTube?: (tube, ev) => void, showNumbers?: bool, compact?: bool,
 * }
 * Row 1 is on the left; air enters at row 1 (left) and leaves at the last row.
 */
export function drawCoil(container, opts) {
  container.innerHTML = '';
  container.classList.add('coil-svg');
  const { nRows, nTubesRow } = opts;
  const dy = opts.compact ? 15 : 19;
  const dx = opts.compact ? 74 : 92;
  const r = opts.compact ? 5.8 : 7.6;
  const m = { l: 34, r: 92, t: 30, b: 16 };
  const W = m.l + m.r + (nRows - 1) * dx + 20;
  const H = m.t + m.b + nTubesRow * dy + dy / 2;
  const pos = (t) => {
    const row = Math.floor((t - 1) / nTubesRow);
    const i = (t - 1) % nTubesRow;
    return [m.l + 10 + row * dx, m.t + i * dy + (row % 2 ? dy / 2 : 0) + r];
  };
  const svg = s('svg', { viewBox: `0 0 ${W} ${H}`, width: W, height: H, class: 'coil' });
  const defs = s('defs');
  CAT.forEach((c, k) => {
    const mk = s('marker', { id: `arr${k}`, viewBox: '0 0 10 10', refX: 9, refY: 5, markerWidth: 6, markerHeight: 6, orient: 'auto-start-reverse' });
    mk.append(s('path', { d: 'M0,0 L10,5 L0,10 z', fill: c }));
    defs.append(mk);
  });
  svg.append(defs);

  for (let row = 0; row < nRows; row++) {
    svg.append(s('text', { x: m.l + 10 + row * dx, y: 14, 'text-anchor': 'middle', class: 'row-label' }, `Row ${row + 1}`));
  }
  // Air arrow: enters at row 1 (left), like the engine (core.rs).
  const tipX = m.l + 10 - r - 4;
  const tailX = tipX - 30;
  const ay = m.t + (nTubesRow * dy) / 2;
  svg.append(s('path', { d: `M${tailX},${ay} L${tipX},${ay}`, class: 'air-arrow', 'marker-end': 'url(#arr7)' }));
  svg.append(s('text', { x: (tailX + tipX) / 2, y: ay - 8, 'text-anchor': 'middle', class: 'row-label' }, 'Air'));

  const tubeCircuit = new Map();
  (opts.circuits || []).forEach((c, ci) => c.forEach((t, k) => tubeCircuit.set(t, [ci, k, c.length])));

  // Links (bends).
  const links = s('g', { class: 'links' });
  (opts.circuits || []).forEach((c, ci) => {
    const col = CAT[ci % CAT.length];
    for (let k = 0; k + 1 < c.length; k++) {
      const [x1, y1] = pos(c[k]);
      const [x2, y2] = pos(c[k + 1]);
      const len = Math.hypot(x2 - x1, y2 - y1) || 1;
      const ux = (x2 - x1) / len;
      const uy = (y2 - y1) / len;
      const sameRow = Math.abs(x2 - x1) < 1;
      const bulge = sameRow && Math.abs(y2 - y1) > dy * 1.5 ? 18 : 0;
      const a = [x1 + ux * r, y1 + uy * r];
      const b = [x2 - ux * (r + 1), y2 - uy * (r + 1)];
      const d = bulge
        ? `M${a[0]},${a[1]} C${a[0] - bulge},${a[1]} ${b[0] - bulge},${b[1]} ${b[0]},${b[1]}`
        : `M${a[0]},${a[1]} L${b[0]},${b[1]}`;
      links.append(s('path', { d, stroke: col, fill: 'none', 'stroke-width': 1.6, 'marker-end': `url(#arr${ci % CAT.length})` }));
    }
  });
  svg.append(links);

  const tip = container.querySelector('.chart-tip') || Object.assign(document.createElement('div'), { className: 'chart-tip' });
  const nT = nRows * nTubesRow;
  for (let t = 1; t <= nT; t++) {
    const [x, y] = pos(t);
    const info = tubeCircuit.get(t);
    const g = s('g', { class: 'tube' + (opts.selected === t ? ' selected' : '') });
    const fill = opts.fill ? opts.fill(t) : 'var(--surface)';
    const stroke = info ? CAT[info[0] % CAT.length] : 'var(--muted)';
    g.append(s('circle', { cx: x, cy: y, r, fill, stroke, 'stroke-width': opts.selected === t ? 3 : 1.4 }));
    if (info && info[1] === 0) g.append(s('circle', { cx: x, cy: y, r: r + 3, fill: 'none', stroke: 'var(--ok)', 'stroke-width': 1.6 }));
    if (info && info[1] === info[2] - 1) g.append(s('rect', { x: x - r - 3, y: y - r - 3, width: 2 * r + 6, height: 2 * r + 6, fill: 'none', stroke: 'var(--bad)', 'stroke-width': 1.4, rx: 2 }));
    if (opts.showNumbers !== false) {
      g.append(s('text', { x: x + r + 4, y: y + 3.5, class: 'tube-num' }, String(t)));
    }
    g.addEventListener('mousemove', (ev) => {
      const extra = opts.label ? opts.label(t) : '';
      const where = info ? `circuit ${info[0] + 1}, position ${info[1] + 1}/${info[2]}` : 'hors circuit';
      tip.innerHTML = `<b>Tube ${t}</b> (${where})${extra ? '<br>' + extra : ''}`;
      tip.style.display = 'block';
      const rc = container.getBoundingClientRect();
      tip.style.left = `${ev.clientX - rc.left + container.scrollLeft + 14}px`;
      tip.style.top = `${ev.clientY - rc.top + container.scrollTop + 10}px`;
    });
    g.addEventListener('mouseleave', () => { tip.style.display = 'none'; });
    if (opts.onTube) {
      g.style.cursor = 'pointer';
      g.addEventListener('click', (ev) => opts.onTube(t, ev));
    }
    svg.append(g);
  }
  container.append(svg, tip);
}
