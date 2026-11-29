// "Tubes" tab: coil heat map, per-circuit profiles, table.
import { state, on } from './state.js';
import { drawCoil } from './coilsvg.js';
import { xyChart } from './charts.js';
import { fmt, h, ramp, download, csvNum, CAT } from './util.js';

const LABELS = {
  t_out_c: ['Refrig. outlet T', '°C', 2], x_out: ['Outlet quality', '', 3], q_w: ['Capacity', 'W', 0],
  p_kpa: ['Inlet pressure', 'kPa', 1], t_air_in_c: ['Air inlet T', '°C', 2], rh_air_in_pct: ['Air inlet RH', '%', 1],
  t_surf_c: ['Surface T', '°C', 2], wet: ['Wetted fraction', '', 2],
  flow_ratio: ['Circuit flow / mean flow', '', 3],
};
const TCOLS = [
  ['tube', 'Tube', 0], ['circuit', 'Circuit', 0], ['pos', 'Position', 0], ['row', 'Row', 0],
  ['t_in_c', 'Inlet T °C', 2], ['t_out_c', 'Outlet T °C', 2], ['x_in', 'Inlet x', 4], ['x_out', 'Outlet x', 4],
  ['p_kpa', 'Inlet P kPa', 2], ['q_w', 'Q W', 1], ['t_air_in_c', 'Air inlet T °C', 2], ['t_air_out_c', 'Air outlet T °C', 2],
  ['rh_air_in_pct', 'Air inlet RH %', 1], ['t_surf_c', 'Surface T °C', 2], ['wet', 'Wetted', 2],
];
let sort = { key: 'tube', desc: false };

export function initTubes() {
  on('result', render);
  on('tab', (t) => { if (t === 'tubes') render(); });
  document.getElementById('heat-var').addEventListener('change', drawHeat);
  document.getElementById('prof-var').addEventListener('change', drawProfile);
  document.getElementById('btn-tubes-csv').addEventListener('click', exportCsv);
  let rt;
  window.addEventListener('resize', () => { clearTimeout(rt); rt = setTimeout(render, 200); });
}

function render() {
  const has = !!state.last?.res?.tubes?.length;
  document.getElementById('tubes-empty').hidden = has;
  document.getElementById('tubes-content').hidden = !has;
  if (!has || !document.getElementById('tab-tubes').classList.contains('active')) return;
  drawHeat();
  drawProfile();
  drawRows();
  drawTable();
}

function drawHeat() {
  const { req, res } = state.last;
  const key = document.getElementById('heat-var').value;
  const [label, unit, d] = LABELS[key];
  // Circuit quantities are spread over the circuit's tubes.
  const val = key === 'flow_ratio' ? (o) => res.circuit_out?.[o.circuit - 1]?.flow_ratio : (o) => o[key];
  const byTube = new Map(res.tubes.map((t) => [t.tube, t]));
  const vals = res.tubes.map(val).filter(Number.isFinite);
  const lo = Math.min(...vals);
  const hi = Math.max(...vals);
  const norm = (v) => (hi > lo ? (v - lo) / (hi - lo) : 0.5);
  const lg = document.getElementById('heat-legend');
  const grad = Array.from({ length: 11 }, (_, i) => ramp(i / 10)).join(',');
  lg.innerHTML = '';
  lg.append(h('span', {}, `${fmt(lo, d)} ${unit}`), h('span', { class: 'ramp', style: `background:linear-gradient(90deg,${grad})` }), h('span', {}, `${fmt(hi, d)} ${unit}`), h('span', {}, `· ${label}`));
  drawCoil(document.getElementById('heat-svg'), {
    nRows: req.coil.n_rows, nTubesRow: req.coil.n_tubes_row, circuits: res.circuits, compact: true,
    fill: (t) => (byTube.has(t) && Number.isFinite(val(byTube.get(t))) ? ramp(norm(val(byTube.get(t)))) : 'var(--surface)'),
    label: (t) => {
      const o = byTube.get(t);
      if (!o) return '';
      const co = res.circuit_out?.[o.circuit - 1];
      const circ = co ? `Circuit ${o.circuit} · flow ${fmt(co.m_kgh, 2)} kg/h (${fmt(co.flow_ratio, 3)} × mean)<br>` : '';
      return `${circ}Refrig. T ${fmt(o.t_in_c, 2)} → ${fmt(o.t_out_c, 2)} °C<br>x ${fmt(o.x_in, 3)} → ${fmt(o.x_out, 3)} · P ${fmt(o.p_kpa, 1)} kPa<br>Q ${fmt(o.q_w, 1)} W · air ${fmt(o.t_air_in_c, 2)} → ${fmt(o.t_air_out_c, 2)} °C<br>Surface T ${fmt(o.t_surf_c, 2)} °C · wetted ${fmt(o.wet, 2)}`;
    },
  });
}

function drawProfile() {
  const { res } = state.last;
  const key = document.getElementById('prof-var').value;
  const [label, unit, d] = LABELS[key];
  const byTube = new Map(res.tubes.map((t) => [t.tube, t]));
  const series = res.circuits.map((c, ci) => ({
    name: `Circuit ${ci + 1}`, color: CAT[ci % CAT.length], line: true, r: 2.5,
    points: c.map((t, k) => {
      const o = byTube.get(t);
      return { x: k + 1, y: o[key], label: `<b>Circuit ${ci + 1}</b>, tube ${t} (no. ${k + 1})<br>${label} ${fmt(o[key], d)} ${unit}` };
    }),
  }));
  xyChart(document.getElementById('chart-profile'), {
    series, xLabel: 'Position in circuit (1 = inlet)', yLabel: `${label}${unit ? ` (${unit})` : ''}`, height: 300,
  });
}

function drawRows() {
  const { res } = state.last;
  const box = document.getElementById('rows-table');
  box.innerHTML = '';
  const t = h('table', { class: 'data small-table' },
    h('thead', {}, h('tr', {}, ['Row', 'Air inlet T', 'Air outlet T', 'Q', 'Latent Q'].map((x, i) => h('th', { class: i ? '' : 'l' }, x)))),
    h('tbody', {}, [...res.rows].reverse().map((w) => h('tr', {}, h('td', { class: 'l' }, String(w.row)),
      h('td', {}, `${fmt(w.t_in_c, 2)} °C`), h('td', {}, `${fmt(w.t_out_c, 2)} °C`), h('td', {}, `${fmt(w.q_w, 0)} W`), h('td', {}, `${fmt(w.ql_w, 0)} W`)))));
  box.append(h('h3', {}, 'Air by row (air pass order)'), t);
}

function drawTable() {
  const { res } = state.last;
  const rows = [...res.tubes];
  const dir = sort.desc ? -1 : 1;
  rows.sort((a, b) => dir * (a[sort.key] - b[sort.key]) || a.tube - b.tube);
  const t = document.getElementById('tubes-table');
  t.innerHTML = '';
  t.append(h('thead', {}, h('tr', {}, TCOLS.map(([k, l]) => h('th', {
    class: `${sort.key === k ? 'sorted' : ''} ${sort.key === k && sort.desc ? 'desc' : ''}`,
    onclick: () => { sort = { key: k, desc: sort.key === k ? !sort.desc : false }; drawTable(); },
  }, l)))));
  t.append(h('tbody', {}, rows.map((o) => h('tr', {}, TCOLS.map(([k, , d]) => h('td', {}, k === 'pos' ? fmt(o[k] + 1, 0) : fmt(o[k], d)))))));
}

function exportCsv() {
  const { res } = state.last;
  const lines = [TCOLS.map((c) => c[0]).join(';')];
  for (const o of [...res.tubes].sort((a, b) => a.tube - b.tube)) {
    lines.push(TCOLS.map(([k, , d]) => csvNum(k === 'pos' ? o[k] + 1 : o[k], Math.max(d, k === 'q_w' ? 2 : d))).join(';'));
  }
  download('tubes.csv', lines.join('\r\n') + '\r\n', 'text/csv');
}
