// "Coil" tab: geometry, circuit editor (schematic + list), .DAT.
import { state, callNow as call, on, setCoil, toast, defaultCoil } from './state.js';
import { drawCoil } from './coilsvg.js';
import { fmt, h, download, readFile } from './util.js';

const FIELDS = [
  ['d_in_mm', 'Inside diameter', 'mm'],
  ['d_out_mm', 'Outside diameter', 'mm'],
  ['pt_mm', 'Vertical pitch Pt', 'mm'],
  ['pl_mm', 'Row pitch Pl', 'mm'],
  ['length_mm', 'Tube length', 'mm'],
  ['height_mm', 'Coil height', 'mm'],
  ['fin_pitch_mm', 'Fin pitch', 'mm'],
  ['fin_thick_mm', 'Fin thickness', 'mm'],
  ['fin_k', 'Fin conductivity', 'W/m·K'],
  ['tube_k', 'Tube conductivity', 'W/m·K'],
  ['n_slabs', 'Slabs in parallel', '', 'int'],
  ['n_rows', 'Rows', '', 'int'],
  ['n_tubes_row', 'Tubes per row', '', 'int'],
  ['n_circuits', 'Number of circuits', '', 'int'],
  ['fin_type', 'Fin type', '', 'sel', [[1, '1: plain'], [2, '2: wavy'], [3, '3: lanced'], [4, '4: louvered']]],
  ['tube_type', 'Tube type', '', 'sel', [[1, '1: smooth'], [2, '2: rifled']]],
  ['airflow_m3h', 'Nominal air flow', 'm³/h'], // stored as m³/min in the .DAT
  ['fan_power_w', 'Fan power', 'W'],
];

/**
 * Fields stored in kW/(m·K) in the engine and the .DAT, displayed in W/(m·K):
 * the displayed value = engine value × SCALE.
 */
const SCALE = { fin_k: 1000, tube_k: 1000 };

let editMode = 'link';
let selected = null;

/**
 * Circuits (evaporator refrigerant flow direction, inlet first) from the
 * ".DAT" tube → next table. A tube that several tubes lead to is a split:
 * one circuit per outlet path, the upstream tubes being shared (the
 * engine's branched circuits; for the condenser, merging circuits).
 */
export function circuitsFromNext(next) {
  const n = next.length;
  const pointed = new Array(n + 1).fill(0);
  const errors = [];
  next.forEach((t, i) => {
    if (t > n) errors.push(`tube ${i + 1}: following tube ${t} is outside the coil`);
    else if (t === i + 1) errors.push(`tube ${t} linked to itself`);
    else if (t > 0) pointed[t]++;
  });
  if (errors.length) return { circuits: [], errors, split: false };
  const reached = new Array(n + 1).fill(false);
  const circuits = [];
  for (let s = 1; s <= n; s++) {
    if (pointed[s]) continue;
    const chain = [];
    const local = new Set();
    for (let t = s; t !== 0; t = next[t - 1]) {
      if (local.has(t)) { errors.push(`loop at tube ${t}`); break; }
      local.add(t);
      reached[t] = true;
      chain.push(t);
    }
    circuits.push(chain.reverse());
  }
  for (let t = 1; t <= n; t++) if (!reached[t]) { errors.push(`tube ${t}: closed loop`); break; }
  return { circuits, errors, split: pointed.some((c) => c > 1) };
}

/** ".DAT" table from circuits (inlet first); shared tubes must agree. */
function nextFromCircuits(circuits, n) {
  const next = new Array(n).fill(0);
  const set = new Array(n).fill(false);
  for (const c of circuits) {
    for (let k = 0; k < c.length; k++) {
      const up = k ? c[k - 1] : 0;
      if (set[c[k] - 1] && next[c[k] - 1] !== up) {
        throw new Error(`tube ${c[k]} has two different upstream tubes (${next[c[k] - 1] || 'inlet'} and ${up || 'inlet'})`);
      }
      next[c[k] - 1] = up;
      set[c[k] - 1] = true;
    }
  }
  return next;
}

export function initCoil() {
  const box = document.getElementById('geo-fields');
  for (const [key, label, unit, kind, opts] of FIELDS) {
    let input;
    if (kind === 'sel') {
      input = h('select', { name: key }, opts.map(([v, t]) => h('option', { value: v }, t)));
    } else {
      input = h('input', { name: key, type: 'number', step: kind === 'int' ? '1' : 'any', min: kind === 'int' ? '1' : null });
    }
    input.addEventListener('change', () => onField(key, input.value, kind));
    box.append(h('label', {}, h('span', {}, label, unit ? h('span', { class: 'u' }, ` (${unit})`) : null), input));
  }
  document.querySelector('#tab-coil .toolbar').append(h('button', {
    type: 'button', id: 'btn-mirror',
    title: 'Reverses the row order: the refrigerant inlet moves to the air side (co- ↔ counter-flow)',
    onclick: mirrorRows,
  }, 'Mirror (rows reversed)'));

  document.getElementById('dat-file').addEventListener('change', async (ev) => {
    const file = ev.target.files[0];
    ev.target.value = '';
    if (!file) return;
    try {
      const coil = JSON.parse(await call('parse_dat', await readFile(file)));
      setCoil(coil);
      toast(`${file.name} imported: ${coil.circuits.length} circuits`);
    } catch (e) { toast(`Import failed: ${e.message}`, 6000); }
  });
  document.getElementById('btn-dat-export').addEventListener('click', async () => {
    try {
      download('Coil.DAT', await call('write_dat', JSON.stringify(state.coil)));
    } catch (e) { toast(`Export failed: ${e.message}`, 6000); }
  });
  document.getElementById('btn-dat-reset').addEventListener('click', async () => {
    setCoil(defaultCoil(JSON.parse(await call('parse_dat', state.defaultDat))));
    toast('Coil1 restored');
  });
  document.querySelectorAll('[data-edit]').forEach((b) => b.addEventListener('click', () => {
    editMode = b.dataset.edit;
    selected = null;
    document.querySelectorAll('[data-edit]').forEach((x) => x.classList.toggle('active', x === b));
    document.getElementById('edit-hint').textContent = editMode === 'link'
      ? 'Click a tube then the next tube downstream of the refrigerant.'
      : 'Click a tube to cut the link to the tube that follows it.';
    render();
  }));
  document.getElementById('btn-circ-apply').addEventListener('click', applyText);
  on('coil', () => { selected = null; render(); });
}

function onField(key, raw, kind) {
  const c = structuredClone(state.coil);
  const v = Number(raw);
  if (!Number.isFinite(v)) return;
  if (key === 'airflow_m3h') {
    c.airflow_m3min = v / 60;
    commit(c);
    return;
  }
  if (key === 'n_circuits') {
    const nc = Math.round(v);
    if (nc < 1 || nc > c.n_tubes_row) {
      toast(`Number of circuits between 1 and ${c.n_tubes_row} (tubes per row)`, 5000);
      render();
      return;
    }
    c.next = regularCircuits(c.n_rows, c.n_tubes_row, nc);
    commit(c);
    return;
  }
  if (SCALE[key]) {
    c[key] = v / SCALE[key];
    commit(c);
    return;
  }
  c[key] = kind === 'int' || kind === 'sel' ? Math.round(v) : v;
  if (key === 'pt_mm' && c.n_tubes_row > 0) {
    // Height follows the vertical pitch: H = n_tubes × Pt (no margin, provisional).
    c.height_mm = c.n_tubes_row * c.pt_mm;
    toast(`Height adjusted to ${c.height_mm.toFixed(1)} mm`, 4000);
  }
  if (key === 'n_rows' || key === 'n_tubes_row') {
    // The .DAT row widths (row_tubes) take precedence over n_rows × n_tubes_row
    // on the engine side: clear them to return to uniform rows.
    c.row_tubes = [];
    if (key === 'n_tubes_row' && c.n_tubes_row > 0) {
      // Height follows the tube count: H = n_tubes × Pt (no margin, provisional).
      c.height_mm = c.n_tubes_row * c.pt_mm;
      toast(`Height adjusted to ${c.height_mm.toFixed(1)} mm`, 4000);
    }
    const n = c.n_rows * c.n_tubes_row;
    if (n !== c.next.length) {
      const nc = Math.min(Math.max(1, circuitsFromNext(c.next).circuits.length), c.n_tubes_row);
      c.next = regularCircuits(c.n_rows, c.n_tubes_row, nc);
      toast(`Geometry changed: ${nc} serpentine circuits recalculated`, 5000);
    }
  }
  commit(c);
}

/**
 * Regular circuiting with `nc` circuits: each circuit takes a group of consecutive
 * columns and snakes row by row (even rows one way, odd rows the other).
 * For Coil1 (3 × 30, 5 circuits): 1…6, 36…31, 61…66 then 7…12, etc.
 */
function regularCircuits(nr, nt, nc) {
  const circuits = [];
  for (let k = 0; k < nc; k++) {
    const c0 = Math.floor((k * nt) / nc);
    const c1 = Math.floor(((k + 1) * nt) / nc);
    const c = [];
    for (let r = 0; r < nr; r++) {
      const cols = [];
      for (let col = c0; col < c1; col++) cols.push(r * nt + col + 1);
      c.push(...(r % 2 ? cols.reverse() : cols));
    }
    circuits.push(c);
  }
  // Reversed circuit direction: same convention as circuitsFromNext (inlet first).
  return nextFromCircuits(circuits.map((c) => c.reverse()), nr * nt);
}

/**
 * Coil mirror symmetry: row r becomes row nr-1-r, circuits follow. Air still
 * enters at row 1; the refrigerant inlet moves sides, so counter-flow becomes
 * co-flow and vice versa.
 */
function mirrorRows() {
  const c = structuredClone(state.coil);
  const nr = c.n_rows;
  const nt = c.n_tubes_row;
  if (c.next.length !== nr * nt) return;
  const map = (t) => (t === 0 ? 0 : (nr - 1 - Math.floor((t - 1) / nt)) * nt + ((t - 1) % nt) + 1);
  const next = new Array(nr * nt).fill(0);
  c.next.forEach((p, i) => { next[map(i + 1) - 1] = map(p); });
  c.next = next;
  commit(c);
  toast('Coil mirrored: rows reversed', 3000);
}

function commit(c) {
  const { circuits, errors } = circuitsFromNext(c.next);
  c.circuits = errors.length ? [] : circuits;
  setCoil(c);
}

function onTube(t) {
  const c = structuredClone(state.coil);
  if (editMode === 'cut') {
    // Cuts the link starting at t (t → x): in the .DAT, next[x] = t.
    const i = c.next.indexOf(t);
    if (i < 0) { toast(`Tube ${t} is already a circuit outlet`); return; }
    c.next[i] = 0;
    commit(c);
    return;
  }
  if (selected === null) { selected = t; render(); return; }
  if (selected === t) { selected = null; render(); return; }
  const a = selected;
  const b = t;
  // Flow a → b: next[b] = a; a must no longer lead anywhere.
  c.next = c.next.map((v, i) => (v === a && i !== b - 1 ? 0 : v));
  c.next[b - 1] = a;
  const { errors } = circuitsFromNext(c.next);
  if (errors.length) { toast(`Link refused: ${errors[0]}`, 4000); selected = null; render(); return; }
  selected = b; // naturally chains to the next tube
  commit(c);
}

function applyText() {
  const n = state.coil.n_rows * state.coil.n_tubes_row;
  const lines = document.getElementById('circuit-text').value.split('\n').map((l) => l.trim()).filter(Boolean);
  const circuits = [];
  const used = new Set();
  for (const l of lines) {
    const c = l.split(/[\s,;→>-]+/).filter(Boolean).map(Number);
    const inLine = new Set();
    for (const t of c) {
      if (!Number.isInteger(t) || t < 1 || t > n) { toast(`Invalid tube: ${t}`, 5000); return; }
      if (inLine.has(t)) { toast(`Tube ${t} listed twice in one circuit`, 5000); return; }
      inLine.add(t);
      used.add(t);
    }
    circuits.push(c);
  }
  const missing = [];
  for (let t = 1; t <= n; t++) if (!used.has(t)) missing.push(t);
  const c = structuredClone(state.coil);
  // A tube may appear in several circuits (shared upstream part of a split
  // circuit) as long as it has the same upstream tube everywhere.
  try { c.next = nextFromCircuits(circuits, n); } catch (e) { toast(e.message, 6000); return; }
  commit(c);
  toast(missing.length ? `Applied. Tubes missing from the list (single-tube circuits): ${missing.slice(0, 12).join(', ')}${missing.length > 12 ? '…' : ''}` : 'Circuits applied', 5000);
}

let renderSeq = 0;

async function render() {
  const c = state.coil;
  if (!c) return;
  const seq = ++renderSeq; // an older validation must not overwrite a newer one
  const box = document.getElementById('geo-fields');
  const { circuits, errors: localErr, split } = circuitsFromNext(c.next);
  for (const [key] of FIELDS) {
    const el = box.querySelector(`[name="${key}"]`);
    if (!el || document.activeElement === el) continue;
    if (key === 'airflow_m3h') el.value = +(c.airflow_m3min * 60).toFixed(3);
    else if (key === 'n_circuits') el.value = localErr.length ? '' : circuits.length;
    else if (SCALE[key]) el.value = +(c[key] * SCALE[key]).toPrecision(10);
    else if (key === 'n_slabs') el.value = c.n_slabs ?? 1; // coils saved before this field
    else el.value = c[key];
  }
  drawCoil(document.getElementById('coil-edit-svg'), {
    nRows: c.n_rows, nTubesRow: c.n_tubes_row, circuits, selected, onTube,
  });
  if (document.activeElement?.id !== 'circuit-text') {
    document.getElementById('circuit-text').value = circuits.map((x) => x.join(' ')).join('\n');
  }

  const v = JSON.parse(await call('validate', JSON.stringify(c)));
  if (seq !== renderSeq) return;
  state.coilErrors = v.errors;
  const errBox = document.getElementById('geo-errors');
  errBox.innerHTML = '';
  for (const e of v.errors) errBox.append(h('div', { class: 'm err' }, e));
  if (v.ok) {
    const af = (c.n_slabs ?? 1) * (c.length_mm / 1000) * (c.height_mm / 1000);
    errBox.append(h('div', { class: 'm ok' }, `Valid geometry. Frontal area ${fmt(af, 4)} m².`));
  }
  const sum = document.getElementById('circ-summary');
  sum.innerHTML = '';
  if (!localErr.length) {
    const lens = circuits.map((x) => x.length);
    const singles = lens.filter((x) => x === 1).length;
    const inlets = [...new Set(circuits.map((x) => x[0]))];
    const outlets = [...new Set(circuits.map((x) => x[x.length - 1]))];
    sum.append(h('div', { class: 'm ok' },
      `${circuits.length} circuits, ${Math.min(...lens)} to ${Math.max(...lens)} tubes per circuit. Evaporator inlets: ${inlets.join(', ')}. Evaporator outlets: ${outlets.join(', ')}.`));
    if (split) {
      sum.append(h('div', { class: 'm ok' },
        `Split circuits: ${inlets.length} evaporator inlet${inlets.length > 1 ? 's' : ''} feeding ${outlets.length} outlets (shared upstream tubes). As a condenser the branches merge instead.`));
    }
    if (singles) sum.append(h('div', { class: 'm warn' }, `${singles} single-tube circuit(s): check for forgotten tubes.`));
    // Air enters at row 1 (line 0), like the engine. The first tube of each circuit is the refrigerant inlet.
    // The condenser runs the circuits the other way: its inlets are the
    // evaporator outlets.
    const rowOf = (t) => Math.floor((t - 1) / c.n_tubes_row);
    const dirOf = (tubes) => {
      const rows = [...new Set(tubes.map(rowOf))];
      if (rows.length === 1 && rows[0] === 0) return 'co-flow (refrigerant enters at row 1, the air inlet side)';
      if (rows.length === 1 && rows[0] === c.n_rows - 1) return `counter-flow (refrigerant enters at row ${c.n_rows})`;
      return null;
    };
    const ev = dirOf(inlets);
    const cd = dirOf(outlets);
    if (ev) sum.append(h('div', { class: 'm ok' }, `Evaporator: ${ev}.`));
    else sum.append(h('div', { class: 'm warn' }, `Evaporator inlets on rows ${[...new Set(inlets.map(rowOf))].map((r) => r + 1).join(', ')}: mixed direction, not supported by the engine.`));
    if (cd) sum.append(h('div', { class: 'm ok' }, `Condenser (circuits run the other way): ${cd}.`));
    else sum.append(h('div', { class: 'm warn' }, `Condenser inlets on rows ${[...new Set(outlets.map(rowOf))].map((r) => r + 1).join(', ')}: mixed direction.`));
    if (new Set(lens).size > 1) sum.append(h('div', { class: 'm warn' }, 'Circuits of unequal length: the engine splits the flow so that the circuit outlet pressures match (shorter circuits take more flow).'));
  }
}
