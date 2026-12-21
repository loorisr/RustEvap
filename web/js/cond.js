// Condenser side of the "Point" tab (Evaporator / Condenser switch):
// operating point, result and JSON export. The tube-by-tube detail is in
// the Tubes tab, which follows the switch.
//
// The coil is the one of the Coil tab. As in EVAP-COND, the condenser reads
// the "next tube" table in the other direction: the refrigerant enters at
// the tubes the Coil tab shows as circuit outlets.
import { state, callNow, emit, on, showTab, toast } from './state.js';
import { fmt, h, download, store } from './util.js';
import { airDpCard } from './point.js';

const form = () => document.getElementById('cond-form');

const HINTS = {
  12: 'Inlet saturation (dew) temperature and superheat imposed (EVAP-COND option 12).',
  11: 'Inlet pressure and temperature imposed (EVAP-COND option 11).',
  13: 'Interface option, no EVAP-COND equivalent: inlet as option 12, the refrigerant flow is searched until the heat rejected matches. The outlet state (subcooling) is a result.',
  14: 'Interface option, no EVAP-COND equivalent: inlet as option 12, the refrigerant flow is searched until the outlet saturation temperature (hence the pressure drop) matches. The outlet state is a result.',
};
/** Options where the subcooling iteration applies (EVAP-COND options). */
const SC_MODES = ['11', '12'];
const CORR = { 1: 'Traviss', 2: 'Shah', 3: 'Thome - El Hajal - Cavallini' };

/** Shows the evaporator or the condenser in the Point tab. */
export function setKind(kind) {
  document.querySelectorAll('[data-kind]').forEach((b) => {
    const on = b.dataset.kind === kind;
    b.classList.toggle('active', on);
    b.setAttribute('aria-pressed', String(on));
  });
  document.getElementById('point-evap').hidden = kind !== 'evap';
  document.getElementById('point-cond').hidden = kind !== 'cond';
  state.kind = kind;
  store.set('pointKind', kind);
  emit('kind', kind);
}

export function initCond() {
  document.querySelectorAll('[data-kind]').forEach((b) => b.addEventListener('click', () => setKind(b.dataset.kind)));
  setKind(store.get('pointKind', 'evap') === 'cond' ? 'cond' : 'evap');
  const f = form();
  const saved = store.get('condForm', null);
  if (saved) for (const [k, v] of Object.entries(saved)) {
    const el = f.elements[k];
    if (!el) continue;
    if (el.type === 'checkbox') el.checked = !!v; else el.value = v;
  }
  const sync = () => {
    const m = f.elements.mode.value;
    f.querySelectorAll('label.cm').forEach((e) => { e.hidden = !e.dataset.modes.split(',').includes(m); });
    const sc = SC_MODES.includes(m) && f.elements.iterate_subcooling.checked;
    f.querySelectorAll('label.sc').forEach((e) => { e.hidden = !sc; });
    document.getElementById('cond-mode-hint').textContent = HINTS[m] || '';
  };
  const syncFluid = () => {
    const before = state.condFluid;
    state.condFluid = f.elements.fluid.value || 'R32';
    if (before && before !== state.condFluid) emit('point-options', 'cond');
  };
  f.addEventListener('change', () => { sync(); syncFluid(); saveForm(); });
  sync();
  syncFluid();
  document.getElementById('btn-cond-sires').addEventListener('click', exportSiRes);
  f.addEventListener('submit', (ev) => { ev.preventDefault(); compute(); });
  document.getElementById('btn-cond-json').addEventListener('click', () => {
    if (state.lastCond) download('condenser_result.json', JSON.stringify(state.lastCond, null, 2), 'application/json');
  });
  on('coil', (c) => {
    document.getElementById('cond-coil-hint').textContent = c
      ? `Coil: ${c.n_rows} rows × ${c.n_tubes_row} tubes, L = ${fmt(c.length_mm, 0)} mm, fan ${fmt(c.fan_power_w, 0)} W (Coil tab). As in EVAP-COND, the condenser runs each circuit in the reverse direction: the refrigerant enters at the tubes shown as outlets in the Coil tab.`
      : '';
    markStale();
  });
}

/** Fills the condenser form from an object (used by the sweep). */
export function fillCond(values) {
  const f = form();
  for (const [k, v] of Object.entries(values)) {
    const el = f.elements[k];
    if (!el) continue;
    if (el.type === 'checkbox') el.checked = !!v; else el.value = v;
  }
  f.dispatchEvent(new Event('change'));
}

export function computeCond() {
  return compute();
}

function saveForm() {
  const o = {};
  for (const el of form().elements) if (el.name) o[el.name] = el.type === 'checkbox' ? el.checked : el.value;
  store.set('condForm', o);
}

function markStale() {
  const out = document.getElementById('cond-result');
  if (!state.lastCond || out.querySelector('.stale-msg')) return;
  const head = out.querySelector('.result-head');
  if (head) head.after(h('div', { class: 'msgs stale-msg' }, h('div', { class: 'm warn' }, 'Coil changed since this result: rerun the calculation.')));
}

function readRequest() {
  const f = form();
  const v = (name) => Number(f.elements[name].value);
  return {
    coil: state.coil,
    mode: Number(f.elements.mode.value),
    air_flow_m3h: v('air_flow_m3h'),
    air_t_c: v('air_t_c'),
    air_rh_pct: v('air_rh_pct'),
    air_p_hpa: v('air_p_hpa'),
    fluid: f.elements.fluid.value || 'R32',
    tsat_in_c: v('tsat_in_c'),
    sh_k: v('sh_k'),
    p_in_kpa: v('p_in_kpa'),
    t_in_c: v('t_in_c'),
    mref_kgh: v('mref_kgh'),
    q_target_kw: v('q_target_kw'),
    tsat_out_c: v('tsat_out_c'),
    iterate_subcooling: SC_MODES.includes(f.elements.mode.value) && f.elements.iterate_subcooling.checked,
    subcooling_k: v('subcooling_k'),
    corr: Number(f.elements.corr.value),
    airflow_adjust: f.elements.airflow_adjust.checked,
    exact_subcooling: SC_MODES.includes(f.elements.mode.value) && f.elements.iterate_subcooling.checked && f.elements.exact_subcooling.checked,
    n_sections: Math.round(v('n_sections')),
    detail: true,
  };
}

async function compute() {
  if (!state.coil) { toast('Engine not ready yet'); return; }
  const empty = [...form().querySelectorAll('input[type="number"]')].find((el) => !el.closest('[hidden]') && el.value.trim() === '');
  if (empty) {
    toast(`Missing value: ${empty.closest('label')?.childNodes[0]?.textContent?.trim() || empty.name}`, 4000);
    empty.focus();
    return;
  }
  const req = readRequest();
  const btn = document.getElementById('btn-cond-calc');
  const out = document.getElementById('cond-result');
  btn.disabled = true;
  btn.innerHTML = '<span class="spin"></span> Computing…';
  const t0 = performance.now();
  try {
    const res = JSON.parse(await callNow('simulate_cond', JSON.stringify(req)));
    state.lastCond = { req, res, ms: performance.now() - t0 };
    renderResult(out, req, res, state.lastCond.ms);
    document.getElementById('btn-cond-json').disabled = false;
    document.getElementById('btn-cond-sires').disabled = false;
    emit('result-cond', state.lastCond);
  } catch (e) {
    out.innerHTML = '';
    out.append(h('div', { class: 'result-head' }, h('span', { class: 'badge error' }, 'Error')),
      h('div', { class: 'msgs' }, h('div', { class: 'm err' }, e.message)));
  } finally {
    btn.disabled = false;
    btn.textContent = 'Compute';
  }
}

const kpi = (k, v, unit, cls = '') => h('div', { class: `kpi ${cls}` }, h('div', { class: 'k' }, k), h('div', { class: 'v' }, v, unit ? h('small', {}, unit) : null));
const kv = (rows) => h('dl', { class: 'kv' }, rows.flatMap(([k, v]) => [h('dt', {}, k), h('dd', {}, v)]));

function renderResult(out, req, r, ms) {
  out.innerHTML = '';
  const label = { ok: 'Converged', warning: 'Warning', error: 'Error' }[r.status] || r.status;
  out.append(h('div', { class: 'result-head' },
    h('h2', { style: 'margin:0' }, `Condenser, option ${r.mode}`),
    h('span', { class: `badge ${r.status}` }, label),
    h('span', { class: 'muted' }, `${fmt(ms, 0)} ms · ${r.passes} coil pass${r.passes > 1 ? 'es' : ''} · ${CORR[req.corr]}${req.exact_subcooling ? ' · exact subcooling' : ''}${r.mode >= 13 ? ' · interface option' : ''}`),
    h('button', { type: 'button', style: 'margin-left:auto', onclick: () => showTab('tubes') }, 'Tube-by-tube detail →')));

  out.append(h('div', { class: 'kpis' },
    kpi('Heat rejected', fmt(r.q_w / 1000, 3), 'kW', 'main'),
    kpi('Refrigerant flow', fmt(r.m_ref_kgh, 1), 'kg/h'),
    r.outlet_state === 'superheated' ? kpi('Outlet superheat', fmt(r.sh_out_k, 2), 'K', 'bad')
      : r.outlet_state === 'two-phase' ? kpi('Outlet quality', fmt(r.x_out, 3), '', 'bad')
        : kpi('Outlet subcooling', fmt(r.subcooling_k, 2), 'K'),
    kpi('Inlet superheat', fmt(r.sh_in_k, 2), 'K'),
    kpi('Refrigerant Δp', fmt(r.dp_kpa, 1), 'kPa'),
    kpi('Air outlet T', fmt(r.air_t_out_c, 2), '°C')));

  out.append(h('div', { class: 'cards' },
    h('div', { class: 'card' }, h('h4', {}, 'Refrigerant'), kv([
      ['Inlet / outlet pressure', `${fmt(r.p_in_kpa, 1)} / ${fmt(r.p_out_kpa, 1)} kPa`],
      ['Inlet dew T / outlet bubble T', `${fmt(r.t_sat_in_c, 2)} / ${fmt(r.t_sat_out_c, 2)} °C`],
      ['Inlet / outlet temperature', `${fmt(r.t_in_c, 2)} / ${fmt(r.t_out_c, 2)} °C`],
      ['Inlet superheat', `${fmt(r.sh_in_k, 2)} K`],
      ['Outlet state', { subcooled: 'subcooled liquid', 'two-phase': 'two-phase', superheated: 'superheated vapor' }[r.outlet_state] || r.outlet_state],
      ['Outlet subcooling / superheat', `${fmt(r.subcooling_k, 2)} / ${fmt(r.sh_out_k, 2)} K`],
      ['Outlet quality', fmt(r.x_out, 3)],
      ['Inlet / outlet enthalpy', `${fmt(r.h_in_kjkg, 1)} / ${fmt(r.h_out_kjkg, 1)} kJ/kg`],
      ['Flow rate', `${fmt(r.m_ref_kgh / 3600, 5)} kg/s`],
    ])),
    h('div', { class: 'card' }, h('h4', {}, 'Pressure drop'), kv([
      ['Inlet − outlet (with bends)', `${fmt(r.dp_kpa, 2)} kPa`],
      ['Circuits (inlets)', `${r.n_circuits}`],
      ['Sections / tube', `${req.n_sections}`],
    ])),
    h('div', { class: 'card' }, h('h4', {}, 'Air'), kv([
      ['Inlet', `${fmt(req.air_t_c, 1)} °C · ${fmt(req.air_rh_pct, 0)} % · ${fmt(req.air_p_hpa, 1)} hPa`],
      ['Outlet', `${fmt(r.air_t_out_c, 2)} °C`],
      ['Face velocity', `${fmt(r.face_velocity_ms, 2)} m/s`],
      ['Heat rejected with fan', `${fmt((r.q_w + r.fan_w) / 1000, 3)} kW (+${fmt(r.fan_w, 0)} W)`],
    ])),
    airDpCard(r)));

  if (r.n_slabs > 1) out.append(h('p', { class: 'hint' }, `${r.n_slabs} slabs in parallel: heat and flow rates are those of the whole coil; the tables below (rows, circuits, tubes) describe one slab.`));
  if (r.rows?.length) {
    const t = h('table', { class: 'data small-table' },
      h('thead', {}, h('tr', {}, ['Row', 'Air inlet T', 'Air outlet T', 'Q', 'Air Δp*'].map((x, i) => h('th', { class: i ? '' : 'l' }, x)))),
      h('tbody', {}, [...r.rows].reverse().map((w) => h('tr', {},
        h('td', { class: 'l' }, `${w.row}${w.row === 1 ? ' (air inlet)' : w.row === r.rows.length ? ' (air outlet)' : ''}`),
        h('td', {}, `${fmt(w.t_in_c, 2)} °C`), h('td', {}, `${fmt(w.t_out_c, 2)} °C`), h('td', {}, `${fmt(w.q_w, 0)} W`),
        h('td', {}, w.air_dp_pa == null ? '–' : `${fmt(w.air_dp_pa, 1)} Pa`)))));
    out.append(h('h3', {}, 'Air row by row'), h('div', { class: 'table-wrap' }, t));
  }
  if (r.circuit_out?.length) out.append(...circuitsTable(r));
  if (r.rows?.length && r.tubes?.length) out.append(...refRowsTable(r));
  if (r.messages?.length) out.append(h('div', { class: 'msgs' }, r.messages.map((m) => h('div', { class: 'm warn' }, m))));
}

/** Flow split per inlet circuit and state at the coil outlet it reaches. */
function circuitsTable(r) {
  const cs = r.circuit_out;
  const ratios = cs.map((c) => c.flow_ratio);
  const lo = Math.min(...ratios);
  const hi = Math.max(...ratios);
  const scale = Math.max(hi, 1) * 1.05;
  const bar = (c) => h('span', { class: 'flow-bar', title: `${fmt(100 * c.flow_ratio, 1)} % of the mean flow` },
    h('span', { class: 'fill', style: `width:${(100 * c.flow_ratio) / scale}%` }),
    h('span', { class: 'mean', style: `left:${100 / scale}%` }));
  const t = h('table', { class: 'data small-table' },
    h('thead', {}, h('tr', {}, ['Circuit', 'Tubes', 'Flow', 'Flow / mean', '', 'Q', 'Outlet T', 'Outlet x', 'Outlet P', 'Δp']
      .map((x, i) => h('th', { class: i ? '' : 'l' }, x)))),
    h('tbody', {}, cs.map((c) => h('tr', { class: c.flow_ratio === lo && hi - lo > 1e-4 ? 'low' : '' },
      h('td', { class: 'l' }, String(c.circuit)),
      h('td', {}, `${c.n_tubes} (${c.inlet_tube} → ${c.outlet_tube})`),
      h('td', {}, `${fmt(c.m_kgh, 2)} kg/h`),
      h('td', {}, fmt(c.flow_ratio, 3)),
      h('td', { class: 'bar-cell' }, bar(c)),
      h('td', {}, `${fmt(c.q_w, 0)} W`),
      h('td', {}, `${fmt(c.t_out_c, 2)} °C`),
      h('td', {}, fmt(c.x_out, 3)),
      h('td', {}, `${fmt(c.p_out_kpa, 1)} kPa`),
      h('td', {}, `${fmt(r.p_in_kpa - c.p_out_kpa, 2)} kPa`)))));
  const spread = cs.length > 1 ? `Flow split from ${fmt(100 * lo, 1)} % to ${fmt(100 * hi, 1)} % of the mean flow. ` : '';
  return [
    h('h3', {}, 'Circuits'),
    h('div', { class: 'table-wrap' }, t),
    h('p', { class: 'hint' }, `${spread}The inlet flows are split so that merging branches reach the merge at the same pressure. When circuits merge, the tubes after the merge are counted in the first circuit that reaches them; the outlet state is the one of the coil outlet reached.`),
  ];
}

/** Refrigerant summary per row, derived from tube detail (row tube means). */
function refRowsTable(r) {
  const nRows = r.rows.length;
  const avg = (a, k) => a.reduce((s, t) => s + t[k], 0) / a.length;
  const stats = r.rows.map((w) => {
    const ts = r.tubes.filter((t) => t.row === w.row);
    if (!ts.length) return null;
    return {
      row: w.row, n: ts.length, q: ts.reduce((s, t) => s + t.q_w, 0),
      tIn: avg(ts, 't_in_c'), tOut: avg(ts, 't_out_c'),
      xIn: avg(ts, 'x_in'), xOut: avg(ts, 'x_out'),
      pMin: Math.min(...ts.map((t) => t.p_in_kpa)), pMax: Math.max(...ts.map((t) => t.p_in_kpa)),
      nSh: ts.filter((t) => t.x_in >= 0.999).length,
      nSc: ts.filter((t) => t.x_out <= 0).length,
    };
  }).filter(Boolean);
  const t = h('table', { class: 'data small-table' },
    h('thead', {}, h('tr', {}, ['Row', 'Tubes', 'Q', 'Refrig. inlet T', 'Refrig. outlet T', 'Inlet → outlet quality', 'Inlet pressure', 'Superheated inlets', 'Subcooled outlets']
      .map((x, i) => h('th', { class: i ? '' : 'l' }, x)))),
    h('tbody', {}, [...stats].reverse().map((x) => h('tr', {},
      h('td', { class: 'l' }, `${x.row}${x.row === 1 ? ' (air inlet)' : x.row === nRows ? ' (air outlet)' : ''}`),
      h('td', {}, `${x.n}`),
      h('td', {}, `${fmt(x.q, 0)} W`),
      h('td', {}, `${fmt(x.tIn, 2)} °C`), h('td', {}, `${fmt(x.tOut, 2)} °C`),
      h('td', {}, `${fmt(x.xIn, 3)} → ${fmt(x.xOut, 3)}`),
      h('td', {}, x.pMax - x.pMin < 0.05 ? `${fmt(x.pMin, 1)} kPa` : `${fmt(x.pMin, 1)} – ${fmt(x.pMax, 1)} kPa`),
      h('td', {}, `${x.nSh} / ${x.n}`),
      h('td', {}, `${x.nSc} / ${x.n}`)))));
  return [
    h('h3', {}, 'Refrigerant row by row'),
    h('div', { class: 'table-wrap' }, t),
    h('p', { class: 'hint' }, 'Temperatures and qualities: row tube means. Superheated inlets: inlet quality ≥ 0.999; subcooled outlets: liquid at the tube outlet.'),
  ];
}

/** Export inspired by the EVAP-COND condenser SI.RES summary. */
function exportSiRes() {
  if (!state.lastCond) return;
  const { req, res: r } = state.lastCond;
  const f = (v, w, d) => (Number.isFinite(v) ? v.toFixed(d) : '****').padStart(w);
  const tAir = req.air_t_c + 273.15;
  // Temperature/pressure air flow correction of EVAP-COND (1 when off).
  const corr = req.airflow_adjust ? Math.abs((req.air_p_hpa / 10 / 101.325) * (299.82 / tAir)) ** 0.64 : 1;
  const mAir = (1.1997820138931274 * req.air_flow_m3h) / 3600 * corr;
  const tFan = r.air_t_out_c + (mAir > 0 ? r.fan_w / 1000 / (mAir * 1.006) : 0);
  const airDist = [req.air_t_c, ...r.rows.map((w) => w.t_out_c)];
  const byTube = new Map(r.tubes.map((t) => [t.tube, t]));
  const outlets = [...new Set(r.circuit_out.map((c) => c.outlet_tube))];
  const L = [];
  L.push('  -----------------------CONDENSER SIMULATION SUMMARY------------------------', ' ');
  L.push('  Coil:                                                     Number of slabs: ' + (r.n_slabs ?? 1), ' ');
  L.push(`  REFRIGERANT: ${req.fluid || 'R32'}   (RustEvap, option ${r.mode})`, ' ');
  L.push('  REFRIGERANT SIDE');
  L.push(`  Refrigerant mass flow rate:        ${f(r.m_ref_kgh, 8, 1)}           [kg/h]`);
  L.push(`  HX heating capacity:               ${f(r.q_w / 1000, 10, 3)}           [kW]`);
  L.push(`  Fan power:                         ${f(r.fan_w / 1000, 10, 3)} [kW]`);
  L.push(`  Heating capacity with fan heat:    ${f((r.q_w + r.fan_w) / 1000, 10, 3)} [kW]`);
  L.push(`  Inlet and outlet temperatures:     ${f(r.t_in_c, 8, 1)} ${f(r.t_out_c, 8, 1)}     [C]`);
  L.push(`  Saturated inlet temp. and superheat:${f(r.t_sat_in_c, 7, 1)} ${f(r.sh_in_k, 8, 1)}     [C]`);
  L.push(`  Sat. outlet temp. and subcooling:  ${f(r.t_sat_out_c, 8, 1)} ${f(r.subcooling_k, 8, 1)}     [C]`);
  L.push(`  Inlet and outlet pressures:        ${f(r.p_in_kpa, 8, 1)} ${f(r.p_out_kpa, 8, 1)}   [kPa]`);
  L.push(`  Inlet and outlet qualities:        ${f(1, 8, 3)} ${f(r.x_out, 8, 3)}`, ' ');
  L.push('  AIR SIDE');
  L.push(`  Air vol. flow rate (std. air):     ${f(req.air_flow_m3h / 60, 8, 1)}        [m^3/min]`);
  L.push(`  Air temperature distribution [C]:${airDist.map((v) => f(v, 6, 1)).join('')}`);
  L.push(`  Air temperature downstream the fan:${f(tFan, 6, 1)}   [C]`);
  L.push(`  Flow rate correction multiplier (temp. & pressure):${f(corr, 7, 3)}`);
  L.push(r.air_dp_pa == null
    ? `  Air pressure drop (not in EVAP-COND): not available (${r.air_dp_note ?? ''})`
    : `  Air pressure drop (not in EVAP-COND): ${f(r.air_dp_pa, 8, 1)} [Pa]  (${r.air_dp_note})`, ' ');
  L.push('  CONDITION OF REFRIGERANT LEAVING OUTLET TUBES');
  L.push('  Tube     Quality    Temperature    Subcooling   Ref. M. Fract.');
  L.push('    #        (-)          (C)           (C)          (-)', '');
  for (const t of outlets) {
    const o = byTube.get(t);
    if (!o) continue;
    const sc = o.x_out <= 0 ? r.t_sat_out_c - o.t_out_c : 0;
    L.push(`  ${String(t).padStart(3)}     ${f(o.x_out, 7, 3)}      ${f(o.t_out_c, 7, 1)}       ${f(sc, 7, 1)}        ${f((o.m_kgh * (r.n_slabs ?? 1)) / r.m_ref_kgh, 7, 3)}`);
  }
  L.push(' ');
  L.push(`  Multiplier for refrig. heat transfer coeff: ${f(req.coil.h_ref_mult ?? 1, 4, 2)}`);
  L.push(`  Multiplier for refrigerant pressure drop..: ${f(req.coil.dp_ref_mult ?? 1, 4, 2)}`);
  L.push(`  Multiplier for air-side heat trans. coeff.: ${f(req.coil.h_air_mult ?? 1, 4, 2)}`);
  L.push(' ', '  ---------------------------------------------------------------------------');
  download('SI.RES', L.join('\r\n') + '\r\n');
}
