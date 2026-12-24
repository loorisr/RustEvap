// "Point" tab: form, calculation, result cards, SI.RES export.
import { state, callNow, emit, on, showTab, toast } from './state.js';
import { fmt, h, download, store } from './util.js';
import { modeOf, imposedFlow, fillModeSelect } from './modes.js';

const form = () => document.getElementById('point-form');

export function initPoint() {
  const f = form();
  fillModeSelect(f.elements.mode, 3);
  const saved = store.get('pointForm', null);
  if (saved) for (const [k, v] of Object.entries(saved)) {
    const el = f.elements[k];
    if (!el) continue;
    if (el instanceof RadioNodeList) { for (const r of el) r.checked = r.value === String(v); } else if (el.type === 'checkbox') el.checked = !!v; else el.value = v;
  }
  const syncMode = () => {
    // A `.mf` label is only visible when its input is a setpoint of the option.
    const m = modeOf(f.elements.mode.value);
    f.elements.mode.value = String(m.id);
    f.querySelectorAll('label.mf').forEach((e) => { e.hidden = !m.fields.includes(e.querySelector('input')?.name); });
    f.querySelectorAll('.m-solver').forEach((e) => { e.hidden = !m.solver; });
    document.getElementById('mode-hint').textContent = m.hint;
  };
  let options = null;
  const syncFluid = () => {
    state.fluid = f.elements.fluid?.value || 'R32';
    const now = JSON.stringify([state.fluid, airDpOptions()]);
    if (options !== null && now !== options) emit('point-options', 'evap');
    options = now;
  };
  f.addEventListener('change', () => { syncMode(); syncFluid(); saveForm(); });
  syncMode();
  syncFluid();
  f.addEventListener('submit', (ev) => { ev.preventDefault(); compute(); });
  document.getElementById('btn-sires').addEventListener('click', exportSiRes);
  document.getElementById('btn-json').addEventListener('click', () => {
    if (state.last) download('point_result.json', JSON.stringify(state.last, null, 2), 'application/json');
  });
  on('coil', (c) => {
    const nc = c ? countCircuits(c) : 0;
    document.getElementById('coil-hint').textContent = c
      ? `Coil: ${(c.n_slabs ?? 1) > 1 ? `${c.n_slabs} slabs of ` : ''}${c.n_rows} rows × ${c.n_tubes_row} tubes, ${nc} circuits, L = ${fmt(c.length_mm, 0)} mm, fan ${fmt(c.fan_power_w, 0)} W (Coil tab).`
      : '';
    markStale();
  });
}

/** Flags that the displayed result no longer matches the current coil. */
function markStale() {
  const out = document.getElementById('point-result');
  if (!state.last || out.querySelector('.stale-msg')) return;
  const head = out.querySelector('.result-head');
  if (head) head.after(h('div', { class: 'msgs stale-msg' }, h('div', { class: 'm warn' }, 'Coil changed since this result: rerun the calculation.')));
}

/** First visible empty number field, or null. */
function firstEmptyField() {
  return [...form().querySelectorAll('input[type="number"]')].find((el) => !el.closest('[hidden]') && el.value.trim() === '') || null;
}

function countCircuits(c) {
  return (c.circuits && c.circuits.length) || c.next.filter((n) => n === 0).length;
}

function saveForm() {
  const f = form();
  const o = {};
  for (const el of f.elements) if (el.name) o[el.name] = el.type === 'radio' ? f.elements[el.name].value : el.type === 'checkbox' ? el.checked : el.value;
  store.set('pointForm', o);
}

/** Fills the form from an object (used by the sweep). */
export function fillPoint(values) {
  const f = form();
  for (const [k, v] of Object.entries(values)) {
    const el = f.elements[k];
    if (!el) continue;
    if (el instanceof RadioNodeList) { for (const r of el) r.checked = r.value === String(v); } else if (el.type === 'checkbox') el.checked = !!v; else el.value = v;
  }
  f.dispatchEvent(new Event('change'));
}

function readRequest() {
  const f = form();
  const v = (name) => Number(f.elements[name].value);
  const mode = Number(f.elements.mode.value);
  return {
    coil: state.coil,
    mode,
    air_flow_m3h: v('air_flow_m3h'),
    air_t_c: v('air_t_c'),
    air_rh_pct: v('air_rh_pct'),
    air_p_hpa: v('air_p_hpa'),
    tsat_out_c: v('tsat_out_c'),
    sh_k: v('sh_k'),
    tsat_in_c: v('tsat_in_c'),
    p_in_kpa: v('p_in_kpa'),
    p_out_kpa: v('p_out_kpa'),
    x_out_target: v('x_out_target'),
    x_in: v('x_in'),
    mref_kgh: imposedFlow(mode) ? v('mref_kgh_6') : v('mref_kgh_3'),
    n_sections: Math.round(v('n_sections')),
    htc: Number(f.elements.htc?.value || 1),
    fluid: f.elements.fluid?.value || 'R32',
    solver: f.elements.solver.value,
    fast: f.elements.fast.checked,
    airflow_adjust: f.elements.airflow_adjust.checked,
    ...airDpOptions(),
    detail: true,
  };
}

/** Air pressure drop options of the point form (also used by the sweep). */
export function airDpOptions() {
  const f = form();
  const num = (name, d) => { const x = Number(f.elements[name]?.value); return Number.isFinite(x) && f.elements[name]?.value !== '' ? x : d; };
  return { air_f_corr: f.elements.air_f_corr?.value || 'auto', air_f_c: num('air_f_c', 1), air_f_n: num('air_f_n', 0) };
}

export async function compute() {
  if (!state.coil) { toast('Engine not ready yet'); return; }
  const empty = firstEmptyField();
  if (empty) {
    toast(`Missing value: ${empty.closest('label')?.childNodes[0]?.textContent?.trim() || empty.name}`, 4000);
    empty.focus();
    return;
  }
  const req = readRequest();
  const btn = document.getElementById('btn-calc');
  const out = document.getElementById('point-result');
  btn.disabled = true;
  btn.innerHTML = '<span class="spin"></span> Computing…';
  const t0 = performance.now();
  try {
    const res = JSON.parse(await callNow('simulate', JSON.stringify(req)));
    const ms = performance.now() - t0;
    state.last = { req, res, ms };
    renderResult(out, req, res, ms);
    document.getElementById('btn-sires').disabled = false;
    document.getElementById('btn-json').disabled = false;
    emit('result', state.last);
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
    h('h2', { style: 'margin:0' }, r.mode === 7 ? 'Result, inlet + outlet Tsat' : `Result, option ${r.mode}`),
    h('span', { class: `badge ${r.status}` }, label),
    h('span', { class: 'muted' }, `${fmt(ms, 0)} ms · ${r.n_runs} coil pass${r.n_runs > 1 ? 'es' : ''}`),
    h('button', { type: 'button', style: 'margin-left:auto', onclick: () => showTab('tubes') }, 'Tube-by-tube detail →')
  ));

  out.append(h('div', { class: 'kpis' },
    kpi('Total capacity', fmt(r.q_total_w / 1000, 3), 'kW', 'main'),
    kpi('Sensible', fmt(r.q_sens_w / 1000, 3), 'kW'),
    kpi('Latent', fmt(r.q_lat_w / 1000, 3), 'kW'),
    kpi('Sensible heat ratio', fmt(r.shr, 3), ''),
    kpi('Refrigerant flow', fmt(r.m_ref_kgh, 1), 'kg/h'),
    kpi('Refrigerant Δp (EVAP)', fmt(r.dp_report_kpa, 1), 'kPa')));

  out.append(h('div', { class: 'cards' },
    h('div', { class: 'card' }, h('h4', {}, 'Refrigerant'), kv([
      ['Inlet / outlet pressure', `${fmt(r.p_in_kpa, 1)} / ${fmt(r.p_out_kpa, 1)} kPa`],
      ['Inlet / outlet Tsat (dew)', `${fmt(r.t_sat_in_c, 2)} / ${fmt(r.t_sat_out_c, 2)} °C`],
      ['Inlet / outlet temperature', `${fmt(r.t_ref_in_c, 2)} / ${fmt(r.t_ref_out_c, 2)} °C`],
      ['Superheat', `${fmt(r.sh_k, 2)} K`],
      ['Inlet / outlet quality', `${fmt(r.x_in, 3)} / ${fmt(r.x_out, 3)}`],
      ['Inlet / outlet enthalpy', `${fmt(r.h_in_kjkg, 1)} / ${fmt(r.h_out_kjkg, 1)} kJ/kg`],
      ['Flow rate', `${fmt(r.m_ref_kgs, 5)} kg/s`],
    ])),
    h('div', { class: 'card' }, h('h4', {}, 'Pressure drops (per circuit)'), kv([
      ['Friction', `${fmt(r.dp_fric_kpa, 2)} kPa`],
      ['Acceleration', `${fmt(r.dp_acc_kpa, 2)} kPa`],
      ['Reported by EVAP (fric. + acc.)', `${fmt(r.dp_report_kpa, 2)} kPa`],
      ['Return bends', `${fmt(r.dp_bend_kpa, 2)} kPa`],
      ['Inlet − outlet (with bends)', `${fmt(r.dp_kpa, 2)} kPa`],
      ['Circuits', `${r.n_circuits}`],
    ])),
    h('div', { class: 'card' }, h('h4', {}, 'Air'), kv([
      ['Inlet', `${fmt(req.air_t_c, 1)} °C · ${fmt(req.air_rh_pct, 0)} % · ${fmt(req.air_p_hpa ?? 1013.25, 1)} hPa`],
      ['Outlet', `${fmt(r.air_t_out_c, 2)} °C · ${fmt(r.air_rh_out_pct, 1)} %`],
      ['Condensate', `${fmt(r.condensate_kgh, 2)} kg/h`],
      ['Face velocity', `${fmt(r.face_velocity_ms, 2)} m/s`],
      ['Capacity with fan', `${fmt(r.q_net_w / 1000, 3)} kW (−${fmt(r.fan_w, 0)} W)`],
    ])),
    airDpCard(r)));

  if (r.n_slabs > 1) out.append(h('p', { class: 'hint' }, `${r.n_slabs} slabs in parallel: capacity, flow rates and condensate are those of the whole coil; the tables below (rows, circuits, tubes) describe one slab.`));
  if (r.rows?.length) {
    const t = h('table', { class: 'data small-table' },
      h('thead', {}, h('tr', {}, ['Row', 'Air inlet T', 'Air outlet T', 'Inlet RH', 'Outlet RH', 'Q', 'Sensible Q', 'Latent Q', 'Surface', 'Layer', 'Re Dh', 'Air Δp*'].map((x, i) => h('th', { class: i ? '' : 'l' }, x)))),
      h('tbody', {}, [...r.rows].reverse().map((w) => h('tr', {},
        h('td', { class: 'l' }, `${w.row}${w.row === 1 ? ' (air inlet)' : w.row === r.rows.length ? ' (air outlet)' : ''}`),
        h('td', {}, `${fmt(w.t_in_c, 2)} °C`), h('td', {}, `${fmt(w.t_out_c, 2)} °C`),
        h('td', {}, `${fmt(w.rh_in_pct, 1)} %`), h('td', {}, `${fmt(w.rh_out_pct, 1)} %`),
        h('td', {}, `${fmt(w.q_w, 0)} W`), h('td', {}, `${fmt(w.qs_w, 0)} W`), h('td', {}, `${fmt(w.ql_w, 0)} W`),
        h('td', {}, w.surface ?? ''), h('td', {}, `${fmt(w.layer_mm ?? 0, 3)} mm`),
        h('td', {}, w.re_dh == null ? '–' : fmt(w.re_dh, 0)),
        h('td', {}, w.air_dp_pa == null ? '–' : `${fmt(w.air_dp_pa, 1)} Pa`)))));
    out.append(h('h3', {}, 'Air row by row'), h('div', { class: 'table-wrap' }, t));
  }
  if (r.circuit_out?.length) out.append(...circuitsTable(r));
  if (r.rows?.length && r.tubes?.length) out.append(...refRowsTable(r));
  if (r.messages?.length) {
    out.append(h('div', { class: 'msgs' }, r.messages.map((m) => h('div', { class: 'm warn' }, m))));
  }
}

const AIR_DP_NOTE = 'Not part of EVAP-COND: computed by RustEvap only, not ported from EVAP-COND.';

/** Air-side pressure drop (not computed by EVAP-COND), evaporator or condenser. */
export function airDpCard(r) {
  if (r.air_dp_pa == null) {
    return h('div', { class: 'card' }, h('h4', {}, 'Air pressure drop (not in EVAP-COND)'),
      h('p', { class: 'muted' }, `Not available: ${r.air_dp_note ?? ''}`),
      h('p', { class: 'muted' }, AIR_DP_NOTE));
  }
  const rows = [
    ['Total', `${fmt(r.air_dp_pa, 1)} Pa`],
    ['Friction / acceleration', `${fmt(r.air_dp_fric_pa, 1)} / ${fmt(r.air_dp_acc_pa, 1)} Pa`],
    ['Correlation', r.air_dp_note],
  ];
  if (r.fan_est_w != null) rows.push(['Fan power estimate (η = 50 %)', `${fmt(r.fan_est_w, 0)} W`]);
  return h('div', { class: 'card' }, h('h4', {}, 'Air pressure drop (not in EVAP-COND)'), kv(rows),
    ...(r.air_dp_warnings ?? []).map((m) => h('p', { class: 'muted' }, m)),
    h('p', { class: 'muted' }, AIR_DP_NOTE));
}

/** Flow split and outlet state per circuit (last pass of the evaluation). */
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
    h('thead', {}, h('tr', {}, ['Circuit', 'Tubes', 'Flow', 'Flow / mean', '', 'Q', 'Outlet T', 'Outlet x', 'Superheat', 'Outlet P', 'Δp']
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
      h('td', {}, c.x_out >= 0.999 ? `${fmt(c.sh_k, 2)} K` : '–'),
      h('td', {}, `${fmt(c.p_out_kpa, 1)} kPa`),
      h('td', {}, `${fmt(c.dp_kpa, 2)} kPa`)))));
  const spread = cs.length > 1 ? `Flow split from ${fmt(100 * lo, 1)} % to ${fmt(100 * hi, 1)} % of the mean flow. ` : '';
  return [
    h('h3', {}, 'Circuits'),
    h('div', { class: 'table-wrap' }, t),
    h('p', { class: 'hint' }, `${spread}The flows are those of the last pass: EVAP redistributes the refrigerant between circuits until their outlet pressures match. Superheat: against the circuit's own outlet pressure.`),
  ];
}

/**
 * Refrigerant summary per row, derived from tube detail: arithmetic
 * means over the row tubes (circuits with similar flow rates).
 */
function refRowsTable(r) {
  const nRows = r.rows.length;
  const avg = (a, k) => a.reduce((s, t) => s + t[k], 0) / a.length;
  const stats = r.rows.map((w) => {
    const ts = r.tubes.filter((t) => t.row === w.row);
    if (!ts.length) return null;
    const q = ts.reduce((s, t) => s + t.q_w, 0);
    return {
      row: w.row, n: ts.length, q,
      tIn: avg(ts, 't_in_c'), tOut: avg(ts, 't_out_c'),
      xIn: avg(ts, 'x_in'), xOut: avg(ts, 'x_out'),
      pMin: Math.min(...ts.map((t) => t.p_kpa)), pMax: Math.max(...ts.map((t) => t.p_kpa)),
      nSh: ts.filter((t) => t.x_out >= 0.999).length,
      tSurf: avg(ts, 't_surf_c'), wet: avg(ts, 'wet'),
    };
  }).filter(Boolean);
  const t = h('table', { class: 'data small-table' },
    h('thead', {}, h('tr', {}, ['Row', 'Tubes', 'Q', 'Refrig. inlet T', 'Refrig. outlet T', 'Inlet → outlet quality', 'Inlet pressure', 'Superheated tubes', 'Surface T', 'Wetted fraction']
      .map((x, i) => h('th', { class: i ? '' : 'l' }, x)))),
    h('tbody', {}, [...stats].reverse().map((x) => h('tr', {},
      h('td', { class: 'l' }, `${x.row}${x.row === 1 ? ' (air inlet)' : x.row === nRows ? ' (air outlet)' : ''}`),
      h('td', {}, `${x.n}`),
      h('td', {}, `${fmt(x.q, 0)} W`),
      h('td', {}, `${fmt(x.tIn, 2)} °C`), h('td', {}, `${fmt(x.tOut, 2)} °C`),
      h('td', {}, `${fmt(x.xIn, 3)} → ${fmt(x.xOut, 3)}`),
      h('td', {}, x.pMax - x.pMin < 0.05 ? `${fmt(x.pMin, 1)} kPa` : `${fmt(x.pMin, 1)} – ${fmt(x.pMax, 1)} kPa`),
      h('td', {}, `${x.nSh} / ${x.n}`),
      h('td', {}, `${fmt(x.tSurf, 2)} °C`),
      h('td', {}, `${fmt(x.wet, 2)}`)))));
  return [
    h('h3', {}, 'Refrigerant row by row'),
    h('div', { class: 'table-wrap' }, t),
    h('p', { class: 'hint' }, 'Temperatures, qualities, surface and wetted fraction: row tube means. Superheated tubes: outlet quality ≥ 0.999.'),
  ];
}

/** Export inspired by the EVAP-COND SI.RES summary. */
function exportSiRes() {
  if (!state.last) return;
  const { req, res: r } = state.last;
  const f = (v, w, d) => (Number.isFinite(v) ? v.toFixed(d) : '****').padStart(w);
  const outlets = (r.circuits || []).map((c, ci) => {
    const t = r.tubes.find((o) => o.tube === c[c.length - 1]);
    const co = r.circuit_out?.[ci];
    // Superheat at the circuit's own outlet pressure, as in the circuit table.
    const sh = co?.sh_k ?? (t && t.x_out >= 1 ? t.t_out_c - r.t_sat_out_c : 0);
    return t && { ...t, sh, frac: co && r.m_ref_kgh > 0 ? (co.m_kgh * (r.n_slabs ?? 1)) / r.m_ref_kgh : 1 / r.n_circuits };
  }).filter(Boolean);
  // Rows in the air direction: row 1 is the air inlet.
  const airDist = [req.air_t_c, ...r.rows.map((w) => w.t_out_c)];
  const rhDist = [req.air_rh_pct / 100, ...r.rows.map((w) => w.rh_out_pct / 100)];
  const L = [];
  L.push(' ', '  -----------------------EVAPORATOR SIMULATION SUMMARY------------------------', ' ');
  L.push('  Coil:                                                     Number of slabs: ' + (r.n_slabs ?? 1), ' ');
  L.push('  REFRIGERANT: ' + (state.last?.req?.fluid || 'R32') + '   (RustEvap, ' + (r.mode === 7 ? 'inlet + outlet Tsat, not an EVAP option' : 'option ' + r.mode) + ')');
  L.push('  REFRIGERANT SIDE');
  L.push(`  Refrigerant mass flow rate:        ${f(r.m_ref_kgh, 8, 1)}   [kg/h] `);
  L.push(`  HX sensible capacity:              ${f(r.q_sens_w / 1000, 10, 3)} [kW]`);
  L.push(`  HX latent capacity:                ${f(r.q_lat_w / 1000, 10, 3)} [kW]`);
  L.push(`  HX total capacity:                 ${f(r.q_total_w / 1000, 10, 3)} [kW]`);
  L.push(`  Fan power:                         ${f(r.fan_w / 1000, 10, 3)} [kW]`);
  L.push(`  Sensible capacity with fan heat:   ${f((r.q_sens_w - r.fan_w) / 1000, 10, 3)} [kW]`);
  L.push(`  Total capacity with fan heat:      ${f(r.q_net_w / 1000, 10, 3)} [kW]`);
  L.push(`  Outlet saturated temp. and superheat:${f(r.t_sat_out_c, 6, 1)}   ${f(r.sh_k, 6, 1)}   [C]`);
  L.push(`  Inlet and outlet temperatures:     ${f(r.t_ref_in_c ?? r.t_sat_in_c, 7, 1)}  ${f(r.t_ref_out_c, 7, 1)}   [C]`);
  L.push(`  Inlet and outlet pressures:        ${f(r.p_in_kpa, 8, 1)} ${f(r.p_out_kpa, 8, 1)}   [kPa] `);
  L.push(`  Inlet and outlet qualities:        ${f(r.x_in, 8, 3)} ${f(r.x_out, 8, 3)}`, ' ');
  L.push('  AIR SIDE');
  L.push(`  Air vol. flow rate:                ${f(req.air_flow_m3h / 60, 7, 1)}   [m^3/min] `);
  L.push(`  Air inlet pressure:                ${f((req.air_p_hpa ?? 1013.25) / 10, 8, 2)}   [kPa] `);
  L.push(`  Air temperature distribution   [C]:${airDist.map((v) => f(v, 6, 1)).join('')}`);
  L.push(`  Air rel. humidity distribution [%]:${rhDist.map((v) => f(v, 6, 3)).join('')}`);
  L.push(`  Condensate:                        ${f(r.condensate_kgh, 8, 2)}   [kg/h]`);
  L.push(r.air_dp_pa == null
    ? `  Air pressure drop (not in EVAP-COND): not available (${r.air_dp_note ?? ''})`
    : `  Air pressure drop (not in EVAP-COND): ${f(r.air_dp_pa, 8, 1)} [Pa]  (${r.air_dp_note})`, ' ');
  L.push('  CONDITION OF REFRIGERANT LEAVING OUTLET TUBES');
  L.push('  Tube     Quality    Temperature    Superheat   Ref. M. Fract.');
  L.push('    #        (-)          (C)           (C)          (-)', '');
  for (const t of outlets) {
    L.push(`  ${String(t.tube).padStart(3)}     ${f(t.x_out, 7, 3)}      ${f(t.t_out_c, 7, 1)}       ${f(t.sh, 7, 1)}        ${f(t.frac, 7, 3)}`);
  }
  L.push(' ', '  ---------------------------------------------------------------------------');
  download('SI.RES', L.join('\r\n') + '\r\n');
}
