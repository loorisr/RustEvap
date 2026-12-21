// "Sweep" tab: vary one input (others fixed), parallel computation,
// plot the checked output quantities. Evaporator options (1 to 8) and
// condenser options (11, 12). No EVAP-COND reference.
import { state, callGroup, cancelGroup, on, showTab, toast } from './state.js';
import { fillPoint, compute, airDpOptions } from './point.js';
import { fillCond, computeCond, setKind } from './cond.js';
import { xyChart } from './charts.js';
import { fmt, h, download, store, csvNum, CAT } from './util.js';
import { MODES, modeOf, imposedFlow, fillModeSelect } from './modes.js';

const $ = (id) => document.getElementById(id);
/** Number of a field; null when empty (`Number('')` would be 0). */
const fieldNum = (el) => (!el || el.value.trim() === '' ? null : Number(el.value));
const MAX_PTS = 400;

// Engine inputs. `modes`: options in which the input is a setpoint.
// `from/to/step`: suggested range; absent = not sweepable.
// `field`: matching Point form field, whose presence in the option's
// setpoints (modes.js) decides `modes`; inputs without a field are common.
const ALL = MODES.map((m) => m.id);
// Condenser options; `fields` are Sweep input keys.
const CMODES = [
  { id: 12, label: 'Condenser 12: inlet Tsat + superheat', fields: ['cTsatIn', 'cSh'], hint: 'Condenser, inlet saturation (dew) temperature and superheat imposed (EVAP-COND option 12).' },
  { id: 11, label: 'Condenser 11: inlet pressure + temperature', fields: ['cPin', 'cTin'], hint: 'Condenser, inlet pressure and temperature imposed (EVAP-COND option 11).' },
  { id: 13, label: 'Condenser 13: heat rejected imposed (interface)', fields: ['cTsatIn', 'cSh', 'cQ'], hint: 'Condenser, interface option: inlet as option 12, the flow is searched to reach the heat rejected.' },
  { id: 14, label: 'Condenser 14: outlet Tsat imposed (interface)', fields: ['cTsatIn', 'cSh', 'cTsatOut'], hint: 'Condenser, interface option: inlet as option 12, the flow is searched to reach the outlet saturation temperature (pressure drop).' },
];
/** Condenser options with the subcooling iteration. */
const SC_MODES = [11, 12];
const CALL = CMODES.map((m) => m.id);
const isCond = (mode) => CALL.includes(Number(mode));
const cmodeOf = (id) => CMODES.find((m) => m.id === Number(id)) || CMODES[0];
const hintOf = (mode) => (isCond(mode) ? cmodeOf(mode).hint : modeOf(mode).hint);
const INPUTS = {
  flow: { label: 'Air flow', unit: 'm³/h', d: 0, field: 'air_flow_m3h', def: 3000, from: 1000, to: 5000, step: 250 },
  tair: { label: 'Air temperature', unit: '°C', d: 1, field: 'air_t_c', def: 5, from: 0, to: 20, step: 2 },
  rh: { label: 'Air relative humidity', unit: '%', d: 0, field: 'air_rh_pct', def: 90, from: 50, to: 100, step: 5 },
  pAir: { label: 'Atmospheric pressure', unit: 'hPa', d: 0, field: 'air_p_hpa', def: 1013.25, from: 900, to: 1050, step: 25 },
  tsatOut: { label: 'Outlet Tsat', unit: '°C', d: 1, field: 'tsat_out_c', mode: true, def: -5, from: -15, to: 0, step: 1 },
  pOut: { label: 'Outlet pressure', unit: 'kPa', d: 1, field: 'p_out_kpa', mode: true, def: 690, from: 500, to: 900, step: 20 },
  sh: { label: 'Superheat', unit: 'K', d: 1, field: 'sh_k', mode: true, def: 5, from: 1, to: 15, step: 1 },
  xOut: { label: 'Outlet quality', unit: '–', d: 2, field: 'x_out_target', mode: true, def: 0.95, from: 0.8, to: 1, step: 0.02 },
  mref0: { label: 'Initial flow (solver start)', unit: 'kg/h', d: 0, field: 'mref_kgh_3', mode: true, def: 150 },
  tsatIn: { label: 'Inlet Tsat', unit: '°C', d: 1, field: 'tsat_in_c', mode: true, def: -4, from: -15, to: 0, step: 1 },
  pIn: { label: 'Inlet pressure', unit: 'kPa', d: 1, field: 'p_in_kpa', mode: true, def: 720, from: 500, to: 900, step: 20 },
  mref: { label: 'Imposed refrig. flow', unit: 'kg/h', d: 0, field: 'mref_kgh_6', mode: true, def: 150, from: 50, to: 300, step: 10 },
  xIn: { label: 'Inlet quality', unit: '–', d: 2, field: 'x_in', def: 0.2, from: 0.05, to: 0.5, step: 0.05 },
  // Condenser inputs (`cond`: Condenser form field; `cmode`: setpoint of the option).
  cFlow: { cond: 'air_flow_m3h', label: 'Air flow', unit: 'm³/h', d: 0, def: 3000, from: 1000, to: 5000, step: 250 },
  cTair: { cond: 'air_t_c', label: 'Air temperature', unit: '°C', d: 1, def: 35, from: 20, to: 45, step: 2.5 },
  cRh: { cond: 'air_rh_pct', label: 'Air relative humidity', unit: '%', d: 0, def: 40, from: 20, to: 80, step: 10 },
  cPair: { cond: 'air_p_hpa', label: 'Atmospheric pressure', unit: 'hPa', d: 0, def: 1013.25, from: 900, to: 1050, step: 25 },
  cTsatIn: { cond: 'tsat_in_c', cmode: true, label: 'Inlet Tsat', unit: '°C', d: 1, def: 48, from: 40, to: 60, step: 2 },
  cSh: { cond: 'sh_k', cmode: true, label: 'Inlet superheat', unit: 'K', d: 1, def: 25, from: 5, to: 40, step: 5 },
  cPin: { cond: 'p_in_kpa', cmode: true, label: 'Inlet pressure', unit: 'kPa', d: 0, def: 2900, from: 2400, to: 3600, step: 100 },
  cTin: { cond: 't_in_c', cmode: true, label: 'Inlet temperature', unit: '°C', d: 1, def: 75, from: 60, to: 95, step: 5 },
  cQ: { cond: 'q_target_kw', cmode: true, label: 'Heat rejected', unit: 'kW', d: 2, def: 10, from: 4, to: 16, step: 1 },
  cTsatOut: { cond: 'tsat_out_c', cmode: true, label: 'Outlet Tsat', unit: '°C', d: 2, def: 47.95, from: 47.5, to: 47.98, step: 0.06 },
  cMref: { cond: 'mref_kgh', label: 'Refrig. flow (imposed or start)', unit: 'kg/h', d: 0, def: 150, from: 50, to: 300, step: 25 },
  cSc: { cond: 'subcooling_k', label: 'Target subcooling', unit: 'K', d: 1, def: 5, from: 1, to: 10, step: 1, scOnly: true },
};
for (const d of Object.values(INPUTS)) {
  if (d.cond) {
    const key = Object.keys(INPUTS).find((k) => INPUTS[k] === d);
    d.modes = d.cmode ? CALL.filter((id) => cmodeOf(id).fields.includes(key)) : d.scOnly ? SC_MODES : CALL;
  }
  else d.modes = d.mode ? ALL.filter((id) => modeOf(id).fields.includes(d.field)) : ALL;
}

// Output quantities (read from `simulate`, see extract()).
const OUTPUTS = [
  { key: 'q', label: 'Total capacity', unit: 'kW', d: 3, get: (o) => o.q / 1000 },
  { key: 'qs', label: 'Sensible capacity', unit: 'kW', d: 3, get: (o) => o.qs / 1000 },
  { key: 'ql', label: 'Latent capacity', unit: 'kW', d: 3, get: (o) => o.ql / 1000 },
  { key: 'shr', label: 'Sensible heat ratio (SHR)', unit: '–', d: 3, get: (o) => o.shr },
  { key: 'm', label: 'Refrig. flow', unit: 'kg/h', d: 1, get: (o) => o.m },
  { key: 'tin', label: 'Inlet Tsat', unit: '°C', d: 2, get: (o) => o.tin },
  { key: 'tsout', label: 'Outlet Tsat', unit: '°C', d: 2, get: (o) => o.tsout },
  { key: 'xout', label: 'Outlet quality', unit: '–', d: 3, get: (o) => o.xout },
  { key: 'sh', label: 'Outlet superheat', unit: 'K', d: 2, get: (o) => o.sh },
  { key: 'tout', label: 'Air outlet T', unit: '°C', d: 2, get: (o) => o.tout },
  { key: 'rhout', label: 'Air outlet RH', unit: '%', d: 1, get: (o) => o.rhout },
  { key: 'dp', label: 'Refrig. Δp', unit: 'kPa', d: 2, get: (o) => o.dp },
  { key: 'cond', label: 'Condensate', unit: 'kg/h', d: 2, get: (o) => o.cond },
  { key: 'vface', label: 'Face velocity', unit: 'm/s', d: 2, get: (o) => o.vface },
  { key: 'dpair', label: 'Air pressure drop (not in EVAP-COND)', unit: 'Pa', d: 1, get: (o) => o.dpair },
  // Condenser (read from `simulate_cond`, see extractCond()).
  { key: 'cq', cond: true, label: 'Heat rejected', unit: 'kW', d: 3, get: (o) => o.q / 1000 },
  { key: 'cm', cond: true, label: 'Refrig. flow', unit: 'kg/h', d: 1, get: (o) => o.m },
  { key: 'csc', cond: true, label: 'Outlet subcooling', unit: 'K', d: 2, get: (o) => o.sc },
  { key: 'cshout', cond: true, label: 'Outlet superheat (not condensed)', unit: 'K', d: 2, get: (o) => o.shout },
  { key: 'cxout', cond: true, label: 'Outlet quality', unit: '–', d: 3, get: (o) => o.xout },
  { key: 'ctsin', cond: true, label: 'Inlet dew T', unit: '°C', d: 2, get: (o) => o.tsin },
  { key: 'ctsout', cond: true, label: 'Outlet bubble T', unit: '°C', d: 2, get: (o) => o.tsout },
  { key: 'ctref', cond: true, label: 'Refrig. outlet T', unit: '°C', d: 2, get: (o) => o.tref },
  { key: 'ctout', cond: true, label: 'Air outlet T', unit: '°C', d: 2, get: (o) => o.tout },
  { key: 'cdp', cond: true, label: 'Refrig. Δp', unit: 'kPa', d: 2, get: (o) => o.dp },
  { key: 'cvface', cond: true, label: 'Face velocity', unit: 'm/s', d: 2, get: (o) => o.vface },
  { key: 'cdpair', cond: true, label: 'Air pressure drop (not in EVAP-COND)', unit: 'Pa', d: 1, get: (o) => o.dpair },
];
const DEFAULT_OUTS = ['q', 'm', 'tout', 'cq', 'cm', 'csc'];
/** Outputs of the heat exchanger of the current option. */
const outputsOf = (mode) => OUTPUTS.filter((o) => !!o.cond === isCond(mode));

const sweepable = (mode) => Object.keys(INPUTS).filter((k) => INPUTS[k].from !== undefined && INPUTS[k].modes.includes(mode));

function defaults() {
  const fixed = {};
  const range = {};
  for (const [k, d] of Object.entries(INPUTS)) {
    fixed[k] = d.def;
    if (d.from !== undefined) range[k] = { from: d.from, to: d.to, step: d.step };
  }
  return {
    mode: 3, varKey: 'flow', fixed, range, outs: [...DEFAULT_OUTS], sec: 4, solver: 'evap', htc: 1, fast: true,
    adjust: false, corr: 2, iter: true, exact: false,
  };
}

function load() {
  const base = defaults();
  const saved = store.get('sweepCfg', null);
  if (!saved || typeof saved !== 'object') return base;
  const s = { ...base, ...saved, fixed: { ...base.fixed, ...saved.fixed }, range: { ...base.range, ...saved.range } };
  if (!ALL.includes(s.mode) && !CALL.includes(s.mode)) s.mode = 3;
  if (!sweepable(s.mode).includes(s.varKey)) s.varKey = sweepable(s.mode)[0];
  if (!Array.isArray(s.outs)) s.outs = [...DEFAULT_OUTS];
  // Any other saved value (the default solver had another name) is the default.
  if (s.solver !== 'robust') s.solver = 'evap';
  // Configurations saved before the condenser options: add its defaults.
  if (!s.outs.some((k) => k.startsWith('c') && k !== 'cond')) s.outs.push('cq', 'cm', 'csc');
  return s;
}

// gen identifies the current sweep; a parameter change bumps gen
// and discards results from in-flight tasks.
const S = { ...load(), results: [], running: false, cancel: false, elapsed: 0, gen: 0, stale: false };

function save() {
  store.set('sweepCfg', {
    mode: S.mode, varKey: S.varKey, fixed: S.fixed, range: S.range, outs: S.outs, sec: S.sec, solver: S.solver, htc: S.htc, fast: S.fast,
    adjust: S.adjust, corr: S.corr, iter: S.iter, exact: S.exact,
  });
}

export function initSweep() {
  fillModeSelect($('sw-mode'), S.mode);
  const grp = h('optgroup', { label: 'Condenser' }, CMODES.map((m) => h('option', { value: String(m.id) }, m.label)));
  $('sw-mode').append(grp);
  $('sw-mode').value = String(S.mode);
  $('sw-mode').addEventListener('change', (ev) => setMode(Number(ev.target.value)));
  $('sw-var').addEventListener('change', (ev) => {
    S.varKey = ev.target.value;
    renderControls();
    invalidate();
  });
  for (const id of ['sw-from', 'sw-to', 'sw-step']) $(id).addEventListener('change', onRange);
  $('sw-sec').value = S.sec;
  $('sw-sec').addEventListener('change', () => {
    S.sec = Math.max(1, Math.min(20, Math.round(Number($('sw-sec').value)) || 4));
    $('sw-sec').value = S.sec;
    invalidate();
  });
  $('sw-solver').value = S.solver;
  $('sw-solver').addEventListener('change', () => { S.solver = $('sw-solver').value; invalidate(); });
  $('sw-fast').value = S.fast ? '1' : '0';
  $('sw-fast').addEventListener('change', () => { S.fast = $('sw-fast').value === '1'; invalidate(); });
  $('sw-htc').value = String(S.htc);
  $('sw-htc').addEventListener('change', () => { S.htc = Number($('sw-htc').value); invalidate(); });
  const sel = (id, get, set) => {
    $(id).value = get();
    $(id).addEventListener('change', () => { set($(id).value); invalidate(); });
  };
  sel('sw-adjust', () => (S.adjust ? '1' : '0'), (v) => { S.adjust = v === '1'; });
  sel('sw-corr', () => String(S.corr), (v) => { S.corr = Number(v); });
  sel('sw-iter', () => (S.iter ? '1' : '0'), (v) => { S.iter = v === '1'; renderControls(); });
  sel('sw-exact', () => (S.exact ? '1' : '0'), (v) => { S.exact = v === '1'; });
  $('btn-sw-current').addEventListener('click', takeCurrentPoint);
  $('btn-sweep-run').addEventListener('click', run);
  $('btn-sweep-stop').addEventListener('click', stop);
  $('btn-sweep-csv').addEventListener('click', exportCsv);
  let rt;
  window.addEventListener('resize', () => { clearTimeout(rt); rt = setTimeout(renderAll, 200); });
  on('tab', (t) => { if (t === 'sweep' && S.results.length) renderAll(); });
  const outdated = () => {
    if (S.running) invalidate();
    else if (S.results.length) S.stale = true;
    updateInfo();
  };
  on('coil', outdated);
  // The sweep takes its fluid and air pressure drop options from the Point tab.
  on('point-options', (kind) => { if (isCond(S.mode) === (kind === 'cond')) outdated(); });
  renderControls();
  renderAll();
}

// ---------------------------------------------------------------- controls

function setMode(mode) {
  S.mode = mode;
  if (!sweepable(mode).includes(S.varKey)) S.varKey = sweepable(mode)[0];
  renderControls();
  invalidate();
}

/** Parameters changed: abort a running sweep and clear results. */
function invalidate() {
  S.gen++;
  if (S.running) {
    S.running = false;
    S.cancel = true;
    cancelGroup('sweep');
    $('sweep-progress').hidden = true;
  }
  S.results = [];
  S.stale = false;
  save();
  renderAll();
}

function renderControls() {
  $('sw-mode').value = String(S.mode);
  $('sw-mode-hint').textContent = hintOf(S.mode);
  const cond = isCond(S.mode);
  $('sw-solver').closest('label').hidden = cond || !modeOf(S.mode).solver;
  for (const id of ['sw-fast', 'sw-htc']) $(id).closest('label').hidden = cond;
  const sc = SC_MODES.includes(Number(S.mode));
  $('sw-corr').closest('label').hidden = !cond;
  $('sw-iter').closest('label').hidden = !sc;
  $('sw-exact').closest('label').hidden = !sc || !S.iter;
  buildOutputs();
  renderVarSelect();
  syncRange();
  renderFixed();
  updateInfo();
}

function renderVarSelect() {
  const sel = $('sw-var');
  sel.innerHTML = '';
  for (const k of sweepable(S.mode)) sel.append(h('option', { value: k }, INPUTS[k].label));
  sel.value = S.varKey;
}

function syncRange() {
  const r = S.range[S.varKey];
  $('sw-unit').textContent = `(${INPUTS[S.varKey].unit})`;
  $('sw-from').value = r.from;
  $('sw-to').value = r.to;
  $('sw-step').value = r.step;
}

function onRange() {
  const r = S.range[S.varKey];
  r.from = fieldNum($('sw-from'));
  r.to = fieldNum($('sw-to'));
  r.step = fieldNum($('sw-step'));
  invalidate();
  updateInfo();
}

function renderFixed() {
  const box = $('sw-fixed');
  box.innerHTML = '';
  for (const [k, d] of Object.entries(INPUTS)) {
    if (!d.modes.includes(S.mode) || k === S.varKey) continue;
    const input = h('input', { type: 'number', step: 'any', value: S.fixed[k] });
    input.addEventListener('change', () => {
      S.fixed[k] = fieldNum(input);
      invalidate();
    });
    box.append(h('label', {}, `${d.label} `, h('span', { class: 'u' }, d.unit), input));
  }
}

function buildOutputs() {
  const box = $('sw-outputs');
  box.innerHTML = '';
  for (const o of outputsOf(S.mode)) {
    const cb = h('input', { type: 'checkbox', value: o.key });
    cb.checked = S.outs.includes(o.key);
    cb.addEventListener('change', () => {
      // Keep the choices of the other heat exchanger.
      const mine = new Set(outputsOf(S.mode).map((x) => x.key));
      S.outs = [...S.outs.filter((k) => !mine.has(k)), ...[...box.querySelectorAll('input:checked')].map((i) => i.value)];
      save();
      renderAll();
    });
    box.append(h('label', {}, cb, `${o.label} (${o.unit})`));
  }
}

/** Copies the values of both sides of the Point tab (evaporator and condenser forms). */
function takeCurrentPoint() {
  const f = $('point-form').elements;
  const cf = $('cond-form').elements;
  const n = (name) => fieldNum(f[name]);
  const cn = (name) => fieldNum(cf[name]);
  const fixed = { ...S.fixed };
  for (const [k, d] of Object.entries(INPUTS)) {
    const v = d.cond ? cn(d.cond) : n(d.field);
    if (Number.isFinite(v)) fixed[k] = v;
  }
  S.adjust = isCond(S.mode) ? cf.airflow_adjust.checked : f.airflow_adjust.checked;
  S.corr = Number(cf.corr.value) || S.corr;
  S.iter = cf.iterate_subcooling.checked;
  S.exact = cf.exact_subcooling.checked;
  for (const [id, v] of [['sw-adjust', S.adjust ? '1' : '0'], ['sw-corr', String(S.corr)], ['sw-iter', S.iter ? '1' : '0'], ['sw-exact', S.exact ? '1' : '0']]) $(id).value = v;
  S.fixed = fixed;
  S.sec = Math.round(n('n_sections')) || S.sec;
  S.solver = f.solver?.value || S.solver;
  S.htc = Number(f.htc?.value) || S.htc;
  $('sw-htc').value = String(S.htc);
  $('sw-sec').value = S.sec;
  $('sw-solver').value = S.solver;
  renderControls();
  invalidate();
  toast('Current point values copied');
}

/** Swept variable values, or { error }. */
function xValues() {
  const empty = Object.entries(INPUTS).find(([k, d]) => k !== S.varKey && d.modes.includes(S.mode) && !Number.isFinite(S.fixed[k]));
  if (empty) return { error: `Missing value: ${empty[1].label}` };
  const { from, to, step } = S.range[S.varKey];
  if (![from, to, step].every(Number.isFinite) || step <= 0) return { error: 'From, to and step must be numbers (step > 0)' };
  if (to < from) return { error: 'End must be greater than start' };
  const n = Math.floor((to - from) / step + 1e-9) + 1;
  if (n > MAX_PTS) return { error: `Too many points (${n}, maximum ${MAX_PTS}): increase the step` };
  return { xs: Array.from({ length: n }, (_, i) => +(from + i * step).toFixed(10)) };
}

function updateInfo() {
  const { xs, error } = xValues();
  const d = INPUTS[S.varKey].d;
  const unit = INPUTS[S.varKey].unit;
  $('sw-npts').textContent = error ?? `${xs.length} points from ${fmt(xs[0], d)} to ${fmt(xs[xs.length - 1], d)} ${unit}.`;
  $('btn-sweep-run').disabled = S.running || !!error || !state.coil;
  $('btn-sweep-run').textContent = xs ? `Run (${xs.length} points)` : 'Run';
  $('btn-sweep-stop').disabled = !S.running;
  $('btn-sweep-csv').disabled = !okRows().length;
  $('sw-stale').hidden = !S.stale;
}

// ---------------------------------------------------------------- computation

function request(x, coil) {
  const f = { ...S.fixed, [S.varKey]: x };
  if (isCond(S.mode)) {
    return {
      coil, mode: S.mode, air_flow_m3h: f.cFlow, air_t_c: f.cTair, air_rh_pct: f.cRh, air_p_hpa: f.cPair,
      fluid: state.condFluid || 'R32', tsat_in_c: f.cTsatIn, sh_k: f.cSh, p_in_kpa: f.cPin, t_in_c: f.cTin,
      q_target_kw: f.cQ, tsat_out_c: f.cTsatOut,
      mref_kgh: f.cMref, iterate_subcooling: S.iter, subcooling_k: f.cSc, exact_subcooling: S.iter && S.exact,
      corr: S.corr, airflow_adjust: S.adjust, n_sections: S.sec, detail: false,
    };
  }
  return {
    airflow_adjust: S.adjust,
    coil, mode: S.mode, air_flow_m3h: f.flow, air_t_c: f.tair, air_rh_pct: f.rh, air_p_hpa: f.pAir, x_in: f.xIn,
    n_sections: S.sec, solver: S.solver, htc: S.htc, fast: S.fast, fluid: state.fluid || 'R32', detail: false,
    ...airDpOptions(),
    tsat_out_c: f.tsatOut, sh_k: f.sh, tsat_in_c: f.tsatIn,
    p_in_kpa: f.pIn, p_out_kpa: f.pOut, x_out_target: f.xOut,
    mref_kgh: imposedFlow(S.mode) ? f.mref : f.mref0,
  };
}

function extractCond(r) {
  return {
    q: r.q_w, m: r.m_ref_kgh, sc: r.subcooling_k, shout: r.sh_out_k, xout: r.x_out,
    tsin: r.t_sat_in_c, tsout: r.t_sat_out_c, tref: r.t_out_c, tout: r.air_t_out_c, dp: r.dp_kpa, vface: r.face_velocity_ms,
    dpair: r.air_dp_pa ?? NaN,
  };
}

function extract(r) {
  return {
    q: r.q_total_w, qs: r.q_sens_w, ql: r.q_lat_w, shr: r.shr, m: r.m_ref_kgh,
    tin: r.t_sat_in_c, tsout: r.t_sat_out_c, xout: r.x_out, sh: r.sh_k,
    tout: r.air_t_out_c, rhout: r.air_rh_out_pct, dp: r.dp_report_kpa,
    cond: r.condensate_kgh, vface: r.face_velocity_ms,
    dpair: r.air_dp_pa ?? NaN,
  };
}

async function run() {
  const { xs, error } = xValues();
  if (error) { toast(error, 5000); return; }
  if (state.coilErrors?.length) { toast('Invalid coil: fix the Coil tab', 5000); return; }
  const gen = ++S.gen;
  const live = () => S.gen === gen;
  const res = new Array(xs.length);
  S.results = res;
  S.running = true;
  S.cancel = false;
  S.stale = false;
  const prog = $('sweep-progress');
  prog.hidden = false;
  updateInfo();
  const coilJson = state.coil;
  const t0 = performance.now();
  let done = 0;
  let lastDraw = 0;
  const tick = () => {
    const el = (performance.now() - t0) / 1000;
    const eta = done ? (el / done) * (xs.length - done) : NaN;
    prog.querySelector('.bar').style.width = `${(100 * done) / xs.length}%`;
    prog.querySelector('.txt').textContent = `${done} / ${xs.length} · ${fmt(el, 0)} s elapsed${Number.isFinite(eta) && done < xs.length ? ` · ≈ ${fmt(eta, 0)} s left` : ''}`;
    if (performance.now() - lastDraw > 1500) { lastDraw = performance.now(); renderAll(); }
  };
  tick();
  const tasks = xs.map(async (x, i) => {
    const req = request(x, coilJson);
    // Saturation temperature that must stay below the air (when set directly).
    const cond = isCond(S.mode);
    const fields = cond ? [] : modeOf(S.mode).fields;
    const limit = fields.includes('tsat_in_c') ? req.tsat_in_c : fields.includes('tsat_out_c') ? req.tsat_out_c : -Infinity;
    let out;
    if (!cond && limit >= req.air_t_c) {
      out = { x, status: 'error', msg: 'Non-physical condition: Tsat ≥ air temperature' };
    } else {
      try {
        const r = JSON.parse(await callGroup('sweep', cond ? 'simulate_cond' : 'simulate', JSON.stringify(req)));
        out = { x, status: r.status, msg: r.messages.join(' ; '), ...(cond ? extractCond(r) : extract(r)) };
      } catch (e) {
        if (!live() || S.cancel) return;
        out = { x, status: 'error', msg: e.message };
      }
    }
    if (!live()) return;
    res[i] = out;
    done++;
    tick();
  });
  await Promise.allSettled(tasks);
  if (!live()) return; // replaced by invalidate(): state was already reset
  S.running = false;
  S.elapsed = (performance.now() - t0) / 1000;
  prog.hidden = true;
  updateInfo();
  renderAll();
  toast(S.cancel ? `Sweep cancelled (${okRows().length} points computed)` : `Sweep finished in ${fmt(S.elapsed, 1)} s`);
}

function stop() {
  S.cancel = true;
  cancelGroup('sweep');
}

// ---------------------------------------------------------------- display

function okRows() {
  return S.results.filter(Boolean).sort((a, b) => a.x - b.x);
}

function renderAll() {
  renderCharts();
  renderTable();
  updateInfo();
}

function renderCharts() {
  const box = $('sw-charts');
  box.innerHTML = '';
  const rows = okRows().filter((r) => r.status !== 'error');
  if (!okRows().length) { box.append(h('p', { class: 'hint' }, 'Set the range then click Run.')); return; }
  const outs = outputsOf(S.mode).filter((o) => S.outs.includes(o.key));
  if (!outs.length) { box.append(h('p', { class: 'hint' }, 'Check at least one quantity.')); return; }
  const v = INPUTS[S.varKey];
  outs.forEach((o, k) => {
    const plot = h('div');
    box.append(h('div', { class: 'out-card' }, h('h3', {}, `${o.label} (${o.unit})`), plot));
    xyChart(plot, {
      series: [{
        name: o.label, color: CAT[k % CAT.length], line: true,
        points: rows.map((r) => ({
          x: r.x, y: o.get(r), data: r,
          label: `<b>${fmt(r.x, v.d)} ${v.unit}</b><br>${o.label}: ${fmt(o.get(r), o.d)} ${o.unit}`,
        })),
      }],
      xLabel: `${v.label} (${v.unit})`, yLabel: `${o.label} (${o.unit})`, height: 230, legend: false,
      onClick: (q) => openPoint(q.data),
    });
  });
}

function renderTable() {
  const t = $('sweep-table');
  t.innerHTML = '';
  const rows = okRows();
  if (!rows.length) return;
  const v = INPUTS[S.varKey];
  const outs = outputsOf(S.mode).filter((o) => S.outs.includes(o.key));
  t.append(h('thead', {}, h('tr', {},
    h('th', {}, `${v.label} (${v.unit})`),
    ...outs.map((o) => h('th', {}, `${o.label} (${o.unit})`)),
    h('th', { class: 'l' }, 'Message'),
  )));
  const body = h('tbody');
  for (const r of rows.slice(0, 2000)) {
    const err = r.status === 'error';
    const tr = h('tr', { class: err ? '' : 'click', onclick: err ? null : () => openPoint(r) },
      h('td', {}, fmt(r.x, v.d)),
      ...outs.map((o) => h('td', {}, err ? '–' : fmt(o.get(r), o.d))),
      h('td', { class: 'l', title: r.msg || null }, (r.msg || '').slice(0, 80)),
    );
    body.append(tr);
  }
  t.append(body);
}

function openPoint(r) {
  const f = { ...S.fixed, [S.varKey]: r.x };
  if (isCond(S.mode)) {
    const values = {
      mode: S.mode, n_sections: S.sec, corr: S.corr, iterate_subcooling: S.iter, exact_subcooling: S.exact,
      airflow_adjust: S.adjust, fluid: state.condFluid || 'R32',
    };
    for (const d of Object.values(INPUTS)) if (d.cond) values[d.cond] = f[Object.keys(INPUTS).find((k) => INPUTS[k] === d)];
    fillCond(values);
    setKind('cond');
    showTab('point');
    computeCond();
    return;
  }
  const values = { mode: S.mode, n_sections: S.sec, solver: S.solver, htc: S.htc, fast: S.fast, airflow_adjust: S.adjust, fluid: state.fluid || 'R32' };
  for (const [k, d] of Object.entries(INPUTS)) values[d.field] = f[k];
  fillPoint(values);
  setKind('evap');
  showTab('point');
  compute();
}

function exportCsv() {
  const rows = okRows();
  if (!rows.length) return;
  const v = INPUTS[S.varKey];
  const outs = outputsOf(S.mode);
  const lines = [[`${v.label} (${v.unit})`, ...outs.map((o) => `${o.label} (${o.unit})`), 'status', 'message'].join(';')];
  for (const r of rows) {
    const err = r.status === 'error';
    lines.push([
      csvNum(r.x, v.d),
      ...outs.map((o) => (err ? '' : csvNum(o.get(r), o.d))),
      err ? 'error' : r.status === 'warning' ? 'warning' : 'OK',
      (r.msg || '').replace(/;/g, ','),
    ].join(';'));
  }
  download(`sweep_${S.varKey}_option${S.mode}.csv`, lines.join('\r\n') + '\r\n', 'text/csv');
}
