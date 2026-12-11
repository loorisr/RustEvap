// Shared application state and a small event bus.
import { Pool } from './pool.js';
import { store } from './util.js';

const nWorkers = Math.min(12, Math.max(1, (navigator.hardwareConcurrency || 4) - 1));

export const state = {
  pool: new Pool(nWorkers),
  nWorkers,
  /** Current geometry (CoilDto, .DAT units). */
  coil: null,
  coilErrors: [],
  /** Last computed evaporator point: { req, res, ms }. */
  last: null,
  /** Last computed condenser point: { req, res, ms }. */
  lastCond: null,
  /** Heat exchanger selected in the Point tab: 'evap' or 'cond'. */
  kind: 'evap',
};

const handlers = {};
export function on(ev, fn) { (handlers[ev] ||= []).push(fn); }
export function emit(ev, data) { for (const fn of handlers[ev] || []) fn(data); }

export async function call(fn, ...args) {
  return state.pool.call(fn, ...args);
}

/** Priority call (jumps ahead of a running sweep). */
export async function callNow(fn, ...args) {
  return state.pool.callFirst(fn, ...args);
}

/** Background call attached to a group (e.g. "sweep"), cancellable by group. */
export async function callGroup(group, fn, ...args) {
  return state.pool.callGroup(group, fn, ...args);
}

export function cancelGroup(group) {
  state.pool.cancelGroup(group);
}

/** Default coil of the interface: fan at 0 W (the .DAT keeps its value). */
export function defaultCoil(coil) {
  return { ...coil, fan_power_w: 0 };
}

export function setCoil(coil, { save = true } = {}) {
  state.coil = coil;
  if (save) store.set('coil', coil);
  emit('coil', coil);
}

export function toast(msg, ms = 2600) {
  const t = document.getElementById('toast');
  t.textContent = msg;
  t.hidden = false;
  clearTimeout(toast._t);
  toast._t = setTimeout(() => { t.hidden = true; }, ms);
}

export function showTab(name) {
  document.querySelectorAll('.tabs button').forEach((b) => {
    const on = b.dataset.tab === name;
    b.classList.toggle('active', on);
    b.setAttribute('aria-selected', String(on));
  });
  document.querySelectorAll('.tab').forEach((s) => s.classList.toggle('active', s.id === `tab-${name}`));
  store.set('tab', name);
  emit('tab', name);
}
