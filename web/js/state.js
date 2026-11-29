// État partagé de l'application et petit bus d'événements.
import { Pool } from './pool.js';
import { store } from './util.js';

const nWorkers = Math.min(12, Math.max(1, (navigator.hardwareConcurrency || 4) - 1));

export const state = {
  pool: new Pool(nWorkers),
  nWorkers,
  /** Géométrie courante (CoilDto, unités du .DAT). */
  coil: null,
  coilErrors: [],
  /** Dernier point calculé : { req, res, ms }. */
  last: null,
};

const handlers = {};
export function on(ev, fn) { (handlers[ev] ||= []).push(fn); }
export function emit(ev, data) { for (const fn of handlers[ev] || []) fn(data); }

export async function call(fn, ...args) {
  return state.pool.call(fn, ...args);
}

/** Appel prioritaire (passe devant un balayage en cours). */
export async function callNow(fn, ...args) {
  return state.pool.callFirst(fn, ...args);
}

/** Appel de fond rattaché à un groupe (ex. « sweep ») ; annulable par groupe. */
export async function callGroup(group, fn, ...args) {
  return state.pool.callGroup(group, fn, ...args);
}

export function cancelGroup(group) {
  state.pool.cancelGroup(group);
}

/** Batterie par défaut de l'interface : ventilateur à 0 W (le .DAT garde sa valeur). */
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
