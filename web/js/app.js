// Entry point: tabs, engine and coil loading.
import { state, call, setCoil, showTab, toast, defaultCoil } from './state.js';
import { store } from './util.js';
import { initPoint } from './point.js';
import { initCoil } from './coil.js';
import { initSweep } from './sweep.js';
import { initTubes } from './tubes.js';

document.querySelectorAll('.tabs button').forEach((b) => b.addEventListener('click', () => showTab(b.dataset.tab)));

initPoint();
initCoil();
initSweep();
initTubes();

const engine = document.getElementById('engine');
(async () => {
  try {
    const t0 = performance.now();
    const dat = await call('default_dat');
    state.defaultDat = dat;
    let coil = store.get('coil', null);
    if (coil) {
      const v = JSON.parse(await call('validate', JSON.stringify(coil)));
      if (!v.ok) coil = null;
    }
    if (!coil) coil = defaultCoil(JSON.parse(await call('parse_dat', dat)));
    setCoil(coil, { save: false });
    engine.textContent = `Engine ready (${state.nWorkers} worker${state.nWorkers > 1 ? 's' : ''}, ${Math.round(performance.now() - t0)} ms)`;
    engine.classList.add('ready');
  } catch (e) {
    engine.textContent = `Engine error: ${e.message}`;
    engine.classList.add('error');
    toast(`Could not load the WASM module: ${e.message}`, 8000);
  }
})();

showTab(store.get('tab', 'coil'));
