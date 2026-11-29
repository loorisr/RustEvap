// Web Worker: loads the WASM module and runs main-thread calls.
// Protocol: { id, fn, args } → { id, ok, result } | { id, ok:false, error, fatal }
import init, * as evap from '../pkg/evap_wasm.js';

const ready = (async () => {
  await init({ module_or_path: new URL('../pkg/evap_wasm_bg.wasm', import.meta.url) });
  evap.init();
})();

const loaded = new Set(['R32', '']);
async function ensureFluid(name) {
  if (loaded.has(name)) return;
  const r = await fetch(new URL(`../data/fluids/${name}.evp`, import.meta.url));
  if (!r.ok) throw new Error(`fluid table ${name} not found (${r.status})`);
  evap.load_fluid(name, await r.text());
  loaded.add(name);
}

self.onmessage = async (ev) => {
  const { id, fn, args } = ev.data;
  try {
    await ready;
    if (fn === 'simulate') await ensureFluid(JSON.parse(args[0]).fluid || '');
    if (typeof evap[fn] !== 'function' || fn === 'default') throw new Error(`unknown function: ${fn}`);
    const result = evap[fn](...(args || []));
    self.postMessage({ id, ok: true, result });
  } catch (e) {
    // A WASM trap (panic) leaves the instance in an uncertain state:
    // the main thread then recreates the worker.
    const fatal = e instanceof WebAssembly.RuntimeError;
    self.postMessage({ id, ok: false, error: String(e && e.message ? e.message : e), fatal });
  }
};
