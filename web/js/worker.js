// Web Worker: loads the WASM module and runs main-thread calls.
// Protocol: { id, fn, args } → { id, ok, result } | { id, ok:false, error, fatal }
import init, * as evap from '../pkg/evap_wasm.js';

const ready = (async () => {
  await init({ module_or_path: new URL('../pkg/evap_wasm_bg.wasm', import.meta.url) });
  evap.init();
})();

const loaded = new Set(['R32', '']);
let lowNames;
async function lowList() {
  if (!lowNames) {
    const r = await fetch(new URL('../data/fluids/low.json', import.meta.url));
    lowNames = r.ok ? await r.json() : [];
  }
  return lowNames;
}
async function ensureFluid(name) {
  if (loaded.has(name)) return;
  const r = await fetch(new URL(`../data/fluids/${name}.evp`, import.meta.url));
  if (!r.ok) throw new Error(`fluid table ${name} not found (${r.status})`);
  // Low-pressure extension (pure fluids only), as the command line attaches
  // it; low.json (written by build_web.sh) lists the fluids that have one.
  let low;
  if ((await lowList()).includes(name)) {
    const rl = await fetch(new URL(`../data/fluids/${name}.low.evp`, import.meta.url));
    if (!rl.ok) throw new Error(`low-pressure table ${name} not found (${rl.status})`);
    low = await rl.text();
  }
  evap.load_fluid(name, await r.text(), low);
  loaded.add(name);
}

// Condensing tables (`.cnd`): none is embedded, R32 included.
const loadedCond = new Set();
async function ensureFluidCond(name) {
  name = name || 'R32';
  if (loadedCond.has(name)) return;
  const r = await fetch(new URL(`../data/fluids/${name}.cnd`, import.meta.url));
  if (!r.ok) throw new Error(`condensing table ${name} not found (${r.status})`);
  evap.load_fluid_cond(name, await r.text());
  loadedCond.add(name);
}

self.onmessage = async (ev) => {
  const { id, fn, args } = ev.data;
  try {
    await ready;
    if (fn === 'simulate') await ensureFluid(JSON.parse(args[0]).fluid || '');
    if (fn === 'simulate_cond') await ensureFluidCond(JSON.parse(args[0]).fluid || '');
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
