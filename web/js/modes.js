// Calculation options: setpoints of each option (Point form field names).
// 1 to 6 and 8 are the EVAP-COND options; 7 is an interface option (inlet
// and outlet Tsat imposed), not EVAP's option 7.
export const MODES = [
  {
    id: 3, label: 'Option 3: outlet Tsat + superheat', solver: true,
    fields: ['tsat_out_c', 'sh_k', 'mref_kgh_3'],
    hint: 'The refrigerant flow rate is solved to meet the requested outlet Tsat and superheat (EVAP RUNEV3).',
  },
  {
    id: 1, label: 'Option 1: outlet pressure + superheat', solver: true,
    fields: ['p_out_kpa', 'sh_k', 'mref_kgh_3'],
    hint: 'Same as option 3, with the outlet pressure instead of the outlet Tsat.',
  },
  {
    id: 8, label: 'Option 8: outlet Tsat + minimum superheat per tube',
    fields: ['tsat_out_c', 'sh_k', 'mref_kgh_3'],
    hint: 'EVAP converges on the smallest superheat among the circuit outlet tubes, not on the mixed superheat: the mixed outlet superheat is usually higher than the target.',
  },
  {
    id: 4, label: 'Option 4: outlet Tsat + outlet quality',
    fields: ['tsat_out_c', 'x_out_target', 'mref_kgh_3'],
    hint: 'Two-phase outlet: the flow rate and inlet pressure are solved to meet the outlet Tsat and quality.',
  },
  {
    id: 2, label: 'Option 2: outlet pressure + outlet quality',
    fields: ['p_out_kpa', 'x_out_target', 'mref_kgh_3'],
    hint: 'Two-phase outlet: the flow rate and inlet pressure are solved to meet the outlet pressure and quality.',
  },
  {
    id: 6, label: 'Option 6: inlet Tsat + flow rate',
    fields: ['tsat_in_c', 'mref_kgh_6'],
    hint: 'Flow rate and inlet Tsat are imposed: direct calculation, outlet Tsat and superheat are results.',
  },
  {
    id: 5, label: 'Option 5: inlet pressure + flow rate',
    fields: ['p_in_kpa', 'mref_kgh_6'],
    hint: 'Flow rate and inlet pressure are imposed: direct calculation, outlet state is a result.',
  },
  {
    id: 7, label: 'Inlet Tsat + outlet Tsat (interface option)',
    fields: ['tsat_in_c', 'tsat_out_c', 'mref_kgh_3'],
    hint: 'Inlet and outlet pressures imposed (via Tsat): the flow rate is solved, superheat is a result. Interface option, not EVAP\'s option 7 (which also imposes inlet and outlet superheat).',
  },
];

export const modeOf = (id) => MODES.find((m) => m.id === Number(id)) || MODES[0];

/** Options where the flow rate is imposed (otherwise it is a solver start value). */
export const imposedFlow = (id) => modeOf(id).fields.includes('mref_kgh_6');

/** Fills a <select> with the options. */
export function fillModeSelect(sel, value) {
  sel.innerHTML = '';
  for (const m of MODES) {
    const o = document.createElement('option');
    o.value = String(m.id);
    o.textContent = m.label;
    sel.append(o);
  }
  sel.value = String(modeOf(value).id);
}
