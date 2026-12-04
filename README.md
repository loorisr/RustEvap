# RustEvap

A Rust port of the **EVAP-COND 5.0** tube-by-tube evaporator model developed by
NIST, with a command-line driver and a browser interface compiled to
WebAssembly.

RustEvap reads the same input files as EVAP-COND (`.dat` coil, `.opc`
operating point, `evset.txt` settings, `.evp` refrigerant tables) and
reproduces its results: per-tube refrigerant and air states, circuit flow
split, capacities, pressure drops and outlet conditions.

## Features

- **Tube-by-tube model**: per-tube air state and mass transfer, wet and frosted
  surfaces, row-by-row air network, return bends, circuit flow redistribution
  until the circuit outlet pressures match.
- **All EVAP calculation options (1 to 8)**: outlet pressure or saturation
  temperature with superheat or outlet quality, imposed flow rate with inlet
  pressure or saturation temperature, minimum superheat per tube.
- **Coils**: up to five rows of different widths, branched circuits,
  multi-slab coils (experimental), plain / wavy / lanced / louver fins, smooth / grooved /
  micro-fin tubes, vertical air velocity profiles.
- **Refrigerants**: R32 (built in), R410A, R134a, R22, R1234yf, R404A, R407C,
  R454B, R452B, R507A, R513A, R152a and propane; other pure fluids can be
  added with `tools/gen_evp.py` (CoolProp).
- **Two-phase correlations**: Jung-Didion (EVAP default) or Kattan-Thome-Favrat.
- **Web interface**: coil editor with circuit drawing, operating point,
  variable sweeps on all cores, tube-by-tube maps and profiles, `.DAT` and
  `SI.RES` export. Everything runs locally in the browser.

## Accuracy

Validated against EVAP-COND 5.0 on a design of experiments of 330 cases
(fluids, geometries, circuits, air and refrigerant conditions):

| Comparison | Cases | Mean deviation on Q | 95th percentile |
|---|---:|---:|---:|
| Imposed inlet pressure and flow rate (option 5) | 252 | 0.04 % | 0.12 % |
| Full solve on outlet Tsat and superheat (option 3) | 253 | 0.10 % | 0.36 % |

The larger deviations of full solves come from a few ill-conditioned cases
where the superheat is very sensitive to the flow rate.

Below the lowest pressure of its tables EVAP calls REFPROP directly. The
port can use optional low-pressure tables instead (`data/fluids/<F>.low.evp`,
pure fluids only), generated locally from an EVAP-COND installation with
`tools/gen_low_tables.sh`. Only the R32 one is shipped (and embedded in
the web interface); without them a
solve that leaves the table stops with an error, as in one case of the
comparison above.

## Build

Requires a recent stable Rust toolchain.

```bash
cargo build --release
cargo test --release --workspace
```

## Command line

`run_evap` runs an EVAP-COND case directory containing `HX/EVAP.dat`,
`HX/EVAP.opc` and `HX/evset.txt` (an optional `TABLE/table.evp` selects the
refrigerant table, R32 by default):

```bash
./target/release/run_evap examples/evap-cond --no-write
./target/release/run_evap my_case          # writes my_case/Results/*.RES
```

It prints the capacities, flow rate, pressures and superheat, and writes
`Results/SI.RES`, `Results/EVAP.RES` (per-tube table) and `Results/BT.RES`
(English units) unless `--no-write` is given.

Environment switches:

- `FLUID=R410A` picks a table from `data/fluids/` when the case has no
  `TABLE/table.evp`;
- like EVAP, the coil is evaluated once per solver step, the circuit flows
  being rebalanced between passes; `FRACT2_OUTER=1` restores the former
  converged circuit flow redistribution (about 6 to 10 times slower).
  `BAL_FAST=1` (fast mode) now gives the same result as the default.

`examples/evap-cond/HX/` holds the sample coils and operating points shipped
with EVAP-COND (`EVAP1n` … `EVAP8n`, `EVAPtut`); copy one pair to
`EVAP.dat` / `EVAP.opc` to run it.

## Web interface

```bash
# needs the wasm32 target and wasm-bindgen-cli (same version as Cargo.lock)
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version 0.2.130 --locked

./build_web.sh --serve        # builds web/ and serves it on http://localhost:8080
```

`web/` is a static site (HTML, JavaScript modules, the WASM engine and the
fluid tables): it can be hosted anywhere. The `Pages` workflow publishes it on
GitHub Pages when run manually.

Tabs:

- **Coil**: geometry, fin and tube types, circuit editor and drawing,
  `.DAT` import and export.
- **Point**: one operating point in any calculation option, with capacities,
  pressures, air and refrigerant states per row, and the flow split per
  circuit.
- **Sweep**: varies one input over a range and plots the chosen outputs; runs
  in parallel Web Workers.
- **Tubes**: coil map coloured by any per-tube quantity, profiles along the
  circuits, tube table and CSV export.

## Repository layout

| Path | Content |
|---|---|
| `src/evap/` | Engine: tables, air and water properties, fins, sections, coil, solvers, case driver |
| `src/bin/run_evap.rs` | Command-line driver |
| `evap-wasm/` | JSON API and WebAssembly binding used by the web interface |
| `web/` | Browser interface |
| `data/fluids/` | Refrigerant property tables (`.evp`) |
| `examples/` | EVAP-COND sample cases, benchmark example |
| `tests/data/` | Coils and cases used by the tests |
| `tools/gen_evp.py` | Table generator for other pure fluids (CoolProp) |
| `tools/gen_low_tables.sh` | Low-pressure tables from NIST TableGen 2 (EVAP-COND install); R32 shipped |
| `Coil1.DAT` | Default coil of the web interface (3 rows × 30 tubes, 5 circuits) |

## License

RustEvap is licensed under the GNU Affero General Public License v3.0 or later
(see `LICENSE`).

It is derived from EVAP-COND 5.0, software developed by the National Institute
of Standards and Technology (NIST). RustEvap is not NIST software and is
neither affiliated with nor endorsed by NIST. The NIST notice, which also
covers the EVAP-COND data files redistributed here, is in `NOTICE-NIST.txt`.
