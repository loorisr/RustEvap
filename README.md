# RustEvap

A Rust port of the **EVAP-COND 5.0** tube-by-tube evaporator and condenser
models developed by NIST, with command-line drivers and a browser interface
compiled to WebAssembly.

RustEvap reads the same input files as EVAP-COND (`.dat` coil, `.opc`
operating point, `evset.txt` / `cdset.txt` settings, `.evp` / `.cnd`
refrigerant tables) and reproduces its results: per-tube refrigerant and air
states, circuit flow split, capacities, pressure drops and outlet
conditions.

## Features

- **Tube-by-tube model**: per-tube air state and mass transfer, wet and frosted
  surfaces, row-by-row air network, return bends, circuit flow redistribution
  until the circuit outlet pressures match.
- **All EVAP calculation options (1 to 8)**: outlet pressure or saturation
  temperature with superheat or outlet quality, imposed flow rate with inlet
  pressure or saturation temperature, minimum superheat per tube.
- **Coils**: up to five rows of different widths, branched circuits,
  multi-slab coils (experimental), plain / wavy / lanced / louver fins, smooth and rifled (grooved)
  tubes (EVAP tube types 1 and 2; type 3, micro-fin with an explicit fin
  height and angle, is rejected: EVAP 5.0 does not read those parameters
  from the `.DAT`), vertical air velocity profiles.
- **Refrigerants**: R32 (built in), R410A, R134a, R22, R1234yf, R404A, R407C,
  R454B, R452B, R507A, R513A, R152a and propane; other pure fluids can be
  added with `tools/gen_evp.py` (CoolProp).
- **Two-phase correlations**: Jung-Didion (EVAP default) or Kattan-Thome-Favrat.
- **Condenser**: desuperheating, condensing and subcooled sections per tube,
  merging circuits with the inlet flows split so that branches meet at the
  same pressure, EVAP-COND options 11 (inlet pressure and temperature) and 12
  (inlet saturation temperature and superheat), optional flow iteration on a
  target subcooling; Traviss, Shah (default) or Thome - El Hajal - Cavallini
  condensation correlations.
- **Air-side pressure drop** (evaporator and condenser): a
  RustEvap addition, not ported from EVAP-COND, which does not compute it
  (see [below](#air-side-pressure-drop)).
- **Web interface**: coil editor with circuit drawing, evaporator and
  condenser operating points, variable sweeps on all cores, tube-by-tube maps
  and profiles, `.DAT` and `SI.RES` export. Everything runs locally in the browser.

## Accuracy

Validated against EVAP-COND 5.0 on a design of experiments of 330 cases
(fluids, geometries, circuits, air and refrigerant conditions):

| Comparison | Cases | Mean deviation on Q | 95th percentile |
|---|---:|---:|---:|
| Imposed inlet pressure and flow rate (option 5) | 252 | 0.04 % | 0.12 % |
| Full solve on outlet Tsat and superheat (option 3) | 253 | 0.10 % | 0.36 % |

The larger deviations of full solves come from a few ill-conditioned cases
where the superheat is very sensitive to the flow rate.

The condenser was compared with EVAP-COND 5.0 on a 212-case design (17
fluids, geometries, correlations and settings), 192 of them comparable, all
within 1 %: mean deviation on Q 0.03 % at EVAP-COND's refrigerant flow (max
0.19 %), 0.02 % with the flow iterated on the subcooling (max 0.58 %), 0.03 %
on Δp (max 0.82 %).

For the blends without a built-in equation of state, EVAP and EVAP-COND take
the heat capacities of the liquid and vapor phases from REFPROP at the phase
compositions. The port does the same when it finds the REFPROP fluid files of
an EVAP-COND installation (`FLUIDS/*.FLD` and `HMX.BNC`, not shipped here):
in a `FLUIDS/` folder next to the case's `TABLE/` folder, in the folder named
by `$EVAP_FLUIDS`, or in `FLUIDS/` at the crate root. The comparison above
uses them; without them the bulk properties are used (R454B test case:
flow +0.5 % instead of −0.3 %).

Below the lowest pressure of its tables EVAP calls REFPROP directly. The
port can use optional low-pressure tables instead (`data/fluids/<F>.low.evp`,
pure fluids only), generated locally from an EVAP-COND installation with
`tools/gen_low_tables.sh`. Tables are shipped for R32 (also embedded in
the web interface), R22, R134a, R1234yf, R152a and Propane; without one a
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

The input files may also sit at the case root instead of `HX/`, and their
names are matched without regard to case (`EVAP.DAT`). Unknown options are
rejected. Input values are checked (relative humidity as a fraction 0–1,
positive pressures and dimensions...) before the solve.

The shipped tables are looked up in `$RUSTEVAP_DATA`, then in `data/fluids/`
next to the executable or up to three levels above it, in the current
directory, and finally in the source tree the binary was built from, so the
binaries work from any directory.

Environment switches:

- `FLUID=R410A` picks a table from `data/fluids/` when the case has no
  `TABLE/table.evp`;
- the other variables the engine reads are diagnostics, and many of them
  change the model (the full list is `rustevap::evap::knobs::KNOWN`). When
  any of them is set, `run_evap` and `run_cond` print a warning naming it,
  and `SI.RES` ends with the same warning;
- like EVAP, the coil is evaluated once per solver step, the circuit flows
  being rebalanced between passes; `FLOW_SPLIT_OUTER=1` restores the former
  converged circuit flow redistribution (about 6 to 10 times slower).
  `BAL_FAST=1` (fast mode) now gives the same result as the default.

Options 1, 3 and 8 (outlet superheat imposed) follow EVAP's own iteration,
which does not always converge, mostly on cold points or long circuits.
`run_evap` then reports the state it stops on, with a warning, as EVAP does.
The web interface goes further: it solves the point again with a bracketed
search on the flow (solver "Bisection", which can also be chosen directly for
options 1 and 3), and says so. Options 2 and 4 (outlet quality imposed) use
this search everywhere, `run_evap` included. When there is no solution, the
message tells why: the pressure drop limits the flow before the outlet reaches
its target, or the outlet temperature asked for is above the air temperature.

The latent heat is EVAP's overall balance, which can drift from the sum of the
rows on a dry coil or with a very low air flow. `run_evap` and the web
interface print a warning when it makes no sense (below -3 % or above 103 % of
the capacity); the web interface also notes a gap above 5 % of the capacity
between the two accounts.

`examples/evap-cond/HX/` holds the sample coils and operating points shipped
with EVAP-COND (`EVAP1n` … `EVAP8n`, `EVAPtut`, `COND11n`, `COND12n`); copy
one pair to `EVAP.dat` / `EVAP.opc` (or `COND.dat` / `COND.opc`) to run it.

`run_cond` runs a condenser case directory containing `HX/COND.dat`,
`HX/COND.opc` and `HX/cdset.txt` (an optional `TABLE/TABLE.CND` selects the
refrigerant table; otherwise `data/fluids/<FLUID>.cnd`, R32 by default):

```bash
./target/release/run_cond examples/evap-cond --no-write
./target/release/run_cond my_case          # writes my_case/Results/COND_SI.RES
FLUID=R410A ./target/release/run_cond my_case
TUBES=1 ./target/release/run_cond my_case   # also prints the state of every tube
```

It prints the refrigerant flow, heat rejected, inlet and outlet states,
subcooling, air temperature after each row and the flow of each inlet
branch, and writes the summary to `Results/COND_SI.RES` unless `--no-write` is
given (not to `SI.RES`, which `run_evap` writes: a case may hold both coils).

When the flow is iterated on the subcooling and EVAP-COND's iteration leaves
the property table (start flow too high for the coil), the exact flow search
takes over, and the result says so. With a fixed flow, a flow beyond what the
pressure drop allows remains an error.

The condenser reads the `.dat` "next tube" table in the other direction from
the evaporator, as EVAP-COND does: its refrigerant inlets are the tubes no
other tube points to, and several tubes may lead to the same tube (merging
circuits).

## Web interface

```bash
# needs the wasm32 target and wasm-bindgen-cli (same version as Cargo.lock)
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version 0.2.130 --locked

./build_web.sh --serve        # builds web/ and serves it on http://localhost:8080
```

`web/` is a static site (HTML, JavaScript modules, the WASM engine and the
fluid tables): it can be hosted anywhere. The `Pages` workflow publishes it on
GitHub Pages on every push to `main` that changes the site, the engine or the
fluid tables (it can also be run by hand from the Actions tab).

Tabs:

- **Coil**: geometry, fin and tube types, circuit editor and drawing,
  `.DAT` import and export. Split circuits (one evaporator inlet feeding
  several outlets, i.e. merging branches for the condenser) are accepted:
  in the text list a shared upstream tube is repeated in each circuit. The
  flow direction is shown for both heat exchangers.
- **Point**: one operating point, with an Evaporator / Condenser switch.
  Evaporator: any calculation option, with capacities, pressures, air and
  refrigerant states per row, and the flow split per circuit.
  Condenser: the coil of the Coil tab run as a condenser (options 11 and
  12, subcooling iteration, condensation correlation, any shipped fluid),
  with heat rejected, outlet state (subcooled, two-phase or superheated
  vapor), refrigerant and air states per row, flow split per inlet circuit,
  `SI.RES`-style and JSON export; tube-by-tube detail in the Tubes tab. The
  subcooling iteration is EVAP-COND's by default; the "exact subcooling"
  option searches the flow until the target is met.
  Besides EVAP-COND's two options (11: inlet pressure and temperature;
  12: inlet Tsat and superheat), the interface adds two options with no
  EVAP-COND equivalent, inlet as option 12 and the flow solved: 13 imposes
  the heat rejected, 14 the outlet saturation temperature (i.e. the
  refrigerant pressure drop).
  Both sides share the air flow adjustment switch (off by default) and the
  default atmospheric pressure (1013.25 hPa). As measured on EVAP-COND, the
  evaporator applies a constant factor 0.9786 to the air flow whatever the air
  temperature and pressure, and the condenser keeps the per-tube air flows
  uncorrected, so the switch does not change the condenser result
  (`COND_AIR_CORR=1` applies the `(P/101.325 · 299.82/T)^0.64` law to them). An error caused by a state leaving the property
  table is reported with the table's range. As in EVAP-COND, the refrigerant enters at the tubes shown as
  circuit outlets in the Coil tab. Coils with merging circuits (imported
  from a condenser `.dat`) are accepted by the condenser only.
- **Sweep**: varies one input over a range and plots the chosen outputs, for
  any evaporator option or condenser option (11 to 14); runs in parallel Web
  Workers. Clicking a point opens it in the Point tab.
- **Tubes**: coil map coloured by any per-tube quantity, profiles along the
  circuits, tube table and CSV export, for the evaporator or the condenser
  (whichever is selected in the Point tab).

## Air-side pressure drop

**Not ported from EVAP-COND.** EVAP-COND does not compute the air pressure
drop: this is a RustEvap addition, with no EVAP-COND reference to compare it
with. It is a post-processing of the converged air states, so no other
result changes. It is printed by `run_evap` and `run_cond`, written at the end
of `SI.RES`, and shown by the web interface (Point tab, row table, Sweep
quantity, with a fan power estimate $`\dot V \, \Delta P / \eta`$ at
$`\eta = 50\,\%`$).

### Equation

Row by row, Kays & London without entrance / exit coefficients (the form used
to reduce the friction data):

```math
\Delta P = \frac{G^2}{2} \left[ (1 + \sigma^2) \left( \frac{1}{\rho_{out}} - \frac{1}{\rho_{in}} \right) + \frac{1}{\rho_m} \left( f \, \frac{A_{row}}{A_c} + k \right) \right]
```

The friction factor $`f`$ depends on the fin type and on the state of the row;
$`k`$ is a tube-bank term, zero except for dry louver fins. Wet wavy rows have
their friction term multiplied by 1.6.

| Fin type | Dry row | Wet row |
|---|---|---|
| Plain | [Wang, Chi & Chang 2000](#plain-fins) | [Wang, Hsieh & Lin 1997](#plain-fins) |
| Wavy | [Wang et al. 1997](#wavy-fins) | [dry × 1.6, Kim 2021](#wavy-fins) |
| Lanced (slit) | none | [Wang, Lee, Sheu & Chang 2001](#lanced-slit-fins) |
| Louver | [Wang, Chen & Jang 1996](#louver-fins) | [Ma et al. 2007](#louver-fins) |

**Frosted rows** use the dry law on a passage narrowed by the layer
$`\delta`$ computed by the model for the row: fin gap
$`F_p - t_f - 2\delta`$, collar $`D_c + 2\delta`$. The frost state is the
model's quasi-steady thickness, not a running time.

<details>
<summary><b>Notation</b></summary>

| Symbol | Meaning |
|---|---|
| $`G`$ | Air mass velocity in the minimum free flow area, $`\dot m_{air} / A_c`$ |
| $`A_c`$ | Minimum free flow area, $`(P_t - D_c) \, L \, (1 - t_f / F_p)`$ per tube |
| $`\sigma`$ | $`A_c`$ / frontal area |
| $`\rho_{in}, \rho_{out}, \rho_m`$ | Humid-air density at the row inlet, outlet, and mean ($`1/\rho_m`$ is the mean of $`1/\rho`$) |
| $`A_{row}`$ | Air-side area of the row |
| $`A_o / A_t`$ | Total area / bare tube area between the fins |
| $`\mathrm{Re}`$ | Reynolds number on the collar diameter $`D_c`$, as in the EVAP fin correlations |
| $`D_c`$ | Collar diameter, $`D_o + 2 t_f`$ |
| $`P_t, P_l`$ | Transverse and longitudinal tube pitches |
| $`F_p, t_f`$ | Fin pitch, fin thickness |
| $`s`$ | Fin gap, $`F_p - t_f`$ |
| $`N`$ | Number of rows |

The Reynolds number on the hydraulic diameter,
$`D_h = 4 A_c P_l / A_{row}`$, is also reported per row (`re_dh`, web row
table).

</details>

### Plain fins

**Dry**: Wang, Chi & Chang (2000), checked against Kim, Youn & Webb (1999)
(within 12 %, Re 500–8000).

```math
f = 0.0267 \; \mathrm{Re}^{F_1} \left( \frac{P_t}{P_l} \right)^{F_2} \left( \frac{F_p}{D_c} \right)^{F_3}
```

```math
\begin{aligned}
F_1 &= -0.764 + 0.739 \, \frac{P_t}{P_l} + 0.177 \, \frac{F_p}{D_c} - \frac{0.00758}{N} \\
F_2 &= -15.689 + \frac{64.021}{\ln \mathrm{Re}} \\
F_3 &= 1.696 - \frac{15.695}{\ln \mathrm{Re}}
\end{aligned}
```

**Wet**: Wang, Hsieh & Lin (1997), not below the dry $`f`$; tested for 2–6
rows, $`F_p`$ 1.82–3.2 mm.

```math
f = 28.209 \; \mathrm{Re}^{-0.5653} \, N^{-0.1026} \left( \frac{F_p}{D_c} \right)^{-1.3405} \left( \frac{A_o}{A_t} \right)^{-1.3343}
```

### Wavy fins

**Dry**: Wang et al. (1997), Exp. Thermal Fluid Sci. 14; no validity range
given.

```math
f = 16.67 \; N^{0.098} \left( \frac{A_t}{A_o} \right)^{0.096} \left( \ln \mathrm{Re} \right)^{-2.64}
```

**Wet**: dry friction × 1.6, the wet / dry ratio measured by Kim (2021) on
12.7 mm tubes (1.56–1.64). No complete wet correlation was found.

### Lanced (slit) fins

**Dry or frosted**: no correlation. The pressure drop is not available unless
a plain-fin law is forced or an adjustment is given (see
[Options](#options)).

**Wet**: Wang, Lee, Sheu & Chang (2001).

```math
f = 0.501 \; \mathrm{Re}^{f_1} \left( \frac{s}{D_c} \right)^{f_2} \left( \frac{P_t}{P_l} \right)^{-1.1858} N^{0.06} \left( \frac{w_s}{h_s} \right)^{-0.07162}
```

```math
\begin{aligned}
f_1 &= -0.3021 + \frac{3.2065}{\sqrt{\mathrm{Re}}} + 0.0844 \, \frac{\ln (1 + 2\Gamma/\mu)}{1 + 2\Gamma/\mu} \\
f_2 &= -0.2756 - 0.0044 \, \ln \mathrm{Re} - 0.0013 \, \frac{s}{D_c}
\end{aligned}
```

$`w_s / h_s`$ is the slit width / height of the EVAP lanced fin
(2.2 / 0.99 mm), $`\Gamma`$ the condensate of one fin per unit of depth and
$`\mu`$ the viscosity of water (small effect).

### Louver fins

**Dry**: Wang, Chen & Jang (1996, convex louvers), plus a staggered tube-bank
term. Tested on $`D_o`$ 10 mm, $`P_t`$ 25.4 mm, $`P_l`$ 19 mm,
$`F_p`$ 1.3–2.5 mm, 2–4 rows: another louver geometry is an extrapolation
(warning).

```math
f =
\begin{cases}
0.02083 \left( \dfrac{A_o}{A_t} \right)^{4.75} \left( \dfrac{F_p}{D_c} \right)^{4.14} \mathrm{Re}^{-0.637} & \mathrm{Re} < 1000 \\[2ex]
2.486 \left( \dfrac{A_o}{A_t} \right)^{-0.06} \left( \dfrac{F_p}{D_c} \right)^{-0.0798} \mathrm{Re}^{-0.461} & \mathrm{Re} \ge 1000
\end{cases}
```

```math
k = \max \left( 0, \; \frac{2.17}{(P_t / D_c)^{1.08}} - \frac{0.174 \, \ln \mathrm{Re}}{(P_t / D_c)^{1.24}} \right)
```

**Wet**: Ma, Ding, Zhang & Wang (2007), relative humidity taken at 60 %
(negligible effect).

```math
f = 5.5335 \; \mathrm{Re}^{-0.5581} \left( \frac{s}{D_c} \right)^{-0.313} \left( \frac{P_t}{P_l} \right)^{0.3379} \mathrm{RH}^{0.0045} \, N^{-0.1844}
```

### Options

**Dry law.** A plain-fin law, Wang 2000 or Gray & Webb (1986) (which gives an
$`f`$ 8 to 26 % lower), can be forced for any fin type. Wet rows keep the law
of their fin type.

**Adjustment** of the friction factor:

```math
f_{adj} = f \, c_f \left( \frac{\mathrm{Re}}{1000} \right)^{n_f}
```

It is applied to the wet rows too, except when the dry law is a plain-fin law
used for another fin type (it then corrects that law).

**Where to set them.** `run_evap` / `run_cond` `--air-f=auto|wang2000|graywebb1986`
and `--f-adj=C,N`; WASM request `air_f_corr`, `air_f_c`, `air_f_n`; web Point
form (also used by the Sweep).

### Reliability of the wet laws

They are fitted on the dry geometry, so the film thickness is not used. They
are taken from papers that reproduce them (Min et al. 2004; Kim 2015, 2016),
not from the originals, and the wavy ratio from an abstract. RMS error on
Kim's coils: 15–17 % (louver), 22–42 % (lanced).

## Repository layout

| Path | Content |
|---|---|
| `src/evap/` | Evaporator engine: tables, air and water properties, fins, sections, coil, solvers, case driver |
| `src/evap/air_dp.rs` | Air-side pressure drop (not in EVAP-COND), evaporator and condenser |
| `src/cond/` | Condenser engine: sections, condensation correlations, refrigerant network, case driver |
| `src/bin/run_evap.rs`, `src/bin/run_cond.rs` | Command-line drivers |
| `evap-wasm/` | JSON API and WebAssembly binding used by the web interface |
| `web/` | Browser interface |
| `data/fluids/` | Refrigerant property tables (`.evp` evaporating, `.cnd` condensing) |
| `examples/` | EVAP-COND sample cases, benchmark example |
| `tests/data/` | Coils and cases used by the tests |
| `tools/gen_evp.py` | Table generator for other pure fluids (CoolProp) |
| `tools/gen_low_tables.sh` | Low-pressure tables from NIST TableGen 2 (EVAP-COND install); six pure fluids shipped |
| `Coil1.DAT` | Default coil of the web interface (3 rows × 30 tubes, 5 circuits) |

## License

RustEvap is licensed under the GNU Affero General Public License v3.0 or later
(see `LICENSE`).

It is derived from EVAP-COND 5.0, software developed by the National Institute
of Standards and Technology (NIST). RustEvap is not NIST software and is
neither affiliated with nor endorsed by NIST. The NIST notice, which also
covers the EVAP-COND data files redistributed here, is in `NOTICE-NIST.txt`.
