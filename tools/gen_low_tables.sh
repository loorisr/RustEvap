#!/bin/bash
# Generates the optional low-pressure extension tables
# data/fluids/<F>.low.evp, used by the port below the lowest pressure of
# the main table (where EVAP calls REFPROP). Only R32.low.evp is shipped
# with this repository.
#
# Requires NIST gen-table.exe and its FLUIDS/MIXTURES folders, installed
# with EVAP-COND ("TableGen 2"). Usage:
#   TABLEGEN=/path/to/"TableGen 2" tools/gen_low_tables.sh
# On Linux/macOS gen-table.exe runs under wine.
#
# Format of tableinfo.txt read by gen-table.exe:
#   name / ncomp / component file names WITH ".FLD" (without it the name
#   is cut to 3 characters: R1234YF -> R12) / fractions / P_low / P_high /
#   n_P / n_h / 0 (linear P) / 1 / 0 / 0 / 0
# With 250/1850/50/50 it reproduces data/fluids/R32.evp byte for byte.
# Mixtures regenerate their thermodynamic columns but not the transport
# ones (the ECS model needs NITROGEN.FLD, absent from FLUIDS): pure
# fluids only.
set -e
R=$(cd "$(dirname "$0")/.." && pwd)
SRC="${TABLEGEN:?set TABLEGEN to the TableGen 2 folder of EVAP-COND}"
case "$(uname -s)" in MINGW*|MSYS*|CYGWIN*) RUN="./gen-table.exe" ;; *) RUN="wine gen-table.exe" ;; esac
W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT
cp "$SRC/gen-table.exe" "$W/"; cp -r "$SRC/FLUIDS" "$SRC/MIXTURES" "$W/"
yes "" | head -50 > "$W/enter.txt"
# 0.2-1.2 pmin on 61 pressure levels (step pmin/60: pmin is a node, as in
# the main table) and 60 enthalpy levels.
# file  FLD  pmin(main table, kPa)
while read -r F FLD PMIN; do
  LP=$(awk "BEGIN{print 0.2*$PMIN}"); HP=$(awk "BEGIN{print 1.2*$PMIN}")
  rm -f "$W/LOW.txt"
  printf "LOW\n1\n%s.FLD\n1.0\n%s\n%s\n61\n60\n0\n1\n0\n0\n0\n" "$FLD" "$LP" "$HP" > "$W/tableinfo.txt"
  # gen-table.exe waits for Enter key presses on a terminal.
  (cd "$W" && timeout 600 script -qfc "$RUN < enter.txt" /dev/null < /dev/null >/dev/null 2>&1 || true)
  [ -s "$W/LOW.txt" ] || { echo "$F: generation failed" >&2; continue; }
  { echo "$F.ev"; echo "$F"; tail -n +2 "$W/LOW.txt"; } > "$R/data/fluids/$F.low.evp"
  echo "$F: $LP..$HP kPa"
done <<EOT
R32 R32 250
R22 R22 150
R134a R134A 75
R1234yf R1234YF 90
Propane PROPANE 150
R152a R152A 70
EOT
