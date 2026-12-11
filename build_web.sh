#!/usr/bin/env bash
# Builds the web interface: WASM module + fluid tables in web/.
# Usage: ./build_web.sh [--serve [PORT]]
set -euo pipefail
cd "$(dirname "$0")"

cargo build --target wasm32-unknown-unknown --release -p evap_wasm
wasm-bindgen --target web --no-typescript --out-dir web/pkg \
  target/wasm32-unknown-unknown/release/evap_wasm.wasm
if command -v wasm-opt >/dev/null; then
  wasm-opt -O3 web/pkg/evap_wasm_bg.wasm -o web/pkg/evap_wasm_bg.wasm
fi

# Fluid tables loaded on demand by the interface (the R32 evaporating table
# is embedded in the WASM module), with their low-pressure extensions
# (*.low.evp), as the command line uses them; the R32 one is embedded.
mkdir -p web/data/fluids
find data/fluids -name '*.evp' ! -name 'R32.evp' ! -name 'R32.low.evp' -exec cp {} web/data/fluids/ \;
# Condensing tables (*.cnd), all loaded on demand by the Condenser tab.
find data/fluids -name '*.cnd' -exec cp {} web/data/fluids/ \;
# List of the low-pressure tables, so that the interface asks only for those
# that exist (the mixtures have none).
# The list is empty in a plain checkout: the extensions are generated
# (tools/gen_low_tables.sh), not committed.
( cd web/data/fluids && { ls *.low.evp 2>/dev/null || true; } | sed 's/\.low\.evp$//' |
  awk 'BEGIN{printf "["} {printf "%s\"%s\"", (NR>1?",":""), $0} END{print "]"}' ) > web/data/fluids/low.json

echo "OK: web/ ready ($(du -h web/pkg/evap_wasm_bg.wasm | cut -f1) of WASM)"

if [[ "${1:-}" == "--serve" ]]; then
  port="${2:-8080}"
  echo "http://localhost:$port"
  python3 -m http.server "$port" --directory web
fi
