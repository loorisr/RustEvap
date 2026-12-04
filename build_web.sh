#!/usr/bin/env bash
# Construit l'interface web : module WASM + tables de fluides dans web/.
# Usage : ./build_web.sh [--serve [PORT]]
set -euo pipefail
cd "$(dirname "$0")"

cargo build --target wasm32-unknown-unknown --release -p evap_wasm
wasm-bindgen --target web --no-typescript --out-dir web/pkg \
  target/wasm32-unknown-unknown/release/evap_wasm.wasm
if command -v wasm-opt >/dev/null; then
  wasm-opt -O3 web/pkg/evap_wasm_bg.wasm -o web/pkg/evap_wasm_bg.wasm
fi

# Tables de fluides chargées à la demande par l'interface (le R32 est intégré au WASM).
mkdir -p web/data/fluids
# Les tables basse pression (*.low.evp) ne sont pas chargées par l'interface ; celle du R32 est intégrée.
find data/fluids -name '*.evp' ! -name 'R32.evp' ! -name '*.low.evp' -exec cp {} web/data/fluids/ \;

echo "OK : web/ prêt ($(du -h web/pkg/evap_wasm_bg.wasm | cut -f1) de WASM)"

if [[ "${1:-}" == "--serve" ]]; then
  port="${2:-8080}"
  echo "http://localhost:$port"
  python3 -m http.server "$port" --directory web
fi
