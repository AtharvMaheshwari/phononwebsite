#!/bin/sh
# Rebuild spglib for the browser: src/spglib.wasm + its Emscripten ES-module
# glue src/spglib.js (default export `spglibFactory`, used by src/symmetry.js).
#
#   npm run build:wasm        (or: sh scripts/build-spglib-wasm.sh)
#
# Needs Emscripten (emcc). If emcc is not on PATH, ~/emsdk/emsdk_env.sh is
# sourced when present. Install emsdk with:
#   git clone https://github.com/emscripten-core/emsdk ~/emsdk
#   cd ~/emsdk && ./emsdk install latest && ./emsdk activate latest
#
# Sources: wasm/spglib_wrapper.c (the exported get_symmetry* functions) and
# the vendored spglib C sources in wasm/spglib/. The interface the loader
# relies on: Module._malloc/_free, Module.HEAP32/HEAPF64, Module.ccall/cwrap,
# and the C functions get_symmetry, get_symmetry_error_code and
# get_symmetry_error_message.
set -eu

ROOT="$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

# Locate emcc, falling back to a local emsdk installation.
if ! command -v emcc >/dev/null 2>&1; then
  EMSDK_DIR="${EMSDK:-$HOME/emsdk}"
  if [ -f "$EMSDK_DIR/emsdk_env.sh" ]; then
    # Under a plain POSIX sh, emsdk_env.sh can only find itself when sourced
    # from inside the emsdk directory. It prints its setup; keep it quiet.
    cd "$EMSDK_DIR"
    . ./emsdk_env.sh >/dev/null 2>&1 || true
    cd "$ROOT"
  fi
fi
if ! command -v emcc >/dev/null 2>&1; then
  echo "error: emcc not found. Install emsdk (see the top of $0)." >&2
  exit 1
fi
echo "Using $(emcc --version | head -n 1)"

# -O3                     optimised code; also minifies import/export names
# MODULARIZE + EXPORT_ES6 an ES module whose default export is an async
#                         factory, named spglibFactory (import in symmetry.js)
# ALLOW_MEMORY_GROWTH     large supercells may need more than the initial 16 MiB
# EXPORTED_FUNCTIONS      C entry points called from JS (+ malloc/free)
# EXPORTED_RUNTIME_METHODS  ccall/cwrap and the heap views used by symmetry.js
# The .wasm is written next to the .js; the glue finds it with
# new URL('spglib.wasm', import.meta.url) (build scripts copy it to build/).
emcc wasm/spglib_wrapper.c wasm/spglib/*.c \
  -Iwasm/spglib \
  -O3 \
  -sMODULARIZE=1 \
  -sEXPORT_ES6=1 \
  -sEXPORT_NAME=spglibFactory \
  -sALLOW_MEMORY_GROWTH=1 \
  -sEXPORTED_FUNCTIONS=_get_symmetry,_get_symmetry_error_code,_get_symmetry_error_message,_malloc,_free \
  -sEXPORTED_RUNTIME_METHODS=ccall,cwrap,HEAP32,HEAPF64 \
  -o src/spglib.js

# emcc marks the .wasm executable; keep it a plain data file in git
chmod 644 src/spglib.wasm

echo "Wrote src/spglib.js and src/spglib.wasm"
