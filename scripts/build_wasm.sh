#!/bin/sh
# Сборка вычислительного ядра C++ в один JS-модуль WebAssembly.
set -eu
ROOT=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
cd "$ROOT"

if ! command -v em++ >/dev/null 2>&1; then
  echo "Не найден компилятор em++."
  echo "Установите Emscripten SDK и выполните: source emsdk_env.sh"
  echo "Инструкция: https://emscripten.org/docs/getting_started/downloads.html"
  exit 1
fi

em++ cpp/wasm_api.cpp -O3 -std=c++17 \
  -s MODULARIZE=1 \
  -s EXPORT_ES6=1 \
  -s EXPORT_NAME=createIntegrateModule \
  -s ENVIRONMENT=web,worker,node \
  -s ALLOW_MEMORY_GROWTH=1 \
  -s SINGLE_FILE=1 \
  -s EXPORTED_FUNCTIONS='["_exact_value","_quad_integrate","_mc_batch","_loglog_fit","_malloc","_free"]' \
  -s EXPORTED_RUNTIME_METHODS='["getValue","setValue"]' \
  -o web/wasm/integrate.js

echo "Готово: web/wasm/integrate.js"
