#!/bin/sh
# Проверка формул и порядков сходимости обычным компилятором C++.
set -eu
ROOT=$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)
cd "$ROOT"
g++ -O2 -std=c++17 -Wall -Wextra -o /tmp/integrals_test cpp/test_main.cpp
/tmp/integrals_test
rm -f /tmp/integrals_test
