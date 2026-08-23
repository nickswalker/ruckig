#!/usr/bin/env bash
# Build all bughunt programs against the repo's existing libruckig build.
set -uo pipefail
cd "$(dirname "$0")/.."
mkdir -p bughunt/bin
shopt -s nullglob
for f in bughunt/w*.cpp bughunt/repro_*.cpp; do
  g++ -std=c++20 -O2 -Wall -Wextra -DWITH_CLOUD_CLIENT -Iinclude -Ithird_party \
     "$f" -Lbughunt/build -lruckig -Wl,-rpath,"$PWD/bughunt/build" \
     -o "bughunt/bin/$(basename "${f%.cpp}")" \
     || echo "SKIP (compile failed): $f"
done
echo "done"
