#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -std=c++17 specialized.cpp -lgmpxx -lgmp -o specialized
g++ -O3 -std=c++17 floor_fast.cpp -lgmpxx -lgmp -o floor_fast
python3 - <<'PY'
from compact import write
for w in (3,5,7,17,31,1279):write(w,f'add{w}.txt')
PY
