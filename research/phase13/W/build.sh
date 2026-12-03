#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -std=c++17 generalized.cpp -lgmpxx -lgmp -o generalized
python3 - <<'PY'
from compact import write
for w in (3,5,7,17,31,1279):write(w,f'add{w}.txt')
PY
