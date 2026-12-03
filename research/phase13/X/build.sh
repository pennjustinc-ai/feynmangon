#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -std=c++17 restricted.cpp -lgmpxx -lgmp -o restricted
python3 - <<'PY'
from compact import write
for w in (3,5,7,17,31,1279):write(w,f'add{w}.txt')
PY
