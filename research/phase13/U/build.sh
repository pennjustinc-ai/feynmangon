#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -std=c++17 contract.cpp -lgmpxx -lgmp -o contract
g++ -O3 -std=c++17 euclid_reference.cpp -lgmpxx -lgmp -o euclid
python3 - <<'PY'
from compact import write
for w in (3,5,7,17,31,1279):write(w,f'add{w}.txt')
PY
