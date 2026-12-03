#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -std=c++17 runner.cpp -lgmpxx -lgmp -o runner
g++ -O3 -std=c++17 roots.cpp -lgmpxx -lgmp -o roots
for mode in small boundary stream1 stream3 stream4 reject; do
  python3 -u verify.py "$mode"
done
python3 combine.py
