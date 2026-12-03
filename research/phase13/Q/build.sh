#!/bin/sh
set -eu
cd "$(dirname "$0")"
for f in signed_runner reference_runner floor_fast roots; do
    g++ -O3 -std=c++17 "$f.cpp" -lgmpxx -lgmp -o "$f"
done
python3 verify.py
