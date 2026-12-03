#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -std=c++17 runner.cpp -lgmpxx -lgmp -o runner
g++ -O3 -std=c++17 roots.cpp -lgmpxx -lgmp -o roots
python3 -u verify.py base
python3 -u verify.py stream
