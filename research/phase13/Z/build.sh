#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -std=c++17 -O3 compiled.cpp -lgmpxx -lgmp -o compiled
