#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -O3 -std=c++17 euclid.cpp -lgmpxx -lgmp -o euclid
