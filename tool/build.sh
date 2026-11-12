#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
g++ -static-libstdc++ -static-libgcc -O3 -std=c++17 -o features features.cpp
