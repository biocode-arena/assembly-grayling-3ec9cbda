#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
g++ -O3 -DNDEBUG -std=c++17 -Wall -Wextra -pedantic -pthread assembler.cpp -o build/grayling
