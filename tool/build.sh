#!/bin/sh
set -eu
cd "$(dirname "$0")"
target=./.strandloom-build.$$
trap 'rm -f "$target"' EXIT
g++ -std=c++17 -O3 -DNDEBUG -pthread -Wall -Wextra -Wpedantic caller.cpp -o "$target"
mv -f "$target" strandloom
