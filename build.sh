#!/bin/bash
# Compile every C++ program next to its source.  usage: ./build.sh   (or CXX=clang++ ./build.sh)
# The programs need a C++17 compiler (they build without warnings under g++ 13 and clang 18 with -Wall -Wextra);
# A3_presentation/region.cpp uses carry-less multiplication (x86-64 with PCLMUL).
set -e
cd "$(dirname "$0")"
for src in $(find . -name "*.cpp" | sort); do
  out="${src%.cpp}"
  flags="-O2 -std=c++17 -Wall -Wextra"
  case "$src" in */region.cpp) flags="$flags -mpclmul -msse4.1";; esac
  echo "${CXX:-g++} $flags -o $out $src"
  ${CXX:-g++} $flags -o "$out" "$src"
done
mkdir -p data
