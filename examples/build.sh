#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
printf '%s  %s\n' 16d24cc143632b9990a3fbe062e2858d5dd9599a0f369dc02a40c2a76036f931 vendor/cadical.tar.gz | sha256sum -c -
mkdir -p build
D=build/cadical-rel-2.2.1
if [ ! -s "$D/build/libcadical.a" ]; then
 tar -xzf vendor/cadical.tar.gz -C build
 (cd "$D"; CXXFLAGS="-O3 -std=c++17 -fPIC" ./configure -fPIC; make -C build build.hpp
  sed -i -e '/^#define IDENTIFIER /d' -e 's/^#define DATE .*/#define DATE "SB1 build, timestamp suppressed"/' build/build.hpp
  make -C build -o build.hpp -j5 libcadical.a)
fi
cmp "$D/LICENSE" vendor/CaDiCaL_LICENSE.txt
g++ -std=c++17 -O3 -fPIC -shared code/duel.cpp -I"$D/src" "$D/build/libcadical.a" -lgmpxx -lgmp -pthread -o code/duel.so
g++ -std=c++17 -O3 -fPIC -shared code/localcheck.cpp -o code/localcheck.so
g++ -std=c++17 -O3 -fPIC -shared reference/duel.cpp -lgmpxx -lgmp -o build/legacy.so
if [ -f tests/primitives.cpp ]; then
 g++ -std=c++17 -O3 -I"$D/src" tests/primitives.cpp "$D/build/libcadical.a" -lgmpxx -lgmp -pthread -o build/primitives
fi
