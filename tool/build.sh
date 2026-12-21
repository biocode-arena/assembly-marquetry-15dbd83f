#!/usr/bin/env bash
# Compile the assembler into bin/ next to this script. Needs only a C++17 compiler.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ -z "${CXX:-}" ]; then
  if [ -x /opt/nbb-agent-env/bin/g++ ]; then CXX=/opt/nbb-agent-env/bin/g++
  elif command -v g++ >/dev/null 2>&1; then CXX=g++
  elif command -v c++ >/dev/null 2>&1; then CXX=c++
  else echo "build.sh: no C++ compiler found" >&2; exit 1; fi
fi
mkdir -p "$here/bin"
flags=(-std=c++17 -O3 -march=x86-64-v2 -pthread)
# Static runtime libraries keep the binary independent of the compiler prefix.
"$CXX" "${flags[@]}" -static-libstdc++ -static-libgcc -o "$here/bin/marquetry.tmp" "$here"/src/*.cpp \
  || "$CXX" -std=c++17 -O3 -pthread -o "$here/bin/marquetry.tmp" "$here"/src/*.cpp
mv -f "$here/bin/marquetry.tmp" "$here/bin/marquetry"
