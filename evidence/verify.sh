#!/bin/sh
# Version 1. Run sequentially. See README.md for scope and inputs.
set -eu
umask 077
test "$#" = 3 || test "$#" = 4 || test "$#" = 5 || {
    echo 'sh verify.sh ABSOLUTE_PYTHON NEW_OUTPUT manuscript.tex [PERMINOV [HKS.tgz]]' >&2
    exit 2
}
py=$1
mkdir "$2"
out=$(CDPATH='' cd -- "$2" && pwd)
here=$(CDPATH='' cd -- "$(dirname "$0")" && pwd)
export PYTHONDONTWRITEBYTECODE=1 PYTHON_JIT=0 TMPDIR="$out" TMP="$out" TEMP="$out"
export XDG_CACHE_HOME="$out/cache" CLANG_MODULE_CACHE_PATH="$out/clang"
cxx=${CXX:-clang++}
"$py" -IB -c 'import sys;assert __debug__ and sys.version_info>=(3,15); print(sys.version, "GIL",sys._is_gil_enabled(),"JIT",sys._jit.is_enabled())' >"$out/runtime.txt"
"$py" -IB "$here/crossing/verify.py" >"$out/crossing.json"
"$py" -IB "$here/printed.py" "$3" >"$out/printed.json"
"$py" -IB "$here/local_graphs.py" >"$out/local_graphs.json"
"$py" -IB "$here/moves.py" >"$out/moves.json"
"$py" -IB "$here/details.py" >"$out/details.txt"
echo 'PASS. Printed example, alignment and small graph checks.'
if test "$#" -ge 4; then
    "$py" -IB "$here/nine_presentations.py" "$4" >"$out/nine.txt"
    "$py" -IB "$here/second_example.py" "$4" >"$out/second.txt"
    "$py" -IB "$here/second_alignment.py" "$4" >"$out/alignment.txt"
    "$py" -IB "$here/maps.py" "$4" "$3" >"$out/maps.json"
    "$py" -IB "$here/displays.py" --direct "$3" "$4" > "$out/direct.json"
    echo 'PASS. Twenty signed exchanges, nine appendix maps and second example.'
    "$py" -IB "$here/originals.py" "$4" "$out" >"$out/inputs.txt"
    "$cxx" --version >"$out/compiler.txt"
    "$cxx" -O2 -Wall -Wextra -std=c++20 "$here/rebuild.cpp" -o "$out/rebuild"
    "$cxx" -O2 -Wall -Wextra -std=c++20 "$here/scan.cpp" -o "$out/scan"
    "$out/rebuild" "$out" >"$out/rebuild.txt"
    "$out/scan" "$out/vertices.bin" "$out/exceptions.txt" >"$out/scan.txt"
    "$py" -IB "$here/closure.py" "$out" >"$out/closure.json"
    "$py" -IB "$here/bridge.py" "$4" "$3" "$out" >"$out/bridge.txt"
    echo 'PASS. Original sources, full flip closure, all four-sets and crossings.'
    "$py" -IB "$here/donors.py" "$4" "$out" >"$out/donors.json"
    echo 'PASS. Ternary donor coverage.'
fi
if test "$#" -eq 5; then
    "$py" -IB "$here/five.py" "$5" >"$out/five.txt"
    echo 'PASS. Five-flip example.'
fi

mode=small
if test "$#" -ge 4; then mode=full; fi
if test "$#" -eq 5; then
    "$py" -IB "$here/displays.py" "$3" "$out" "$mode" "$5" > "$out/displays.txt"
else
    "$py" -IB "$here/displays.py" "$3" "$out" "$mode" > "$out/displays.txt"
fi
cat "$out/displays.txt"
