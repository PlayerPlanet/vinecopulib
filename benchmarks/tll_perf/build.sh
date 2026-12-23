#!/usr/bin/env bash
# Builds the tll benchmark and parity harness against a vinecopulib source tree,
# with the release flags of the pyvinecopulib x86-64 wheels
# (-O3 -DNDEBUG -march=x86-64-v3, i.e. CMake Release + PYVINECOPULIB_X86_64_V3).
#
# usage: build.sh <vinecopulib_root> <out_dir> [extra CXXFLAGS...]
#   env: CXX (default g++), EIGEN3_INCLUDE_DIR (default /usr/include/eigen3),
#        BOOST_INCLUDE_DIR (default /usr/include), WDM_INCLUDE_DIR (fetched
#        into <out_dir>/wdm when unset), ARCH_FLAGS (default -march=x86-64-v3)
set -euo pipefail
root=$(cd "$1" && pwd)
out=$2
shift 2
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"
out=$(cd "$out" && pwd)
CXX=${CXX:-g++}
EIGEN=${EIGEN3_INCLUDE_DIR:-/usr/include/eigen3}
BOOST=${BOOST_INCLUDE_DIR:-/usr/include}
ARCH_FLAGS=${ARCH_FLAGS:--march=x86-64-v3}
if [ -z "${WDM_INCLUDE_DIR:-}" ]; then
  if [ ! -d "$out/wdm" ]; then
    git clone -q --depth 1 https://github.com/tnagler/wdm "$out/wdm"
  fi
  WDM_INCLUDE_DIR="$out/wdm/include"
fi
flags=(-std=c++17 -O3 -DNDEBUG $ARCH_FLAGS -pthread
  -DBOOST_NO_AUTO_PTR -DBOOST_ALLOW_DEPRECATED_HEADERS
  -DBOOST_MATH_PROMOTE_DOUBLE_POLICY=false -DBOOST_ALL_NO_LIB
  -I"$root/include" -isystem "$EIGEN" -isystem "$WDM_INCLUDE_DIR")
# a system directory must not be passed as -isystem (breaks #include_next)
if [ "$BOOST" != /usr/include ]; then flags+=(-isystem "$BOOST"); fi
flags+=("$@")
pids=()
for prog in tll_bench tll_parity; do
  "$CXX" "${flags[@]}" "$here/$prog.cpp" -o "$out/$prog" &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done
echo "built $out/tll_bench $out/tll_parity with: $CXX ${flags[*]}"
