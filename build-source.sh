#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
b=${1:-"$here/build"}
cmake -S "$here/src" -B "$b" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O1 -DNDEBUG" -DENABLE_MPI=ON -DENABLE_ELPA=ON -DENABLE_OPENMP=ON -DENABLE_LIBXC=ON -DENABLE_LCAO=ON -DENABLE_LIBRI=OFF -DENABLE_DFTD4=OFF -DBUILD_TESTING=OFF -DLibxc_DIR="$here/share/cmake/Libxc" -DCMAKE_BUILD_RPATH_USE_ORIGIN=ON
cmake --build "$b" -j "${JOBS:-4}" --target abacus_basic_para
echo "ABACUS_EXE=$(realpath "$b/abacus_basic_para")"
gcc -std=gnu11 -O2 -fopenmp "$here/scheme_b.c" -o "$b/scheme_b" -lfftw3 -lopenblas -lm
echo "SCHEME_B=$(realpath "$b/scheme_b")"
