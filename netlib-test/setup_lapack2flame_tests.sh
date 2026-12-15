#!/bin/sh
#
# setup_lapack2flame_tests.sh
#
# Prepares a netlib LAPACK test tree to be linked against libflame's
# LAPACK2FLAME interface.
#
# The netlib test makefiles require files named liblapack.a and libblas.a to
# exist and list liblapack.a on every link line. Rather than pointing them at
# the real libraries (which may be static or dynamic, or not files at all, as
# with -framework Accelerate), this script creates small placeholder archives.
# The real libflame and BLAS link line is supplied to the netlib makefiles
# through the BLASLIB make variable, which is linked after the test objects.
#
# Usage: setup_lapack2flame_tests.sh <netlib_lapack_dir> [c_compiler]
#

set -e

if [ $# -lt 1 ]; then
    echo "Usage: $0 <netlib_lapack_dir> [c_compiler]" >&2
    exit 1
fi

lapack_dir=$1
cc=${2:-cc}

tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT

# An archive member with a symbol, since some archivers reject empty archives.
printf 'int fla_netlib_placeholder;\n' > "$tmpdir/placeholder.c"
$cc -c "$tmpdir/placeholder.c" -o "$tmpdir/placeholder.o"

cd "$lapack_dir"
for lib in liblapack.a libblas.a; do
    rm -f "$lib"
    ar rc "$lib" "$tmpdir/placeholder.o"
    ranlib "$lib" 2>/dev/null || true
done
