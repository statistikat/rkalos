#!/bin/sh
# Check the R BLAS link under stock R without building the entire package.
set -eu
if test "$(uname -s)" != Darwin; then
    echo "Skipping macOS OpenMP checks on this platform."
    exit 0
fi
root=$(cd "$(dirname "$0")/.." && pwd)
R_HOME=$(R RHOME)
export R_HOME KALOS_BLAS_PROVIDER=r OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE
r="$R_HOME/bin/R"
if test ! -f "$R_HOME/lib/libomp.dylib"; then
    echo "Skipping macOS OpenMP checks because R has no bundled libomp."
    exit 0
fi
tmp=${TMPDIR:-/tmp}
work=$(mktemp -d "${tmp%/}/rkalos-omp.XXXXXX")
trap 'rm -rf "$work"' EXIT HUP INT QUIT TERM
mkdir "$work/src"
cp "$root/configure" "$work/"
cp "$root/src/Makevars.in" "$root/src/Makevars.win.in" "$work/src/"
user_vars=$("$r" --vanilla --slave -e 'cat(tools::makevars_user())')
if test -f "$user_vars"; then cp "$user_vars" "$work/user.mk"; else : > "$work/user.mk"; fi
cd "$work"
export R_MAKEVARS_USER="$work/user.mk"

# Exercise the generated package link independently of the configure check.
cat > images.cpp <<'CPP'
#include <mach-o/dyld.h>
#include <cstring>
extern "C" void loaded_runtimes(int* count) {
    *count = 0;
    for (unsigned i = 0; i < _dyld_image_count(); ++i) {
        const char* path = _dyld_get_image_name(i);
        const char* base = path ? std::strrchr(path, '/') : nullptr;
        if (base && (!std::strncmp(base, "/libomp.", 8) ||
                     !std::strncmp(base, "/libgomp.", 9) ||
                     !std::strncmp(base, "/libiomp5.", 10))) ++*count;
    }
}
CPP
check_link() {
    sh configure
    sed '/^OBJECTS[[:space:]]*=/,$d' src/Makevars > Makevars
    rm -f images.so
    "$r" CMD SHLIB --preclean -o images.so images.cpp
    "$r" --vanilla --slave -e 'dyn.load(file.path(R.home("lib"), "libomp.dylib"))
        dyn.load("images.so")
        count <- .C("loaded_runtimes", integer(1))[[1]]
        if (count != 1L) stop("Expected one OpenMP runtime, found ", count)'
}
check_link

# Keep the requested compiler but force serial execution as a second case.
printf '\nSHLIB_OPENMP_CXXFLAGS =\n' >> user.mk
check_link
if grep -q SHLIB_OPENMP_CXXFLAGS src/Makevars; then
    echo "OpenMP flags survived the forced serial configuration." >&2
    exit 1
fi

# An inert dylib exercises the duplicate-image guard even on serial toolchains.
# Use the provider link flags so the second image survives disabling OpenMP.
lib="$work/libomp.rkalos-test.dylib"
printf 'void harmless(void) {}\n' | cc -x c -dynamiclib -install_name "$lib" -o "$lib" -
printf 'FLIBS += -Wl,-needed_library,"%s"\n' "$lib" >> user.mk
if sh configure > conflict.log 2>&1; then
    echo "The R BLAS probe accepted a second OpenMP image." >&2
    exit 1
fi
if ! grep -q 'OpenMP image: .*libomp.rkalos-test.dylib' config.log; then
    cat conflict.log >&2
    exit 1
fi
echo "Single-runtime link, serial fallback and conflicting provider checks passed."
