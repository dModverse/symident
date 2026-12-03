#!/bin/sh
# Builds msolve with static GMP, MPFR and FLINT into
# $SYMIDENT_LIBS_CACHE/deps-msolve-$SYMIDENT_MSOLVE_VERSION; prints the prefix.
set -eu

CACHE=${SYMIDENT_LIBS_CACHE:?}
MSOLVE=${SYMIDENT_MSOLVE_VERSION:-0.11.0}
GMP=${SYMIDENT_GMP_VERSION:-6.3.0}
MPFR=${SYMIDENT_MPFR_VERSION:-4.2.1}
FLINT=${SYMIDENT_FLINT_VERSION:-3.3.1}
JOBS=${SYMIDENT_JOBS:-2}
# GMP 6.3 does not configure under C23
CC="${CC:-cc} -std=gnu17"
export CC

PREFIX="$CACHE/deps-msolve-$MSOLVE"
WORK="$CACHE/build-msolve-$MSOLVE"
rm -rf "$WORK" "$PREFIX/.msolve-complete"
mkdir -p "$WORK" "$PREFIX/bin"
cd "$WORK"

# fetch OUT URL...: the first URL that answers, each tried three times
fetch() {
  out=$1; shift
  for url in "$@"; do
    if command -v curl >/dev/null 2>&1; then
      curl -fsSL --retry 3 --connect-timeout 30 -o "$out" "$url" && return 0
    else
      wget -q --tries=3 --timeout=30 -O "$out" "$url" && return 0
    fi
  done
  return 1
}
# GNU sources from the main server or a mirror
gnu() { fetch "$2" "https://ftp.gnu.org/gnu/$1" "https://ftpmirror.gnu.org/gnu/$1"; }
step() { echo "==> $*" >&2; }

step "GMP $GMP"
gnu "gmp/gmp-$GMP.tar.xz" gmp.tar.xz
tar xf gmp.tar.xz
# generic build triples: the binary runs on every CPU of the architecture, not only on the
# one that built it
(cd "gmp-$GMP" && ./configure --build="$(sh ./configfsf.guess)" --prefix="$PREFIX" \
   --disable-shared --enable-static --with-pic >&2 && make -j"$JOBS" >&2 && make install >&2)

step "MPFR $MPFR"
gnu "mpfr/mpfr-$MPFR.tar.xz" mpfr.tar.xz
tar xf mpfr.tar.xz
(cd "mpfr-$MPFR" && ./configure --prefix="$PREFIX" --disable-shared --enable-static \
   --with-pic --with-gmp="$PREFIX" >&2 && make -j"$JOBS" >&2 && make install >&2)

step "FLINT $FLINT"
fetch flint.tar.gz "https://github.com/flintlib/flint/releases/download/v$FLINT/flint-$FLINT.tar.gz"
tar xzf flint.tar.gz
(cd "flint-$FLINT" && ./configure --build="$(sh config/configfsf.guess)" --prefix="$PREFIX" \
   --disable-shared --enable-static --with-pic --with-gmp="$PREFIX" --with-mpfr="$PREFIX" >&2 &&
 make -j"$JOBS" >&2 && make install >&2)

step "msolve $MSOLVE"
fetch msolve.tar.gz "https://github.com/algebraic-solving/msolve/archive/refs/tags/v$MSOLVE.tar.gz"
tar xzf msolve.tar.gz
cd "msolve-$MSOLVE"
cat > config.h <<EOF
#define VERSION "$MSOLVE"
#define HAVE_FLINT_NMOD_H 1
#define HAVE_TIMESPEC_GET 1
EOF
# the version header that configure writes from the template since msolve 0.11
if [ -f src/msolve/msolve-version.h.in ]; then
  MINPAT=${MSOLVE#*.}
  sed -e "s/@MSOLVE_VERSION_MAJOR@/${MSOLVE%%.*}/" -e "s/@MSOLVE_VERSION_MINOR@/${MINPAT%%.*}/" \
      -e "s/@MSOLVE_VERSION_PATCH@/${MINPAT#*.}/" -e "s/@PACKAGE_VERSION@/$MSOLVE/" \
      src/msolve/msolve-version.h.in > src/msolve/msolve-version.h
fi
mkdir -p ompstub obj
# OpenMP where the compiler has it, so that msolve -t runs threads; else a stub of one thread
printf '#include <omp.h>\nint main(void) { return omp_get_max_threads() > 0 ? 0 : 1; }\n' > omptest.c
if $CC -fopenmp omptest.c -o omptest >/dev/null 2>&1 && ./omptest; then
  OMP=-fopenmp
  LOMP=-fopenmp
else
  OMP=-Iompstub
  LOMP=
fi
cat > ompstub/omp.h <<'EOF'
#ifndef SYMIDENT_OMP_STUB_H
#define SYMIDENT_OMP_STUB_H
#include <time.h>
static inline int omp_get_thread_num(void) { return 0; }
static inline int omp_get_max_threads(void) { return 1; }
static inline void omp_set_num_threads(int n) { (void)n; }
static inline double omp_get_wtime(void) {
  struct timespec ts; timespec_get(&ts, TIME_UTC); return ts.tv_sec + 1e-9 * ts.tv_nsec;
}
#endif
EOF
# one translation unit per library; main.c includes libmsolve.c
for u in src/usolve/usolve.c src/fglm/fglm_core.c src/neogb/gb.c src/msolve/main.c; do
  $CC -O2 $OMP -DHAVE_CONFIG_H -I. -Isrc -I"$PREFIX/include" -w \
    -c "$u" -o "obj/$(basename "$u" .c).o"
done
# the thread pool of FLINT needs pthread, a library of its own before glibc 2.34
$CC -pthread $LOMP obj/main.o obj/gb.o obj/fglm_core.o obj/usolve.o -o "$PREFIX/bin/msolve" \
  "$PREFIX/lib/libflint.a" "$PREFIX/lib/libmpfr.a" "$PREFIX/lib/libgmp.a" -lm
strip "$PREFIX/bin/msolve" 2>/dev/null || true

step "check"
printf 'x, y\n65521\nx^2+y-7,\nx*y-6\n' > check.ms
"$PREFIX/bin/msolve" -f check.ms -o check.out -P 1 >&2
grep -q "65521" check.out

# keep the binary only; the marker flags a complete build
cd "$CACHE"
rm -rf "$WORK" "$PREFIX/include" "$PREFIX/lib" "$PREFIX/share"
touch "$PREFIX/.msolve-complete"
echo "$PREFIX"
