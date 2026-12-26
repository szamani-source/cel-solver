#!/bin/bash
# Author: Sia Zamani, first version 2026-12-14, celFoam 2.3.0 of 2026-12-26
#
# check_shim.sh SHIM.so LIBM.so.6: prove that the shim is active (decision 0152):
# hypot through the shim must equal the other libm's own hypot for every input, and
# differ from the running glibc's on some inputs (glibc 2.35 rewrote hypot: about 12 %
# of random inputs differ by 1 ulp between 2.34 and 2.39).
set -eo pipefail
shim="$(readlink -f "$1")"; libm="$(readlink -f "$2")"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
cat > "$tmp/h.c" <<'EOF'
#include <dlfcn.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char** argv)
{
    void* h = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
    if (!h) { fprintf(stderr, "%s\n", dlerror()); return 2; }
    double (*other)(double, double) = (double (*)(double, double)) dlsym(h, "hypot");
    long n = 200000, same = 0, differ = 0;
    srand48(12345);
    for (long i = 0; i < n; ++i)
    {
        double x = (drand48() - 0.5)*pow(10, 6*drand48() - 3);
        double y = (drand48() - 0.5)*pow(10, 6*drand48() - 3);
        double a = hypot(x, y);           /* through the shim when preloaded */
        double b = other(x, y);
        if (a == b) ++same; else ++differ;
    }
    printf("%ld %ld\n", same, differ);
    return 0;
}
EOF
gcc -O0 -fno-builtin -o "$tmp/h" "$tmp/h.c" -lm -ldl
read -r same0 diff0 < <("$tmp/h" "$libm")
read -r same1 diff1 < <(SHIM_LIBM="$libm" SHIM_FUNCS=all LD_PRELOAD="$shim" "$tmp/h" "$libm")
echo "hypot of 200000 random inputs against $libm: without the shim $diff0 differ, with it $diff1"
[ "$diff0" -gt 1000 ] || { echo "FAIL: this libm's hypot does not differ from the running glibc's"; exit 1; }
[ "$diff1" -eq 0 ] || { echo "FAIL: the shim does not route hypot to $libm"; exit 1; }
echo "shim check: PASS"
