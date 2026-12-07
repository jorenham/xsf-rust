// An LD_PRELOAD shim that moves inexact results of glibc's libm by an ulp, as another libm (macOS,
// Windows, musl) may round them (see tools/libm_wobble.py).
//
//     cc -O2 -shared -fPIC -o libm_wobble.so tools/libm_wobble.c -lm
//     LIBM_WOBBLE=<mode> LD_PRELOAD=./libm_wobble.so cargo test --release
//
// LIBM_WOBBLE=up or down moves every inexact result up or down, and a number seeds a hash of the
// function and its arguments that moves each result down, up, or not at all, so that the results
// do not depend on the order of the calls. Without LIBM_WOBBLE, the results are those of glibc.
#define _GNU_SOURCE
#include <dlfcn.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static const char *mode;
static uint64_t seed;

__attribute__((constructor)) static void read_mode(void) {
    mode = getenv("LIBM_WOBBLE");
    seed = mode ? strtoull(mode, NULL, 10) : 0;
}

static uint64_t splitmix64(uint64_t h) {
    h += 0x9e3779b97f4a7c15;
    h = (h ^ (h >> 30)) * 0xbf58476d1ce4e5b9;
    h = (h ^ (h >> 27)) * 0x94d049bb133111eb;
    return h ^ (h >> 31);
}

// -1, 0 or +1 for the call `name(x, y)`
static int direction(const char *name, double x, double y) {
    if (!mode) return 0;
    if (!strcmp(mode, "up")) return 1;
    if (!strcmp(mode, "down")) return -1;
    uint64_t bx, by, h = seed;
    memcpy(&bx, &x, sizeof bx);
    memcpy(&by, &y, sizeof by);
    for (const char *c = name; *c; c++) h = splitmix64(h ^ (uint64_t)*c);
    h = splitmix64(splitmix64(h ^ bx) ^ by);
    return (int)(h % 3) - 1;
}

// The result `v` of `name(x, y)`, moved unless it is `exact`, the result in long double, which is
// the same only if both are exact.
static double wobble(const char *name, double x, double y, double v, long double exact) {
    int d = isfinite(v) && v != 0 && v != exact ? direction(name, x, y) : 0;
    return d ? nextafter(v, d * INFINITY) : v;
}

static float wobblef(const char *name, float x, float v, long double exact) {
    int d = isfinite(v) && v != 0 && v != exact ? direction(name, x, 0.0) : 0;
    return d ? nextafterf(v, d * INFINITY) : v;
}

#define F1(f)                                                \
    double f(double x) {                                     \
        static double (*next)(double);                       \
        if (!next) next = dlsym(RTLD_NEXT, #f);              \
        return wobble(#f, x, 0.0, next(x), f##l(x));         \
    }
#define F2(f)                                                \
    double f(double x, double y) {                           \
        static double (*next)(double, double);               \
        if (!next) next = dlsym(RTLD_NEXT, #f);              \
        return wobble(#f, x, y, next(x, y), f##l(x, y));     \
    }
#define F1F(g)                                               \
    float g##f(float x) {                                    \
        static float (*next)(float);                         \
        if (!next) next = dlsym(RTLD_NEXT, #g "f");          \
        return wobblef(#g "f", x, next(x), g##l(x));         \
    }

// the functions of libm that the methods of `f64` and `f32` call
F1(acos) F1(acosh) F1(asin) F1(asinh) F1(atan) F1(atanh) F1(cbrt) F1(cos) F1(cosh) F1(exp)
F1(exp2) F1(expm1) F1(log) F1(log10) F1(log1p) F1(log2) F1(sin) F1(sinh) F1(tan) F1(tanh)
F2(atan2) F2(hypot) F2(pow)
F1F(exp) F1F(expm1) F1F(log) F1F(log1p)

void sincos(double x, double *s, double *c) {
    static void (*next)(double, double *, double *);
    if (!next) next = dlsym(RTLD_NEXT, "sincos");
    next(x, s, c);
    long double sl, cl;
    sincosl(x, &sl, &cl);
    *s = wobble("sin", x, 0.0, *s, sl);
    *c = wobble("cos", x, 0.0, *c, cl);
}
