// An LD_PRELOAD shim that moves inexact results of glibc's libm by an ulp, as another libm (macOS,
// Windows, musl) may round them (see tools/lints/libm_wobble.py).
//
//     cc -O2 -shared -fPIC -o libm_wobble.so tools/lints/libm_wobble.c -lm
//     runner="['env', 'LD_PRELOAD=$PWD/libm_wobble.so', 'LIBM_WOBBLE=up']"
//     cargo test --release --config "target.$(rustc -vV | sed -n 's/^host: //p').runner = $runner"
//
// LIBM_WOBBLE=up or down moves every inexact result up or down, and a number seeds a hash of the
// function and its arguments that moves each result down, up, or not at all, so that the results
// do not depend on the order of the calls. Without LIBM_WOBBLE, the results are those of glibc.
// Only normal results move, and only to normal numbers. `errno` and the floating-point exception
// flags are those of glibc.
#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <fenv.h>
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

// -1, 0 or +1 for the result `v` of `name(x, y)`: 0 if `v` is `exact`, the result in long double
// (the same only if both are exact)
static int direction(const char *name, double x, double y, double v, long double exact) {
    if (!mode || v == exact) return 0;
    if (!strcmp(mode, "up")) return 1;
    if (!strcmp(mode, "down")) return -1;
    uint64_t bx, by, h = seed;
    memcpy(&bx, &x, sizeof bx);
    memcpy(&by, &y, sizeof by);
    for (const char *c = name; *c; c++) h = splitmix64(h ^ (uint64_t)*c);
    h = splitmix64(splitmix64(h ^ bx) ^ by);
    return (int)(h % 3) - 1;
}

// (the floating-point environment is held, with traps masked, until `restore`)
typedef struct {
    int errno_;
    fenv_t env;
} side_effects;

static side_effects save(void) {
    side_effects s = {.errno_ = errno};
    feholdexcept(&s.env);
    return s;
}

static void restore(const side_effects *s) {
    fesetenv(&s->env);
    errno = s->errno_;
}

// `v`, moved by an ulp in direction `d` unless `v` or the result is not normal
static double step(double v, int d) {
    double w = d ? nextafter(v, d * INFINITY) : v;
    return isnormal(v) && isnormal(w) ? w : v;
}

static float stepf(float v, int d) {
    float w = d ? nextafterf(v, d * INFINITY) : v;
    return isnormal(v) && isnormal(w) ? w : v;
}

// the wrapper `T f(params)` of `f` of glibc, which is resolved before `main`
#define WRAP(T, f, params, args, x, y, exact)                                             \
    static T(*next_##f) params;                                                           \
    __attribute__((constructor)) static void resolve_##f(void) {                          \
        next_##f = dlsym(RTLD_NEXT, #f);                                                  \
    }                                                                                     \
    T f params {                                                                          \
        T v = next_##f args;                                                              \
        if (!isnormal(v)) return v;                                                       \
        side_effects s = save();                                                          \
        v = _Generic(v, float: stepf, default: step)(v, direction(#f, x, y, v, exact));   \
        restore(&s);                                                                      \
        return v;                                                                         \
    }
#define F1(f) WRAP(double, f, (double x), (x), x, 0.0, f##l(x))
#define F2(f) WRAP(double, f, (double x, double y), (x, y), x, y, f##l(x, y))
#define F1F(g) WRAP(float, g##f, (float x), (x), x, 0.0, g##l(x))

// the functions of libm that the methods of `f64` and `f32` call
F1(acos) F1(acosh) F1(asin) F1(asinh) F1(atan) F1(atanh) F1(cbrt) F1(cos) F1(cosh) F1(exp)
F1(exp2) F1(expm1) F1(log) F1(log10) F1(log1p) F1(log2) F1(sin) F1(sinh) F1(tan) F1(tanh)
F2(atan2) F2(hypot) F2(pow)
F1F(exp) F1F(expm1) F1F(log) F1F(log1p)

static void (*next_sincos)(double, double *, double *);
__attribute__((constructor)) static void resolve_sincos(void) {
    next_sincos = dlsym(RTLD_NEXT, "sincos");
}

void sincos(double x, double *s, double *c) {
    next_sincos(x, s, c);
    side_effects e = save();
    long double sl, cl;
    sincosl(x, &sl, &cl);
    *s = step(*s, direction("sin", x, 0.0, *s, sl));
    *c = step(*c, direction("cos", x, 0.0, *c, cl));
    restore(&e);
}
