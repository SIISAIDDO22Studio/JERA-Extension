#ifndef JERA_H
#define JERA_H

#include <math.h>
#include <stddef.h>

#define JERA_RHO 1.324717957244746
#define JERA_PHI 1.618033988749895
#define JERA_E   2.718281828459045
#define JERA_PI  3.141592653589793
#define JERA_TAU (2.0 * 3.141592653589793)

typedef double (*jera_seq_fn)(int n);
typedef double (*jera_math_fn)(double x);
typedef double (*jera_vec_fn)(const double* P);

static inline double jera_sum(int upb, int lwb, jera_seq_fn fn) {
    double rsum = 0.0;
    for (int n = lwb; n <= upb; ++n) {
        rsum += fn(n);
    }
    return rsum;
}

static inline double jera_prod(int upb, int lwb, jera_seq_fn fn) {
    double rprod = 1.0;
    for (int n = lwb; n <= upb; ++n) {
        rprod *= fn(n);
    }
    return rprod;
}

static inline double jera_integrate(double lwb, double upb, jera_math_fn fn) {
    const int steps = 10000;
    const double dx = (upb - lwb) / steps;
    const double fnlwb = fn(lwb);
    const double fnupb = fn(upb);

    double oddInt = 0.0;
    for (int n = 1; n <= steps / 2; ++n) {
        oddInt += fn(lwb + (2 * n - 1) * dx);
    }

    double evenInt = 0.0;
    for (int n = 1; n <= steps / 2 - 1; ++n) {
        evenInt += fn(lwb + (2 * n) * dx);
    }

    return (dx / 3.0) * (fnlwb + fnupb + 4.0 * oddInt + 2.0 * evenInt);
}

static double _jera_gamma_z = 0.0;
static double _jera_gamma_integrand(double x) {
    return pow(x, _jera_gamma_z - 1.0) * pow(JERA_E, -x);
}

static inline double jera_gamma(double z) {
    _jera_gamma_z = z;
    return jera_integrate(0.0, 100.0, _jera_gamma_integrand);
}

static inline double jera_fact(double x) {
    return jera_gamma(x + 1.0);
}

static inline double jera_nthroot(double n, double x) { return pow(x, 1.0 / n); }
static inline double jera_log(double n, double x)     { return log10(x) / log10(n); }
static inline double jera_ln(double x)                { return jera_log(JERA_E, x); }

static inline double jera_sin(double x)   { return sin(x); }
static inline double jera_cos(double x)   { return cos(x); }
static inline double jera_tan(double x)   { return tan(x); }
static inline double jera_sec(double x)   { return 1.0 / cos(x); }
static inline double jera_csc(double x)   { return 1.0 / sin(x); }
static inline double jera_cot(double x)   { return 1.0 / tan(x); }

static inline double jera_sinh(double x)  { return sinh(x); }
static inline double jera_cosh(double x)  { return cosh(x); }
static inline double jera_tanh(double x)  { return tanh(x); }
static inline double jera_sech(double x)  { return 1.0 / cosh(x); }
static inline double jera_csch(double x)  { return 1.0 / sinh(x); }
static inline double jera_coth(double x)  { return 1.0 / tanh(x); }

static inline double jera_asin(double x)  { return asin(x); }
static inline double jera_acos(double x)  { return acos(x); }
static inline double jera_atan(double x)  { return atan(x); }
static inline double jera_asec(double x)  { return acos(1.0 / x); }
static inline double jera_acsc(double x)  { return asin(1.0 / x); }
static inline double jera_acot(double x)  { return atan(1.0 / x); }

static inline double jera_asinh(double x) { return asinh(x); }
static inline double jera_acosh(double x) { return acosh(x); }
static inline double jera_atanh(double x) { return atanh(x); }
static inline double jera_asech(double x) { return acosh(1.0 / x); }
static inline double jera_acsch(double x) { return asinh(1.0 / x); }
static inline double jera_acoth(double x) { return atanh(1.0 / x); }

/* Nabla Vector Calculus (P is an array: P[0]=x, P[1]=y, P[2]=z) */
static inline double jera_nabla_pder(jera_vec_fn fn, int var_idx, const double* P, int dims) {
    const double h = 1e-7;
    double plus[16], minus[16];
    for (int i = 0; i < dims; ++i) {
        plus[i] = P[i];
        minus[i] = P[i];
    }
    plus[var_idx] += h;
    minus[var_idx] -= h;
    return (fn(plus) - fn(minus)) / (2.0 * h);
}

static inline void jera_nabla_grad(jera_vec_fn fn, const double* P, int dims, double* out_grad) {
    for (int i = 0; i < dims; ++i) {
        out_grad[i] = jera_nabla_pder(fn, i, P, dims);
    }
}

static inline double jera_nabla_div(jera_vec_fn* field, const double* P, int dims) {
    double total = 0.0;
    for (int i = 0; i < dims; ++i) {
        total += jera_nabla_pder(field[i], i, P, dims);
    }
    return total;
}

static inline void jera_nabla_curl(jera_vec_fn field[3], const double P[3], double out_curl[3]) {
    out_curl[0] = jera_nabla_pder(field[2], 1, P, 3) - jera_nabla_pder(field[1], 2, P, 3);
    out_curl[1] = jera_nabla_pder(field[0], 2, P, 3) - jera_nabla_pder(field[2], 0, P, 3);
    out_curl[2] = jera_nabla_pder(field[1], 0, P, 3) - jera_nabla_pder(field[0], 1, P, 3);
}

static inline double jera_nabla_lapl(jera_vec_fn fn, const double* P, int dims) {
    const double h = 1e-5;
    const double center = fn(P);
    double laplt = 0.0;
    double plus[16], minus[16];

    for (int i = 0; i < dims; ++i) {
        for (int j = 0; j < dims; ++j) {
            plus[j] = P[j];
            minus[j] = P[j];
        }
        plus[i] += h;
        minus[i] -= h;
        laplt += (fn(plus) - 2.0 * center + fn(minus)) / (h * h);
    }
    return laplt;
}

#endif
