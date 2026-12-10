#ifndef ACCELERATION_2PN_CLOSED_INTERNAL_H
#define ACCELERATION_2PN_CLOSED_INTERNAL_H

#include "acceleration_2PN.h"
#include <math.h>

typedef acceleration_2pn_real pn_real;
typedef acceleration_2pn_status pn_status;

static inline int pn_isfinite(pn_real value) {
#if defined(__MINGW32__)
    /* Older MinGW isfinite macros narrow unused branches to float. */
    return fabsl(value) < INFINITY;
#else
    return isfinite(value);
#endif
}

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "This library requires standard floating-point semantics"
#endif

typedef struct {
    pn_real r, unit[3];  /* From the smaller index to the larger index. */
} pn_pair;

typedef struct {
    pn_real newton[3], first[3], jerk[3], potential, T;
} pn_body;

static inline size_t pn_pair_index(size_t high, size_t low) {
    return (high % 2 ? high * ((high-1)/2) : (high/2) * (high-1)) + low;
}

/* Neumaier summation retains the rounding residual of each addition. */
static inline void pn_add(pn_real value, pn_real *sum, pn_real *residual) {
    pn_real next = *sum + value;
    *residual += fabsl(*sum) >= fabsl(value) ? (*sum-next)+value : (value-next)+*sum;
    *sum = next;
}

typedef struct {
    size_t n;
    const pn_real *gm;
    const pn_real *positions;
    const pn_real *velocities;
    pn_pair *pairs;
    pn_body *body;
} pn_state;

static inline const pn_pair *pn_geometry(const pn_state *s, size_t a, size_t b) {
    return &s->pairs[a > b ? pn_pair_index(a,b) : pn_pair_index(b,a)];
}

/* n_ab points from b to a. The caller supplies distinct indices. */
static inline void pn_direction(const pn_state *s, size_t a, size_t b, pn_real out[3]) {
    const pn_pair *pair = pn_geometry(s, a, b);
    for (size_t k = 0; k < 3; ++k) out[k] = a > b ? pair->unit[k] : -pair->unit[k];
}

pn_status nc_prepare(pn_state *s, int mode);

#define PN_OK ACCELERATION_2PN_OK
#define PN_INVALID_ARGUMENT ACCELERATION_2PN_INVALID_ARGUMENT
#define PN_OUT_OF_MEMORY ACCELERATION_2PN_OUT_OF_MEMORY
#define PN_RANGE_ERROR ACCELERATION_2PN_RANGE_ERROR

pn_status nc_closed_coefficients(const pn_state *state, size_t body,
                                 int need_1pn, int need_2pn,
                                 pn_real a_N[3], pn_real a_1PN[3],
                                 pn_real a_2PN_closed[3]);

#endif
