#ifndef ACCELERATION_2PN_H
#define ACCELERATION_2PN_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef long double acceleration_2pn_real;

typedef enum {
    ACCELERATION_2PN_OK = 0,
    ACCELERATION_2PN_INVALID_ARGUMENT = -1,
    ACCELERATION_2PN_OUT_OF_MEMORY = -2,
    ACCELERATION_2PN_RANGE_ERROR = -3
} acceleration_2pn_status;

/* Instantaneous point-mass accelerations in harmonic coordinates.
 * Modes 0/1/2 give the total through 2PN/1PN/Newtonian order, respectively.
 * Modes 3 and 4 give the 1PN and 2PN corrections, including their powers of 1/c.
 * x, v and a store xyz triples for n bodies. Use consistent units.
 * Keep a separate from the inputs. Only success writes to a.
 * Intermediate overflow or underflow can return ACCELERATION_2PN_RANGE_ERROR.
 */
acceleration_2pn_status acceleration_2PN(
    size_t n,
    int mode,
    const acceleration_2pn_real *x,
    const acceleration_2pn_real *v,
    const acceleration_2pn_real *m,
    acceleration_2pn_real G,
    acceleration_2pn_real c,
    acceleration_2pn_real *a);

#ifdef __cplusplus
}
#endif

#endif
