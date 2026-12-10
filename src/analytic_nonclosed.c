#include "acceleration_2PN.h"
#include "closed_internal.h"

#include <fenv.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(__clang__)
#pragma STDC FENV_ACCESS ON
#endif

/* mingw-w64 6.x on x64 does not preserve MXCSR through fenv.h. */
#if defined(__MINGW64_VERSION_MAJOR) && __MINGW64_VERSION_MAJOR == 6 && defined(__x86_64__)
#include <x86intrin.h>
typedef struct {
    uint16_t control, status;
    uint32_t mxcsr;
} pn_environment;

typedef struct {
    uint16_t control, status;
    unsigned char reserved[20];
    uint32_t mxcsr;
    unsigned char rest[484];
} pn_fx_state;
_Static_assert(sizeof(pn_fx_state) == 512 && offsetof(pn_fx_state,mxcsr) == 24,
               "Invalid FXSAVE layout");

static int hold_environment(pn_environment *saved) {
    _Alignas(16) pn_fx_state current;
    _fxsave(&current);
    saved->control = current.control;
    saved->status = current.status;
    saved->mxcsr = current.mxcsr;
    current.control |= 0x3f;
    current.status &= (uint16_t)~0x80ffu;
    current.mxcsr = (current.mxcsr & ~0x3fu) | 0x1f80u;
    _fxrstor(&current);
    return 0;
}

static int restore_environment(const pn_environment *saved) {
    _Alignas(16) pn_fx_state current;
    _fxsave(&current);
    current.control = saved->control;
    current.status = (uint16_t)((current.status & 0x7f00u) | (saved->status & 0x80ffu));
    current.mxcsr = saved->mxcsr;
    _fxrstor(&current);
    return 0;
}
#else
typedef fenv_t pn_environment;
#define hold_environment feholdexcept
#define restore_environment fesetenv
#endif

static pn_real dot3(const pn_real a[3], const pn_real b[3]) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static int finite3(const pn_real v[3]) {
    return pn_isfinite(v[0]) && pn_isfinite(v[1]) && pn_isfinite(v[2]);
}

/* Four-distinct-center kernel in Paper II, Eq. (5.7a).
 * Eqs. (4.20)-(4.24) and (5.8)-(5.24) define the geometry and auxiliary
 * coefficients for Eqs. (5.25)-(5.26). The kernel scales as length^-4. */
static int distinct_center_kernel(const pn_state *state,
                                  size_t A, size_t B, size_t C, size_t D,
                                  pn_real out[3]) {
    pn_real rB = pn_geometry(state,A,B)->r, rC = pn_geometry(state,A,C)->r;
    pn_real rD = pn_geometry(state,A,D)->r, x = pn_geometry(state,B,C)->r;
    pn_real y = pn_geometry(state,B,D)->r, z = pn_geometry(state,C,D)->r;
    pn_real nAB[3], nAC[3], nAD[3], nBC[3], nBD[3], nCD[3], N[3], u[3], v[3];
    pn_real tau, geomD, Pcal, Rcal, Tcal, qlog, h, atan_term;
    pn_real P[3], Dc[3], Rc[3], Tc[3], ell[3], gamma[3], gamma_perp;
    int exponent;
    frexpl(fmaxl(fmaxl(rB,rC),fmaxl(rD,fmaxl(x,fmaxl(y,z)))), &exponent);
    rB = scalbnl(rB,-exponent); rC = scalbnl(rC,-exponent);
    rD = scalbnl(rD,-exponent); x = scalbnl(x,-exponent);
    y = scalbnl(y,-exponent); z = scalbnl(z,-exponent);
    pn_real tri = x + y + z, s1, s2, s3, s4, common, scalar;
    size_t i;
    pn_direction(state,A,B,nAB); pn_direction(state,A,C,nAC); pn_direction(state,A,D,nAD);
    pn_direction(state,B,C,nBC); pn_direction(state,B,D,nBD); pn_direction(state,C,D,nCD);
    for (i = 0; i < 3; ++i) {
        u[i] = scalbnl(state->positions[3*B+i]-state->positions[3*C+i],-exponent);
        v[i] = scalbnl(state->positions[3*B+i]-state->positions[3*D+i],-exponent);
    }
    N[0] = u[1]*v[2] - u[2]*v[1];
    N[1] = u[2]*v[0] - u[0]*v[2];
    N[2] = u[0]*v[1] - u[1]*v[0];
    for (i = 0; i < 3; ++i) u[i] = scalbnl(state->positions[3*A+i]-state->positions[3*B+i],-exponent);
    tau = dot3(u, N);

    geomD = 0.5L * (
        x*(rD+rB+y)*(rD+rC+z)
        + rD*(x+rB+rC)*(x+y+z)
        + (rB+y+rC+z)*(rB*z+y*rC-x*rD));
    if (!(geomD > 0.0L) || !pn_isfinite(geomD) || !pn_isfinite(tau)) return 0;

    /* Evaluate q_log from Eq. (5.21) and the distance differences using
     * scalar products of displacements. */
    qlog = -2.0L*x*rD*dot3(nBC,nAD);
    for (i = 0; i < 3; ++i) {
        u[i] = (rB*nAB[i]+rC*nAC[i])/(rB+rC);
        v[i] = (y*nBD[i]+z*nCD[i])/(y+z);
    }
    pn_real drA = x*dot3(nBC,u);    /* rC - rB */
    pn_real drD = -x*dot3(nBC,v);   /* z - y */
    pn_real inverse_diff = ((drA+drD)/(rB+rD+y))/(rC+rD+z);
    Pcal = (rB+y+rC+z)*(2.0L*rB*z+2.0L*y*rC-x*rD)
         + (drA-drD)*qlog;
    Rcal = x/(x+rB+rC) - (y+z)/tri
         + rD/(rD+rB+y) + rD/(rD+rC+z) - 1.0L
         + x*rD*(x*rD+y*rC)/(y*rC*(x*rD+rB*z+y*rC));
    Tcal = 2.0L*(x+rD) + x*rD/(y*rC)
         *(x+rD+2.0L*y+2.0L*rC+rB+z);

    P[0] = 2.0L*rB*z + 2.0L*y*rC - x*rD
         + 2.0L*z*(rB+rC+y+z) - qlog
         + 2.0L*rB*(drA-drD);
    P[1] = 2.0L*rB*z + 2.0L*y*rC - x*rD
         + 2.0L*y*(rB+rC+y+z) + qlog
         - 2.0L*rC*(drA-drD);
    P[2] = -x*(rB+rC+y+z);

    Dc[0] = z*rB + 0.5L*tri*(rD+rC+z);
    Dc[1] = y*rC + 0.5L*tri*(rD+rB+y);
    Dc[2] = x*rD + 0.5L*tri*(x+rB+rC);

    s1 = x*rD + y*rC;
    s2 = x*rD + rB*z + y*rC;
    s3 = x+rB+rC;
    s4 = rD+rB+y;
    common = s1*s1 + x*rD*rB*z;
    Rc[0] = -x/(s3*s3) - rD/(s4*s4)
          - x*z*rD*s1/(y*rC*s2*s2);
    Rc[1] = -x/(s3*s3) - rD/((rD+rC+z)*(rD+rC+z))
          - x*rD/(y*rC*rC)*common/(s2*s2);
    Rc[2] = (rB+y)/(s4*s4) + (rC+z)/((rD+rC+z)*(rD+rC+z))
          + x/(y*rC)*(s1*s1+rB*z*(2.0L*x*rD+y*rC))/(s2*s2);

    Tc[0] = x*rD/(y*rC);
    Tc[1] = -x*rD/(y*rC*rC)*(x+rD+2.0L*y+rB+z);
    Tc[2] = 2.0L + x/(y*rC)*(x+2.0L*rD+2.0L*y+2.0L*rC+rB+z);

    ell[0] = 1.0L/(2.0L*x*x*x) * (
        2.0L*rB/rD*inverse_diff
        - ((-2.0L*x*dot3(nBC,nBD))+qlog/rD)/((rB+rD+y)*(rB+rD+y)));
    ell[1] = 1.0L/(2.0L*x*x*x) * (
        -2.0L*rC/rD*inverse_diff
        + ((-2.0L*x*dot3(nBC,nCD))+qlog/rD)/((rC+rD+z)*(rC+rD+z)))
        + 1.0L/(2.0L*x*rC*rC)*(1.0L/rD-1.0L/z);
    ell[2] = 1.0L/(2.0L*x*x*x) * (
        qlog/(rD*rD)*(-inverse_diff)
        - ((-2.0L*x*dot3(nBC,nBD))+qlog/rD)/((rB+rD+y)*(rB+rD+y))
        + ((-2.0L*x*dot3(nBC,nCD))+qlog/rD)/((rC+rD+z)*(rC+rD+z)))
        + 1.0L/(2.0L*x*rD*rD)*(1.0L/rC-1.0L/z);

    h = hypotl(geomD, tau);
    if (!(h > 0.0L) || !pn_isfinite(h)) return 0;
    atan_term = atan2l(tau, geomD);
    gamma_perp = (atan_term + (tau/h)*(geomD/h))/(x*x*x*rD*rD*rD);

    for (i = 0; i < 3; ++i) {
        pn_real delta_PD = (i == 2) ? 1.0L : 0.0L;
        pn_real delta_PB = (i == 0) ? 1.0L : 0.0L;
        pn_real tau_fraction = (tau/h)*(tau/h);
        pn_real finite_factor = Pcal + 2.0L*geomD*Rcal - x*rD*Tcal
                              - 4.0L*tau*atan_term;
        scalar = P[i] + (2.0L*Rcal+4.0L*tau_fraction)*Dc[i]
               + 2.0L*geomD*Rc[i] - x*rD*Tc[i]
               - delta_PD*(x*Tcal + 3.0L/rD*finite_factor);
        gamma[i] = -scalar/(4.0L*x*x*x*rD*rD*rD)
                 + 0.5L*ell[i]
                 - 1.0L/(12.0L*rB*rC*rD*((i == 0) ? rB : ((i == 1) ? rC : rD)))
                 + delta_PB/(4.0L*x*y*rB*rB);
    }

    for (i = 0; i < 3; ++i)
        out[i] = scalbnl(gamma[0]*nAB[i] + gamma[1]*nAC[i] + gamma[2]*nAD[i]
               + gamma_perp*N[i], -4*exponent);
    return finite3(out);
}

/* Coincident-center kernels in Paper II, Eqs. (5.7b)-(5.7d).
 * Evaluate the coefficients of Eqs. (5.27)-(5.32) using differences
 * between the triangle semiperimeter and its side lengths. */
static int coincident_center_kernel(const pn_state *state,
                                    size_t A, size_t B, size_t C, size_t D,
                                    pn_real out[3]) {
    pn_real x = pn_geometry(state,B,C)->r, y = pn_geometry(state,B,D)->r;
    pn_real z = pn_geometry(state,C,D)->r, n1[3], n2[3], alpha, beta, poly;
    int exponent;
    frexpl(fmaxl(x,fmaxl(y,z)), &exponent);
    x = scalbnl(x,-exponent); y = scalbnl(y,-exponent); z = scalbnl(z,-exponent);
    pn_real sum = x+y+z, u, v, w, nBC[3], nBD[3], nCD[3], bisector[3];
    size_t i;
    pn_direction(state,B,C,nBC);
    pn_direction(state,B,D,nBD);
    pn_direction(state,C,D,nCD);
    /* x=u+v, y=u+w, z=v+w. At the largest angle use
       (a+b-c)/2 = ab |n1+n2|^2 / (2(a+b+c)). */
    if (z >= x && z >= y) {
        for (i = 0; i < 3; ++i) bisector[i] = nBC[i]+nBD[i];
        u = 0.5L*(x/sum)*y*dot3(bisector,bisector);
        v = x-u; w = y-u;
    } else if (y >= x) {
        for (i = 0; i < 3; ++i) bisector[i] = nCD[i]-nBC[i];
        v = 0.5L*(x/sum)*z*dot3(bisector,bisector);
        u = x-v; w = z-v;
    } else {
        for (i = 0; i < 3; ++i) bisector[i] = nBD[i]+nCD[i];
        w = 0.5L*(y/sum)*z*dot3(bisector,bisector);
        u = y-w; v = z-w;
    }
    pn_real u2 = u*u, u3 = u2*u, u4 = u2*u2, u5 = u4*u;
    pn_real v2 = v*v, v3 = v2*v, v4 = v2*v2;
    pn_real w2 = w*w, w3 = w2*w, w4 = w2*w2;

    if (A == B) {
        /* Eqs. (5.27)-(5.28) give alpha_B and beta_B. */
        poly = u4*(-2.0L)
             + u3*(6.0L*v - 2.0L*w)
             + u2*(18.0L*v2 + 26.0L*v*w - 4.0L*w2)
             + u*(10.0L*v3 + 22.0L*v2*w + 16.0L*v*w2 - 4.0L*w3)
             + (-6.0L*v3*w - 4.0L*v2*w2 + 4.0L*v*w3);
        alpha = poly/(4.0L*x*x*x*y*y*y*z*sum);
        poly = u5*(2.0L)
             + u4*(20.0L*v + 22.0L*w)
             + u3*(34.0L*v2 + 66.0L*v*w + 36.0L*w2)
             + u2*(16.0L*v3 + 20.0L*v2*w + 6.0L*v*w2 + 14.0L*w3)
             + u*(-24.0L*v3*w - 54.0L*v2*w2 - 42.0L*v*w3 - 2.0L*w4)
             + (8.0L*v3*w2 + 8.0L*v2*w3 - 2.0L*v*w4);
        beta = -poly/(4.0L*x*x*x*y*y*y*y*z*sum);
        pn_direction(state,A,C,n1);
        pn_direction(state,A,D,n2);
    } else if (A == C) {
        /* Eqs. (5.29)-(5.30) give alpha_C and beta_C. */
        poly = u3*(28.0L*v - 36.0L*w)
             + u2*(56.0L*v2 + 40.0L*v*w - 48.0L*w2)
             + u*(36.0L*v3 + 128.0L*v2*w + 64.0L*v*w2 + 4.0L*w3)
             + (8.0L*v4 + 60.0L*v3*w + 80.0L*v2*w2 + 36.0L*v*w3 + 8.0L*w4);
        alpha = poly/(16.0L*x*x*x*y*z*z*z*sum);
        poly = u4*(8.0L*v + 8.0L*w)
             + u3*(68.0L*v2 - 56.0L*v*w + 68.0L*w2)
             + u2*(112.0L*v3 + 104.0L*v2*w - 128.0L*v*w2 + 72.0L*w3)
             + u*(52.0L*v4 + 236.0L*v3*w + 72.0L*v2*w2 - 108.0L*v*w3 + 4.0L*w4)
             + (68.0L*v4*w + 140.0L*v3*w2 + 76.0L*v2*w3 + 4.0L*v*w4);
        beta = -poly/(16.0L*x*x*x*y*z*z*z*z*sum);
        pn_direction(state,A,B,n1);
        pn_direction(state,A,D,n2);
    } else { /* A == D */
        /* Eqs. (5.31)-(5.32) give alpha_D and beta_D. */
        poly = u3*(8.0L*v - 8.0L*w)
             + u2*(-8.0L*v*w - 24.0L*w2)
             + u*(-16.0L*v3 - 32.0L*v2*w - 8.0L*v*w2 - 8.0L*w3)
             + (-8.0L*v4 - 16.0L*v3*w + 8.0L*v*w3);
        alpha = -poly/(32.0L*x*x*x*y*y*y*z*z);
        poly = u4*(8.0L)
             + u3*(24.0L*v + 8.0L*w)
             + u2*(32.0L*v2 + 8.0L*v*w + 8.0L*w2)
             + u*(16.0L*v3 + 8.0L*v*w2 + 8.0L*w3)
             + (-16.0L*v3*w - 16.0L*v2*w2 - 8.0L*v*w3);
        beta = -poly/(32.0L*x*x*x*y*y*z*z*z);
        pn_direction(state,A,B,n1);
        pn_direction(state,A,C,n2);
        if (x <= y && x <= z) {
            /* In Eq. (5.7d), combine alpha_D and beta_D from Eqs. (5.31)-(5.32)
             * over a common denominator with h = y - z. Evaluate the vector
             * as (alpha_D + beta_D)*n_DB + beta_D*(n_DC - n_DB). */
            pn_real mean[3];
            for (i = 0; i < 3; ++i) mean[i] = (y*nBD[i]+z*nCD[i])/(y+z);
            pn_real h = x*dot3(nBC,mean);
            pn_real x2 = x*x, h2 = h*h;
            pn_real numerator = x2*x2*(6*z+5*h)
                              + x2*(z*(-8*z*z+8*h*z+8*h2)+2*h*h2)
                              + h2*h2*(2*z+h);
            pn_real combined = -numerator/(32*x*x*x*y*y*y*z*z*z);
            for (i = 0; i < 3; ++i) {
                pn_real dn = (x*nBC[i]+h*n1[i])/z;
                out[i] = scalbnl(combined*n1[i]+beta*dn, -4*exponent);
            }
            return finite3(out);
        }
    }
    for (i = 0; i < 3; ++i) out[i] = scalbnl(alpha*n1[i] + beta*n2[i], -4*exponent);
    return pn_isfinite(alpha) && pn_isfinite(beta) && finite3(out);
}

/* Paper II, Eqs. (3.6), (3.12), and (5.6). Sum over ordered triples
 * of distinct source labels B, C, D. The target A may coincide with a
 * source label. Return 4 (I_i)_A before applying c^-4. */
static int nonclosed_coefficient(const pn_state *state, size_t A,
                                 pn_real a_2PN_I_A[3]) {
    size_t B, C, D, k;
    pn_real residual[3] = {0};
    a_2PN_I_A[0] = a_2PN_I_A[1] = a_2PN_I_A[2] = 0.0L;
    for (B = 0; B < state->n; ++B) {
        for (C = 0; C < state->n; ++C) {
            if (C == B) continue;
            for (D = 0; D < state->n; ++D) {
                pn_real A_A_BCD[3], four_mu_B_mu_C_mu_D;
                int ok;
                if (D == B || D == C) continue;
                if (A == B || A == C || A == D)
                    ok = coincident_center_kernel(state, A, B, C, D, A_A_BCD);
                else
                    ok = distinct_center_kernel(state, A, B, C, D, A_A_BCD);
                if (!ok) return 0;
                four_mu_B_mu_C_mu_D = 4.0L*state->gm[B]*state->gm[C]*state->gm[D];
                if (!pn_isfinite(four_mu_B_mu_C_mu_D)) return 0;
                for (k = 0; k < 3; ++k) {
                    pn_add(four_mu_B_mu_C_mu_D*A_A_BCD[k], &a_2PN_I_A[k], &residual[k]);
                    if (!pn_isfinite(a_2PN_I_A[k])) return 0;
                }
            }
        }
    }
    for (k = 0; k < 3; ++k) a_2PN_I_A[k] += residual[k];
    return finite3(a_2PN_I_A);
}

/* Cache pair geometry and, in Newtonian mode, accumulate Eq. (3.5)
 * of Paper II once per pair. */
static pn_status prepare_geometry(pn_state *state, pn_real *newton, pn_real *residual) {
    for (size_t A = 0; A < state->n; ++A) {
        if (!finite3(state->positions+3*A) || !finite3(state->velocities+3*A))
            return PN_INVALID_ARGUMENT;
        for (size_t B = 0; B < A; ++B) {
            pn_pair local, *p = state->pairs ? &state->pairs[pn_pair_index(A,B)] : &local;
            for (size_t k = 0; k < 3; ++k)
                p->unit[k] = state->positions[3*A+k] - state->positions[3*B+k];
            p->r = hypotl(hypotl(p->unit[0],p->unit[1]),p->unit[2]);
            if (!pn_isfinite(p->r)) return PN_RANGE_ERROR;
            if (p->r == 0) return PN_INVALID_ARGUMENT;
            for (size_t k = 0; k < 3; ++k) p->unit[k] /= p->r;
            if (newton) {
                pn_real a = (state->gm[B]/p->r)/p->r, b = (state->gm[A]/p->r)/p->r;
                for (size_t k = 0; k < 3; ++k) {
                    pn_add(-a*p->unit[k], &newton[3*A+k], &residual[3*A+k]);
                    pn_add( b*p->unit[k], &newton[3*B+k], &residual[3*B+k]);
                }
            }
        }
    }
    return PN_OK;
}

acceleration_2pn_status acceleration_2PN(
    size_t n,
    int mode,
    const acceleration_2pn_real *positions,
    const acceleration_2pn_real *velocities,
    const acceleration_2pn_real *masses,
    acceleration_2pn_real G,
    acceleration_2pn_real c,
    acceleration_2pn_real *accelerations) {
    pn_real *gm, *temporary = NULL, c2 = 1.0L, c4 = 1.0L;
    pn_state state = {0};
    pn_real *residual = NULL;
    pn_environment saved_environment;
    size_t A, k, count;
    pn_status status;
    int need_1pn, need_2pn;

    if (mode < 0 || mode > 4 || n < 2 || n > SIZE_MAX/(3*sizeof(pn_real)) ||
        !positions || !velocities || !masses || !accelerations)
        return PN_INVALID_ARGUMENT;

    need_1pn = mode != 2;
    need_2pn = mode == 0 || mode == 4;

    size_t half = n%2 ? (n-1)/2 : n/2, other = n%2 ? n : n-1;
    if (need_1pn && (half > SIZE_MAX/sizeof(*state.pairs)/other ||
                     n > SIZE_MAX/sizeof(*state.body))) return PN_OUT_OF_MEMORY;

    gm = malloc(n*sizeof(*gm));
    if (!gm) return PN_OUT_OF_MEMORY;

    /* An intermediate overflow can still give a finite result. */
    if (hold_environment(&saved_environment) != 0) {
        free(gm);
        return PN_RANGE_ERROR;
    }

    if (!pn_isfinite(G) || !(G > 0) || !pn_isfinite(c) || !(c > 0)) {
        status = PN_INVALID_ARGUMENT;
        goto finish;
    }
    for (A = 0; A < n; ++A) {
        if (!pn_isfinite(masses[A]) || !(masses[A] > 0.0L)) {
            status = PN_INVALID_ARGUMENT;
            goto finish;
        }
        gm[A] = G*masses[A];
        if (!pn_isfinite(gm[A]) || !(gm[A] > 0.0L)) {
            status = PN_RANGE_ERROR;
            goto finish;
        }
    }

    state.n = n;
    state.gm = gm;
    state.positions = positions;
    state.velocities = velocities;
    count = n*3;
    temporary = calloc(count, sizeof(*temporary));
    if (!temporary) {
        status = PN_OUT_OF_MEMORY;
        goto finish;
    }
    if (mode == 2) {
        residual = calloc(count, sizeof(*residual));
        if (!residual) {
            status = PN_OUT_OF_MEMORY;
            goto finish;
        }
        status = prepare_geometry(&state, temporary, residual);
        if (status == PN_OK) {
            for (k = 0; k < count; ++k) {
                temporary[k] += residual[k];
                if (!pn_isfinite(temporary[k])) status = PN_RANGE_ERROR;
            }
        }
        goto finish;
    }
    state.pairs = malloc(half*other*sizeof(*state.pairs));
    state.body = calloc(n, sizeof(*state.body));
    if (!state.pairs || !state.body) {
        status = PN_OUT_OF_MEMORY;
        goto finish;
    }
    status = prepare_geometry(&state, NULL, NULL);
    if (status != PN_OK) goto finish;
    status = nc_prepare(&state, mode);
    if (status != PN_OK) goto finish;
    c2 = c*c;
    if (!pn_isfinite(c2) || c2 == 0.0L) {
        status = PN_RANGE_ERROR;
        goto finish;
    }
    if (need_2pn) {
        c4 = c2*c2;
        if (!pn_isfinite(c4) || c4 == 0.0L) {
            status = PN_RANGE_ERROR;
            goto finish;
        }
    }
    for (A = 0; A < n; ++A) {
        pn_real a_N[3], a_1PN[3], a_2PN_closed[3], a_2PN_I[3];
        status = nc_closed_coefficients(&state, A, need_1pn, need_2pn,
                                        a_N, a_1PN, a_2PN_closed);
        if (status != PN_OK) goto finish;

        if (need_2pn && !nonclosed_coefficient(&state, A, a_2PN_I)) {
            status = PN_RANGE_ERROR;
            goto finish;
        }

        /* Restore the powers of 1/c as in Paper II, Eq. (3.13). */
        for (k = 0; k < 3; ++k) {
            switch (mode) {
            case 0:
                temporary[3*A+k] = a_N[k] + a_1PN[k]/c2
                                  + (a_2PN_closed[k]+a_2PN_I[k])/c4;
                break;
            case 1:
                temporary[3*A+k] = a_N[k] + a_1PN[k]/c2;
                break;
            case 3:
                temporary[3*A+k] = a_1PN[k]/c2;
                break;
            case 4:
                temporary[3*A+k] = (a_2PN_closed[k]+a_2PN_I[k])/c4;
                break;
            default:
                status = PN_INVALID_ARGUMENT;
                goto finish;
            }
            if (!pn_isfinite(temporary[3*A+k])) {
                status = PN_RANGE_ERROR;
                goto finish;
            }
        }
    }

finish:
    if (status == PN_OK &&
        fetestexcept(FE_OVERFLOW | FE_UNDERFLOW | FE_DIVBYZERO | FE_INVALID))
        status = PN_RANGE_ERROR;
    if (restore_environment(&saved_environment) != 0) status = PN_RANGE_ERROR;
    if (status == PN_OK)
        memcpy(accelerations, temporary, count*sizeof(*temporary));
    free(residual);
    free(state.body);
    free(state.pairs);
    free(temporary);
    free(gm);
    return status;
}
