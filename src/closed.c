/* Closed harmonic-coordinate coefficients, with powers of 1/c factored out. */
#include "closed_internal.h"
#include <math.h>
#include <string.h>

#if defined(__clang__)
#pragma STDC FENV_ACCESS ON
#endif

typedef pn_real real_t;
typedef struct { size_t n; const real_t *gms; unsigned order; } PNConstants;
static real_t dot3(const real_t a[3], const real_t b[3]) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
static void load_velocity(const pn_state *state, size_t body, real_t v[3]) {
    size_t k;
    for (k=0;k<3;++k) v[k]=state->velocities[3*body+k];
}

static real_t delta3(size_t i, size_t j) {
    return (i == j) ? 1.0L : 0.0L;
}

static void project_vector(const real_t n[3], const real_t w[3], real_t out[3]) {
    size_t i;
    real_t n_dot_w = dot3(n, w);

    for (i = 0; i < 3; i++) {
        out[i] = w[i] - n[i] * n_dot_w;
    }
}

static void build_projection_tensor(const real_t n[3], real_t P[3][3]) {
    size_t i, j;

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            P[i][j] = delta3(i, j) - n[i] * n[j];
        }
    }
}

static int compute_pair_geometry(const pn_state *state, size_t A, size_t B,
                                 real_t n_AB[3], real_t *r_AB) {
    if (A == B) return 0;
    *r_AB = pn_geometry(state, A, B)->r;
    pn_direction(state, A, B, n_AB);
    return 1;
}

static int compute_gm_sum_over_r(size_t B,
                          const PNConstants *constants,
                          const pn_state *state,
                          real_t *sum_value) {
    size_t C;
    real_t residual = 0;

    *sum_value = 0.0L;

    for (C = 0; C < constants->n; C++) {
        real_t n_BC[3], r_BC;

        if (C == B) {
            continue;
        }

        if (!compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
            return 0;
        }

        pn_add(constants->gms[C]/r_BC, sum_value, &residual);
    }
    *sum_value += residual;

    return 1;
}

/* Pair-distance and unit-vector time derivatives in Paper I, Eq. (C.5). */
static int compute_dot_r_and_dot_n_for_pair(const pn_state *state,
                                     size_t A,
                                     size_t B,
                                     real_t *dot_r_AB,
                                     real_t dot_n_AB[3]) {
    real_t n_AB[3], r_AB;
    real_t vA[3], vB[3], dv[3];
    size_t i;

    if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
        return 0;
    }

    load_velocity(state, A, vA);
    load_velocity(state, B, vB);

    for (i = 0; i < 3; i++) {
        dv[i] = vA[i] - vB[i];
    }

    *dot_r_AB = dot3(n_AB, dv);
    for (i = 0; i < 3; i++) {
        dot_n_AB[i] = (dv[i] - (*dot_r_AB) * n_AB[i]) / r_AB;
    }

    return 1;
}

/* Newtonian acceleration in Paper I, Eq. (III.17). */
static int compute_newtonian_acceleration_for_body(size_t B,
                                            const PNConstants *constants,
                                            const pn_state *state,
                                            real_t aN[3]) {
    size_t C, i;
    real_t residual[3] = {0};

    for (i = 0; i < 3; i++) {
        aN[i] = 0.0L;
    }

    for (C = 0; C < constants->n; C++) {
        real_t n_BC[3], r_BC;
        real_t coeff;

        if (C == B) {
            continue;
        }

        if (!compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
            return 0;
        }

        coeff = -(constants->gms[C]/r_BC)/r_BC;
        for (i = 0; i < 3; i++) {
            pn_add(coeff*n_BC[i], &aN[i], &residual[i]);
        }
    }
    for (i = 0; i < 3; ++i) aN[i] += residual[i];

    return 1;
}

/* Newtonian jerk in Paper I, Eq. (A.4). */
static int compute_newtonian_jerk_for_body(size_t B,
                                    const PNConstants *constants,
                                    const pn_state *state,
                                    real_t jerk[3]) {
    size_t C, i;
    real_t vB[3];

    load_velocity(state, B, vB);
    for (i = 0; i < 3; i++) {
        jerk[i] = 0.0L;
    }

    for (C = 0; C < constants->n; C++) {
        real_t n_BC[3], r_BC;
        real_t vC[3], dv[3];
        real_t n_dot_dv;
        real_t coeff;

        if (C == B) {
            continue;
        }

        if (!compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
            return 0;
        }

        load_velocity(state, C, vC);
        for (i = 0; i < 3; i++) {
            dv[i] = vB[i] - vC[i];
        }

        n_dot_dv = dot3(n_BC, dv);
        coeff = -((constants->gms[C]/r_BC)/r_BC)/r_BC;

        for (i = 0; i < 3; i++) {
            jerk[i] += coeff * (dv[i] - 3.0L * n_dot_dv * n_BC[i]);
        }
    }

    return 1;
}

/* Compute r_AB - r_AC using the source separation directly. */
static real_t radial_difference(const pn_state *state, size_t B, size_t C,
                                const real_t nB[3], real_t rB,
                                const real_t nC[3], real_t rC, real_t d[3]) {
    real_t mean[3], sum = rB + rC;
    for (size_t i = 0; i < 3; ++i) {
        d[i] = state->positions[3*C+i] - state->positions[3*B+i];
        mean[i] = (rB/sum)*nB[i] + (rC/sum)*nC[i];
    }
    if (rB == 0.0L) return -rC;
    if (rC == 0.0L) return rB;
    return dot3(d, mean);
}


/* Combine the snap terms from Paper I, Eqs. (C.15) and (C.33), using
 * the weights in Eq. (III.15). Sum the Newtonian snap in Eq. (A.5)
 * over unordered pairs. */
static int compute_snap_contribution(size_t A, const PNConstants *constants,
                                     const pn_state *state, real_t out[3]) {
    size_t B, C, i;
    for (i = 0; i < 3; ++i) out[i] = 0.0L;

    for (B = 0; B < constants->n; ++B) {
        real_t nB[3] = {0}, rB = 0, aB[3], vB[3];
        if (B != A && !compute_pair_geometry(state, A, B, nB, &rB)) return 0;
        memcpy(aB, state->body[B].newton, sizeof aB);
        load_velocity(state, B, vB);

        for (C = B + 1; C < constants->n; ++C) {
            real_t nC[3] = {0}, rC = 0, nBC[3], rBC, aC[3], vC[3];
            real_t d[3], dv[3], da[3], bracket[3], residual[3];
            real_t radial_v, radial_a, radial_change, b_dot, residual_dot, factor;
            if (C != A && !compute_pair_geometry(state, A, C, nC, &rC)) return 0;
            if (!compute_pair_geometry(state, B, C, nBC, &rBC)) return 0;
            memcpy(aC, state->body[C].newton, sizeof aC);
            load_velocity(state, C, vC);
            for (i = 0; i < 3; ++i) {
                dv[i] = vB[i] - vC[i];
                da[i] = aB[i] - aC[i];
            }
            radial_v = dot3(nBC, dv);
            radial_a = dot3(nBC, da);
            factor = 3.0L * (radial_a + (dot3(dv, dv) - 5.0L*radial_v*radial_v)/rBC);
            radial_change = radial_difference(state, B, C, nB, rB, nC, rC, d);
            for (i = 0; i < 3; ++i) {
                bracket[i] = da[i] - 6.0L*(radial_v/rBC)*dv[i] - factor*nBC[i];
                residual[i] = d[i] - radial_change*nB[i];
            }
            b_dot = dot3(nB, bracket);
            residual_dot = dot3(residual, bracket);
            for (i = 0; i < 3; ++i) {
                /* Difference of r(15 I - n n^T) acting on the pair snap. */
                real_t weighted = (15.0L*radial_change*bracket[i]
                                   - d[i]*b_dot - nC[i]*residual_dot)/8.0L;
                out[i] -= ((weighted/rBC)*(constants->gms[B]/rBC))
                          * (constants->gms[C]/rBC);
            }
        }
    }
    return 1;
}

/* Order-reduced EIH coefficient of c^-2 in Paper I, Eq. (III.18). */
static int compute_1pn_acceleration_for_body(size_t A,
                                      const PNConstants *constants,
                                      const pn_state *state,
                                      real_t a1PN[3]) {
    size_t i, B, C;
    real_t vA[3];
    real_t vA2;
    real_t sum_gm_over_r_A;

    load_velocity(state, A, vA);
    vA2 = dot3(vA, vA);

    sum_gm_over_r_A = state->body[A].potential;

    for (i = 0; i < 3; i++) {
        a1PN[i] = 0.0L;
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3], vB2, vA_dot_vB, nAB_dot_vB;
        real_t bracket_scalar;
        real_t inner_sum_B = 0.0L;

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }

        load_velocity(state, B, vB);
        vB2 = dot3(vB, vB);
        vA_dot_vB = dot3(vA, vB);
        nAB_dot_vB = dot3(n_AB, vB);

        inner_sum_B = state->body[B].potential;

        bracket_scalar = vA2
                       + 2.0L * vB2
                       - 4.0L * vA_dot_vB
                       - 1.5L * nAB_dot_vB * nAB_dot_vB
                       - 4.0L * sum_gm_over_r_A
                       - inner_sum_B;

        for (i = 0; i < 3; i++) {
            a1PN[i] += -constants->gms[B] * n_AB[i] * bracket_scalar / (r_AB * r_AB);
        }

        for (C = 0; C < constants->n; ++C) {
            real_t nBC[3], rBC, weight[3], projection;
            if (C == B || (C != A && C < B)) continue;
            if (!compute_pair_geometry(state, B, C, nBC, &rBC)) return 0;
            projection = dot3(n_AB, nBC);
            if (C == A) {
                for (i = 0; i < 3; ++i)
                    weight[i] = (7.0L*nBC[i] + n_AB[i]*projection)/r_AB;
            } else {
                real_t nC[3], rC, d[3], dn[3], dr, inverse_diff, diff_projection;
                if (!compute_pair_geometry(state, A, C, nC, &rC)) return 0;
                dr = radial_difference(state, B, C, n_AB, r_AB, nC, rC, d);
                inverse_diff = -(dr/r_AB)/rC;
                for (i = 0; i < 3; ++i)
                    dn[i] = r_AB >= rC ? (d[i] - dr*nC[i])/r_AB
                                        : (d[i] - dr*n_AB[i])/rC;
                diff_projection = dot3(dn, nBC);
                /* Difference of (7 I + n n^T)/r for the two sources. */
                for (i = 0; i < 3; ++i)
                    weight[i] = inverse_diff*(7.0L*nBC[i] + n_AB[i]*projection)
                              + (dn[i]*projection + nC[i]*diff_projection)/rC;
            }
            for (i = 0; i < 3; ++i)
                a1PN[i] -= 0.5L*(constants->gms[B]/rBC)
                                *((constants->gms[C]/rBC)*weight[i]);
        }

        for (i = 0; i < 3; i++) {
            a1PN[i] += constants->gms[B] * (vA[i] - vB[i])
                     * (4.0L * dot3(n_AB, vA) - 3.0L * nAB_dot_vB) / (r_AB * r_AB);
        }
    }

    return 1;
}

/* The c^-2 coefficient of the regularized V in Paper I, Eq. (C.12).
 * The leading Newtonian potential is cached separately. */
static int compute_V_for_body(size_t A,
                       const PNConstants *constants,
                       const pn_state *state,
                       real_t *V_A) {
    size_t B;
    real_t value = 0.0L;

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3], vB2, n_dot_vB;
        real_t aB_N[3], n_dot_aB_N;
        real_t sum_C;

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }

        load_velocity(state, B, vB);
        vB2 = dot3(vB, vB);
        n_dot_vB = dot3(n_AB, vB);

        memcpy(aB_N, state->body[B].newton, sizeof aB_N);
        n_dot_aB_N = dot3(n_AB, aB_N);

        sum_C = state->body[B].potential / r_AB;

        value += constants->gms[B] / 2.0L * (
            (4.0L * vB2 - n_dot_vB * n_dot_vB) / r_AB
            - 2.0L * sum_C
            - n_dot_aB_N
        );
    }

    *V_A = value;
    return 1;
}

/* Leading coefficient of the regularized V_i in Paper I, Eq. (C.14). */
static int compute_Vi_for_body(size_t A,
                        const PNConstants *constants,
                        const pn_state *state,
                        real_t Vi_A[3]) {
    for (size_t i = 0; i < 3; ++i) Vi_A[i] = 0;
    for (size_t B = 0; B < state->n; ++B) {
        if (B == A) continue;
        real_t weight = constants->gms[B]/pn_geometry(state,A,B)->r;
        for (size_t i = 0; i < 3; ++i) Vi_A[i] += weight*state->velocities[3*B+i];
    }
    return 1;
}

/* Paper I, Eq. (C.18). */
static int compute_Wij_for_body(size_t A,
                         const PNConstants *constants,
                         const pn_state *state,
                         real_t Wij_A[3][3]) {
    size_t i, j, B, C;
    real_t gmA;

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            Wij_A[i][j] = 0.0L;
        }
    }

    gmA = constants->gms[A];

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3], vB2;

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }

        load_velocity(state, B, vB);
        vB2 = dot3(vB, vB);

        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                real_t delta_ij = (i == j) ? 1.0L : 0.0L;

                Wij_A[i][j] += constants->gms[B] / r_AB *
                               (vB[i] * vB[j] - delta_ij * vB2);

                Wij_A[i][j] += -(constants->gms[B] * constants->gms[B] / 4.0L) *
                               (delta_ij - n_AB[i] * n_AB[j]) / (r_AB * r_AB);

                Wij_A[i][j] += -gmA * constants->gms[B] *
                               (2.0L * n_AB[i] * n_AB[j] - delta_ij) / (r_AB * r_AB);
            }
        }
    }

    for (B = 0; B < constants->n; B++) {
        if (B == A) {
            continue;
        }

        for (C = B + 1; C < constants->n; C++) {
            real_t n_BC[3], n_AC[3], n_AB[3];
            real_t r_BC, r_AC, r_AB;
            real_t S_ABC;

            if (C == A) {
                continue;
            }

            if (!compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
                return 0;
            }
            if (!compute_pair_geometry(state, A, C, n_AC, &r_AC)) {
                return 0;
            }
            if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
                return 0;
            }

            S_ABC = r_AB + r_AC + r_BC;

            for (i = 0; i < 3; i++) {
                for (j = 0; j < 3; j++) {
                    real_t delta_ij = (i == j) ? 1.0L : 0.0L;
                    real_t sym_BC_AC = 0.5L * (n_BC[i] * n_AC[j] + n_BC[j] * n_AC[i]);
                    real_t sym_BC_AB = 0.5L * (n_BC[i] * n_AB[j] + n_BC[j] * n_AB[i]);
                    real_t sym_AB_AC = 0.5L * (n_AB[i] * n_AC[j] + n_AB[j] * n_AC[i]);
                    real_t term1;
                    real_t term2;

                    term1 = 2.0L * (n_BC[i] * n_BC[j] - delta_ij) / (r_BC * S_ABC);

                    term2 = (2.0L * n_BC[i] * n_BC[j]
                            + 2.0L * sym_BC_AC
                            - 2.0L * sym_BC_AB
                            - 2.0L * sym_AB_AC) / (S_ABC * S_ABC);

                    Wij_A[i][j] += -constants->gms[B] * constants->gms[C] *
                                   (term1 + term2);
                }
            }
        }
    }

    return 1;
}

/* G^2 times Omega_B from Paper I, Eq. (C.28), grouped using G*m_C. */
static int compute_Omega_for_body(size_t B,
                           const PNConstants *constants,
                           const pn_state *state,
                           real_t *Omega_B) {
    /* Diagonal and unordered cross terms give (3/2) U_B^2. */
    real_t U = state->body[B].potential;
    real_t sum = 0, residual = 0;
    for (size_t C = 0; C < state->n; ++C) {
        if (C != B)
            pn_add((constants->gms[C]/pn_geometry(state,B,C)->r)*state->body[C].potential,
                   &sum, &residual);
    }
    *Omega_B = 1.5L*U*U - 2.0L*(sum+residual);
    return 1;
}

/* G times Sigma_B from Paper I, Eq. (C.29), using G*m_C. */
static int compute_Sigma_for_body(size_t B,
                           const PNConstants *constants,
                           const pn_state *state,
                           real_t *Sigma_B) {
    size_t C;
    real_t value = 0.0L;

    for (C = 0; C < constants->n; C++) {
        real_t n_BC[3], r_BC;
        real_t vC[3], vC2;
        real_t inner_sum = 0.0L;
        real_t bracket2;

        if (C == B) {
            continue;
        }

        if (!compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
            return 0;
        }

        load_velocity(state, C, vC);
        vC2 = dot3(vC, vC);

        inner_sum = state->body[C].potential;

        bracket2 = -dot3(n_BC, state->body[C].newton);
        bracket2 += (vC2 - dot3(n_BC, vC) * dot3(n_BC, vC)) / r_BC;

        value += constants->gms[C] / r_BC * (1.5L * vC2 - inner_sum)
               + 0.5L * constants->gms[C] * bracket2;
    }

    *Sigma_B = value;
    return 1;
}

/* T_B from Paper I, Eq. (C.32). */
static int compute_T_for_body(size_t B,
                       const PNConstants *constants,
                       const pn_state *state,
                       real_t *T_B) {
    size_t C;
    real_t vB[3], vB2, sum_gm_over_r, Omega_B, Sigma_B;
    real_t value;

    load_velocity(state, B, vB);
    vB2 = dot3(vB, vB);

    if (!compute_Omega_for_body(B, constants, state, &Omega_B) ||
        !compute_Sigma_for_body(B, constants, state, &Sigma_B)) return 0;
    sum_gm_over_r = state->body[B].potential;

    value = 0.875L * vB2 * vB2
          + 0.5L * vB2 * sum_gm_over_r
          + Omega_B
          - Sigma_B;

    for (C = 0; C < constants->n; C++) {
        real_t n_BC[3], r_BC;
        real_t vC[3], vC2;

        if (C == B) {
            continue;
        }

        if (!compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
            return 0;
        }

        load_velocity(state, C, vC);
        vC2 = dot3(vC, vC);

        value += -4.0L * constants->gms[C] * dot3(vC, vB) / r_BC
               + 4.0L * constants->gms[C] * vC2 / r_BC;
    }

    *T_B = value;
    return 1;
}

/* The c^-2 and c^-4 coefficients of the regularized grad(V) in Paper I,
 * Eq. (C.24). The snap terms from Eq. (C.33) are accumulated separately. */
static int compute_gradV_for_body(size_t A,
                           const PNConstants *constants,
                           const pn_state *state,
                           real_t gradV_1[3], real_t gradV_2[3]) {
    size_t i, B, C, D;

    for (i = 0; i < 3; i++) {
        gradV_1[i] = gradV_2[i] = 0.0L;
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3], aB_N[3], jerkB[3];
        real_t alpha_B, beta_B, gamma_B;
        real_t vB2, aB2, vB_dot_aB, vB_dot_jerkB;
        real_t sum_gm_over_r_B;
        real_t Phi_B, Psi_B, Xi_B, T_B;
        real_t q_B;
        real_t Xi_sum = 0.0L;
        real_t proj_vB[3], proj_aB[3], proj_jerkB[3];

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }
        memcpy(aB_N, state->body[B].newton, sizeof aB_N);
        memcpy(jerkB, state->body[B].jerk, sizeof jerkB);
        sum_gm_over_r_B = state->body[B].potential;
        T_B = state->body[B].T;

        load_velocity(state, B, vB);
        vB2 = dot3(vB, vB);
        aB2 = dot3(aB_N, aB_N);
        vB_dot_aB = dot3(vB, aB_N);
        vB_dot_jerkB = dot3(vB, jerkB);
        alpha_B = dot3(n_AB, vB);
        beta_B = dot3(n_AB, aB_N);
        gamma_B = dot3(n_AB, jerkB);
        q_B = vB2 - alpha_B * alpha_B;

        project_vector(n_AB, vB, proj_vB);
        project_vector(n_AB, aB_N, proj_aB);
        project_vector(n_AB, jerkB, proj_jerkB);

        Phi_B = 1.5L * vB2 - sum_gm_over_r_B;
        Psi_B = 3.0L * vB_dot_aB;

        for (C = 0; C < constants->n; C++) {
            real_t n_BC[3], r_BC;
            real_t vC[3], aC_N[3], dv[3], da[3];
            real_t n_dot_dv;
            real_t dv2;

            if (C == B) {
                continue;
            }

            if (!compute_pair_geometry(state, B, C, n_BC, &r_BC)) return 0;
            memcpy(aC_N, state->body[C].newton, sizeof aC_N);

            load_velocity(state, C, vC);
            dv2 = 0.0L;
            for (i = 0; i < 3; i++) {
                dv[i] = vB[i] - vC[i];
                da[i] = aB_N[i] - aC_N[i];
                dv2 += dv[i] * dv[i];
            }

            n_dot_dv = dot3(n_BC, dv);
            Psi_B += constants->gms[C] * n_dot_dv / (r_BC * r_BC);
            Xi_sum += constants->gms[C] * (
                dot3(n_BC, da) / (r_BC * r_BC)
                + (dv2 - 3.0L * n_dot_dv * n_dot_dv) / (r_BC * r_BC * r_BC)
            );
        }

        Xi_B = 3.0L * aB2 + 3.0L * vB_dot_jerkB + Xi_sum;

        for (i = 0; i < 3; i++) {
            real_t A_term;
            real_t B_term;

            A_term = ((-4.0L * vB2 + alpha_B * alpha_B) * n_AB[i]
                    - 2.0L * alpha_B * proj_vB[i]) / (r_AB * r_AB);

            A_term += 2.0L * sum_gm_over_r_B * n_AB[i] / (r_AB*r_AB);

            A_term += -proj_aB[i] / r_AB;
            gradV_1[i] += constants->gms[B] * A_term / 2.0L;

            B_term = -n_AB[i] * T_B / (r_AB * r_AB)
                   + 0.5L * n_AB[i] * Xi_B
                   - proj_vB[i] * Psi_B / r_AB;

            B_term += 0.5L * Phi_B * (
                -(q_B * n_AB[i] + 2.0L * alpha_B * proj_vB[i]) / (r_AB * r_AB)
                - proj_aB[i] / r_AB
            );

            B_term += 0.125L * (
                (3.0L / (r_AB * r_AB)) * (-4.0L * alpha_B * q_B * proj_vB[i] - q_B * q_B * n_AB[i])
                - (6.0L / r_AB) * (q_B * proj_aB[i] - 2.0L * alpha_B * beta_B * proj_vB[i])
                - (12.0L * vB_dot_aB / r_AB) * proj_vB[i]
                + 4.0L * gamma_B * proj_vB[i]
                + 4.0L * alpha_B * proj_jerkB[i]
                + 6.0L * beta_B * proj_aB[i]
                + (4.0L * alpha_B * gamma_B + 3.0L * beta_B * beta_B + 3.0L * aB2
                   + 4.0L * vB_dot_jerkB) * n_AB[i]
            );

            for (C = 0; C < constants->n; C++) {
                real_t n_BC[3], r_BC;
                real_t aC_N[3], vC[3], dv_BC[3];
                real_t Lambda_BC, M_BC;
                real_t proj_nBC[3], proj_dv_BC[3], sum_D3_vec[3];
                real_t sum_D1 = 0.0L;
                real_t sum_D2 = 0.0L;

                if (C == B) {
                    continue;
                }

                if (!compute_pair_geometry(state, B, C, n_BC, &r_BC)) return 0;
                memcpy(aC_N, state->body[C].newton, sizeof aC_N);

                load_velocity(state, C, vC);
                project_vector(n_AB, n_BC, proj_nBC);
                /* Evaluate the inner sums of Eqs. (C.30) and (C.33) using
                 * cached Newtonian potentials at B and C and acceleration at C. */
                sum_D1 = sum_gm_over_r_B;
                sum_D2 = state->body[C].potential + 0.5L*r_BC*dot3(n_BC,aC_N);
                project_vector(n_AB, aC_N, sum_D3_vec);

                for (D = 0; D < 3; D++) {
                    dv_BC[D] = vB[D] - vC[D];
                }
                project_vector(n_AB, dv_BC, proj_dv_BC);

                Lambda_BC = vB2 + 2.0L * dot3(vC, vC) - 4.0L * dot3(vB, vC)
                          - 1.5L * dot3(n_BC, vC) * dot3(n_BC, vC)
                          - 4.0L * sum_D1
                          - sum_D2;

                M_BC = 4.0L * dot3(n_BC, vB) - 3.0L * dot3(n_BC, vC);

                B_term += 0.5L * constants->gms[C] * proj_nBC[i] * Lambda_BC / (r_BC * r_BC * r_AB);
                B_term -= 1.75L * constants->gms[C] * (sum_D3_vec[i]/r_BC) / r_AB;
                B_term += -0.5L * constants->gms[C] * proj_dv_BC[i] * M_BC / (r_BC * r_BC * r_AB);
            }

            gradV_2[i] += constants->gms[B] * B_term;
        }
    }

    return 1;
}

/* Paper I, Eq. (C.34). */
static int compute_V_gradV_for_body(size_t A,
                             const PNConstants *constants,
                             const pn_state *state,
                             real_t V_gradV_A[3]) {
    size_t i, B, C;
    real_t V_N = 0.0L;
    real_t V_1PN_half = 0.0L;   
    real_t gradV_N[3] = {0.0L, 0.0L, 0.0L};
    real_t gradV_1PN_half[3] = {0.0L, 0.0L, 0.0L};

    if (constants == NULL || state == NULL || V_gradV_A == NULL) {
        return 0;
    }


    
    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3], vB2, alpha_B;
        real_t aB_N[3], beta_B;
        real_t sum_C;
        real_t V_bracket_B;

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }

        load_velocity(state, B, vB);
        vB2 = dot3(vB, vB);
        alpha_B = dot3(n_AB, vB);

        memcpy(aB_N, state->body[B].newton, sizeof aB_N);
        beta_B = dot3(n_AB, aB_N);

        sum_C = state->body[B].potential / r_AB;

        V_N += constants->gms[B] / r_AB;

        V_bracket_B =
            (4.0L * vB2 - alpha_B * alpha_B) / r_AB
            - 2.0L * sum_C
            - beta_B;

        V_1PN_half += 0.5L * constants->gms[B] * V_bracket_B;
    }

    for (i = 0; i < 3; i++) {
        gradV_N[i] = 0.0L;
        gradV_1PN_half[i] = 0.0L;
    }

    for (C = 0; C < constants->n; C++) {
        real_t n_AC[3], r_AC;
        real_t vC[3], vC2, alpha_C;
        real_t aC_N[3];
        real_t proj_vC[3], proj_aC[3];
        real_t A_term[3];

        if (C == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, C, n_AC, &r_AC)) {
            return 0;
        }

        load_velocity(state, C, vC);
        vC2 = dot3(vC, vC);
        alpha_C = dot3(n_AC, vC);

        memcpy(aC_N, state->body[C].newton, sizeof aC_N);

        project_vector(n_AC, vC, proj_vC);
        project_vector(n_AC, aC_N, proj_aC);

        for (i = 0; i < 3; i++) {
            gradV_N[i] += -constants->gms[C] * n_AC[i] / (r_AC * r_AC);

            A_term[i] =
                ((-4.0L * vC2 + alpha_C * alpha_C) * n_AC[i]
                 - 2.0L * alpha_C * proj_vC[i])
                / (r_AC * r_AC);

            for (B = 0; B < constants->n; B++) {
                real_t n_CB[3], r_CB;

                if (B == C) {
                    continue;
                }

                if (!compute_pair_geometry(state, C, B, n_CB, &r_CB)) {
                    return 0;
                }

                A_term[i] +=
                    2.0L * constants->gms[B] * n_AC[i]
                    / (r_AC * r_AC * r_CB);
            }

            A_term[i] += -proj_aC[i] / r_AC;

            gradV_1PN_half[i] += 0.5L * constants->gms[C] * A_term[i];
        }
    }

    for (i = 0; i < 3; i++) {
        V_gradV_A[i] = constants->order == 0 ? V_N * gradV_N[i]
            : V_N * gradV_1PN_half[i] + V_1PN_half * gradV_N[i];
    }

    return 1;
}

/* Paper I, Eq. (C.35). */
static int compute_gradVj_for_body(size_t A,
                            const PNConstants *constants,
                            const pn_state *state,
                            real_t gradVj_A[3][3]) {
    size_t i, j, B;

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            gradVj_A[i][j] = 0.0L;
        }
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3], aB_N[3], jerkB[3];
        real_t vB2, alpha_B;
        real_t sum_gm_over_r_B = 0.0L;
        real_t proj_vB[3], proj_aB[3];

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) return 0;
        memcpy(aB_N, state->body[B].newton, sizeof aB_N);
        memcpy(jerkB, state->body[B].jerk, sizeof jerkB);
        sum_gm_over_r_B = state->body[B].potential;

        load_velocity(state, B, vB);
        vB2 = dot3(vB, vB);
        alpha_B = dot3(n_AB, vB);
        project_vector(n_AB, vB, proj_vB);
        project_vector(n_AB, aB_N, proj_aB);

        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                if (constants->order == 0) gradVj_A[i][j] += -constants->gms[B] * n_AB[i] * vB[j] / (r_AB * r_AB);
            }
        }

        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                real_t correction;

                correction = vB[j] / (r_AB * r_AB) * (
                    (-vB2 + 1.5L * alpha_B * alpha_B + sum_gm_over_r_B) * n_AB[i]
                    - alpha_B * vB[i]
                );

                correction += -0.5L * vB[j] * proj_aB[i] / r_AB;
                correction += -proj_vB[i] * aB_N[j] / r_AB;
                correction += 0.5L * n_AB[i] * jerkB[j];

                if (constants->order == 1) gradVj_A[i][j] += constants->gms[B] * correction;
            }
        }
    }

    return 1;
}

/* Paper I, Eq. (C.57). */
static int compute_Vj_gradVj_for_body(size_t A,
                               const PNConstants *constants,
                               const pn_state *state,
                               real_t Vj_gradVj_A[3]) {
    size_t i, B, C;

    for (i = 0; i < 3; i++) {
        Vj_gradVj_A[i] = 0.0L;
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3], vB2;

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }

        load_velocity(state, B, vB);
        vB2 = dot3(vB, vB);

        for (i = 0; i < 3; i++) {
            Vj_gradVj_A[i] += -constants->gms[B] * constants->gms[B] * vB2 * n_AB[i] / (r_AB * r_AB * r_AB);
        }

        for (C = B + 1; C < constants->n; C++) {
            real_t n_AC[3], r_AC;
            real_t vC[3];

            if (C == A) {
                continue;
            }

            if (!compute_pair_geometry(state, A, C, n_AC, &r_AC)) {
                return 0;
            }

            load_velocity(state, C, vC);
            for (i = 0; i < 3; i++) {
                real_t dot_vB_vC = dot3(vB, vC);

                Vj_gradVj_A[i] += -constants->gms[B] * constants->gms[C] * dot_vB_vC
                                * (n_AB[i] / (r_AB * r_AB * r_AC) + n_AC[i] / (r_AC * r_AC * r_AB));
            }
        }
    }

    return 1;
}

/* Paper I, Eq. (C.58). */
static int compute_V2_gradV_for_body(size_t A,
                              const PNConstants *constants,
                              const pn_state *state,
                              real_t V2_gradV_A[3]) {
    real_t V2_A;
    size_t i, D;

    V2_A = state->body[A].potential * state->body[A].potential;

    for (i = 0; i < 3; i++) {
        V2_gradV_A[i] = 0.0L;
    }

    for (D = 0; D < constants->n; D++) {
        real_t n_AD[3], r_AD;

        if (D == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, D, n_AD, &r_AD)) {
            return 0;
        }

        for (i = 0; i < 3; i++) {
            V2_gradV_A[i] += constants->gms[D] * n_AD[i] / (r_AD * r_AD);
        }
    }

    for (i = 0; i < 3; i++) {
        V2_gradV_A[i] *= -V2_A;
    }

    return 1;
}

/* Paper I, Eq. (C.59). */
static int compute_Vj_gradV_for_body(size_t A,
                              const PNConstants *constants,
                              const pn_state *state,
                              real_t Vj_gradV_A[3][3]) {
    size_t i, j, B, C;

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            Vj_gradV_A[i][j] = 0.0L;
        }
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3];

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }

        load_velocity(state, B, vB);
        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                Vj_gradV_A[i][j] += -constants->gms[B] * constants->gms[B] * vB[j] * n_AB[i] / (r_AB * r_AB * r_AB);
            }
        }

        for (C = B + 1; C < constants->n; C++) {
            real_t n_AC[3], r_AC;
            real_t vC[3];

            if (C == A) {
                continue;
            }

            if (!compute_pair_geometry(state, A, C, n_AC, &r_AC)) {
                return 0;
            }

            load_velocity(state, C, vC);
            for (i = 0; i < 3; i++) {
                for (j = 0; j < 3; j++) {
                    Vj_gradV_A[i][j] += -constants->gms[B] * constants->gms[C] *
                                        (vB[j] * n_AC[i] / (r_AB * r_AC * r_AC)
                                       + vC[j] * n_AB[i] / (r_AC * r_AB * r_AB));
                }
            }
        }
    }

    return 1;
}

/* Paper I, Eq. (C.60). */
static int compute_V_gradVj_for_body(size_t A,
                              const PNConstants *constants,
                              const pn_state *state,
                              real_t V_gradVj_A[3][3]) {
    size_t i, j, B, C;

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            V_gradVj_A[i][j] = 0.0L;
        }
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3];

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }

        load_velocity(state, B, vB);
        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                V_gradVj_A[i][j] += -constants->gms[B] * constants->gms[B] * vB[j] * n_AB[i] / (r_AB * r_AB * r_AB);
            }
        }

        for (C = B + 1; C < constants->n; C++) {
            real_t n_AC[3], r_AC;
            real_t vC[3];

            if (C == A) {
                continue;
            }

            if (!compute_pair_geometry(state, A, C, n_AC, &r_AC)) {
                return 0;
            }

            load_velocity(state, C, vC);
            for (i = 0; i < 3; i++) {
                for (j = 0; j < 3; j++) {
                    V_gradVj_A[i][j] += -constants->gms[B] * constants->gms[C] *
                                        (vB[j] * n_AB[i] / (r_AB * r_AB * r_AC)
                                       + vC[j] * n_AC[i] / (r_AC * r_AC * r_AB));
                }
            }
        }
    }

    return 1;
}

/* Paper I, Eq. (C.36). */
static int compute_gradRj_for_body(size_t A,
                            const PNConstants *constants,
                            const pn_state *state,
                            real_t gradRj_A[3][3]) {
    size_t i, j, k, B, C;
    real_t gmA = constants->gms[A];
    real_t vA[3];

    load_velocity(state, A, vA);
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            gradRj_A[i][j] = 0.0L;
        }
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3], alpha_B;
        real_t proj_vB[3];

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }

        load_velocity(state, B, vB);
        alpha_B = dot3(n_AB, vB);
        project_vector(n_AB, vB, proj_vB);

        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                gradRj_A[i][j] += gmA * constants->gms[B] * n_AB[i] * (vA[j] - vB[j]) / (r_AB * r_AB * r_AB);

                gradRj_A[i][j] += (constants->gms[B] * constants->gms[B] / 8.0L) / (r_AB * r_AB * r_AB)
                                * (2.0L * n_AB[i] * proj_vB[j]
                                   + alpha_B * (delta3(i, j) - n_AB[i] * n_AB[j])
                                   + n_AB[j] * proj_vB[i]);
            }
        }
    }

    for (B = 0; B < constants->n; B++) {
        if (B == A) {
            continue;
        }

        for (C = B + 1; C < constants->n; C++) {
            real_t n_AB[3], n_AC[3], n_BC[3];
            real_t r_AB, r_AC, r_BC;
            real_t vB[3], vC[3];

            if (C == A) {
                continue;
            }

            if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
                !compute_pair_geometry(state, A, C, n_AC, &r_AC) ||
                !compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
                return 0;
            }

            load_velocity(state, B, vB);
            load_velocity(state, C, vC);

            for (i = 0; i < 3; i++) {
                for (j = 0; j < 3; j++) {
                    gradRj_A[i][j] += constants->gms[B] * constants->gms[C] / r_BC
                                    * (-n_AB[i] / (r_AB * r_AB) + n_AC[i] / (r_AC * r_AC))
                                    * (vB[j] - vC[j]);
                }
            }
        }
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3];

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }
        load_velocity(state, B, vB);

        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                real_t sum1 = 0.0L;
                real_t sum2 = 0.0L;

                for (k = 0; k < 3; k++) {
                    real_t Hijk = (0.25L * delta3(j, k) * n_AB[i]
                                 + 0.25L * delta3(i, j) * n_AB[k]
                                 + 0.5L * delta3(i, k) * n_AB[j]
                                 - n_AB[i] * n_AB[j] * n_AB[k]) / (r_AB * r_AB * r_AB);

                    real_t Hikj = (0.25L * delta3(j, k) * n_AB[i]
                                 + 0.5L * delta3(i, j) * n_AB[k]
                                 + 0.25L * delta3(i, k) * n_AB[j]
                                 - n_AB[i] * n_AB[j] * n_AB[k]) / (r_AB * r_AB * r_AB);

                    sum1 += (2.0L * vB[k] - 1.5L * vA[k]) * Hijk;
                    sum2 += (2.0L * vA[k] - 1.5L * vB[k]) * Hikj;
                }

                gradRj_A[i][j] += -gmA * constants->gms[B] * (sum1 + sum2);
            }
        }
    }

    for (B = 0; B < constants->n; B++) {
        if (B == A) {
            continue;
        }

        for (C = 0; C < constants->n; C++) {
            real_t n_AB[3], n_AC[3], n_BC[3];
            real_t r_AB, r_AC, r_BC, S_ABC;
            real_t N_ABC[3];
            real_t vB[3], vC[3];

            if (C == A || C == B) {
                continue;
            }

            if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
                !compute_pair_geometry(state, A, C, n_AC, &r_AC) ||
                !compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
                return 0;
            }

            S_ABC = r_AB + r_AC + r_BC;
            load_velocity(state, B, vB);
            load_velocity(state, C, vC);

            for (i = 0; i < 3; i++) {
                N_ABC[i] = n_AB[i] + n_AC[i];
            }

            for (i = 0; i < 3; i++) {
                for (j = 0; j < 3; j++) {
                    real_t sumK = 0.0L;

                    for (k = 0; k < 3; k++) {
                        real_t Kijk;
                        real_t PAB_ik = delta3(i, k) - n_AB[i] * n_AB[k];
                        real_t PAC_ij = delta3(i, j) - n_AC[i] * n_AC[j];

                        Kijk = -(n_BC[j] * n_BC[k] - delta3(j, k)) * N_ABC[i] / (r_BC * S_ABC * S_ABC)
                             - PAB_ik * (n_BC[j] + n_AC[j]) / (r_AB * S_ABC * S_ABC)
                             + (n_BC[k] - n_AB[k]) * PAC_ij / (r_AC * S_ABC * S_ABC)
                             - 2.0L * (n_BC[k] - n_AB[k]) * (n_BC[j] + n_AC[j]) * N_ABC[i] / (S_ABC * S_ABC * S_ABC);

                        sumK += (2.0L * vC[k] - 1.5L * vB[k]) * Kijk;
                    }

                    gradRj_A[i][j] += -constants->gms[B] * constants->gms[C] * sumK;
                }
            }
        }
    }

    return 1;
}

/* Paper I, Eq. (C.54). */
static int compute_gradWjk_for_body(size_t A,
                             const PNConstants *constants,
                             const pn_state *state,
                             real_t gradWjk_A[3][3][3]) {
    size_t i, j, k, B, C;
    real_t gmA = constants->gms[A];

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            for (k = 0; k < 3; k++) {
                gradWjk_A[i][j][k] = 0.0L;
            }
        }
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3], vB2;

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }

        load_velocity(state, B, vB);
        vB2 = dot3(vB, vB);

        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                for (k = 0; k < 3; k++) {
                    gradWjk_A[i][j][k] += -constants->gms[B] * n_AB[i]
                                        * (vB[j] * vB[k] - delta3(j, k) * vB2) / (r_AB * r_AB);

                    gradWjk_A[i][j][k] += (constants->gms[B] * constants->gms[B] / 4.0L)
                                        * (2.0L * n_AB[i] * (delta3(j, k) - n_AB[j] * n_AB[k])
                                         + (delta3(i, j) - n_AB[i] * n_AB[j]) * n_AB[k]
                                         + (delta3(i, k) - n_AB[i] * n_AB[k]) * n_AB[j])
                                        / (r_AB * r_AB * r_AB);

                    gradWjk_A[i][j][k] += -gmA * constants->gms[B]
                                        * (2.0L * n_AB[i] * (delta3(j, k) - n_AB[j] * n_AB[k])
                                         + 3.0L * (delta3(i, j) - n_AB[i] * n_AB[j]) * n_AB[k]
                                         + 3.0L * (delta3(i, k) - n_AB[i] * n_AB[k]) * n_AB[j])
                                        / (4.0L * r_AB * r_AB * r_AB);
                }
            }
        }
    }

    for (B = 0; B < constants->n; B++) {
        if (B == A) {
            continue;
        }

        for (C = B + 1; C < constants->n; C++) {
            real_t n_AB[3], n_AC[3], n_BC[3];
            real_t r_AB, r_AC, r_BC, S_ABC;
            real_t N_ABC[3], L_ABC[3], M_ABC[3];

            if (C == A) {
                continue;
            }

            if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
                !compute_pair_geometry(state, A, C, n_AC, &r_AC) ||
                !compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
                return 0;
            }

            S_ABC = r_AB + r_AC + r_BC;
            for (i = 0; i < 3; i++) {
                N_ABC[i] = n_AB[i] + n_AC[i];
                L_ABC[i] = n_BC[i] - n_AB[i];
                M_ABC[i] = n_BC[i] + n_AC[i];
            }

            for (i = 0; i < 3; i++) {
                for (j = 0; j < 3; j++) {
                    for (k = 0; k < 3; k++) {
                        real_t PBC_jk = delta3(j, k) - n_BC[j] * n_BC[k];
                        real_t PAB_ij = delta3(i, j) - n_AB[i] * n_AB[j];
                        real_t PAB_ik = delta3(i, k) - n_AB[i] * n_AB[k];
                        real_t PAC_ik = delta3(i, k) - n_AC[i] * n_AC[k];
                        real_t PAC_ij = delta3(i, j) - n_AC[i] * n_AC[j];
                        real_t Dijk;

                        Dijk = 2.0L * N_ABC[i] * PBC_jk / (r_BC * S_ABC * S_ABC)
                             - (PAB_ij * M_ABC[k] + PAB_ik * M_ABC[j]) / (r_AB * S_ABC * S_ABC)
                             + (L_ABC[j] * PAC_ik + L_ABC[k] * PAC_ij) / (r_AC * S_ABC * S_ABC)
                             - 2.0L * (N_ABC[i] * L_ABC[j] * M_ABC[k] + N_ABC[i] * L_ABC[k] * M_ABC[j])
                               / (S_ABC * S_ABC * S_ABC);

                        gradWjk_A[i][j][k] += -constants->gms[B] * constants->gms[C] * Dijk;
                    }
                }
            }
        }
    }

    return 1;
}

/* Time derivative of Q_AB in Paper I, Eq. (C.10). */
static void compute_dotQ_tensor(const real_t n[3],
                         const real_t dot_n[3],
                         real_t r,
                         real_t dot_r,
                         real_t dotQ[3][3]) {
    real_t P[3][3];
    size_t i, j, k;

    build_projection_tensor(n, P);
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            real_t sym = 0.0L;

            for (k = 0; k < 3; k++) {
                sym += (P[k][i] * n[j] + P[k][j] * n[i]) * (dot_n[k] * r + dot_r * n[k]);
            }

            dotQ[i][j] = -(2.0L * dot_r * P[i][j] + sym) / (r * r * r);
        }
    }
}

/* Time derivative of Z_AB in Paper I, Eq. (C.10). */
static void compute_dotZ_tensor(const real_t n[3],
                         const real_t dot_n[3],
                         real_t r,
                         real_t dot_r,
                         real_t dotZ[3][3]) {
    real_t P[3][3];
    size_t i, j, k;

    build_projection_tensor(n, P);
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            real_t sym = 0.0L;

            for (k = 0; k < 3; k++) {
                sym += 2.0L * (P[k][i] * n[j] + P[k][j] * n[i]) * (dot_n[k] * r + dot_r * n[k]);
            }

            dotZ[i][j] = (sym - 2.0L * dot_r * (2.0L * n[i] * n[j] - delta3(i, j))) / (r * r * r);
        }
    }
}

/* N_ABC in Paper I, Eq. (C.9). */
static void compute_N_tensor(const real_t nAB[3],
                      const real_t nAC[3],
                      const real_t nBC[3],
                      real_t N[3][3]) {
    size_t i, j;

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            N[i][j] = 2.0L * nBC[i] * nBC[j]
                    + (nBC[i] * nAC[j] + nBC[j] * nAC[i])
                    - (nBC[i] * nAB[j] + nBC[j] * nAB[i])
                    - (nAB[i] * nAC[j] + nAB[j] * nAC[i]);
        }
    }
}

/* Time derivative of N_ABC in Paper I, Eq. (C.11). */
static void compute_dotN_tensor(const real_t nAB[3],
                         const real_t nAC[3],
                         const real_t nBC[3],
                         const real_t dot_nAB[3],
                         const real_t dot_nAC[3],
                         const real_t dot_nBC[3],
                         real_t dotN[3][3]) {
    size_t i, j;

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            dotN[i][j] = 2.0L * (dot_nBC[i] * nBC[j] + dot_nBC[j] * nBC[i])
                       + (dot_nBC[i] * nAC[j] + dot_nBC[j] * nAC[i] + nBC[i] * dot_nAC[j] + nBC[j] * dot_nAC[i])
                       - (dot_nBC[i] * nAB[j] + dot_nBC[j] * nAB[i] + nBC[i] * dot_nAB[j] + nBC[j] * dot_nAB[i])
                       - (dot_nAB[i] * nAC[j] + dot_nAB[j] * nAC[i] + nAB[i] * dot_nAC[j] + nAB[j] * dot_nAC[i]);
        }
    }
}

/* Paper I, Eq. (C.13). */
static int compute_dVdt_for_body(size_t A,
                          const PNConstants *constants,
                          const pn_state *state,
                          real_t *leading, real_t *first) {
    size_t B, C;
    real_t dVdt_N = 0.0L;
    real_t dVdt_1PN = 0.0L;

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB, dot_r_AB;
        real_t dot_n_AB[3];
        real_t vB[3], aB_N[3], jerkB[3];
        real_t alpha_B, beta_B, gamma_B, dot_alpha_B, dot_beta_B;
        real_t vB2, inner_sum = 0.0L;

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
            !compute_dot_r_and_dot_n_for_pair(state, A, B, &dot_r_AB, dot_n_AB)) return 0;
        memcpy(aB_N, state->body[B].newton, sizeof aB_N);
        memcpy(jerkB, state->body[B].jerk, sizeof jerkB);

        load_velocity(state, B, vB);
        vB2 = dot3(vB, vB);
        alpha_B = dot3(n_AB, vB);
        beta_B = dot3(n_AB, aB_N);
        gamma_B = dot3(n_AB, jerkB);

        dot_alpha_B = dot3(dot_n_AB, vB) + beta_B;
        dot_beta_B = dot3(dot_n_AB, aB_N) + gamma_B;

        dVdt_N += -constants->gms[B] * dot_r_AB / (r_AB * r_AB);

        for (C = 0; C < constants->n; C++) {
            real_t n_BC[3], r_BC, dot_r_BC, dot_n_BC[3];

            if (C == B) {
                continue;
            }

            if (!compute_pair_geometry(state, B, C, n_BC, &r_BC) ||
                !compute_dot_r_and_dot_n_for_pair(state, B, C, &dot_r_BC, dot_n_BC)) {
                return 0;
            }

            inner_sum += constants->gms[C] *
                        (dot_r_AB / (r_AB * r_AB * r_BC)
                         + dot_r_BC / (r_AB * r_BC * r_BC));
        }

        dVdt_1PN += 0.5L * constants->gms[B] * (
            (8.0L * dot3(vB, aB_N) - 2.0L * alpha_B * dot_alpha_B) / r_AB
            - (4.0L * vB2 - alpha_B * alpha_B) * dot_r_AB / (r_AB * r_AB)
            + 2.0L * inner_sum
            - dot_beta_B
        );
    }

    *leading = dVdt_N;
    *first = dVdt_1PN;
    return 1;
}

/* Leading and c^-2 coefficients of d(V_i)_A/dt in Paper I, Eq. (C.15).
 * The snap term is accumulated separately. */
static int compute_dVidt_for_body(size_t A,
                           const PNConstants *constants,
                           const pn_state *state,
                           real_t leading[3], real_t first[3]) {
    size_t i, B, C;
    real_t dVidt_N[3] = {0.0L, 0.0L, 0.0L};
    real_t dVidt_1PN[3] = {0.0L, 0.0L, 0.0L};

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB, dot_r_AB;
        real_t dot_n_AB[3];
        real_t vB[3], aB_N[3], aB_1PN[3], jerkB[3];
        real_t alpha_B, beta_B, gamma_B, dot_alpha_B, dot_beta_B;
        real_t vB2, inner_sum = 0.0L;
        real_t bracket0, bracket1;

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
            !compute_dot_r_and_dot_n_for_pair(state, A, B, &dot_r_AB, dot_n_AB)) return 0;
        memcpy(aB_N, state->body[B].newton, sizeof aB_N);
        memcpy(jerkB, state->body[B].jerk, sizeof jerkB);

        /* Eq. (C.15) uses the 1PN source acceleration from Eq. (III.18). */
        memcpy(aB_1PN, state->body[B].first, sizeof aB_1PN);

        load_velocity(state, B, vB);
        vB2 = dot3(vB, vB);
        alpha_B = dot3(n_AB, vB);
        beta_B = dot3(n_AB, aB_N);
        gamma_B = dot3(n_AB, jerkB);

        dot_alpha_B = dot3(dot_n_AB, vB) + beta_B;
        dot_beta_B = dot3(dot_n_AB, aB_N) + gamma_B;

        for (i = 0; i < 3; i++) {
            dVidt_N[i] += constants->gms[B] *
                        (aB_N[i] / r_AB - dot_r_AB * vB[i] / (r_AB * r_AB));
        }

        for (C = 0; C < constants->n; C++) {
            real_t n_BC[3], r_BC, dot_r_BC, dot_n_BC[3];

            if (C == B) {
                continue;
            }

            if (!compute_pair_geometry(state, B, C, n_BC, &r_BC) ||
                !compute_dot_r_and_dot_n_for_pair(state, B, C, &dot_r_BC, dot_n_BC)) {
                return 0;
            }

            inner_sum += constants->gms[C] *
                        (dot_r_AB / (r_AB * r_AB * r_BC) + dot_r_BC / (r_AB * r_BC * r_BC));
        }

        bracket0 = vB2 / r_AB
                 - 0.5L * alpha_B * alpha_B / r_AB
                 - 0.5L * beta_B;

        {
            real_t sum_gm = 0.0L;

            for (C = 0; C < constants->n; C++) {
                real_t n_BC[3], r_BC;

                if (C == B) {
                    continue;
                }

                if (!compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
                    return 0;
                }
                sum_gm += constants->gms[C] / (r_AB * r_BC);
            }

            bracket0 -= sum_gm;
        }

        bracket1 = (2.0L * dot3(vB, aB_N) - alpha_B * dot_alpha_B) / r_AB
                 - (vB2 - 0.5L * alpha_B * alpha_B) * dot_r_AB / (r_AB * r_AB)
                 + inner_sum
                 - 0.5L * dot_beta_B;

        for (i = 0; i < 3; i++) {
            dVidt_1PN[i] += constants->gms[B] * (
                aB_N[i] * bracket0
                + vB[i] * bracket1
                - dot_alpha_B * aB_N[i]
                - alpha_B * jerkB[i]
                + 0.5L * dot_r_AB * jerkB[i]
            );
            dVidt_1PN[i] += constants->gms[B] * aB_1PN[i] / r_AB;
        }
    }

    for (i = 0; i < 3; i++) {
        leading[i] = dVidt_N[i];
        first[i] = dVidt_1PN[i];
    }

    return 1;
}

/* Paper I, Eq. (C.17). */
static int compute_dRidt_for_body(size_t A,
                           const PNConstants *constants,
                           const pn_state *state,
                           real_t dRidt_A[3]) {
    size_t i, j, B, C;
    real_t gmA = constants->gms[A];
    real_t vA[3], aA_N[3];

    load_velocity(state, A, vA);
    memcpy(aA_N, state->body[A].newton, sizeof aA_N);

    for (i = 0; i < 3; i++) {
        dRidt_A[i] = 0.0L;
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB, dot_r_AB, dot_n_AB[3];
        real_t vB[3], aB_N[3];
        real_t Q[3][3], dotQ[3][3], Z[3][3], dotZ[3][3];

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
            !compute_dot_r_and_dot_n_for_pair(state, A, B, &dot_r_AB, dot_n_AB)) return 0;
        memcpy(aB_N, state->body[B].newton, sizeof aB_N);

        load_velocity(state, B, vB);
        build_projection_tensor(n_AB, Q);
        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                Q[i][j] /= (r_AB * r_AB);
                Z[i][j] = (2.0L * n_AB[i] * n_AB[j] - delta3(i, j)) / (r_AB * r_AB);
            }
        }
        compute_dotQ_tensor(n_AB, dot_n_AB, r_AB, dot_r_AB, dotQ);
        compute_dotZ_tensor(n_AB, dot_n_AB, r_AB, dot_r_AB, dotZ);

        for (i = 0; i < 3; i++) {
            dRidt_A[i] += -gmA * constants->gms[B] *
                        ((aA_N[i] - aB_N[i]) / (r_AB * r_AB) - 2.0L * dot_r_AB * (vA[i] - vB[i]) / (r_AB * r_AB * r_AB));
        }

        for (i = 0; i < 3; i++) {
            real_t term = 0.0L;
            for (j = 0; j < 3; j++) {
                term += dotQ[i][j] * vB[j] + Q[i][j] * aB_N[j];
            }
            dRidt_A[i] += -(constants->gms[B] * constants->gms[B] / 8.0L) * term;
        }

        for (i = 0; i < 3; i++) {
            real_t term = 0.0L;
            for (j = 0; j < 3; j++) {
                term += (aA_N[j] + aB_N[j]) * Z[i][j] + (vA[j] + vB[j]) * dotZ[i][j];
            }
            dRidt_A[i] += -(gmA * constants->gms[B] / 4.0L) * term;
        }
    }

    for (B = 0; B < constants->n; B++) {
        if (B == A) {
            continue;
        }

        for (C = B + 1; C < constants->n; C++) {
            real_t n_AB[3], n_AC[3], n_BC[3];
            real_t r_AB, r_AC, r_BC;
            real_t dot_r_AB, dot_r_AC, dot_r_BC;
            real_t dot_n_AB[3], dot_n_AC[3], dot_n_BC[3];
            real_t vB[3], vC[3], aB_N[3], aC_N[3];

            if (C == A) {
                continue;
            }

            if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
                !compute_pair_geometry(state, A, C, n_AC, &r_AC) ||
                !compute_pair_geometry(state, B, C, n_BC, &r_BC) ||
                !compute_dot_r_and_dot_n_for_pair(state, A, B, &dot_r_AB, dot_n_AB) ||
                !compute_dot_r_and_dot_n_for_pair(state, A, C, &dot_r_AC, dot_n_AC) ||
                !compute_dot_r_and_dot_n_for_pair(state, B, C, &dot_r_BC, dot_n_BC)) return 0;
            memcpy(aB_N, state->body[B].newton, sizeof aB_N);
            memcpy(aC_N, state->body[C].newton, sizeof aC_N);

            load_velocity(state, B, vB);
            load_velocity(state, C, vC);

            real_t displacement[3];
            real_t dr = radial_difference(state,B,C,n_AB,r_AB,n_AC,r_AC,displacement);
            real_t inverse_diff = -(dr/r_AB)/r_AC;
            for (i = 0; i < 3; i++) {
                dRidt_A[i] += constants->gms[B] * constants->gms[C] * (
                    -dot_r_BC / (r_BC * r_BC) * inverse_diff * (vB[i] - vC[i])
                    + (1.0L / r_BC) * (-dot_r_AB / (r_AB * r_AB) + dot_r_AC / (r_AC * r_AC)) * (vB[i] - vC[i])
                    + (1.0L / r_BC) * inverse_diff * (aB_N[i] - aC_N[i])
                );
            }
        }
    }

    for (B = 0; B < constants->n; B++) {
        if (B == A) {
            continue;
        }

        for (C = 0; C < constants->n; C++) {
            real_t n_AB[3], n_AC[3], n_BC[3];
            real_t r_AB, r_AC, r_BC, S_ABC, dot_S_ABC;
            real_t dot_r_AB, dot_r_AC, dot_r_BC;
            real_t dot_n_AB[3], dot_n_AC[3], dot_n_BC[3];
            real_t L[3][3], dotL[3][3];
            real_t vB[3], vC[3], aB_N[3], aC_N[3];

            if (C == A || C == B) {
                continue;
            }

            if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
                !compute_pair_geometry(state, A, C, n_AC, &r_AC) ||
                !compute_pair_geometry(state, B, C, n_BC, &r_BC) ||
                !compute_dot_r_and_dot_n_for_pair(state, A, B, &dot_r_AB, dot_n_AB) ||
                !compute_dot_r_and_dot_n_for_pair(state, A, C, &dot_r_AC, dot_n_AC) ||
                !compute_dot_r_and_dot_n_for_pair(state, B, C, &dot_r_BC, dot_n_BC)) return 0;
            memcpy(aB_N, state->body[B].newton, sizeof aB_N);
            memcpy(aC_N, state->body[C].newton, sizeof aC_N);

            S_ABC = r_AB + r_AC + r_BC;
            dot_S_ABC = dot_r_AB + dot_r_AC + dot_r_BC;
            load_velocity(state, B, vB);
            load_velocity(state, C, vC);

            for (i = 0; i < 3; i++) {
                for (j = 0; j < 3; j++) {
                    real_t base1 = (n_BC[i] * n_BC[j] - delta3(i, j)) / (r_BC * S_ABC);
                    real_t base2 = (n_BC[j] - n_AB[j]) * (n_BC[i] + n_AC[i]) / (S_ABC * S_ABC);

                    L[i][j] = base1 + base2;

                    dotL[i][j] =
                        (dot_n_BC[i] * n_BC[j] + n_BC[i] * dot_n_BC[j]) / (r_BC * S_ABC)
                        - (n_BC[i] * n_BC[j] - delta3(i, j)) * (dot_r_BC * S_ABC + r_BC * dot_S_ABC) / (r_BC * r_BC * S_ABC * S_ABC)
                        + ((dot_n_BC[j] - dot_n_AB[j]) * (n_BC[i] + n_AC[i]) + (n_BC[j] - n_AB[j]) * (dot_n_BC[i] + dot_n_AC[i])) / (S_ABC * S_ABC)
                        - 2.0L * dot_S_ABC * (n_BC[j] - n_AB[j]) * (n_BC[i] + n_AC[i]) / (S_ABC * S_ABC * S_ABC);
                }
            }

            for (i = 0; i < 3; i++) {
                real_t term = 0.0L;
                for (j = 0; j < 3; j++) {
                    term += (2.0L * aC_N[j] - 1.5L * aB_N[j]) * L[i][j]
                          + (2.0L * vC[j] - 1.5L * vB[j]) * dotL[i][j];
                }
                dRidt_A[i] += -constants->gms[B] * constants->gms[C] * term;
            }
        }
    }

    return 1;
}

/* Paper I, Eq. (C.19). */
static int compute_dWijdt_for_body(size_t A,
                            const PNConstants *constants,
                            const pn_state *state,
                            real_t dWijdt_A[3][3]) {
    size_t i, j, B, C;
    real_t gmA = constants->gms[A];

    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) {
            dWijdt_A[i][j] = 0.0L;
        }
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB, dot_r_AB, dot_n_AB[3];
        real_t vB[3], aB_N[3];
        real_t Qdot[3][3], Zdot[3][3];

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
            !compute_dot_r_and_dot_n_for_pair(state, A, B, &dot_r_AB, dot_n_AB)) return 0;
        memcpy(aB_N, state->body[B].newton, sizeof aB_N);

        load_velocity(state, B, vB);
        compute_dotQ_tensor(n_AB, dot_n_AB, r_AB, dot_r_AB, Qdot);
        compute_dotZ_tensor(n_AB, dot_n_AB, r_AB, dot_r_AB, Zdot);

        for (i = 0; i < 3; i++) {
            for (j = 0; j < 3; j++) {
                dWijdt_A[i][j] += constants->gms[B] * (
                    (vB[i] * aB_N[j] + aB_N[i] * vB[j] - 2.0L * delta3(i, j) * dot3(vB, aB_N)) / r_AB
                    - dot_r_AB * (vB[i] * vB[j] - delta3(i, j) * dot3(vB, vB)) / (r_AB * r_AB)
                );

                dWijdt_A[i][j] += -(constants->gms[B] * constants->gms[B] / 4.0L) * Qdot[i][j];
                dWijdt_A[i][j] += -gmA * constants->gms[B] * Zdot[i][j];
            }
        }
    }

    for (B = 0; B < constants->n; B++) {
        if (B == A) {
            continue;
        }

        for (C = B + 1; C < constants->n; C++) {
            real_t n_AB[3], n_AC[3], n_BC[3];
            real_t r_AB, r_AC, r_BC, S_ABC, dot_S_ABC;
            real_t dot_r_AB, dot_r_AC, dot_r_BC;
            real_t dot_n_AB[3], dot_n_AC[3], dot_n_BC[3];
            real_t Ntensor[3][3], dotN[3][3], dotY[3][3];

            if (C == A) {
                continue;
            }

            if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
                !compute_pair_geometry(state, A, C, n_AC, &r_AC) ||
                !compute_pair_geometry(state, B, C, n_BC, &r_BC) ||
                !compute_dot_r_and_dot_n_for_pair(state, A, B, &dot_r_AB, dot_n_AB) ||
                !compute_dot_r_and_dot_n_for_pair(state, A, C, &dot_r_AC, dot_n_AC) ||
                !compute_dot_r_and_dot_n_for_pair(state, B, C, &dot_r_BC, dot_n_BC)) {
                return 0;
            }

            S_ABC = r_AB + r_AC + r_BC;
            dot_S_ABC = dot_r_AB + dot_r_AC + dot_r_BC;
            compute_N_tensor(n_AB, n_AC, n_BC, Ntensor);
            compute_dotN_tensor(n_AB, n_AC, n_BC, dot_n_AB, dot_n_AC, dot_n_BC, dotN);

            for (i = 0; i < 3; i++) {
                for (j = 0; j < 3; j++) {
                    dotY[i][j] =
                        2.0L * (dot_n_BC[i] * n_BC[j] + n_BC[i] * dot_n_BC[j]) / (r_BC * S_ABC)
                        - 2.0L * (n_BC[i] * n_BC[j] - delta3(i, j)) * (dot_r_BC * S_ABC + r_BC * dot_S_ABC) / (r_BC * r_BC * S_ABC * S_ABC)
                        + dotN[i][j] / (S_ABC * S_ABC)
                        - 2.0L * dot_S_ABC * Ntensor[i][j] / (S_ABC * S_ABC * S_ABC);

                    dWijdt_A[i][j] += -constants->gms[B] * constants->gms[C] * dotY[i][j];
                }
            }
        }
    }

    return 1;
}



/* Leading closed term of the regularized grad(Xhat) in Paper I,
 * Eq. (C.44). The nonclosed term (I_i)_A is evaluated separately. */
static int compute_gradX_closed_for_body(size_t A,
                                  const PNConstants *constants,
                                  const pn_state *state,
                                  real_t gradX_closed_A[3]) {
    size_t i, j, k, B, C;

    if (constants == NULL || state == NULL || gradX_closed_A == NULL) {
        return 0;
    }

    for (i = 0; i < 3; i++) {
        gradX_closed_A[i] = 0.0L;
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t vB[3], aB_N[3];
        real_t vB2, sum_gm_over_r;
        real_t alpha_B, beta_B, q_B;
        real_t P_AB[3][3];

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) return 0;
        sum_gm_over_r = state->body[B].potential;
        memcpy(aB_N, state->body[B].newton, sizeof aB_N);

        load_velocity(state, B, vB);
        vB2 = dot3(vB, vB);
        alpha_B = dot3(n_AB, vB);
        beta_B = dot3(n_AB, aB_N);
        q_B = vB2 - alpha_B * alpha_B;
        build_projection_tensor(n_AB, P_AB);

        for (i = 0; i < 3; i++) {
            real_t proj_a = 0.0L;
            real_t proj_v = 0.0L;

            for (j = 0; j < 3; j++) {
                proj_a += P_AB[i][j] * aB_N[j];
                proj_v += P_AB[i][j] * vB[j];
            }

            gradX_closed_A[i] += -constants->gms[B] * n_AB[i] * vB2 * sum_gm_over_r / (r_AB * r_AB);
            gradX_closed_A[i] += constants->gms[B] * constants->gms[B] * (
                -(proj_a - beta_B * n_AB[i]) / (2.0L * r_AB * r_AB)
                + (q_B * n_AB[i] + alpha_B * proj_v) / (4.0L * r_AB * r_AB * r_AB)
            );
        }
    }

    for (B = 0; B < constants->n; B++) {
        if (B == A) {
            continue;
        }

        for (C = B + 1; C < constants->n; C++) {
            real_t n_AB[3], n_AC[3], n_BC[3];
            real_t r_AB, r_AC, r_BC, S_ABC;
            real_t gmB, gmC;
            real_t vB[3], vC[3], aB_N[3], aC_N[3];
            real_t P_AB[3][3], P_AC[3][3], P_BC[3][3];
            real_t N_ABC[3], L_ABC[3], M_ABC[3];
            real_t Pi_BC[3][3], Pi_tilde_BC[3][3];
            real_t Theta_BC[3][3], Theta_CB[3][3];

            if (C == A) {
                continue;
            }

            if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
                !compute_pair_geometry(state, A, C, n_AC, &r_AC) ||
                !compute_pair_geometry(state, B, C, n_BC, &r_BC)) return 0;
            memcpy(aB_N, state->body[B].newton, sizeof aB_N);
            memcpy(aC_N, state->body[C].newton, sizeof aC_N);

            gmB = constants->gms[B];
            gmC = constants->gms[C];
            S_ABC = r_AB + r_AC + r_BC;
            load_velocity(state, B, vB);
            load_velocity(state, C, vC);
            build_projection_tensor(n_AB, P_AB);
            build_projection_tensor(n_AC, P_AC);
            build_projection_tensor(n_BC, P_BC);

            for (i = 0; i < 3; i++) {
                N_ABC[i] = n_AB[i] + n_AC[i];
                L_ABC[i] = n_BC[i] - n_AB[i];
                M_ABC[i] = n_BC[i] + n_AC[i];

                for (j = 0; j < 3; j++) {
                    Pi_BC[i][j] =
                        vC[i] * vC[j] + vB[i] * vB[j]
                        - 2.0L * vC[i] * vB[j]
                        - delta3(i, j) * dot3(vC, vC);
                    Pi_tilde_BC[i][j] =
                        vC[i] * vC[j] + vB[i] * vB[j]
                        - 2.0L * vB[i] * vC[j]
                        - delta3(i, j) * dot3(vB, vB);
                    Theta_BC[i][j] = 1.5L * vB[i] * vC[j] - 2.0L * vB[j] * vC[i];
                    Theta_CB[i][j] = 1.5L * vC[i] * vB[j] - 2.0L * vC[j] * vB[i];
                }
            }

            for (i = 0; i < 3; i++) {
                real_t g_BC_contraction_i = 0.0L;

                for (j = 0; j < 3; j++) {
                    real_t mathcal_G_A_BC_ij =
                        -P_AB[i][j] / (r_AB * S_ABC)
                        - N_ABC[i] * L_ABC[j] / (S_ABC * S_ABC);
                    real_t mathcal_Gtilde_A_BC_ij =
                        -P_AC[i][j] / (r_AC * S_ABC)
                        + N_ABC[i] * M_ABC[j] / (S_ABC * S_ABC);

                    g_BC_contraction_i += aB_N[j] * mathcal_G_A_BC_ij + aC_N[j] * mathcal_Gtilde_A_BC_ij;

                    for (k = 0; k < 3; k++) {
                        real_t F_AB_ijk =
                            (n_AB[i] * P_AB[j][k]
                             + P_AB[i][j] * n_AB[k]
                             + P_AB[i][k] * n_AB[j]) / (r_AB * r_AB);
                        real_t F_AC_ijk =
                            (n_AC[i] * P_AC[j][k]
                             + P_AC[i][j] * n_AC[k]
                             + P_AC[i][k] * n_AC[j]) / (r_AC * r_AC);
                        real_t mathcal_G_A_BC_ijk =
                            -F_AB_ijk / S_ABC
                            - N_ABC[i] * (P_BC[j][k] / r_BC + P_AB[j][k] / r_AB) / (S_ABC * S_ABC)
                            + (P_AB[i][j] * L_ABC[k] + P_AB[i][k] * L_ABC[j]) / (r_AB * S_ABC * S_ABC)
                            + 2.0L * N_ABC[i] * L_ABC[j] * L_ABC[k] / (S_ABC * S_ABC * S_ABC);
                        real_t mathcal_Gtilde_A_BC_ijk =
                            -F_AC_ijk / S_ABC
                            - N_ABC[i] * (P_BC[j][k] / r_BC + P_AC[j][k] / r_AC) / (S_ABC * S_ABC)
                            - (P_AC[i][j] * M_ABC[k] + P_AC[i][k] * M_ABC[j]) / (r_AC * S_ABC * S_ABC)
                            + 2.0L * N_ABC[i] * M_ABC[j] * M_ABC[k] / (S_ABC * S_ABC * S_ABC);
                        real_t mathcal_J_A_BC_ijk =
                            P_BC[j][k] * N_ABC[i] / (r_BC * S_ABC * S_ABC)
                            - P_AB[i][j] * M_ABC[k] / (r_AB * S_ABC * S_ABC)
                            + L_ABC[j] * P_AC[i][k] / (r_AC * S_ABC * S_ABC)
                            - 2.0L * N_ABC[i] * L_ABC[j] * M_ABC[k] / (S_ABC * S_ABC * S_ABC);
                        real_t mathcal_J_A_CB_ijk =
                            P_BC[j][k] * N_ABC[i] / (r_BC * S_ABC * S_ABC)
                            + P_AC[i][j] * L_ABC[k] / (r_AC * S_ABC * S_ABC)
                            - M_ABC[j] * P_AB[i][k] / (r_AB * S_ABC * S_ABC)
                            - 2.0L * N_ABC[i] * M_ABC[j] * L_ABC[k] / (S_ABC * S_ABC * S_ABC);

                        g_BC_contraction_i += Pi_BC[j][k] * mathcal_G_A_BC_ijk
                              + Pi_tilde_BC[j][k] * mathcal_Gtilde_A_BC_ijk
                              + Theta_BC[j][k] * mathcal_J_A_BC_ijk
                              + Theta_CB[j][k] * mathcal_J_A_CB_ijk;
                    }
                }

                gradX_closed_A[i] += gmB * gmC * g_BC_contraction_i;
            }
        }
    }

    for (B = 0; B < constants->n; B++) {
        real_t n_AB[3], r_AB;
        real_t gmB;

        if (B == A) {
            continue;
        }

        if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) {
            return 0;
        }

        gmB = constants->gms[B];
        for (i = 0; i < 3; i++) {
            gradX_closed_A[i] += -(gmB * gmB * gmB) * n_AB[i] / (4.0L * r_AB * r_AB * r_AB * r_AB);
        }
    }

    for (B = 0; B < constants->n; B++) {
        for (C = 0; C < constants->n; C++) {
            real_t n_AC[3], n_BC[3];
            real_t r_AC, r_BC;
            real_t gmB, gmC;

            if (B == C || C == A) {
                continue;
            }

            if (!compute_pair_geometry(state, A, C, n_AC, &r_AC) ||
                !compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
                return 0;
            }

            gmB = constants->gms[B];
            gmC = constants->gms[C];
            for (i = 0; i < 3; i++) {
                gradX_closed_A[i] += 0.125L * gmB * gmB * gmC * n_AC[i]
                                   / (r_AC * r_AC * r_BC * r_BC);
            }
        }
    }

    for (B = 0; B < constants->n; B++) {
        if (B == A) {
            continue;
        }

        for (C = 0; C < constants->n; C++) {
            real_t n_AB[3], n_AC[3];
            real_t r_AB, r_AC, r_BC;
            real_t n_BC[3];
            real_t gmB, gmC;

            if (C == A || C == B) {
                continue;
            }

            if (!compute_pair_geometry(state, A, B, n_AB, &r_AB) ||
                !compute_pair_geometry(state, A, C, n_AC, &r_AC) ||
                !compute_pair_geometry(state, B, C, n_BC, &r_BC)) {
                return 0;
            }

            gmB = constants->gms[B];
            gmC = constants->gms[C];
            for (i = 0; i < 3; i++) {
                real_t K_A_BC_i =
                    n_AB[i] * (
                        2.0L / (r_AB * r_AB * r_AB * r_AC)
                        - r_AC / (r_AB * r_AB * r_AB * r_BC * r_BC)
                        - (r_BC * r_BC) / (r_AB * r_AB * r_AB * r_AC * r_AC * r_AC)
                        + r_AB / (r_AC * r_AC * r_AC * r_BC * r_BC)
                    )
                    + n_AC[i] * (
                        3.0L / (r_AC * r_AC * r_AC * r_AC)
                        - 1.0L / (r_AC * r_AC * r_BC * r_BC)
                        + 1.0L / (r_AB * r_AB * r_AC * r_AC)
                        + 1.0L / (2.0L * r_AB * r_AB * r_BC * r_BC)
                        - 3.0L * r_BC * r_BC / (2.0L * r_AB * r_AB * r_AC * r_AC * r_AC * r_AC)
                        - 3.0L * r_AB * r_AB / (2.0L * r_AC * r_AC * r_AC * r_AC * r_BC * r_BC)
                    );
                real_t H_A_BC_i =
                    n_AB[i] * (
                        3.0L / (2.0L * r_AB * r_AB * r_AB * r_AB)
                        + 1.0L / (2.0L * r_AB * r_AB * r_AB * r_BC)
                        + r_AC / (r_AB * r_AB * r_AB * r_BC * r_BC)
                        - 3.0L * r_AC / (2.0L * r_AB * r_AB * r_AB * r_AB * r_BC)
                        - 3.0L * r_AC * r_AC / (2.0L * r_AB * r_AB * r_AB * r_BC * r_BC * r_BC)
                        - 3.0L * r_AC * r_AC / (2.0L * r_AB * r_AB * r_AB * r_AB * r_BC * r_BC)
                        + 3.0L * r_AC * r_AC * r_AC / (2.0L * r_AB * r_AB * r_AB * r_AB * r_BC * r_BC * r_BC)
                    )
                    + n_AC[i] * (
                        -1.0L / (2.0L * r_AB * r_AB * r_BC * r_BC)
                        + 1.0L / (2.0L * r_AB * r_AB * r_AB * r_BC)
                        + 3.0L * r_AC / (2.0L * r_AB * r_AB * r_BC * r_BC * r_BC)
                        + r_AC / (r_AB * r_AB * r_AB * r_BC * r_BC)
                        - 3.0L * r_AC * r_AC / (2.0L * r_AB * r_AB * r_AB * r_BC * r_BC * r_BC)
                    );
                real_t H_A_CB_i =
                    n_AC[i] * (
                        3.0L / (2.0L * r_AC * r_AC * r_AC * r_AC)
                        + 1.0L / (2.0L * r_AC * r_AC * r_AC * r_BC)
                        + r_AB / (r_AC * r_AC * r_AC * r_BC * r_BC)
                        - 3.0L * r_AB / (2.0L * r_AC * r_AC * r_AC * r_AC * r_BC)
                        - 3.0L * r_AB * r_AB / (2.0L * r_AC * r_AC * r_AC * r_BC * r_BC * r_BC)
                        - 3.0L * r_AB * r_AB / (2.0L * r_AC * r_AC * r_AC * r_AC * r_BC * r_BC)
                        + 3.0L * r_AB * r_AB * r_AB / (2.0L * r_AC * r_AC * r_AC * r_AC * r_BC * r_BC * r_BC)
                    )
                    + n_AB[i] * (
                        -1.0L / (2.0L * r_AC * r_AC * r_BC * r_BC)
                        + 1.0L / (2.0L * r_AC * r_AC * r_AC * r_BC)
                        + 3.0L * r_AB / (2.0L * r_AC * r_AC * r_BC * r_BC * r_BC)
                        + r_AB / (r_AC * r_AC * r_AC * r_BC * r_BC)
                        - 3.0L * r_AB * r_AB / (2.0L * r_AC * r_AC * r_AC * r_BC * r_BC * r_BC)
                    );

                gradX_closed_A[i] += -(gmB * gmB * gmC / 16.0L) * K_A_BC_i;
                gradX_closed_A[i] += -gmB * gmC * (
                    0.5L * gmB * H_A_BC_i + 0.5L * gmC * H_A_CB_i
                );
            }
        }
    }

    /* Add the coincident-center finite parts in Eq. (C.44), including C_AB. */
    {
        real_t vA[3], aA_N[3], gmA = constants->gms[A];
        load_velocity(state, A, vA);
        memcpy(aA_N, state->body[A].newton, sizeof aA_N);
        for (B = 0; B < constants->n; ++B) {
            real_t n_AB[3], r_AB, vB[3], aB_N[3], lambda_AB, eta_AB, nAB_dot_aA_N, nAB_dot_aB_N;
            real_t gmB, r2, r3, r4;
            if (B == A) continue;
            if (!compute_pair_geometry(state, A, B, n_AB, &r_AB)) return 0;
            memcpy(aB_N, state->body[B].newton, sizeof aB_N);
            load_velocity(state, B, vB);
            gmB = constants->gms[B]; r2 = r_AB*r_AB; r3 = r2*r_AB; r4 = r2*r2;
            lambda_AB = dot3(n_AB, vA); eta_AB = dot3(n_AB, vB);
            nAB_dot_aA_N = dot3(n_AB, aA_N); nAB_dot_aB_N = dot3(n_AB, aB_N);
            for (i = 0; i < 3; ++i) {
                real_t C_AB_i = (aA_N[i]-n_AB[i]*nAB_dot_aA_N)/(4.0L*r2)
                    + (2.0L*n_AB[i]*nAB_dot_aB_N-aB_N[i])/(2.0L*r2)
                    + ((-10.0L*lambda_AB+12.0L*eta_AB)*vA[i]
                       +(5.0L*lambda_AB-10.0L*eta_AB)*vB[i]
                       +n_AB[i]*(7.0L*dot3(vA,vB)-4.0L*dot3(vB,vB)
                              +18.0L*lambda_AB*lambda_AB-32.0L*lambda_AB*eta_AB+18.0L*eta_AB*eta_AB))
                      /(4.0L*r3);
                gradX_closed_A[i] += gmA*gmB*C_AB_i
                    - n_AB[i]*(gmA*gmA*gmB/8.0L+2.0L*gmA*gmB*gmB)/r4;
            }
        }
    }

    return 1;
}

pn_status nc_prepare(pn_state *s, int mode) {
    PNConstants leading = {s->n, s->gm, 0};
    for (size_t A = 0; A < s->n; ++A) {
        if (!compute_gm_sum_over_r(A, &leading, s, &s->body[A].potential)) return PN_RANGE_ERROR;
        if (mode != 3 && !compute_newtonian_acceleration_for_body(A, &leading, s, s->body[A].newton))
            return PN_RANGE_ERROR;
    }
    for (size_t A = 0; A < s->n; ++A) {
        if (!compute_1pn_acceleration_for_body(A, &leading, s, s->body[A].first)) return PN_RANGE_ERROR;
        if ((mode == 0 || mode == 4) &&
            (!compute_newtonian_jerk_for_body(A, &leading, s, s->body[A].jerk) ||
             !compute_T_for_body(A, &leading, s, &s->body[A].T))) return PN_RANGE_ERROR;
    }
    return PN_OK;
}

/* Assemble the closed c^-4 coefficient of Paper I, Eq. (III.15).
 * Use Eqs. (III.16)-(III.18) to order-reduce the acceleration terms. */
pn_status nc_closed_coefficients(const pn_state *p, size_t A,
                                 int need_1pn, int need_2pn,
                                 pn_real a_N[3], pn_real a_1PN[3],
                                 pn_real a_2PN_closed[3]) {
    const pn_state *state = p;
    PNConstants leading = {p->n, p->gm, 0};
    PNConstants first = {p->n, p->gm, 1};
    /* Suffix _p denotes the c^(-2p) coefficient. V_sq denotes V squared. */
    real_t V_A_0, V_A_1, V_sq_A_0, V_i_A_0[3], W_ij_A_0[3][3], v_A[3];
    real_t d_i_V_A_1[3], d_i_V_A_2[3], V_d_i_V_A_0[3], V_d_i_V_A_1[3];
    real_t d_i_V_j_A_0[3][3], d_i_V_j_A_1[3][3], d_i_R_j_A_0[3][3], d_i_W_jk_A_0[3][3][3];
    real_t d_i_X_closed_A[3], V_j_d_i_V_j_A_0[3], V_sq_d_i_V_A_0[3];
    real_t V_j_d_i_V_A_0[3][3], V_d_i_V_j_A_0[3][3];
    real_t dt_V_A_0, dt_V_A_1, dt_V_i_A_0[3], dt_V_i_A_1[3], dt_R_i_A_0[3], dt_W_ij_A_0[3][3], dt_V_sq_A_0, dt_V_V_i_A_0[3];
    real_t snap_term[3], v_A_sq, v_A_fourth, an_dot_v, a1_dot_v, v_dot_Vi, an_dot_Vi;
    size_t i, j, k;
#define REQUIRE(call) do { if (!(call)) return PN_RANGE_ERROR; } while (0)
    memcpy(a_N, p->body[A].newton, sizeof p->body[A].newton);
    if (need_1pn || need_2pn)
        memcpy(a_1PN, p->body[A].first, sizeof p->body[A].first);
    if (!need_2pn) return PN_OK;
    REQUIRE(compute_snap_contribution(A, &leading, state, snap_term));
    V_A_0 = p->body[A].potential;
    REQUIRE(compute_V_for_body(A, &first, state, &V_A_1));
    REQUIRE(compute_Vi_for_body(A, &leading, state, V_i_A_0));
    /* Eq. (C.20) gives the square of the leading term of (V)_A. */
    V_sq_A_0 = p->body[A].potential * p->body[A].potential;
    REQUIRE(compute_Wij_for_body(A, &leading, state, W_ij_A_0));
    REQUIRE(compute_gradV_for_body(A, &leading, state, d_i_V_A_1, d_i_V_A_2));
    REQUIRE(compute_V_gradV_for_body(A, &leading, state, V_d_i_V_A_0));
    REQUIRE(compute_V_gradV_for_body(A, &first, state, V_d_i_V_A_1));
    REQUIRE(compute_gradVj_for_body(A, &leading, state, d_i_V_j_A_0));
    REQUIRE(compute_gradVj_for_body(A, &first, state, d_i_V_j_A_1));
    REQUIRE(compute_gradRj_for_body(A, &leading, state, d_i_R_j_A_0));
    REQUIRE(compute_gradWjk_for_body(A, &leading, state, d_i_W_jk_A_0));
    REQUIRE(compute_gradX_closed_for_body(A, &leading, state, d_i_X_closed_A));
    REQUIRE(compute_Vj_gradVj_for_body(A, &leading, state, V_j_d_i_V_j_A_0));
    REQUIRE(compute_V2_gradV_for_body(A, &leading, state, V_sq_d_i_V_A_0));
    REQUIRE(compute_Vj_gradV_for_body(A, &leading, state, V_j_d_i_V_A_0));
    REQUIRE(compute_V_gradVj_for_body(A, &leading, state, V_d_i_V_j_A_0));
    REQUIRE(compute_dVdt_for_body(A, &leading, state, &dt_V_A_0, &dt_V_A_1));
    REQUIRE(compute_dVidt_for_body(A, &leading, state, dt_V_i_A_0, dt_V_i_A_1));
    REQUIRE(compute_dRidt_for_body(A, &leading, state, dt_R_i_A_0));
    REQUIRE(compute_dWijdt_for_body(A, &leading, state, dt_W_ij_A_0));
    /* The time derivatives in Eqs. (C.21) and (C.23) use the leading
     * products in Eqs. (C.20) and (C.22). */
    dt_V_sq_A_0 = 2.0L*V_A_0*dt_V_A_0;
    for (i = 0; i < 3; ++i)
        dt_V_V_i_A_0[i] = dt_V_A_0*V_i_A_0[i] + V_A_0*dt_V_i_A_0[i];
#undef REQUIRE
    load_velocity(state, A, v_A);
    v_A_sq = dot3(v_A, v_A); v_A_fourth = v_A_sq*v_A_sq;
    an_dot_v = dot3(a_N, v_A); a1_dot_v = dot3(a_1PN, v_A);
    v_dot_Vi = dot3(v_A, V_i_A_0); an_dot_Vi = dot3(a_N, V_i_A_0);
    for (i = 0; i < 3; ++i) {
        real_t v_gradVj0 = 0, v_gradVj1 = 0, v_gradRj = 0, vv_gradWjk = 0;
        real_t v_VjgradV = 0, v_VgradVj = 0, v_dWij = 0, vi_dVj = 0, Wij_an = 0;
        real_t RHS_A_2PN_i, dP_1PN_order_reduction_i, dP_2PN_acceleration_i;
        for (j = 0; j < 3; ++j) {
            v_gradVj0 += v_A[j]*d_i_V_j_A_0[i][j];
            v_gradVj1 += v_A[j]*d_i_V_j_A_1[i][j];
            v_gradRj += v_A[j]*d_i_R_j_A_0[i][j];
            v_VjgradV += v_A[j]*V_j_d_i_V_A_0[i][j];
            v_VgradVj += v_A[j]*V_d_i_V_j_A_0[i][j];
            v_dWij += v_A[j]*dt_W_ij_A_0[i][j];
            vi_dVj += v_A[i]*v_A[j]*dt_V_i_A_0[j];
            Wij_an += W_ij_A_0[i][j]*a_N[j];
            for (k = 0; k < 3; ++k) vv_gradWjk += v_A[j]*v_A[k]*d_i_W_jk_A_0[i][j][k];
        }
        RHS_A_2PN_i = snap_term[i] + d_i_V_A_2[i]
            - V_d_i_V_A_1[i] + 1.5L*v_A_sq*d_i_V_A_1[i] - 4.0L*v_gradVj1
            + 4.0L*dt_V_i_A_1[i] - 3.0L*dt_V_A_1*v_A[i]
            + 4.0L*d_i_X_closed_A[i] + 8.0L*V_j_d_i_V_j_A_0[i] - 8.0L*v_gradRj
            + 4.5L*v_A_sq*V_d_i_V_A_0[i] + 2.0L*vv_gradWjk
            - 2.0L*v_A_sq*v_gradVj0 + 0.875L*v_A_fourth*a_N[i] + 0.5L*V_sq_d_i_V_A_0[i]
            - 4.0L*v_VjgradV - 4.0L*v_VgradVj + 8.0L*dt_R_i_A_0[i]
            - 4.5L*dt_V_sq_A_0*v_A[i] - 4.0L*v_dWij + 4.0L*dt_V_V_i_A_0[i]
            - 3.5L*dt_V_A_0*v_A_sq*v_A[i] + 2.0L*v_A_sq*dt_V_i_A_0[i] + 4.0L*vi_dVj;
        dP_1PN_order_reduction_i = (3.0L*V_A_0 + 0.5L*v_A_sq)*a_1PN[i]
                         + a1_dot_v*v_A[i] + 3.0L*V_A_1*a_N[i];
        dP_2PN_acceleration_i = (4.5L*V_sq_A_0 + 3.5L*V_A_0*v_A_sq + 0.375L*v_A_fourth)*a_N[i]
                    + 4.0L*Wij_an + (7.0L*V_A_0 + 1.5L*v_A_sq)*an_dot_v*v_A[i]
                    - 4.0L*an_dot_v*V_i_A_0[i] - 4.0L*a_N[i]*v_dot_Vi
                    - 4.0L*v_A[i]*an_dot_Vi;
        a_2PN_closed[i] = RHS_A_2PN_i - dP_1PN_order_reduction_i - dP_2PN_acceleration_i;
        if (!pn_isfinite(a_2PN_closed[i])) return PN_RANGE_ERROR;
    }
    return PN_OK;
}
