/*
 * bitplane_popcnt.c — Exact u64 bitplane AND + POPCNT 3-way contingency scanner
 * and fast cubic-IPF Mantel-Haenszel Z-score screen for WEFT-Fiber.
 *
 * Compile (single-threaded, zero external deps):
 *   gcc -O3 -mpopcnt -shared -fPIC -o bitplane_popcnt.so bitplane_popcnt.c -lm
 */

#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <math.h>

static inline double solve_ipf_delta(
    double n0, double n1, double n2, double n3,
    double n4, double n5, double n6, double n7,
    double *out_var
) {
    /*
     * Find delta in [d_min, d_max] such that m_b = n_b + s_b * delta satisfies
     * (n7+d)(n4+d)(n2+d)(n1+d) = (n6-d)(n5-d)(n3-d)(n0-d)
     * where odd-popcount cells {1,2,4,7} get +d and even-popcount {0,3,5,6} get -d.
     */
    double min_odd = n7;
    if (n4 < min_odd) min_odd = n4;
    if (n2 < min_odd) min_odd = n2;
    if (n1 < min_odd) min_odd = n1;
    double lo = -min_odd;

    double min_even = n6;
    if (n5 < min_even) min_even = n5;
    if (n3 < min_even) min_even = n3;
    if (n0 < min_even) min_even = n0;
    double hi = min_even;

    if (hi - lo <= 1e-12) {
        *out_var = 0.0;
        return 0.0;
    }

    double d = 0.0;
    double a = lo, b = hi;

    /* Safeguarded Newton-bisection on strictly increasing cubic f(d). */
    for (int it = 0; it < 40; ++it) {
        double p7 = n7 + d, p4 = n4 + d, p2 = n2 + d, p1 = n1 + d;
        double q6 = n6 - d, q5 = n5 - d, q3 = n3 - d, q0 = n0 - d;
        double prod_p = p7 * p4 * p2 * p1;
        double prod_q = q6 * q5 * q3 * q0;
        double f = prod_p - prod_q;

        if (f > 0.0) {
            b = d;
        } else if (f < 0.0) {
            a = d;
        } else {
            break;
        }

        double tol_ab = 1e-10 * (1.0 + fabs(a) + fabs(b));
        if (b - a < tol_ab) {
            d = 0.5 * (a + b);
            break;
        }

        double fp = (p4 * p2 * p1 + p7 * p2 * p1 + p7 * p4 * p1 + p7 * p4 * p2)
                  + (q5 * q3 * q0 + q6 * q3 * q0 + q6 * q5 * q0 + q6 * q5 * q3);

        double d_new;
        if (fp > 0.0) {
            d_new = d - f / fp;
            if (d_new <= a || d_new >= b) {
                d_new = 0.5 * (a + b);
            }
        } else {
            d_new = 0.5 * (a + b);
        }
        if (fabs(d_new - d) < 1e-10 * (1.0 + fabs(d))) {
            d = d_new;
            break;
        }
        d = d_new;
    }

    double m7 = n7 + d, m4 = n4 + d, m2 = n2 + d, m1 = n1 + d;
    double m6 = n6 - d, m5 = n5 - d, m3 = n3 - d, m0 = n0 - d;
    if (m7 > 1e-12 && m4 > 1e-12 && m2 > 1e-12 && m1 > 1e-12 &&
        m6 > 1e-12 && m5 > 1e-12 && m3 > 1e-12 && m0 > 1e-12) {
        double inv_sum = 1.0/m7 + 1.0/m4 + 1.0/m2 + 1.0/m1
                       + 1.0/m6 + 1.0/m5 + 1.0/m3 + 1.0/m0;
        *out_var = 1.0 / inv_sum;
    } else {
        *out_var = 0.0;
    }
    return d;
}

/*
 * Count exact n1, n2, and n111 across all strata and all M*(M-1)*(M-2)/6 triplets,
 * and simultaneously compute stratified cubic-IPF Mantel-Haenszel Z-score and G2_3.
 *
 * Layout of `bitplanes`:
 *   Concatenated per stratum s = 0..S-1; stratum s has W_s = word_offsets[s+1] - word_offsets[s]
 *   uint64_t words per site, stored as site-major:
 *   site i of stratum s starts at bitplanes[M * word_offsets[s] + i * W_s].
 *
 * Outputs (caller-allocated):
 *   out_n111: int32_t[S * n_triplets] (may be NULL if only Z/G2 needed)
 *   out_n1:   int32_t[S * M]          (may be NULL)
 *   out_n2:   int32_t[S * M * M]      (may be NULL)
 *   out_z:    double[n_triplets]      (stratified signed Z for theta_123 > 0)
 *   out_g2:   double[n_triplets]      (sum_s G2_3^{(s)} across strata, df=S)
 *   out_num:  double[n_triplets]      (sum_s (n111 - m111) = sum_s (-delta_s))
 *   out_var:  double[n_triplets]      (sum_s var_s)
 */
int scan_triplets_stratified_u64(
    const uint64_t *bitplanes,
    int S,
    int M,
    const int32_t *stratum_N,
    const int32_t *word_offsets,
    int32_t *out_n111,
    int32_t *out_n1,
    int32_t *out_n2,
    double *out_z,
    double *out_g2,
    double *out_num,
    double *out_var
) {
    if (S <= 0 || M < 3 || !stratum_N || !word_offsets || !out_z || !out_num || !out_var) return -1;
    int64_t n_triplets = ((int64_t)M * (M - 1) * (M - 2)) / 6;

    for (int64_t t = 0; t < n_triplets; ++t) {
        out_num[t] = 0.0;
        out_var[t] = 0.0;
        if (out_g2) out_g2[t] = 0.0;
    }

    int max_W = 0;
    for (int s = 0; s < S; ++s) {
        int W = word_offsets[s + 1] - word_offsets[s];
        if (W < 0 || stratum_N[s] < 0) return -3;
        if (W > 0 && !bitplanes) return -1;
        if (W > max_W) max_W = W;
    }

    uint64_t *tmp_ij = (uint64_t *)malloc((size_t)(max_W > 0 ? max_W : 1) * sizeof(uint64_t));
    int32_t *n1 = (int32_t *)malloc((size_t)M * sizeof(int32_t));
    int32_t *n2 = (int32_t *)malloc((size_t)M * (size_t)M * sizeof(int32_t));
    if (!tmp_ij || !n1 || !n2) {
        free(tmp_ij);
        free(n1);
        free(n2);
        return -2;
    }

    for (int s = 0; s < S; ++s) {
        int W = word_offsets[s + 1] - word_offsets[s];
        int N_s = stratum_N[s];
        const uint64_t *base_s = (W > 0) ? (bitplanes + (size_t)M * (size_t)word_offsets[s]) : NULL;

        /* 1-way counts */
        for (int i = 0; i < M; ++i) {
            const uint64_t *bi = base_s + (size_t)i * (size_t)W;
            int32_t c = 0;
            for (int w = 0; w < W; ++w) {
                c += __builtin_popcountll(bi[w]);
            }
            n1[i] = c;
            if (out_n1) out_n1[(size_t)s * (size_t)M + (size_t)i] = c;
        }

        /* 2-way counts */
        for (int i = 0; i < M; ++i) {
            const uint64_t *bi = base_s + (size_t)i * (size_t)W;
            n2[i * M + i] = n1[i];
            if (out_n2) out_n2[(size_t)s * (size_t)M * (size_t)M + (size_t)i * (size_t)M + (size_t)i] = n1[i];
            for (int j = i + 1; j < M; ++j) {
                const uint64_t *bj = base_s + (size_t)j * (size_t)W;
                int32_t c = 0;
                for (int w = 0; w < W; ++w) {
                    c += __builtin_popcountll(bi[w] & bj[w]);
                }
                n2[i * M + j] = c;
                n2[j * M + i] = c;
                if (out_n2) {
                    size_t off = (size_t)s * (size_t)M * (size_t)M;
                    out_n2[off + (size_t)i * (size_t)M + (size_t)j] = c;
                    out_n2[off + (size_t)j * (size_t)M + (size_t)i] = c;
                }
            }
        }

        /* 3-way counts + cubic-IPF */
        int64_t tidx = 0;
        for (int i = 0; i < M - 2; ++i) {
            const uint64_t *bi = base_s + (size_t)i * (size_t)W;
            int32_t ni = n1[i];
            for (int j = i + 1; j < M - 1; ++j) {
                const uint64_t *bj = base_s + (size_t)j * (size_t)W;
                int32_t nj = n1[j];
                int32_t nij = n2[i * M + j];
                for (int w = 0; w < W; ++w) {
                    tmp_ij[w] = bi[w] & bj[w];
                }
                for (int k = j + 1; k < M; ++k) {
                    const uint64_t *bk = base_s + (size_t)k * (size_t)W;
                    int32_t n111 = 0;
                    for (int w = 0; w < W; ++w) {
                        n111 += __builtin_popcountll(tmp_ij[w] & bk[w]);
                    }
                    if (out_n111) {
                        out_n111[(size_t)s * (size_t)n_triplets + (size_t)tidx] = n111;
                    }

                    int32_t nk = n1[k];
                    int32_t nik = n2[i * M + k];
                    int32_t njk = n2[j * M + k];

                    double c7 = (double)n111;
                    double c6 = (double)(nij - n111);
                    double c5 = (double)(nik - n111);
                    double c3 = (double)(njk - n111);
                    double c4 = (double)(ni - nij - nik + n111);
                    double c2 = (double)(nj - nij - njk + n111);
                    double c1 = (double)(nk - nik - njk + n111);
                    double c0 = (double)(N_s - ni - nj - nk + nij + nik + njk - n111);

                    double v_s = 0.0;
                    double delta = solve_ipf_delta(c0, c1, c2, c3, c4, c5, c6, c7, &v_s);
                    out_num[tidx] += (-delta);
                    out_var[tidx] += v_s;

                    /* Exact G2_3 = 2 * sum n_b * log(n_b / m_b), only when requested */
                    if (out_g2) {
                        double m[8] = {
                            c0 - delta, c1 + delta, c2 + delta, c3 - delta,
                            c4 + delta, c5 - delta, c6 - delta, c7 + delta
                        };
                        double c[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
                        double g2_s = 0.0;
                        for (int b = 0; b < 8; ++b) {
                            if (c[b] > 0.0 && m[b] > 0.0) {
                                g2_s += 2.0 * c[b] * log(c[b] / m[b]);
                            }
                        }
                        if (g2_s > 0.0) out_g2[tidx] += g2_s;
                    }

                    ++tidx;
                }
            }
        }
    }

    for (int64_t t = 0; t < n_triplets; ++t) {
        if (out_var[t] > 1e-12) {
            out_z[t] = out_num[t] / sqrt(out_var[t]);
        } else {
            out_z[t] = 0.0;
        }
    }

    free(tmp_ij);
    free(n1);
    free(n2);
    return 0;
}
