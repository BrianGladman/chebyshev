
// ---------------------------------------------------------------------------
// Copyright (c) 1998-2007, Brian Gladman, Worcester, UK. All rights reserved.
//   
// TERMS
//
//  Redistribution and use in source and binary forms, with or without 
//  modification, are permitted subject to the following conditions:
//
//  1. Redistributions of source code must retain the above copyright 
//     notice, this list of conditions and the following disclaimer.
//
//  2. Redistributions in binary form must reproduce the above copyright
//     notice, this list of conditions and the following disclaimer in the 
//     documentation and/or other materials provided with the distribution.
//
//  3. The copyright holder's name must not be used to endorse or promote 
//     any products derived from this software without his specific prior
//     written permission. 
//
//  This software is provided 'as is' with no express or implied warranties 
//  of correctness or fitness for purpose.
// ---------------------------------------------------------------------------

#include "cheby_mpf.h"

const int extra_terms = 10;


void nh2_coeffs(const mp_real& k, int size, vec_mp_real& r, mp_real& v)
{
    mp_real al(-2 * k), bt(1), sp(0), sm(0);

    TNT::Array2D<mp_real> mat(size, size);
    for (int i = 0; i < size; ++i)
    {
        int j = 0;
        while (j < i)
            mat[i][j++] = 0;

        mp_real r(i + 2);
        mp_real t((r - 1) / (r * r - 4 * r + 5));

        if (j < size)
            mat[i][j++] = mp_real(1);
        if (j < size)
            mat[i][j++] = 2 * t * (2 * bt * r - (al + 3 * bt));
        if (j < size)
            mat[i][j++] = 2 * t * r * ((2 * bt * bt + 1) - 2 / (r * r - 1));
        if (j < size)
            mat[i][j++] = 2 * t * (2 * bt * r + (al + 3 * bt));
        if (j < size)
            mat[i][j++] = t * (r * r + 4 * r + 5) / (r + 1);

        while (j < size)
            mat[i][j++] = 0;
    }

    TNT::Array1D<mp_real> bv(size), rv(size);
    for (int i = 0; i < size; ++i)
        bv[i] = 1;
    JAMA::LU<mp_real> jm(mat);
    rv = jm.solve(bv);

    r.resize(size);
    for (int i = size - 1; i >= 0; --i)
    {
        r[i] = rv[i];
        sp += rv[i];
        sm = rv[i] - sm;
    }
    sm = 1 / (sm - r[0] / 2);
    v = sm * (sp - r[0] / 2);
    r *= sm;
}

void coeff_expint_nhi2(const mp_real& k, const int n_terms, vec_mp_real& a, mp_real& v)
{
    mp_real al(-2 * k), bt(1), sp(0), sm(0), nf, xp;
    int terms = n_terms + extra_terms;

    if (a.size() < terms)
        a.resize(terms);

    a[terms - 1] = 0;
    a[terms - 2] = 0;
    a[terms - 3] = 0;
    a[terms - 4] = 1;
    for (int i = terms - 5; i >= 0; --i)
    {
        mp_real r(i + 2);
        a[i] = -((4 * bt * r - 2 * (al + 3 * bt)) * a[i + 1]
            + ((4 * bt * bt + 2) - 4 / (r * r - 1)) * r * a[i + 2]
            + (4 * bt * r + 2 * (al + 3 * bt)) * a[i + 3]
            + (r * r + 4 * r + 5) * a[i + 4] / (r + 1)
            ) * (r - 1) / (r * r - 4 * r + 5);
        sp += a[i];
        sm = a[i] - sm;
    }
    sm = 1 / (sm - a[0] / 2);
    v = (sp - a[0] / 2) * sm;
    a *= sm;
}

#if 0

void coeff_expint_nhi(const mp_real& k, const int n_terms, vec_mp_real& a)
{
    mp_real al(2 * abs(k)), bt(k < 0 ? -1 : 1), sp(0), sm(0), nf, xp;
    int terms = n_terms + extra_terms;

    // normalise the function by evaluating the function at
    // the transition using the expansion for low x values
    coeff_ln1pkx(abs(k) - 1, n_terms, a);
    nf = chebyshev_series_sum(1.0, a);
    coeff_expkx(1.0, n_terms, a);
    xp = chebyshev_series_sum(1.0, a);
    coeff_expint_lo(abs(k), n_terms, a);
    mp_real t(chebyshev_series_sum(-bt, a) - nf);
    scientific_out(t, 30, true);
    nf = pow(xp, -abs(k)) * (chebyshev_series_sum(-bt, a) - nf);

    if (a.size() < terms)
        a.resize(terms);
    a[terms - 1] = 0;
    a[terms - 2] = 0;
    a[terms - 3] = 0;
    a[terms - 4] = 0;
    a[terms - 5] = 0;
    a[terms - 6] = 1;
    for (int i = terms - 7; i > 0; --i)
    {
        mp_real r(i + 3);
        mp_real c2o(6 * bt * r);
        mp_real c2e(-2 * (al + 6 * bt));
        mp_real c1o(3 * (4 * bt * bt + 1) * r);
        mp_real c1e(-(12 * bt * bt + 4 * al * bt + 3));

        a[i] = -(
            (c2e + c2o) * a[i + 1] +
            (c1e + c1o) * a[i + 2] +
            4 * bt * (2 * bt * bt + 3) * r * a[i + 3] +
            (c1e - c1o) * a[i + 4] +
            (c2e - c2o) * a[i + 5] +
            (r + 3) * a[i + 6]
            ) / (r - 3);
        sp += a[i];
        sm = a[i] - sm;
    }
    a[0] = 2 * sm;
    a *= nf / (sm + sp);
    a.resize(n_terms);
}

void coeff_einx_nhi(const mp_real& k, const int n_terms, vec_mp_real& a)
{
    mp_real al(2 * abs(k)), bt(k < 0 ? -1 : 1), sp(0), sm(0), nf, xp;
    int terms = n_terms + extra_terms;

    // normalise the function by evaluating the function at
    // the transition using the expansion for low x values
    coeff_ln1pkx(abs(k) - 1, n_terms, a);
    nf = chebyshev_series_sum(1.0, a);
    coeff_expkx(1.0, n_terms, a);
    xp = chebyshev_series_sum(1.0, a);
    coeff_einx_lo(abs(k), n_terms, a);
    nf = pow(xp, abs(k)) * (chebyshev_series_sum(bt, a) - nf);
    clenshaw_out(nf, 30, true);

    if (a.size() < terms)
        a.resize(terms);
    a[terms - 1] = 0;
    a[terms - 2] = 0;
    a[terms - 3] = 0;
    a[terms - 4] = 0;
    a[terms - 5] = 0;
    a[terms - 6] = 0;
    a[terms - 7] = 0;
    a[terms - 8] = 1;
    for (int i = terms - 9; i > 0; --i)
    {
        mp_real r(i + 4);
        mp_real c3e(2 * bt * (4 * r * r + 39) + 10 * al);
        mp_real c3o(-2 * (3 * al + 25 * bt) * r);
        mp_real c2o(4 * ((6 * bt * bt + 1) * r * r + (al * (2 * al + 7 * bt) + 3 * bt * bt - 1)) * r / (r * r - 1));
        mp_real c2e(-2 * ((6 * bt * (7 * bt + 2 * al) + 7) * r * r + 4 * al * al + 26 * al * bt + 60 * bt * bt + 16) / (r * r - 1));
        mp_real c1e(2 * (4 * bt * (4 * bt * bt + 3) * r * r - bt * (28 * bt * bt + 12 * al * bt + 39) - 10 * al));
        mp_real c1o(-6 * (bt * (4 * bt * bt + 4 * al * bt + 3) + al));

        a[i] = -(
            (c3e + c3o) * a[i + 1] / (r - 1) +
            (c2e + c2o) * a[i + 2] +
            (c1e + c1o) * a[i + 3] / (r + 1) +
            2 * r * ((8 * bt * bt * (bt * bt + 3) + 3) * r * r + bt * bt * (8 * bt * bt + 60)
                + 8 * al * al + 28 * al * bt + 12) * a[i + 4] / (r * r - 1) +
            (c1e - c1o) * a[i + 5] / (r - 1) +
            (c2e - c2o) * a[i + 6] +
            (c3e - c3o) * a[i + 7] / (r + 1) +
            (r + 4) * (r + 4) * a[i + 8] / (r + 1)
            ) * (r - 1) / ((r - 4) * (r - 4));
        sp += a[i];
        sm = a[i] - sm;
    }
    a[0] = 2 * sm;
    a *= nf / (sm + sp);
    a.resize(n_terms);
}

#endif

int expint_neg()
{
    mp_set_def_prec(200);
    vec_mp_real a, b;
    mp_real nf, xp, vh, vnh, k(4);

    // normalise the function by evaluating the function at
    // the transition using the expansion for low x values
    coeff_ln1pkx(abs(k) - 1, max_terms, a);
    nf = chebyshev_series_sum(1.0, a);
    coeff_expkx(1.0, max_terms, a);
    xp = chebyshev_series_sum(1.0, a);
    coeff_expint_lo(abs(k), max_terms, a);
    nf = abs(k) * pow(xp, -abs(k)) * (chebyshev_series_sum(-1, a) - nf);
    scientific_out(nf, 30, true);

    a.resize(max_terms);
    b.resize(max_terms);

    coeff_expint_nhi1(k, max_terms, a, vh);
    nh1_coeffs(k, max_terms, b, vnh);

    scientific_out(vh, 30, true);
    // scientific_out(chebyshev_series_sum(1.0, a), 30, true);
    scientific_out(vnh, 30, true);
    // scientific_out(chebyshev_series_sum(1.0, b), 30, true);

    // coeffs_out(a, clenshaw, both, max_terms);
    // coeffs_out(b, clenshaw, both, max_terms);
    
    // c * vh + d * vh = -vh
    // c * vh + d * vnh  = nf
    // d = -(vh + nf) / (vh - vnh)
    // c = -(d + 1)

    mp_real d(-(vh + nf) / (vh - vnh));
    scientific_out(d, 30, true);
    a = -(d + 1) * a + d * b;
    a.resize(max_terms);
    coeffs_out(a, clenshaw, both, max_terms);
    for (mp_real x = k; x <= 100; ++x)
    {
        mp_real t(chebyshev_series_sum(2 * k / x - 1, a));
        scientific_out(t, 30, true);
        // correct E1(x) for x > 0
        // scientific_out(exp(-x) * t / x, 30, true);
        // correct ein(x) for x > 0
        // scientific_out(exp(-x) * t / x + mp_real_euler + log(x), 30, true);
    }

#if 0
    for (int i = 4; i <= 100; ++i)
    {
        mp_real t = y(1, i * mp_real(-1));
        scientific_out(exp(i) * t, 30, true);
    }
#endif
#if 0
    // E1(x) x > 0
    coeff_expint_hi(4.0, max_terms, a, false);
    coeffs_out(a, clenshaw, both, max_terms);
    for (int i = 4; i <= 100; ++i)
    {
        mp_real x(i);
        mp_real t(chebyshev_series_sum(8 / x - 1, a));
        scientific_out(t, 30, true);
        // correct E1(x) for x > 0
        // scientific_out(exp(-x) * t / x, 30, true);
        // correct ein(x) for x > 0
        // scientific_out(exp(-x) * t / x + mp_real_euler + log(x), 30, true);
    }
#endif

#if 0
    // E1(x) x > 0
    coeff_expint_hi(4.0, max_terms, a, true);
    coeffs_out(a, clenshaw, both, max_terms);
    for (int i = 4; i <= 100; ++i)
    {
        mp_real x(i);
        mp_real t(chebyshev_series_sum(8 / x - 1, a));
        // correct E1(x) for x > 0
        scientific_out(exp(-x) * t, 30, true);
        // correct ein(x) for x > 0
        // scientific_out(exp(-x) * t / x + mp_real_euler + log(x), 30, true);
    }
#endif

#if 0
#include "coeff.h"

    coeff_expint_nhi2(4.0, max_terms, a, vh);
    for (int i = 0; i < 100; ++i)
        a[i] += mp_real(cexpin[i]);
    coeffs_out(a, clenshaw, both, max_terms);
    for (int i = 4; i <= 100; ++i)
    {
        mp_real x(i);
        mp_real t(chebyshev_series_sum(8 / x - 1, a));
        scientific_out(t);
        // scientific_out(exp(x) * t / x);
    }
#endif

#if 0

    coeff_expint_nhi(4.0, max_terms, a);
    coeffs_out(a, clenshaw, both, max_terms);
    scientific_out(chebyshev_series_sum(-1, a), 30, true);
    scientific_out(chebyshev_series_sum(1, a), 30, true);
    for (int i = 4; i <= 100; ++i)
    {
        mp_real x(i);
        mp_real t(chebyshev_series_sum(8 / x - 1, a));
        scientific_out(t);
        // scientific_out(exp(x) * t / x);
    }
#endif
}
