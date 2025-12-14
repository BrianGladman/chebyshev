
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

// table to output (Clenshaw: 1 .. 17, si/ci: 18, 19) 
#define TABLE_20

static mp_real y(int n, const mp_real& x)
{
    mp_real aa(0), aao(1), bb(1), bbo(0), t;
    for (int i = 1; i < 1000; ++i)
    {
        mp_real num(i == 1 ? 1 : ((i - 1) / 2 + (i & 1 ? 0 : n)));
        mp_real den(i & 1 ? x : 1);
        t = aa;  aa = den * aa + num * aao; aao = t;
        t = bb;  bb = den * bb + num * bbo; bbo = t;
    }
    return aa / bb;
}

int main(void)
{   
	mp_set_def_prec(250);
	vec_mp_real a, b;
	a.resize(max_terms);
	b.resize(max_terms);

#ifdef TABLE_1
    coeff_sinkx(2.0, max_terms, a); 
	coeffs_out(a, clenshaw, even, max_terms);
	coeff_coskx(2.0, max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
#endif

#ifdef TABLE_2
	coeff_sinkx(1.0, max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
	coeff_coskx(1.0, max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
#endif

#ifdef TABLE_3
	coeff_tankx(4.0, max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
	coeff_cotkx(2.0, max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
#endif

#ifdef TABLE_4
	coeff_arcsinkx(sqrt(mp_real(0.5)), max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
	coeff_arctankx(1.0, max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
#endif

#ifdef TABLE_5
	coeff_expkx(1.0, max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
	coeff_twomx(max_terms, a);
	coeffs_out(a, clenshaw, both, max_terms);
#endif

#ifdef TABLE_6
	mp_real t;
	coeff_ln1pkx(1.0, max_terms, a);
	coeffs_out(a, clenshaw, both, max_terms);
#endif

#ifdef TABLE_7
	coeff_arcsinhkx_lo(1.0, max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
	coeff_arcsinhkx_hi(1.0, max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
#endif

#ifdef TABLE_8
    coeffs_gamma_1px(a, b);
    coeffs_out(a, clenshaw, both, max_terms);
    coeffs_out(b, clenshaw, both, max_terms);
#endif

#ifdef TABLE_9
	coeff_erf_lo(4.0, max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
	coeff_erf_hi(4.0, max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
#endif

#ifdef TABLE_10
	coeff_expint_lo(4.0, max_terms, a);
	coeffs_out(a, clenshaw, both, max_terms);
	coeff_expint_hi_clen(4.0, max_terms, a);
	coeffs_out(a, clenshaw, both, max_terms);
#endif

#ifdef TABLE_11
	coeff_bessel_jy0_lo(8.0, max_terms, a, b);
	coeffs_out(a, clenshaw, even, max_terms);
	coeffs_out(b, clenshaw, even, max_terms);
#endif

#ifdef TABLE_12
	coeff_bessel_jy1_lo(8.0, max_terms, a, b);
	coeffs_out(a, clenshaw, even, max_terms);
	coeffs_out(b, clenshaw, even, max_terms);
#endif

#ifdef TABLE_13
	coeff_bessel_jy_hi(0, 8.0, max_terms, a, b);
	coeffs_out(a, clenshaw, even, max_terms);
	coeffs_out(b, clenshaw, even, max_terms);
#endif

#ifdef TABLE_14
	coeff_bessel_jy_hi(1, 8.0, max_terms, a, b);
	coeffs_out(a, clenshaw, even, max_terms);
	coeffs_out(b, clenshaw, even, max_terms);
#endif

#ifdef TABLE_15
	coeff_bessel_ik0_lo(8.0, max_terms, a, b);
	coeffs_out(a, clenshaw, even, max_terms);
	coeffs_out(b, clenshaw, even, max_terms);
#endif

#ifdef TABLE_16
	coeff_bessel_ik1_lo(8.0, max_terms, a, b);
	coeffs_out(a, clenshaw, even, max_terms);
	coeffs_out(b, clenshaw, even, max_terms);
#endif

#ifdef TABLE_17
	coeff_bessel_ik_hi(0, 8.0, max_terms, a);
	coeff_bessel_ik_hi(1, 8.0, max_terms, b);
	coeffs_out(a, clenshaw, both, max_terms);
	coeffs_out(b, clenshaw, both, max_terms);
#endif

#ifdef TABLE_18
	coeff_sikx(10.0, max_terms, a);
	coeff_cikx(10.0, max_terms, b);
	coeffs_out(a, clenshaw, both, max_terms);
	coeffs_out(b, clenshaw, both, max_terms);
#endif

#ifdef TABLE_19
	coeff_fgkx(10.0, max_terms, a, b);
	coeffs_out(a, clenshaw, both, max_terms);
	coeffs_out(b, clenshaw, both, max_terms);
#endif

#ifdef TABLE_20

#if 0
    mp_real expint_lo(const mp_real& x);

    mp_real nf, xp, vh, vnh, k(8.0), t;

    coeff_expint_nhi(-mp_real_plus_inf, -k, -1, expint_lo(-k), max_terms, a);
    coeffs_out(a, clenshaw, both, max_terms);
    for(mp_real x = k; x <= 100; ++x)
    {
        mp_real t(chebyshev_series_sum(2 * k / x - 1, a));
        scientific_out(t, 30, true);
        // correct E1(x) for x > 0
        // scientific_out(exp(-x) * t / x, 30, true);
        // correct ein(x) for x > 0
        // scientific_out(exp(-x) * t / x + mp_real_euler + log(x), 30, true);
    }
#endif

#if 0
    mp_real aa(-8.0), bb(4.0), x;
    coeff_einx_lo(aa, bb, max_terms, a);
    coeffs_out(a, clenshaw, both, max_terms);
    scientific_out(chebyshev_series_sum(-1, a), 30, false);
    scientific_out(chebyshev_series_sum(1, a), 30, false);
    for(mp_real x = aa; x <= bb + 0.005;  x += (bb - aa) / 150)
    {
        mp_real t(chebyshev_series_sum((2 * x - bb - aa) / (bb - aa), a));
        scientific_out(t, 30, false);
    }
#endif

#if 0
    exponential_integral xi;
    mp_real eps(1.0e-45), x1(-15.0), x2(4.0);

    scientific_out(xi.exp_int(x1 - eps), 30, true);
    scientific_out(xi.exp_int(x1 + eps), 30, true);
    scientific_out(xi.exp_int(x2 - eps), 30, true);
    scientific_out(xi.exp_int(x2 + eps), 30, true);

    scientific_out(-eint(-x1 - eps), 30, true);
    scientific_out(-eint(-x2 - eps), 30, true);
#endif

#if 1
    coeff_bessel_k_hi(0, 8.0, 100, a);
    coeffs_out(a, out_type::clenshaw, tab_type::both, max_terms);
#endif

#endif
}
