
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

// High Precision Chebycheff Coefficients for the low order Bessel Functions 

#include "cheby_mpf.h"

const bool y_norm = true;
const bool k_norm = false;
const int extra_terms = 10;

void coeff_bessel_jy0_lo(const mp_real& al, const int n_terms, vec_mp_real& f, vec_mp_real& g)
{ 
    int terms = n_terms + extra_terms;
    if(f.size() < terms)
        f.resize(terms);
    if(g.size() < terms)
        g.resize(terms);

    mp_real al2(16 / (al * al)), s(0), t(0);
    f[terms - 1] = 0; 
    f[terms - 2] = 0;
    f[terms - 3] = 1;
    for( int i = terms - 3 ; i ; --i )
    {
        f[i - 1] =((1 - al2 * i * (i + 1)) * (i * f[i] + (i + 1) * f[i + 1])
            - i * f[i + 2]) /(i + 1);
        s = f[i] - s;
    }
    s = 2 / (f[0] - 2 * s);
    f *= s;       

    g[terms - 1] = 0;
    g[terms - 2] = 0; 
    g[terms - 3] = 0;
    for( int i = terms - 3 ; i ; --i )
    {
        g[i - 1] = ((1 - al2 * i * (i + 1)) * (i * g[i] + (i + 1) * g[i + 1])
            -i * g[i + 2]) / (i + 1) + i * al2 * (f[i] - f[i + 1]);
        t = g[i] - t;
    }
    t = g[0] / 2 - t;
    mp_real tpi(-2 / mp_real_pi);
    g *= tpi;

    // y_norm = true  : Y0(x) = (2 / pi) * ln(x) * J0(x) + ...
    // y_norm = false : Y0(x) = (2 / pi) * ln(x / al) * J0(x) + ...
    s = log(y_norm ? mp_real(2) : 2 / al);
    t = tpi *(s - mp_real_euler - t);
    g += f * t;

    f.resize(n_terms);
    g.resize(n_terms);
}

mp_real bessel_j0_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f)
{ 
    mp_real s(x / al);
    s = 2 * s * s - 1;
    return chebyshev_series_sum(s, f);
}

mp_real bessel_y0_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f, const vec_mp_real& g)
{ 
    mp_real s(x / al), t, fv, gv;
    t = 2 * s * s - 1;
    fv = chebyshev_series_sum(t, f);
    gv = chebyshev_series_sum(t, g);
    return (2 / mp_real_pi) * log(y_norm ? x : s) * fv + gv;
}

void coeff_bessel_jy1_lo(const mp_real& al, const int n_terms, vec_mp_real& f, 
                       vec_mp_real& g)
{
    int terms = n_terms + extra_terms;
    if(f.size() < terms)
        f.resize(terms);
    if(g.size() < terms)
        g.resize(terms);

    mp_real ral(16 / (al * al)), s(0), t(0), hc(0);
    f[terms - 1] = 0;
    f[terms - 2] = 0;
    f[terms - 3] = 0; 
    f[terms - 4] = 1;
    for( int i = terms - 4 ; i ; --i )
    {
        f[i - 1] = i *(f[i] - f[i + 2]) /(i + 1) + f[i + 1]
            - ral * i *((i + 1) * f[i] + i * f[i + 1]);
        s = f[i] - s;
    }
    s = f[0] - 2 * s; 
    f *= al / s;  

    g[terms - 1] = 0;
    g[terms - 2] = 0;
    g[terms - 3] = 0; 
    g[terms - 4] = 0;
    for( int i = terms - 4 ; i ; --i )
    {
        g[i - 1] = i * (g[i] - g[i + 2]) / (i + 1) + g[i + 1]
            - ral * i * ((i + 1) * g[i] + i * g[i + 1]) 
            - ral * ((i + i + 1) / mp_real(2)) * 
            ((i + 1) * f[i] - i * f[i + 1] - hc) / (i + 1);
        hc = 2 * f[i] - hc;
        t = g[i] - t;
    }
    t = g[0] - 2 * t;
    hc = 2 / mp_real_pi;

    // y_norm = true  : Y1(x) = (2 / pi) * [ln(x) * J1(x) - 1 / x] + ...
    // y_norm = false : Y1(x) = (2 / pi) * [ln(x / al) * J1(x) - 1 / x] + ...
    s = log(y_norm ? mp_real(2) : 2 / al);
    t = hc * (mp_real_euler - s - mp_real(0.5) - t / al);
    g *= hc;
    g += vec_mp_real(t * f);

    f.resize(n_terms);
    g.resize(n_terms);
}

mp_real bessel_j1_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f)
{ 
    mp_real s(x / al), t = 2 * s * s - 1;
    return s * chebyshev_series_sum(t, f);
}

mp_real bessel_y1_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f, const vec_mp_real& g)
{ 
    mp_real s(x / al), t, fv, gv, pi;
    t = 2 * s * s - 1;
    fv = chebyshev_series_sum(t, f);
    gv = chebyshev_series_sum(t, g);

    return (2 / mp_real_pi) *(log(y_norm ? x : s) * s * fv - 1 / x) + s * gv;
}

// |x| >= al, theta = x - (2 * n + 1) * pi / 4  
// p(al / x) = sum_i{ p_i * T_2i(al / x) }
// q(al / x) = sum_i{ q_i * T_2i(al / x) }
// Jn(x) = [p(al / x) * cos(theta) - (al / x) * q(al / x) * sin(theta)] / sqrt(pi * x / 2)
// Yn(x) = [p(al / x) * sin(theta) + (al / x) * q(al / x) * cos(theta)] / sqrt(pi * x / 2)

void coeff_bessel_jy_hi(int nn, const mp_real& al, const int n_terms, vec_mp_real& p, vec_mp_real& q)
{
    int terms = n_terms + extra_terms;
    if(p.size() < terms)
        p.resize(terms);
    if(q.size() < terms)
        q.resize(terms);

    mp_real mu((4 * nn - 1) / mp_real(4)), s(0);
    p[terms - 1] = 0; 
    p[terms - 2] = 1;
    q[terms - 1] = 0; 
    q[terms - 2] = 0;
    for( int i = terms - 2 ; i ; --i )
    { 
        int r = 2 * i;
        q[i - 1] =(
            -(2 * r + 2) * mu * q[i] + r * mu * q[i + 1]
            -(2 * r *(r + 2) *(r + 1)) * q[i] 
            -(r *(r + 2) *(r + 3)) * q[i + 1]
            +(4 * r *(r + 2)) * al *(p[i] - p[i + 1])
        ) /((r + 2) *(r * r - r - mu));
        
        --r;
        p[i - 1] =(
            - 2 *(r + 1) * mu * p[i] + r * mu * p[i + 1]
            -(2 * r *(r + 1) *(r + 2)) * p[i] 
            -(r *(r + 2) *(r + 3)) * p[i + 1] 
            -(4 * r *(r + 2)) * al *(q[i - 1] - q[i])
        ) /((r + 2) *(r * r - r - mu));
        s = p[i] - s;
    }
    s = 2 / (p[0] - 2 * s); 
    for( int i = terms - 1 ; i ; --i )
    {
        q[i - 1] = 2 * s * q[i - 1] - q[i]; p[i - 1] *= s;
    }

    p.resize(n_terms);
    q.resize(n_terms);
}

void bessel_jy_hi(mp_real& jn, mp_real& yn, const mp_real& x, int nn, 
                     const mp_real& al, const vec_mp_real& pc, const vec_mp_real& qc)
{
    mp_real t, s, c, p, q;
    q = x - (2 * nn + 1) * mp_real_pi / 4;
    p = sqrt(2 / (mp_real_pi * x));
    s = p * sin(q); c = p * cos(q);
    t = al / x; t = 2 * t * t - 1;
    p = chebyshev_series_sum(t, pc);
    q = (al / x) * chebyshev_series_sum(t, qc);
    jn = p * c - q * s;
    yn = p * s + q * c;
}

void coeff_bessel_ik0_lo(const mp_real& al, const int n_terms, vec_mp_real& f, vec_mp_real& g)
{
    int terms = n_terms + extra_terms;
    if(f.size() < terms)
        f.resize(terms);
    if(g.size() < terms)
        g.resize(terms);

    mp_real al2(-16 / (al * al)), s(0), t(0);
    f[terms - 1] = 0; 
    f[terms - 2] = 0;
    f[terms - 3] = 1;
    for( int i = terms - 3 ; i ; --i )
    {
        f[i - 1] =((1 - al2 * i *(i + 1)) *(i * f[i] +(i + 1) * f[i + 1])
            -i * f[i + 2]) /(i + 1);
        s = f[i] - s;
    }
    s = 2 / (f[0] - 2 * s);
    f *= s; 

    g[terms - 1] = 0;
    g[terms - 2] = 0; 
    g[terms - 3] = 0;
    for( int i = terms - 3 ; i ; --i )
    {
        g[i - 1] =((1 - al2 * i *(i + 1)) *(i * g[i] +(i + 1) * g[i + 1])
            -i * g[i + 2]) /(i + 1) + i * al2 *(f[i] - f[i + 1]);
        t = g[i] - t;
    }
    t = g[0] / 2 - t;

    // k_norm = true  : K0(x) = S - ln(x) * I0(x) 
    // k_norm = false : K0(x) = S - ln(x / al) * I0(x) 
    t = log(k_norm ? mp_real(2) : 2 / al) - mp_real_euler - t;
    g += t * f;
    
    f.resize(n_terms);
    g.resize(n_terms);
}

mp_real bessel_i0_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f)
{ 
    mp_real s(x / al);
    s = 2 * s * s - 1;
    return chebyshev_series_sum(s, f);
}

mp_real bessel_k0_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f, const vec_mp_real& g)
{ 
    mp_real s = x / al, t, fv, gv;
    t = 2 * s * s - 1;
    fv = chebyshev_series_sum(t, f);
    gv = chebyshev_series_sum(t, g);
    return -log(k_norm ? x : s) * fv + gv;
}

void coeff_bessel_ik1_lo(const mp_real& al, const int n_terms, vec_mp_real& f, vec_mp_real& g)
{
    int terms = n_terms + extra_terms;
    if(f.size() < terms)
        f.resize(terms);
    if(g.size() < terms)
        g.resize(terms);

    mp_real ral(-16 /(al * al)), s(0), t(0), hc(0);
    f[terms - 1] = 0;
    f[terms - 2] = 0; 
    f[terms - 3] = 0;
    f[terms - 4] = 1;
    f[terms - 4] = 1;
    for( int i = terms - 4 ; i ; --i )
    {
        f[i - 1] = i *(f[i] - f[i + 2]) /(i + 1) + f[i + 1]
            - ral * i *((i + 1) * f[i] + i * f[i + 1]);
        s = f[i] - s;
    }
    s = f[0] - 2 * s; 
    f *= al / s;  

    g[terms - 1] = 0;
    g[terms - 2] = 0;
    g[terms - 3] = 0; 
    g[terms - 4] = 0;
    for( int i = terms - 4 ; i ; --i )
    {
        g[i - 1] = i *(g[i] - g[i + 2]) /(i + 1) + g[i + 1]
            - ral * i *((i + 1) * g[i] + i * g[i + 1]) 
            - ral * ((i + i + 1) / mp_real(2)) *((i + 1) * f[i] - i * f[i + 1] - hc) /(i + 1);
        hc = 2 * f[i] - hc;
        t = g[i] - t;
    }
    t = g[0] - 2 * t;

    // k_norm = true  : K1(x) = S + [ln(x) * I1(x) + 1 / x]
    // k_norm = false : K1(x) = S + [ln(x / al) * I1(x) + 1 / x]
    s = log(k_norm ? mp_real(2) : 2 / al);

    t = mp_real_euler - s - mp_real(0.5) - t / al;
    g += vec_mp_real(t * f);

    f.resize(n_terms);
    g.resize(n_terms);
}

mp_real bessel_i1_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f)
{ 
    mp_real s(x / al), t = 2 * s * s - 1;
    return s * chebyshev_series_sum(t, f);
}

mp_real bessel_k1_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f, const vec_mp_real& g)
{ 
    mp_real s(x / al), t, fv, gv, pi;
    t = 2 * s * s - 1;
    fv = chebyshev_series_sum(t, f);
    gv = chebyshev_series_sum(t, g);    
    return log(k_norm ? x : s) * s * fv + 1 / x + s * gv;
}

static void bess_i(const mp_real& x, mp_real& v0, mp_real& v1)
{ mp_real cim1, ci, cip1, s; 

    if(x == mp_real(0))
    {
        v0 = 1; v1 = 0; return;
    }

    ci = 1; cip1 = 0; s = 0;
    for( int i = 4 * max_terms / 2; i ; --i )
    {
        cim1 =(i + i) * ci / x + cip1;
        s += ci;
        cip1 = ci; ci = cim1;
    }
    s = 1 / (ci + 2 * s);
    v0 = ci * s; v1 = cip1 * s;
}

static void bess_asym(const int nn, const mp_real& x, mp_real& v)
{
    mp_real t(1), lt;
    v = 0;
    for( int i = 1 ; i < 100 ; ++i )
    {
        v += t;
        lt = t;
        t *= -(4 * nn * nn - (i + i - 1) * (i + i - 1)) / (8 * i * x);
        if(abs(t) >= abs(lt))
            break;
    }
    return;
}

// In(x) = [exp(x) / sqrt(x)] * sum_i{ a_i * T_i(al / x - bt) } for a <= x <= b
// where al = 2 * a * b /(b - a) and bt = (b + a) /(b - a). This function is
// specialised here for an 'infinite' b value but will work for other ranges.

const int trans_x = 35; // to guarantee 30 decimal digits for the asymptotic
                        // expansion (decimal_digits = 1.076 + 2.03 * x) 

void coeff_bessel_i_hi(int nn, const mp_real& a, const int n_terms, vec_mp_real& w)
{
    int n_sample = 2 * (n_terms / 2) + extra_terms;
    mp_real al(2 * a), bt(1), pii, x, t, f0, f1;
    vec_mp_real fv, ikh;
    w.resize(n_terms);
    fv.resize(n_sample);
#if 0
    double  b = 1e300;
    al = 2 * a / (1 - a / mp_real(b));
    bt = 1 + al / mp_real(b);
#endif

    pii = mp_real_pi / (2 * n_sample);
    for( int i = 0 ; i < n_sample ; ++i )
    {
        t = cos((i + i + 1) * pii); 
        x = al / (t + bt);
        if(x < mp_real(trans_x))
        {
            bess_i(x, f0, f1);
            fv[i] = (nn ? f1 : f0) * sqrt(x);
        }
        else
        {
            bess_asym(nn, x, fv[i]);
            fv[i] /= sqrt(2 * mp_real_pi);
        }
    }
    table_to_coeff_b(fv, w);
}

mp_real bessel_i_hi(const mp_real &x, const mp_real& a, const vec_mp_real& w)
{
    return exp(x) * chebyshev_series_sum(2 * a / x - 1, w) / sqrt(abs(x));
}

mp_real bessel_ixs_hi(const mp_real &x, const mp_real& a, const vec_mp_real& w)
{
    return chebyshev_series_sum(2 * a / x - 1, w) / sqrt(abs(x));
}

// Kn(x) = [exp(-x) / sqrt(x)] * sum_i{ a_i * T_i(al / x - bt) } for a <= x <= b
// where al = 2 * a * b /(b - a) and bt = (b + a) /(b - a)   This function is
// specialised here for an 'infinite' b value but will work for other ranges if
// the end of range normalisation value used below is changed. 

void coeff_bessel_k_hi(int nn, const mp_real& a, const int n_terms, vec_mp_real& w)
{ 
    int terms = n_terms + extra_terms;
    if(w.size() < terms)
        w.resize(terms);
    mp_real mu((4 * nn - 1) / mp_real(4)), al(2 * a), bt(1), s(0);
#if 0
    double  b = 1e300;
    al = 2 * a / (1 - a / mp_real(b));
    bt = 1 + al / mp_real(b);
#endif
    w[terms - 1] = 0; 
    w[terms - 2] = 0; 
    w[terms - 3] = 0; 
    w[terms - 4] = 1;
    for( int i = terms - 4 ; i ; --i )
    {
        w[i - 1] =  -(  
                4 *(i * bt + al) * i *(i + 2)  * w[i] 
              + 2 *(i + 1) *(i *(i + 2) *(2 * bt * bt + 1) + mu) * w[i + 1]
              + 4 *((i + 2) * bt - al) * i *(i + 2)  * w[i + 2]
              + i *((i + 2) *(i + 3) - mu) * w[i + 3]
             ) /((i + 2) *(i *(i - 1) - mu));
        s = w[i] - s;
    }
    s = mp_real(0.5) * w[0] - s;
    s = sqrt(mp_real_pi / 2) / s;
    w *= s;

    w.resize(n_terms);
}

mp_real bessel_k_hi(const mp_real &x, const mp_real& a, const vec_mp_real& w)
{
    return exp(-x) * chebyshev_series_sum(2 * a / x - 1, w) / sqrt(abs(x));
}

mp_real bessel_kxs_hi(const mp_real &x, const mp_real& a, const vec_mp_real& w)
{
    return chebyshev_series_sum(2 * a / x - 1, w) / sqrt(abs(x));
}

#if 0

// |x| >= k
// In(x) = [exp(x) / sqrt(2 * pi * x)] * sum_i{ a[i] * T_i(k / x) }
// Kn(x) = pi * [exp(-x) / sqrt(2 * pi * x)] * sum_i{ a[i] * T_i(-k / x) }
//
// NOTE: The precision available form this expansion depends on the k 
// value because of instability in the solution.  It is given roughly
// by decimal_digits_accuracy ~ 0.891 * k_value - 1.45.  For 15 digit
// accuracy k must be > 18.5.   Because of this an alternative method
// for computing the coefficients is given below for n = 0 and n = 1.

void coeff_bessel_ik_hi(int nn, const mp_real& k, const int n_terms, vec_mp_real& a)
{ mp_real s, kv, mu;
    int terms = n_terms + extra_terms;
    if(a.size() < terms) 
        a.resize(terms);
    mu = (4 * nn - 1) / mp_real(4); kv = k;

#if 1
    a[terms - 1] = 0; 
    a[terms - 2] = 0; 
    a[terms - 3] = 0; 
    a[terms - 4] = 1; 
    s = 0;
    for( int i = terms - 4 ; i ; --i )
    {
        a[i - 1] =(4 * kv * i * (i + 2) * (a[i] - a[i + 2])
                        - 2 * (i + 1) * (i * (i + 2) + mu) * a[i + 1]
                                - i * ((i + 2) * (i + 3) - mu) * a[i + 3]) 
                / ((i + 2) * (i * (i - 1) - mu));
        if(!(i & 1))
            s = a[i] - s;
    }
#else
    mp_real d0,d1,d2;
    a[terms - 2] = 1; a[terms - 1] = 0; 
    d0 = d1 = d2 = s = 0;
    for( int i = terms - 2 ; i ; --i )  
    {
        a[i - 1] = a[i + 1]  + 2 *(a[i + 1] + 2 *(kv * a[i] - d0)) / (i - 1 - mu / i);
        d2 = d1; d1 = d0; d0 = i * a[i] + d2;
        if(i & 1)
            s = a[i + 1] - s;
    }
#endif
    s = a[0] / 2 - s;
    s = 1 / (s * sqrt(2 * mp_real_pi));
    a *= s;

    a.resize(n_terms);
}

#elif 1

void coeff_bessel_ik_hi(int nn, const mp_real& k, const int n_terms, vec_mp_real& a)
{ int n_sample = 2 *(n_terms / 2) + extra_terms;

    if(nn >= 2)
        return;

    vec_mp_real ic, kc, fv;
    mp_real pii, tx;
    
    if(a.size() < n_terms) 
        a.resize(n_terms);
    ic.resize(n_sample);
    kc.resize(n_sample);
    fv.resize(n_sample + 1);

    coeff_bessel_i_hi(nn, k, n_sample, ic);

    coeff_bessel_k_hi(nn, k, n_sample, kc);
    kc *= 1 / mp_real_pi;

    pii = mp_real_pi / n_sample;
    for( int i = 0 ; i <= n_sample ; ++i )
    {
        tx = cos(i * pii);
        if(tx > mp_real(0))
            fv[i] = chebyshev_series_sum(2 * tx - 1, ic);
        else
            fv[i] = chebyshev_series_sum(-2 * tx - 1, kc);
    }
    table_to_coeff_a(fv, a);
}

#else

void coeff_bessel_ik_hi(int nn, const mp_real& k, const int n_terms, vec_mp_real& a)
{ int n_sample = 2 *(n_terms / 2) + 20;
    if(nn >= 2)
        return;

    vec_mp_real la, lb, hv, fv;
    mp_real pii, x, s, t, tx, u0, u1;
    
    a.resize(n_terms);
    la.resize(n_sample);
    lb.resize(n_sample);
    hv.resize(n_sample);
    fv.resize(n_sample + 1);

    pii = mp_real_pi / n_sample;
    
    // we are going to compute the coefficients for I_n[k / x] and 
    // K_n[k / x] for k <= x < infinity by calculating the values 
    // of I and K using other expansions and summing these values 
    // to produce the coefficients using discrete orthogonality.  
    
    // the forward functions I_n[x /(3 * k)] and K_n[x /(3 * k)] 
    // are used for the lower part of the range
    if(!nn)
        coeff_bessel_ik0_lo(mp_real(3 * mp_real(k)), n_terms, la, lb);
    else
        coeff_bessel_ik1_lo(mp_real(3 * mp_real(k)), n_terms, la, lb);

    // and the asymptotic expansion coefficients for the high end
    // of the range
    coeff_bessel_ik_hi(nn, 3 * k, n_sample, hv);

    for( int i = 0 ; i <= n_sample ; ++i )
    { 
        // tx is the chebyshev variable for the final coefficents 
        // so that x = k / tx
        tx = cos(i * pii); x = mp_real(k) / tx;
        // when tx is above 1 / 3 we move into the lower(forward)
        // expansion region;

        if(abs(x) < 3 * mp_real(k))               // lower expansions used in this case
        {
            s = x / mp_real(3 * mp_real(k));          // chebyshev variable within the lower range
#if 0
            t = chebyshev_series_sum(2 * s * s - 1, la);
#else
            bess_i(mp_real(abs(x)), u0, u1);
            t =(nn ? u1 : u0) * exp(abs(x));
#endif
            if(x > mp_real(0))      // we need the In(x) value (but take out
                t *= sqrt(x) * exp(-x); // asymptotic factor)
            else                // we need the Kn(x) value
            { 
                u0 = chebyshev_series_sum(2 * s * s - 1, lb);
                u1 = (normik_x ? -x : -s); 
                if(!nn)
                    t = u0 - log(u1) * t;
                else
                    t = -s * u0 + log(u1) * t - 1 / x;
                // take out asymptotic factor
                t *= sqrt(-x) * exp(-x) / mp_real_pi;
            }
        }   // otherwise use the large argument expansions 
        else  // in the high part of the range
            t = chebyshev_series_sum(3 * tx, hv);
        fv[i] = t;
    }

    table_to_coeff_a(fv, a);
}

#endif
