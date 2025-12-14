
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

// Trigonometric, Exponential and Related Functions

// sin(x * pi / q) = x * sum[i]{a[i] * T[2 * i](x)} for -1 <= x <= 1
 
void coeff_sinkx(const mp_real& q, const int n_terms, vec_mp_real& a)
{
    int terms = n_terms + extra_terms;
    if(a.size() < terms) 
        a.resize(terms);

	mp_real kv(mp_real_pi / q), kv2(2 / (kv * kv));
	mp_real s(0), b0(0), b1(1), b2;
	a[terms - 1] = 0;
    for( int i = terms - 1 ; i ; --i )
    {
        mp_real r(i + i + 1); 
		b2 = b1; b1 = b0; 
        b0 = (r * (1 - kv2 * (r * r - 1)) * b1 - i * b2) / (i + 1); 
        a[i - 1] = 2 * b0 - a[i];
        s = a[i] - s;
    }
    a *= 2 * kv / (a[0] - 2 * s); 
    a.resize(n_terms);
}

// cos(x * pi / q) = sum[i]{a[i] * T[2 * i](x)} for -1 <= x <= 1

void coeff_coskx(const mp_real& q, const int n_terms, vec_mp_real& a)
{
    int terms = n_terms + extra_terms;

    if(a.size() < terms) 
        a.resize(terms);

	mp_real kv(mp_real_pi / q), kv2(2 / (kv * kv));
	mp_real s(0), b0(0), b1(1), b2;
	a[terms - 1] = 0;
    for( int i = terms - 1 ; i ; --i )
    {
        mp_real r(i + i); 
		b2 = b1; b1 = b0; 
        b0 = (2 * r * (1 - kv2 * (r * r - 1)) * b1 - (r - 1) * b2) / (r + 1); 
        a[i - 1] = b0;
        s = b1 - s;
    }
    a *= 2 / (a[0] - 2 * s); 
    a.resize(n_terms);
}

void coeff_tankx(const mp_real& q, const int n_terms, vec_mp_real& a)
{   vec_mp_real s, c;
    int terms = n_terms + extra_terms;
    s.resize(terms);
    c.resize(terms);
    a.resize(terms);

    coeff_coskx(q, terms, a);
    recip_series(c, a);
    coeff_sinkx(q, terms, s);
    prod_series(a, s, c);

    a.resize(n_terms);
}

void coeff_cotkx(const mp_real& q, const int n_terms, vec_mp_real& a)
{   vec_mp_real s, c; 
    int terms = n_terms + extra_terms;
    s.resize(terms);
    c.resize(terms);
    a.resize(terms);
    
    coeff_sinkx(q, terms, a);
    recip_series(s, a);
    coeff_coskx(q, terms, c);
    prod_series(a, s, c);

    a.resize(n_terms);
}

void coeff_arcsinkx(const mp_real& k, const int n_terms, vec_mp_real& a)
{
	int terms = n_terms + extra_terms;
	if (a.size() < terms)
		a.resize(terms);

	mp_real s(0);
	a[terms - 1] = 0;
	a[terms - 2] = 1;
	for (int i = terms - 2; i; --i)
	{
		mp_real r(i + i + 1);
		a[i - 1] = -(2 * r * (1 - 2 / (k * k) - 1 / (r * r - 1)) * a[i]
			+ (r + 3 + 1 / (r + 1)) * a[i + 1]) / (r - 3 + 1 / (r - 1));
	}

	for (int i = terms - 2; i; --i)
	{
		a[i - 1] = 2 * a[i - 1] - a[i];
		s = a[i] - s;
	}
	a *= 2 * k / (a[0] - 2 * s);

	a.resize(n_terms);
}

void coeff_arctankx(const mp_real& k, const int n_terms, vec_mp_real& a)
{   
    int terms = n_terms + extra_terms;
    if(a.size() < terms) 
        a.resize(terms);

	mp_real s(0), a0(1), a1(0), a2;

    a[terms - 1] = 0;
    for( int i = terms - 1 ; i ; --i )
    {
        a2 = a1; a1 = a0;
        a0 = -((2 + 4 / k) * (i + i + 1) * a1 + (i + i + 3) * a2) / (i + i - 1);
        a[i - 1] = 2 * a0 - a[i];
        s = a[i] - s;
    }
    a *= 2 / (a[0] - 2 * s);

    a.resize(n_terms);
}

void coeff_arcsinhkx_lo(const mp_real& k, const int n_terms, vec_mp_real& a)
{
   int terms = n_terms + extra_terms;
    if(a.size() < terms) 
        a.resize(terms);

	mp_real s(0);
	a[terms - 1] = 0;
	a[terms - 2] = 0;
	a[terms - 3] = 1;
	for (int i = terms - 4; i >= 0; --i)
	{
		mp_real r(i + i + 3);
		a[i] = -(  (r - 1) * (7 * r * r + 4 * r - 4) * a[i + 1]
			     + (r + 1) * (7 * r * r - 4 * r - 4) * a[i + 2]
			     + (r - 1) * (r + 2) * (r + 2) * a[i + 3]
			) / ((r - 2) * (r - 2) * (r + 1));
		s = a[i + 1] - s;
	}
    a *= 2 * k / (a[0] - 2 * s);
    a.resize(n_terms);
}

void coeff_arcsinhkx_hi(const mp_real& k, const int n_terms, vec_mp_real& a)
{
    int terms = n_terms + extra_terms;
    if(a.size() < terms) 
        a.resize(terms);

	mp_real sm(0), t;
	a[terms - 1] = 0;
	a[terms - 2] = 0;
	a[terms - 3] = 1;
	for (int i = terms - 4; i > 0; --i)
	{
		mp_real r(i + i + 3);
		a[i] = -((4 * k * k + 3) * (r * r - 1) * ((r - 1) * a[i + 1] + (r + 1) * a[i + 2])
			     - (r - 1) * (r + 3) * a[i + 1]
			     + (r + 1) * (r - 3) * a[i + 2]
			     + ((r - 1) * (r + 2) * (r + 3) * a[i + 3])) / ((r - 3) * (r - 2) * (r + 1));
		sm = a[i] - sm;
	}
	// normalise the coefficients
    t = 2 / (16 * k * k * (a[1] + 2 * a[2]) + 9 * a[1] + 24 * a[2] + 15 * a[3]);
    a *= t;
	// adjust the constant term so that f(0) = ln(2)
	a[0] += 2 * (mp_real_ln2 + t * sm);
    a.resize(n_terms);
}

// exp(x) = sum[i]{a[i] * T[i](x/k)} for -k <= x <= k

void coeff_expkx(const mp_real& k, const int n_terms, vec_mp_real& a)
{
	int terms = n_terms + extra_terms;
	if (a.size() < terms)
		a.resize(terms);

	mp_real s(0);
	a[terms - 1] = 0;
	a[terms - 2] = 1;
	for (int i = terms - 2; i; --i)
	{
		a[i - 1] = 2 * i * a[i] / k + a[i + 1];
		if (!(i & 1))
			s = a[i] - s;
	}
	a *= 2 / (a[0] - 2 * s);

	a.resize(n_terms);
}

// 2^(-x^2) = sum[i]{a[i] * T[2 * i](x)} for -1 <= x <= 1
// 2^-x     = sum[i]{a[i] * T[i](2 * x - 1)} for 0 <= x <= 1

void coeff_twomx(const int n_terms, vec_mp_real& a)
{
	int terms = n_terms + extra_terms;
	if (a.size() < terms)
		a.resize(terms);

	mp_real k(-log(mp_real(2)));
	mp_real s(0);
	a[terms - 1] = 0;
	a[terms - 2] = 1;
	for (int i = terms - 2; i; --i)
	{
		a[i - 1] = 4 * i * a[i] / k + a[i + 1];
		s = a[i] - s;
	}
	a *= 2 / (a[0] - 2 * s);

	a.resize(n_terms);
}

// ln(1 + k * x^2) = sum[i]{a[i] * T[2 * i](x)} for -1 <= x <= 1
// ln(1 + k * x)   = sum[i]{a[i] * T[i](2 * x - 1)} for 0 <= x <= 1

void coeff_ln1pkx(const mp_real& k, const int n_terms, vec_mp_real& a)
{
	mp_real s(0);
	int terms = n_terms + extra_terms;
	if (a.size() < terms)
		a.resize(terms);

	a[terms - 2] = 1; a[terms - 1] = 0;
	for (int i = terms - 2; i > 1; --i)
	{
		a[i - 1] = -((2 + 4 / k) * i * a[i] + (i + 1) * a[i + 1]) / (i - 1);
		s = a[i] - s;
	}
	a[0] = 2 * (a[1] - s);
	a *= 1 / ((1 + 2 / k) * a[1] + a[2]);

	a.resize(n_terms);
}

#if 0

void coeff_erf_lo(const mp_real& k, const int n_terms, vec_mp_real& a)
{   mp_real kv(k), s(0), d0, d1;
    int terms = n_terms + extra_terms;
    if(a.size() < terms) 
        a.resize(terms);
    kv = k; a[terms - 2] = 1; a[terms - 1] = d1 = 0;
    for( int i = terms - 2 ; i  ; --i )
    {   
        a[i - 1] = -((i + i + 1) * (4 * i * (i + 1) / (kv * kv) + 1) * a[i]
                     -i * (i + i + 3) * a[i + 1]) / ((i + i - 1) * (i + 1)); 
        d0 = 2 * (i + i - 1) * a[i - 1] + d1;
        s = d1 - s; d1 = d0;
    }
    d1 = 1 / sqrt(mp_real_pi);
    a *= 2 * kv * d1 / (d0 / 2 - s);
    s = 0;
    for( int i = terms - 2 ; i ; --i )
    {
        a[i - 1] = 2 * a[i - 1] - a[i];
        s = a[i] - s;
    }
    a[0] = 2 * (8 * d1 + s); 
    a.resize(n_terms);
}

#else

void coeff_erf_lo(const mp_real& k, const int n_terms, vec_mp_real& a)
{
	int terms = n_terms + extra_terms;
	if (a.size() < terms)
		a.resize(terms);

	mp_real kv2(k * k), s(0);
	a[terms - 1] = 0;
	a[terms - 2] = 0;
	a[terms - 3] = 1;
	for (int i = terms - 4; i >= 0; --i)
	{
		mp_real r(i + i + 3);
		a[i] = -(
			  (r - 1) * (r + 2 + 2 * r * (r + 1) / kv2) * a[i + 1]
			- (r + 1) * (r - 2 - 2 * (r - 1) * r / kv2) * a[i + 2]
			- (r - 1) * (r + 2) * a[i + 3]
			) / ((r - 2) * (r + 1));
		s = a[i + 1] - s;
	}
	a *= 2 * k / (sqrt(mp_real_pi) * (a[0] / 2 - s));
	a.resize(n_terms);
}

#endif

#if 1

void coeff_erf_hi(const mp_real& k, const int n_terms, vec_mp_real& a)
{
	mp_real kv2(k * k), s(0), n(0);
	int terms = n_terms + extra_terms;
	if (a.size() < terms)
		a.resize(terms);
	a[terms - 1] = 0;
	a[terms - 2] = 0;
	a[terms - 3] = 0;
	a[terms - 4] = 1;
	for(int i = terms - 5; i >= 0; --i)
	{
		mp_real r(i + i + 4);
		a[i] = -(  4 * (r * r * (r - 2) - r + 3 
			                + 2 * kv2 * (r + 1) * (r + n - 2)) * a[i + 1]
			     + 2 * r * (3 * r * r - 5 - 8 * kv2 * (n - 1)) * a[i + 2]
			     + 4 * (r * r * (r + 2) - r - 3 
				            - 2 * kv2 * (r - 1) * (r - n + 2)) * a[i + 3]
			     + (r - 1) * (r + 2) * (r + 3) * a[i + 4]
			    ) / ((r - 3) * (r - 2) * (r + 1));
		s = a[i + 1] - s;
	}
	a *= 1 / (a[0] / 2 - s);
	a.resize(n_terms);
}

#else

// Evaluate the function exp(-x)E1(x) using the continued fraction:
//
//      (     1  |     n |    1  |   n+1 |    2  |   n+2 |    3      )
//  x * (   ------  ------  ------  ------  ------  ------  ---  ... )
//      (   | x +   | 1 +   | x +   | 1 +   | x +   | 1 +   | x      )

//  n    0  1  2   3  4  5
// a[n]  1  n  1  n+1 2 n+2
// b[n]  x  1  x   1  x  1

// A[n] = b[n].A[n-1] + a[n].A[n-2]
// B[n] = b[n].B[n-1] + a[n].B[n-2]
// A[0] = b[0]   A[1] = b[1].b[0] + a[1]
// B[0] =    1   B[1] = b[1]

// A[0] =   0  A[1] = a[1]
// B[0] =   1   B[1] = b[1]

b[0] * ? + a[0] * 

// B[0] = 1
// A[1] = b[1].b[0] + a[1]
// B[1] = b[1]


static mp_real y(int n, mp_real& x)
{
    mp_real a(1), ao(0), b(x), bo(1), c, t;
    for (int i = 1; i <= 100; ++i)
    {
        mp_real num(i / 2 + (i & 1 ? n : 0);
        mp_real den(i & 1 ? 1 : x);
        t = a;  a = num * a + den * ao; ao = t;
        t = b;  b = num * b + den * bo; bo = t;
    }
    return a b;
}




//
// (which is an even function of x).  Generate the convergents.





// Evaluate the function y(x) = pi * x * exp(x^2) * erfc(x) using
// the continued fraction:
//
//      (     1  |   1/2 |    1  |   3/2 |    2  |   5/2 |     )
//  x * (   ------  ------  ------  ------  ------  ------ ... )
//      (   | x +   | x +   | x +   | x +   | x +   | x +      )
//
// (which is an even function of x).  Generate the convergents.

static mp_real y(mp_real& x)
{
	mp_real a(x), ao(1), b(1), bo(0), c, t;
	for (int i = 1; i <= 100; ++i)
	{
		c = mp_real(i) / 2;
		t = a;  a = x * a + c * ao; ao = t;
		t = b;  b = x * b + c * bo; bo = t;
	}
	return x * b / a;
}

void coeff_erf_hi(const mp_real& k, const int n_terms, vec_mp_real& a)
{
	int n_sample = 2 * n_terms + 10;

	mp_real pii, tx;
	vec_mp_real fv;
	fv.resize(n_sample);

	if (a.size() < 2 * n_terms)
		a.resize(2 * n_terms);

	pii = mp_real_pi / (2 * n_sample);
	for (int i = 0; i < n_sample; ++i)
	{
		tx = k / cos((2 * i + 1)* pii);
		fv[i] = y(tx);
	}
	table_to_coeff_b(fv, a);
	for (int i = 1; i < n_terms; ++i)
	{
		a[i] = a[i + i];
	}
	a.resize(n_terms);
}

#endif


// Si(x) = (x/k) * sum[i] { a[i] * T[2 * i](x/k) } for -k <= x <= k

void coeff_sikx(const mp_real& k, const int n_terms, vec_mp_real& a)
{   mp_real kv(k), s(0), r, b0, b1, b2;
    int terms = n_terms + extra_terms;
    if(a.size() < terms) 
        a.resize(terms);

    a[terms - 1] = b2 = 0; b1 = 1;
    for( int i = terms - 1 ; i ; --i )
    {
        r = i + i + 1; b2 = b1; b1 = b0; 
        b0 = (2 * r * (1 - 2 * (r * r - 1) / (kv * kv)) * b1 - (r - 1) * b2) / (r + 1); 
        a[i - 1] = 2 * b0 - a[i];
        s = a[i] - s;
    }
    s = 2 * kv / (a[0] - 2 * s); 

    b0 = 0;
    for( int i = terms - 1 ; i ; --i )
    {
        b1 = b0; b0 = a[i - 1] * s;
        a[i - 1] = (b0 - b1) / (2 * i - 1) - a[i];
    }

    a.resize(n_terms);
}

// Ci(x) = gamma + ln(x) + sum[i] { a[i] * T[2 * i](x/k) } for 0 < x <= k

void coeff_cikx(const mp_real& k, const int n_terms, vec_mp_real& a)
{   mp_real kv(k), s(0), r, b0, b1, b2;
    int terms = n_terms + extra_terms;
    if(a.size() < terms) 
        a.resize(terms);
    
    a[terms - 1] = b2 = 0; b1 = 1; 
    for( int i = terms - 1 ; i ; --i )
    {
        r = i + i; b2 = b1; b1 = b0; 
        b0 =(2 * r * (1 - 2 * (r * r - 1) / (kv * kv)) * b1 - (r - 1) * b2) / (r + 1); 
        a[i - 1] = b0;
        s = b1 - s;
    }

    s = 2 / (a[0] - 2 * s); 

    b0 = r = 0;
    for( int i = terms - 1 ; i ; --i )
    {
        b1 = b0; b0 = a[i] * s - b1;
        a[i] = (b0 - b1) / (2 * i);
        r = a[i] - r;
    }
    a[0] = 2 * r;

    a.resize(n_terms);
}

// |x| >= k
// f(k/x) = sum[i] { f[i] * T[2 * i](k/x) }
// g(k/x) = sum[i] { g[i] * T[2 * i](k/x) }

// si(x) = pi / 2 - (k/x) * f(k/x) * cos(x) - g(k/x) * sin(x)
// ci(x) =          (k/x) * f(k/x) * sin(x) - g(k/x) * cos(x)

void coeff_fgkx(const mp_real& k, const int n_terms, vec_mp_real& f, vec_mp_real& g)
{   mp_real kv(k), s(0), t(0), r, f0, f1, f2;
    int terms = n_terms + extra_terms;
    if(f.size() < terms) 
        f.resize(terms);
    if(g.size() < terms) 
        g.resize(terms);

    f[terms - 1] = 0; f[terms - 2] = f1 = 1;
    g[terms - 1] = 0; g[terms - 2] = 0;
    for( int i = terms - 2 ; i ; --i )
    {   
        r = i + i; f2 = f1; f1 = f0;
        f0 =(2 * kv * (g[i] - g[i + 1]) - 2 * (r + 1) * f1 - (r + 3) * f2) / (r - 1);
        f[i - 1] = 2 * f0 - f[i];
        if(i != 1)
            g[i - 1] = (-2 * kv * (f0 - f1) - 2 * r * g[i] -(r + 2) * g[i + 1]) / (r - 2);
        s = g[i] - s;
        t = f[i] - t;
    }

    g[0] = 2 * s;
    s = 2 / (kv * (f[0] - 2 * t));
    f *= s; g *= s;

    f.resize(n_terms);
    g.resize(n_terms);
}

//  Ei(x) =  gamma + ln(x) - Ein(-x)
//  E1(x) = -gamma - ln(|x|) + Ein(x)

//  Chebyshev coefficients for Ein(kx) for -1 <= x <= 1 
void coeff_einx_lo(const mp_real& k, const int n_terms, vec_mp_real& a)
{
	mp_real s(0), sz(0);
	int terms = n_terms + extra_terms;
	if (a.size() < terms)
		a.resize(terms);
	a[terms - 1] = 0;
	a[terms - 2] = 0;
	a[terms - 3] = 1;
	a[terms - 4] = 1;
	for (int i = terms - 5; i > 0; --i)
	{
		mp_real r(i + 2);
		a[i] = -(
			(2 / k) * (r * r - 1) * ((r - 1) * a[i + 1] + (r + 1) * a[i + 3])
			+ 2 * r * a[i + 2] - (r - 1) * (r + 2) * a[i + 4]
			) / ((r - 2) * (r + 1));
		s = a[i] - s;
		if(i & 1)
			sz = a[i + 1] - sz;
	}
    a[0] = 2 * sz;
	a *= 3 * k / (3 * (a[1] + 3 * a[3]) + 2 * k * (a[2] - a[4]));
	a.resize(n_terms);
}

void coeff_expint_lo(const mp_real& k, const int n_terms, vec_mp_real& a)
{
	// returns Table 10 (left hand table) with signs inverted so
	// that E1(x) = -gamma - ln(|x|) + ein(x) 
	coeff_einx_lo(k, max_terms, a);
	a[0] -= 2 * mp_real_euler;
}

#if 1
// for k <= x <= +inf and k >  0:
// clen = false:  E1(x) = (exp(-x) / x) * sum{a[i] * T[i](2 * x / k - 1)}
// clen = true :  E1(x) =  exp(-x) * sum{a[i] * T[i](2 * x / k - 1)}
void coeff_expint_hi(const mp_real& k, const int n_terms, vec_mp_real& a, bool clen)
{    mp_real al(2 * k), bt(1), sp(0), sm(0), nf, xp;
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
        a[i] = -((4 * bt * r + 2 * (al - bt)) * a[i + 1]
            + (4 * bt * bt + 2) * r * a[i + 2]
            + (4 * bt * r - 2 * (al - bt)) * a[i + 3]
            + (r + 1) * a[i + 4]
            ) / (r - 1);
        sm = a[i] - sm;
    }
    a *= 2 / (2 * sm - a[0]);
    sm = (bt * a[0] + a[1]) / al;
    if(clen)
        // include x = al / (t + bt) in the expansion (i.e. aka Clenshaw)
        for( int i = 1 ; i < max_terms ; ++i )
        {
            mp_real t = (a[i - 1] + 2 * bt * a[i] + a[i + 1]) / (2 * al);
            a[i - 1] = sm;
            sm = t;
        }
    a.resize(n_terms);
}
#endif

#if 0
// now obsolete
// E1(x) = exp(-x) * sum{a[i] * T[i](2 * x / k - 1)} ; k <= x <= inf ; k > 0
void coeff_expint_hi(const mp_real& k, const int n_terms, vec_mp_real& a)
{	mp_real al(2 * k), bt(1), sp(0), sm(0), nf, xp;
	int terms = n_terms + extra_terms;

	// normalise the function by evaluating the function at
	// the transition using the expansion for low x values
	coeff_ln1pkx(k - 1, n_terms, a);
	nf = chebyshev_series_sum(1.0, a);
	coeff_expkx(1.0, n_terms, a);
	xp = chebyshev_series_sum(1.0, a);
	coeff_expint_lo(abs(k), n_terms, a);
	nf = pow(xp, k) * (chebyshev_series_sum(1, a) - nf);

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
		mp_real c2e(3 * bt * r * r - (3 * al - 14 * bt));
		mp_real c2o((al - 13 * bt) * r);
		mp_real c1e(3 * (4 * bt * bt + 1) * r * r - (20 * bt * bt - 4 * al * bt + 9));
		mp_real c1o(-2 * (4 * bt * bt - 2 * al * bt + 1) * r);

		a[i] = -(
			2 * (c2e + c2o) * a[i + 1] / (r - 1) +
			(c1e + c1o) * a[i + 2] / (r + 1) +
			4 * r * (bt * (2 * bt * bt + 3) * r * r  - 
				(2 * bt * bt * bt - 2 * al + 7 * bt)) * a[i + 3] / (r * r - 1) +
			(c1e - c1o) * a[i + 4] / (r - 1) +
			2 * (c2e - c2o) * a[i + 5] / (r + 1) +
		    (r + 3) * (r + 3) * a[i + 6] / (r + 1)
			) * (r - 1) / ((r - 3) * (r - 3));
		sp += a[i];
		sm = a[i] - sm;
	}
	a[0] = 2 * sm;
	a *= nf / (sm + sp);
	a.resize(n_terms);
}
#endif

#if 1

void coeff_expint_nhi(const mp_real& k, const int n_terms, vec_mp_real& a)
{    mp_real al(2 * k), bt(1), sp(0), sm(0), nf, xp;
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
    a *= -2 / (2 * sm - a[0]);
    a.resize(n_terms);
}

#else

void coeff_expint_nhi(const mp_real& k, const int n_terms, vec_mp_real& a)
{
    mp_real al(-2 * k), bt(-1), sp(0), sm(0), nf, xp;
    int terms = n_terms + extra_terms;
#if 0
    // normalise the function by evaluating the function at
    // the transition using the expansion for low x values
    coeff_ln1pkx(abs(k) - 1, n_terms, a);
    nf = chebyshev_series_sum(1.0, a);
    coeff_expkx(1.0, n_terms, a);
    xp = chebyshev_series_sum(1.0, a);
    coeff_expint_lo(abs(k), n_terms, a);
    nf = abs(k) * pow(xp, -abs(k)) * (chebyshev_series_sum(-1, a) - nf);
#endif
    if (a.size() < terms)
        a.resize(terms);
    a[terms - 1] = 0;
    a[terms - 2] = 0;
    a[terms - 3] = 0;
    a[terms - 4] = 1;
    for (int i = terms - 5; i >= 0; --i)
    {
        mp_real r(i + 2);
        a[i] = -((4 * bt * r + 2 * (al - bt)) * a[i + 1]
              +  (4 * bt * bt + 2) * r * a[i + 2]
               + (4 * bt * r - 2 * (al - bt)) * a[i + 3]
               + (r + 1) * a[i + 4]
            ) / (r - 1);
        sp += a[i];
        sm = a[i] - sm;
    }
    a *= -2 / (2 * sm - a[0]);
    a.resize(n_terms);
}

#endif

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

#endif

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
        mp_real c3e( 2 * bt * (4 * r * r + 39) + 10 * al);
        mp_real c3o(-2 * (3 * al + 25 * bt) * r);
        mp_real c2o( 4 * ((6 * bt * bt + 1) * r * r + (al * (2 * al + 7 * bt) + 3 * bt * bt - 1)) * r / (r * r - 1));
        mp_real c2e(-2 * ((6 * bt * (7 * bt + 2 * al) + 7) * r * r + 4 * al * al + 26 * al * bt + 60 * bt * bt + 16) / (r * r - 1));
        mp_real c1e( 2 * (4 * bt * (4 * bt * bt + 3) * r * r - bt * (28 * bt * bt + 12 * al * bt + 39) - 10 * al));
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

// The Reimann Zeta function 
// for N digit accuracy n > 1.25 * N
class zeta
{
    int n;
    vec_mp_real zc;
public:
    zeta(int n) : n(n)
    {
        mp_real s(1), t(1), u(1);
        zc.resize(n + 1);
        for (int i = 0; i <= n; ++i)
        {
            zc[i] = s;
            t *= 4 * (n - i) * (n + i);
            u *= (2 * i + 1) * (2 * i + 2);
            s += t / u;
        }
    }

    mp_real operator()(const mp_real& x)
    {
        mp_real sm(0);
        for (int i = n - 1; i >= 0; --i)
        {
            sm = (zc[n] - zc[i]) / pow(i + 1, x) - sm;
        }
        return sm / (zc[n] * (1 - 2 / pow(2, x)));
    }
};

void coeffs_gamma_1px(vec_mp_real& a, vec_mp_real& b)
{
    zeta fz(50);
    a.clear();
    a.push_back(mp_real_euler);
    for (int i = 1; i < max_terms; ++i)
    {
        a.push_back(fz(i + 1));
    }
    b.clear();
    b.push_back(mp_real(1));
    for (int r = 1; r < max_terms; ++r)
    {
        mp_real sm(0);
        for (int j = 0; j < r; ++j)
        {
            sm = a[j] * b[r - 1 - j] - sm;
        }
        b.push_back((r & 1 ? sm : -sm) / r);
    }
    pwr_to_shifted_cheby(b);
    recip_series(a, b);
}
