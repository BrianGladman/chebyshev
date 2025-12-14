/*
 ---------------------------------------------------------------------------
 Copyright (c) 1998-2008, Brian Gladman, Worcester, UK. All rights reserved.

 LICENSE TERMS

 The redistribution and use of this software (with or without changes)
 is allowed without the payment of fees or royalties provided that:

  1. source code distributions include the above copyright notice, this
     list of conditions and the following disclaimer;

  2. binary distributions include the above copyright notice, this list
     of conditions and the following disclaimer in their documentation;

  3. the name of the copyright holder is not used to endorse products
     built using this software without specific written permission.

 DISCLAIMER

 This software is provided 'as is' with no explicit or implied warranties
 in respect of its properties, including, but not limited to, correctness
 and/or fitness for purpose.
 ---------------------------------------------------------------------------
*/
#ifndef __MPFR_CHEBY_H_
#define __MPFR_CHEBY_H_

#include <iostream>
#include <iomanip>
#include <string>
#include <vector>
#include <algorithm>

#include "mpfrc++/mpreal.h"

typedef mpfr::mpreal    mp_real;

#define mp_real_plus_inf    mpfr::const_infinity(1)
#define mp_real_minus_inf   mpfr::const_infinity(-1)
#define mp_real_pi          mpfr::const_pi()
#define mp_real_euler       mpfr::const_euler()
#define mp_real_ln2         log(mp_real(2))
#define mp_set_def_prec(x)  mpfr::mpreal::set_default_prec(x)

inline long to_long(mp_real& x)
{
    return x.toLong();
}

inline mp_real round_to_int(const mp_real& x)
{
    return rint(x);
}

// inline functions for operations on arrays of mp_real values

typedef std::vector<mp_real> vec_mp_real;

const unsigned int max_terms = 100;

template<typename T> inline std::vector<T>& operator+=(std::vector<T>& v, const T& m)
{
    for(int i = 0; i < v.size(); ++i)
        v[i] += m;
    return v;
}

template<typename T> inline std::vector<T> operator+(std::vector<T>& v, const T& m)
{	vec_mp_real t(v);
    t += m;
    return t;
}

template<typename T> inline std::vector<T>& operator-=(std::vector<T>& v, const T& m)
{
    for(int i = 0; i < v.size(); ++i)
        v[i] -= m;
    return v;
}

template<typename T> inline std::vector<T> operator-(std::vector<T>& v, const T& m)
{	vec_mp_real t(v);
    t -= m;
    return t;
}

template<typename T> inline std::vector<T>& operator*=(std::vector<T>& v, const T& m)
{
    for(int i = 0; i < v.size(); ++i)
        v[i] *= m;
    return v;
}

template<typename T> inline std::vector<T> operator*(std::vector<T>& v, const T& m)
{	vec_mp_real t(v);
    t *= m;
    return t;
}

template<typename T> inline std::vector<T> operator*(const T& m, std::vector<T>& v)
{	vec_mp_real t(v);
    t *= m;
    return t;
}

template<typename T> inline std::vector<T>& operator/=(std::vector<T>& v, const T& m)
{
    for(int i = 0; i < v.size(); ++i)
        v[i] /= m;
    return v;
}

template<typename T> inline std::vector<T> operator/(std::vector<T>& v, const T& m)
{	vec_mp_real t(v);
    t /= m;
    return t;
}

template<typename T> inline std::vector<T>& operator+=(std::vector<T>& v, std::vector<T>& w)
{
    if(v.size() > w.size())
        v.resize(w.size());
    for(int i = 0; i < v.size(); ++i)
        v[i] += w[i];
    return v;
}

template<typename T> inline std::vector<T>& operator-=(std::vector<T>& v, std::vector<T>& w)
{
    if(v.size() > w.size())
        v.resize(w.size());
    for(int i = 0; i < v.size(); ++i)
        v[i] -= w[i];
    return v;
}

template<typename T> inline std::vector<T> operator+(std::vector<T>& v, std::vector<T>& w)
{	vec_mp_real t(v);
    t += w;
    return t;
}

template<typename T> inline std::vector<T> operator-(std::vector<T>& v, std::vector<T>& w)
{	vec_mp_real t(v);
    t -= w;
    return t;
}

// Utility Functions

// Evaluate a Chebyshev series at x
template <typename T> T chebyshev_series_sum(const T& x, const std::vector<T>& c)
{
    T b0(0), b1(0), b2;
    for(int i = static_cast<int>(c.size()); i; --i)
    {
        b2 = b1; b1 = b0;
        b0 = 2 * x * b1 - b2 + c[i - 1];
    }
    return (b0 - b2) / 2;
}

// Compute Euler's constant(0.577...)

void ComputeEuler(mp_real& res);

// Solve the Matrix/Vector equation: mm[][] * xx[] = vv[]. The determinant of the 
// matrix is returned in d.  If d is non-zero, the solution is returned in xx[]

bool solve(mp_real& d, vec_mp_real& xx, const vec_mp_real& mm, const vec_mp_real& vv);

// Given the coefficients of the Chebyshev series expansions of two functions
// over a common range, calculate the coefficients of the Chebyshev series
// expansion of their product in this range  

void prod_series(vec_mp_real& r, const vec_mp_real& a, const vec_mp_real& b);

// Given the coefficients of the Chebyshev series expansion of a function
// over a range, calculate coefficients of its reciprocal

void recip_series(vec_mp_real& r, const vec_mp_real& a);

// Coefficient Output Functions

const unsigned int out_terms = 30;

// Output a floating point number in the memory format of an IEEE extended real 
// number(80-bits)

std::string fp80_to_str(const mp_real& v);

inline void fp80_out(const mp_real& v)
{
    std::cout << fp80_to_str(v);
}

// Output a floating point number in scientific format

std::string scientific_to_str(const mp_real& v, const int width, const bool sep);

inline void scientific_out(const mp_real& v, const int width=10, const bool sep=false)
{
    std::cout << scientific_to_str(v, width, sep) << std::endl;
}

inline void scientific_out2(const mp_real& v, const int width = 10, const bool sep = false)
{
    std::cout << scientific_to_str(v, width, sep) << "  ";
}

// Output a number in the format used by Clenshaw

std::string clenshaw_to_str(const mp_real& v, int i_width, int f_width, const bool sep, const bool first);

inline void clenshaw_out(const mp_real& v, const int f_width, const bool sep)
{
    std::cout << clenshaw_to_str(v, 0, f_width, sep, true) << std::endl;;
}

// Output coefficients in a form suitable for initialising a C/C++ array

enum class tab_type { even,     odd,  both };
enum class out_type { clenshaw, fp80, all  };

void coeffs_out(const vec_mp_real& c, const out_type oty = out_type::all, const tab_type ty = tab_type::even, const int n = out_terms);

// Chebyshev series coefficients from a table of n + 1 function
// values: f(cos{k * pi / n}) for 0 <= k <= n

int table_to_coeff_a(const vec_mp_real& fv, vec_mp_real& a);

// Chebyshev series coefficients from a table of n function
// values: f(cos{(2 * k + 1) * pi /(2 * n)}) for 0 <= k < n

int table_to_coeff_b(const vec_mp_real& fv, vec_mp_real& a);

// coefficients of the differential of f(x) from those of f(x)

void coeff_diff_fx(vec_mp_real& yd, const vec_mp_real& y);

// coefficients of the integral of f(x) from those of f(x)

void coeff_int_fx(vec_mp_real& yi, const vec_mp_real& y);

// multiply a function expressed as a Chebyshev series in x by x

void coeff_x_fx(vec_mp_real& xy, const vec_mp_real& y);

// divide a function expressed as a Chebyshev series in x by x

void coeff_fx_x(vec_mp_real& xy, const vec_mp_real& y);

// convert power series coefficients to Chebyshev coefficients

void pwr_to_cheby(vec_mp_real& a);

// convert power series coefficients to shifted Chebyshev coefficients

void pwr_to_shifted_cheby(vec_mp_real& a);

// Trigonometric, Exponential and Related Functions 

// sin(x*pi/q) = x * sum[i]{a[i] * T[2 *i](x)} for -1 <= x <= 1
// cos(x*pi/q) = sum[i]{a[i] * T[2 *i](x)} for -1 <= x <= 1

void coeff_sinkx(const mp_real& q, const int n_terms, vec_mp_real& a);
void coeff_coskx(const mp_real& q, const int n_terms, vec_mp_real& a);

void coeff_tankx(const mp_real& q, const int n_terms, vec_mp_real& a);
void coeff_cotkx(const mp_real& q, const int n_terms, vec_mp_real& a);
void coeff_arctankx(const mp_real& k, const int n_terms, vec_mp_real& a);
void coeff_arcsinkx(const mp_real& k, const int n_terms, vec_mp_real& a);

// exp(x) = sum[i]{a[i] * T[i](x/k)} for -k <= x <= k

void coeff_expkx(const mp_real& k, const int n_terms, vec_mp_real& a);

void coeff_arcsinhkx_lo(const mp_real& k, const int n_terms, vec_mp_real& a);
void coeff_arcsinhkx_hi(const mp_real& k, const int n_terms, vec_mp_real& a);

void coeff_erf_lo(const mp_real& k, const int n_terms, vec_mp_real& a);
void coeff_erf_hi(const mp_real& k, const int n_terms, vec_mp_real& a);

void coeffs_gamma_1px(vec_mp_real& a, vec_mp_real& b);

// 2^(-x^2) = sum[i]{a[i] * T[2 * i](x)} for -1 <= x <= 1
// 2^-x     = sum[i]{a[i] * T[i](2 * x - 1)} for 0 <= x <= 1

void coeff_twomx(const int n_terms, vec_mp_real& a);

// ln(1 + k * x^2) = sum[i]{a[i] * T[2 * i](x)} for -1 <= x <= 1
// ln(1 + k * x)   = sum[i]{a[i] * T[i](2 * x - 1)} for 0 <= x <= 1

void coeff_ln1pkx(const mp_real& k, const int n_terms, vec_mp_real& a);

// Si(x) = (x/k) * sum[i]{a[i] * T[2 * i](x/k)} for -k <= x <= k

void coeff_sikx(const mp_real& k, const int n_terms, vec_mp_real& a);

// Ci(x) = gamma + ln(x) + sum[i]{a[i] * T[2 * i](x/k)} for 0 < x <= k

void coeff_cikx(const mp_real& k, const int n_terms, vec_mp_real& a);

// Ein(x) = sum[i]{a[i] * T[i](x/k)} for -k <= x <= k
// E1(x) = -gamma - ln(|x|) + Ein(x)

void coeff_einx_lo(const mp_real& a, const mp_real& b, const int n_terms, vec_mp_real& c);
void coeff_expint_lo(const mp_real& k, const int n_terms, vec_mp_real& a);
void coeff_expint_hi(const mp_real& a, const mp_real& b, const int n_terms, vec_mp_real& c);
void coeff_expint_nhi(const mp_real& a, const mp_real& b,
                      const mp_real& fa, const mp_real& fb, const int n_terms, vec_mp_real& c);
void coeff_expint_hi_clen(const mp_real& k, const int n_terms, vec_mp_real& c);

// |x| >= k
// f(k/x) = sum[i]{f[i] * T[2 * i](k/x)}
// g(k/x) = sum[i]{g[i] * T[2 * i](k/x)}
// si(x) = pi / 2 -(k/x) * f(k/x) * cos(x) - g(k/x) * sin(x)
// ci(x) =(k/x) * f(k/x) * sin(x) - g(k/x) cos(x)

void coeff_fgkx(const mp_real& k, const int n_terms, vec_mp_real& f, vec_mp_real& g);

// High Precision Chebycheff Coefficients for the Bessel Functions

// Compute Chebyshev expansion coeeficients for the zero order Bessel
// functions of the first and second kinds.  For -k <= x <= k
//	
//	J0(x) = sum_i{ f_i * T_2i(x / al) }
//	Y0(x) =(2 / pi) * ln(x) * J0(x) + sum_i{ g_i * T_2i( x / al) }
//	Y0(x) =(2 / pi) * ln(x / al) * J0(x) + sum_i{ g_i * T_2i( x / al) }

void coeff_bessel_jy0_lo(const mp_real& al, const int n_terms, vec_mp_real& f, vec_mp_real& g);
mp_real bessel_j0_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f);
mp_real bessel_y0_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f, const vec_mp_real& g);

//	Compute Chebyshev expansion coeeficients for the first order Bessel
//	functions of the first and second kinds.  For -k <= x <= k
//
//	J1(x) =(x / al) * sum_i{ f_i * T_2i(x / al) }
//	Y1(x) =(2/pi) * [ln(x) * J1(x) - 1/x] 
//				+(x / al) * sum_i{ g_i * T_2i( x / al) }
//	Y1(x) =(2/pi) * [ln(x / al) * J1(x) - 1/x] 
//				+(x / al) * sum_i{ g_i * T_2i( x / al) }

void coeff_bessel_jy1_lo(const mp_real& al, const int n_terms, vec_mp_real& f, vec_mp_real& g);
mp_real bessel_j1_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f);
mp_real bessel_y1_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f, const vec_mp_real& g);

//	Compute Chebyshev expansion coeeficients for the Bessel functions of order
//  n for |x| >= k and theta = x -(2 * n + 1) * pi / 4
//
//	p(al / x) = sum_i{ p_i * T_2i(al / x) }
//	q(al / x) = sum_i{ q_i * T_2i(al / x) }
//
//	Jn(x) = [p(al / x) * cos(theta) -(al / x) * q(al /x) * sin(theta)] / sqrt(pi * x / 2)
//	Yn(x) = [p(al / x) * sin(theta) +(al / x) * q(al /x) * cos(theta)] / sqrt(pi * x / 2)

void coeff_bessel_jy_hi(int nn, const mp_real& al, const int n_terms, vec_mp_real& p, vec_mp_real& q);
void bessel_jy_hi(mp_real& jn, mp_real& yn, const mp_real& x, int nn, 
                     const mp_real& al, const vec_mp_real& p, const vec_mp_real& q);

//	Compute Chebyshev expansion coeeficients for the zero order modified
//  Bessel functions of the first and second kinds.  For -k <= x <= k
//	
//	I0(x) = sum_i{ f_i * T_2i( x / al) }
//	K0(x) = -ln(x) * I0(x) + sum_i{ g_i * T_2i( x / al) }
//	K0(x) = -ln(x / al) * I0(x) + sum_i{ g_i * T_2i( x / al) }

void coeff_bessel_ik0_lo(const mp_real& al, const int n_terms, vec_mp_real& f, vec_mp_real& g);
mp_real bessel_i0_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f);
mp_real bessel_k0_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f, const vec_mp_real& g);

//	Compute Chebyshev expansion coeeficients for the zero order modified
//  Bessel functions of the first and second kinds.  For -k <= x <= k
//	
//	I1(x) =(x / al) * sum_i{ f_i * T_2i(x / al) }
//	K1(x) = [ln(x) * I1(x) + 1/x] +(x / al) * sum_i{ g_i * T_2i(x / al) }
//	K1(x) = [ln(x / al) * I1(x) + 1/x] +(x / al) * sum_i{ g_i * T_2i(x / al) }

void coeff_bessel_ik1_lo(const mp_real& al, const int n_terms, vec_mp_real& f, vec_mp_real& g);
mp_real bessel_i1_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f);
mp_real bessel_k1_lo(const mp_real& x, const mp_real& al, const vec_mp_real& f, const vec_mp_real& g);

//	Compute Chebyshev expansion coeeficients for the modified Bessel functions 
//  for |x| >= al and order n
//
//	In(x) = [exp(x) / sqrt(2 * pi * x)] * sum_ii{ w_i * T_i( 2 * al / x - 1) }
//	Kn(x) = pi * [exp(-x) / sqrt(2 * pi * x)] * sum_i{ w_i * T_i(2 * al / x - 1) }

void coeff_bessel_ik_hi(int nn, const mp_real& al, const int n_terms, vec_mp_real& a);
void coeff_bessel_i_hi(int nn, const mp_real& a, const int n_terms, vec_mp_real& w);
void coeff_bessel_k_hi(int nn, const mp_real& a, const int n_terms, vec_mp_real& w);
mp_real bessel_i_hi(const mp_real &x, const mp_real& a, const vec_mp_real& w);
mp_real bessel_ixs_hi(const mp_real &x, const mp_real& a, const vec_mp_real& w);
mp_real bessel_k_hi(const mp_real &x, const mp_real& a, const vec_mp_real& w);
mp_real bessel_kxs_hi(const mp_real &x, const mp_real& a, const vec_mp_real& w);

class mp_real_ex : public mp_real
{
    mp_real x;
public:
    mp_real_ex(void) : x(0) {}
    mp_real_ex(mp_real& xx) : x(xx) {}
    mp_real_ex operator=(mp_real& xx) { x = xx; }
    friend std::iostream& operator <<(std::iostream& s, mp_real& x)
    {
        s << scientific_to_str(x, 30, true);
        return s;
    }
};

mp_real expint_lo(const mp_real& x);

class exponential_integral
{
    vec_mp_real c_lo;
    vec_mp_real c_ph;
    vec_mp_real c_nh;
    mp_real spn, spp;
    int terms;
public:
    exponential_integral() : terms(100), spn(-15.0), spp(4.0)
    {
        coeff_einx_lo(spn, spp, terms, c_lo);
        coeff_expint_hi(mp_real_plus_inf, spp, terms, c_ph);
        coeff_expint_nhi(mp_real_minus_inf, spn, 1, expint_lo(spn), terms, c_nh);
    }

    mp_real exp_int(const mp_real& x)
    {
        if(x < spn)
            return -exp(-x) * chebyshev_series_sum(2 * spn / x - 1, c_nh) / x;
        else if(x > spp)
            return exp(-x) * chebyshev_series_sum(2 * spp / x - 1, c_ph) / x;
        else
            return ein(x) - mp_real_euler - log(abs(x));
    }

    mp_real ein(const mp_real& x)
    {
        if(x < spn || x > spp)
            return exp_int(x) + mp_real_euler + log(abs(x));
        else
            return chebyshev_series_sum((2 * x - spn - spp) / (spp - spn), c_lo);
    }
};

#endif
