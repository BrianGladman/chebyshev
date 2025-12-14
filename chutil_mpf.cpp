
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

// Utility Functions

#if 0

// Compute Euler's constant(0.577...) using the method described in:
// "Some New Algorithms for High Speed Computation of Euler's Constant",
// Richard P. Brent and Edwin M. McMillan, Mathematics of Computation,
// Volume 34, Issue 149(January 1980), pp 305-312.

void ComputeEuler(mp_real& res)
{
    long prec = prec = Library.getPrecision(), n = prec / 5 + 2;
    mp_real a, b, u, v, t, nn(n);

    a = -log(mp_real(n)); b = 1; u = a; v = b;
    for( int k = 1 ; k < 4 * n ; ++k )
    {
        t = nn / k;
        t *= t;
        b *= t;
        a = a * t + b / k;
        u += a;
        v += b;
    }

    res = u / v;
}

#endif

// Chebyshev series coefficients from a table of n + 1 function
// values: f(cos{k * pi / n}) for 0 <= k <= n

int table_to_coeff_a(const vec_mp_real& fv, vec_mp_real& a)
{	
    int nv = static_cast<int>(fv.size() - 1);
    if(a.size() >= nv) 
        return -1;

    mp_real pii(mp_real_pi / nv), s;
    vec_mp_real cosv;
    cosv.resize(nv + 1);
    for( int i = 0 ; i <= nv ; ++i )
        cosv[i] = cos(i * pii);

    for( int i = 0 ; i < a.size() ; ++i )
    {   
        if(i & 1)
            s = (fv[0] - fv[nv]) / 2;
        else
            s = (fv[0] + fv[nv]) / 2;
        for( int r = 1 ; r < nv ; ++r )
        {	
            int j =(i * r) % (2 * nv);
            s += fv[r] * cosv[j < nv ? j : 2 * nv - j];
        }
        a[i] = 2 * s / nv;
    }
    return 0;
}

// Chebyshev series coefficients from a table of n function
// values: f(cos{(2 * k + 1) * pi /(2 * n)}) for 0 <= k < n

int table_to_coeff_b(const vec_mp_real& fv, vec_mp_real& a)
{
    int nv = static_cast<int>(fv.size());
    if(a.size() >= nv) 
        return -1;

    mp_real pii = mp_real_pi / (2 * nv), s;
    vec_mp_real cosv;
    cosv.resize(nv + 1);
    for( int i = 0 ; i <= nv ; ++i )
        cosv[i] = cos(i * pii);

    for( int i = 0 ; i < a.size() ; ++i )
    {   
        s = 0;
        for( int r = 0 ; r < nv ; ++r )
        {	
            int j = ((r + r + 1) * i) % (4 * nv);
            if(j < nv)
                s += fv[r] * cosv[j];
            else if(j < 2 * nv)
                s -= fv[r] * cosv[2 * nv - j];
            else if(j < 3 * nv)
                s -= fv[r] * cosv[j - 2 * nv];
            else
                s += fv[r] * cosv[4 * nv - j];
        }
        a[i] = 2 * s / nv;
    }
    return 0;
}

// coefficients of the differential of f(x) from those of f(x)

void coeff_diff_fx(vec_mp_real& yd, const vec_mp_real& y)
{	int i, len = static_cast<int>(y.size());
    
    if(yd.size() < len) 
        yd.resize(len);

    if(len > 1)
    {
        yd[len - 1] = 0;
        if(len > 2)
        {
            yd[len - 2] = 0;
            for( i = len - 2 ; i ; --i )
                yd[i - 1] = 2 * i * y[i] + yd[i + 1];
        }
    }
}

// coefficients of the integral of f(x) from those of f(x)

void coeff_int_fx(vec_mp_real& yi, const vec_mp_real& y)
{
	int i, len = static_cast<int>(y.size());

	if (yi.size() < len)
		yi.resize(len);

	if (len > 2)
	{
		yi[0] = 0;
		for (i = len - 2; i > 0; --i)
			yi[i] = (y[i - 1] - y[i + 1]) / (2 * i);
	}
}

// coefficients of x * f(x) from those of f(x)

void coeff_x_fx(vec_mp_real& xy, const vec_mp_real& y)
{	int len = static_cast<int>(y.size());

    if(xy.size() < len) 
        xy.resize(len);

    if(len > 0)
    {
        xy[0] = 0;
        if(len > 1)
        {
            xy[0] = y[1];
            for( int i = 1 ; i < len - 2 ; ++i )
                xy[i] = (y[i - 1] + y[i + 1]) / 2;
        }
        xy[len - 1] = y[len - 2] / 2;
    }
}

// coefficients of f(x) / x from those of f(x)

void coeff_fx_x(vec_mp_real& xy, const vec_mp_real& y)
{
	int len = static_cast<int>(y.size());

	if (xy.size() < len)
		xy.resize(len);

	if (len > 0)
	{
		xy[len - 1] = 0;
		if (len > 1)
		{
			for (int i = len - 2; i > 0; --i)
				xy[i - 1] = 2 * y[i] - xy[i + 1];
		}
	}
}

// convert power series coefficients to Chebyshev coefficients

void pwr_to_cheby(vec_mp_real& a)
{
    mp_real p2(2);
    int n = a.size();
    for (int k = 1; k <= n - 3; ++k)
    {
        a[k] /= p2;
        p2 *= 2;
    }

    a[n - 1] /= p2;
    a[n - 2] = 2 * a[n - 2] / p2;
    a[n - 3] += a[n - 1];
    for (int k = n - 3; k >= 1; --k)
    {
        a[k - 1] += a[k + 1];
        a[k] = 2 * a[k] + a[k + 2];
        for (int l = k + 1; l <= n - 3; ++l)
            a[l] += a[l + 2];
    }
    a[0] *= 2;
}

// convert power series coefficients to shifted Chebyshev coefficients

void pwr_to_shifted_cheby(vec_mp_real& a)
{
    int n = a.size();
    mp_real c0(2);
    for (int k = 0; k < n; ++k)
    {
        mp_real c1(c0), sm(0);
        for (int j = k; j < n; ++j)
        {
            sm += c1 * a[j];
            c1 *= (j + 1) * (j + j + 1) / mp_real(2 * (j - k + 1) * (j + k + 1));
        }
        a[k] = sm;
        c0 /= 4;
    }
}

// Given the coefficients of the Chebyshev series expansions of two functions
// over a common range, calculate the coefficients of the Chebyshev series
// expansion of their product in this range  

void prod_series(vec_mp_real& r, const vec_mp_real& a, const vec_mp_real& b)
{   
    int n_terms = static_cast<int>(a.size());
    r.resize(n_terms);
    mp_real t;
    for( int i = 0 ; i < n_terms ; ++i )
        r[i] = 0;

    for( int i = 1 ; i < n_terms ; ++i )
    {   
        r[i] += (a[0] * b[i] + b[0] * a[i]) / 2;
        for( int j = 1 ; j < n_terms ; ++j )
        {
            t = (a[i] * b[j]) / 2;
            r[i <= j ? j - i : i - j] += t;
            if(i + j < n_terms) r[i + j] += t;
        }
    }
    r[0] = 2 * r[0] + (a[0] * b[0]) / 2;
}

// Solve the Matrix/Vector equation: mm[][] * xx[] = vv[]. The determinant of the 
// matrix is returned in d.  If d is non-zero, the solution is returned in xx[]

bool solve(mp_real& d, vec_mp_real& xx, const vec_mp_real& mm, const vec_mp_real& vv)
{
	int i, j, k, piv_pos, n = static_cast<int>(vv.size()), nd = n + 1;
	if (mm.size() != n * n)
		return false;
	else if (n == 0)
	{
		d = 1; xx.clear(); return true;
	}

	mp_real t1, piv_val, det = 1;

	vec_mp_real mat;
	mat.resize(n * nd);

	for (i = 0; i < n; ++i)
	{
		for (j = 0; j < n; ++j)
			mat[i * nd + j] = mm[j * n + i];
		mat[i * nd + n] = vv[i];
	}

	for (k = 0; k < n; ++k)
	{
		piv_pos = -1; piv_val = 0;
		for (i = k; i < n; ++i)
		{
			t1 = abs(mat[i * nd + k]);
			if (t1 > piv_val)
			{
				piv_pos = i; piv_val = t1;
			}
		}

		if (piv_pos == -1)
		{
			d = 0; return false;
		}

		if (k != piv_pos)
		{
			for (j = 0; j <= n; ++j)
			{
				t1 = mat[piv_pos * nd + j];
				mat[piv_pos * nd + j] = mat[k * nd + j];
				mat[k * nd + j] = t1;
			}
			det = -det;
		}

		det *= mat[k * nd + k];
		t1 = -1 / mat[k * nd + k];
		for (j = k + 1; j <= n; ++j)
			mat[k * nd + j] *= t1;

		for (i = k + 1; i < n; i++)
		{
			t1 = mat[i * nd + k];
			for (j = k + 1; j <= n; ++j)
				mat[i * nd + j] += t1 * mat[k * nd + j];
		}
	}

	for (i = n - 1; i >= 0; --i)
	{
		t1 = -mat[i * nd + n];
		for (j = i + 1; j < n; ++j)
			t1 += xx[j] * mat[i * nd + j];
		xx[i] = t1;
	}
	d = det;

	return true;
}

// Given the coefficients of the Chebyshev series expansion of a function
// over a range, calculate coefficients of its reciprocal

#if 1	// using the Template Numerical Toolkit

#include "tnt\jama_lu.h"

void recip_series(vec_mp_real& r, const vec_mp_real& a)
{
    TNT::Array1D<mp_real> bv(a.size()), rv(a.size());
    bv[0] = 2;
    for( int i = 1 ; i < a.size() ; ++i )
        bv[i] = 0;

    TNT::Array2D<mp_real> mat(a.size(), a.size());
    mat[0][0] = a[0] / 2;
    for( int i = 1 ; i < a.size() ; ++i )
        mat[i][0] = mat[0][i] = a[i];
    for( int i = 1 ; i < a.size() ; ++i )
        for( int j = i ; j < a.size() ; ++j )
            mat[i][j] = mat[j][i] = a[j - i] + (j + i < a.size() ? a[j + i] : 0);

    JAMA::LU<mp_real> jm(mat);
    rv = jm.solve(bv);

    r.resize(a.size());
    for( int i = 0 ; i < a.size() ; ++i )
        r[i] = rv[i];
}

#else

void recip_series(vec_mp_real& r, const vec_mp_real& a)
{
    int n_terms = static_cast<int>(a.size());
    mp_real t;
    
    vec_mp_real bv; 
    bv.resize(n_terms);
    bv[0] = 2;
    for(int i = 1; i < n_terms; ++i)
        bv[i] = 0;

    vec_mp_real mm; 
    mm.resize(n_terms * n_terms);
    mm[0] = a[0] / 2;
    for( int i = 1 ; i < n_terms ; ++i )
        mm[i * n_terms] = mm[i] = a[i];

    for( int i = 1 ; i < n_terms ; ++i )
        for( int j = i ; j < n_terms ; ++j)
            mm[i * n_terms + j] =  mm[j * n_terms + i] = a[j - i] +(j + i < n_terms ? a[j + i] : 0);

    r.resize(n_terms);
    solve(t, r, mm, bv);	// t = det mm, r = A^-1 * bv
}

#endif

// Coefficient Output Functions

// Output a floating point number in the memory format of an IEEE extended real 
// number (80-bits)

std::string fp80_to_str(const mp_real& v)
{   std::string s;
    mp_real t(abs(v)), i_part, f_part, z(0), u;

    // The number in t cosnsists of an array of doubles where the value of t
    // is given by sum[i(0..n) : t[i + 3] * 2^(-48 * i)] * 2^(48 * t[2])
    // where each double(d) lies in the range 0 <= d < 2^48.  To obtain the
    // mantissa for an IEEE floating point number we set the exponent in t[2]
    // to zero and then separate out the integer and fractional parts
    if(t != mp_real(0))
        z = log2(t);
    if(z < mp_real(0))
        z = z - 1;
    z = trunc(z);
    long xp = to_long(z);
    u = exp2(mp_real(63));
    z = round_to_int(t * exp2(mp_real(63 - xp)));

    // The integer part of the mantissa in z might be less than 64 bits in 
    // length so we adjust it to exactly 64 bits by multiplying by 2 and 
    // reducing the exponent accordingly, adding in the top part of the
    // fractional part to z if necessary. The IEEE floating point format 
    // uses a mantissa m in the range 1.0 <= m < 2.0 so the decimal point 
    // in our number is after the highest bit. To re-interpret our 64 bit 
    // mantissa as the mantissa of an IEEE floating point number we have to
    // increase the exponent value by 63 but we have already increased it 
    // by 16 so we have to increase it by 47 more. The top bit of the top 
    // word in the IEEE format is set if the number is -ve,  whilst the 
    // exponent value is actually coded by adding 16383 to it.
    xp =(t == mp_real(0) ? 0 : xp +(v < mp_real(0) ? 32768 : 0) + 16383);

    // output the 4 16-bit mantissa elements 
    s += "{ ";
    for(int i = 0; i < 4; ++i)
    {
        mp_real q;
        q = trunc(z / 65536); 
        long r = to_long(mp_real(z - 65536 * q)); 
        z = q;
        s += "0x";
        for( int j = 0 ; j < 4 ; ++j )
        {
            s += "0123456789abcdef"[r / 4096];
            r = (r * 16) & 65535;;
        }
        s += ", "; 
    }

    // output the 16-bit word exponent value
    s += "0x";
    for( int j = 0 ; j < 4 ; ++j )
    {
        s += "0123456789abcdef"[xp / 4096];
        xp = (xp * 16) & 65535;;
    }
    s += " }";
    return s;
}

std::string scientific_to_str(const mp_real& v, const int width, const bool sep)
{	std::string s;
    mp_real t(abs(v));
    long    xp = 0;

    // adjust the number to be in the range 1.0 <= |n| < 10.0
    if(t != mp_real(0))
    {
        while(t < mp_real(1))
        {
            --xp; t *= 10;
        }

        while(t >= mp_real(10))
        {
            ++xp; t /= 10;
        }
    }

    // u is the long integer by which a floating point number in the
    // range 1.0 <= |n| < 10.0 is now repeatedly multiplied by ten 
    // to obtain a number whose integer part contains the number of
    // digits to be output.  The long integer z is the result.

    mp_real u(1), z;
    for( int i = 0; i < width ; ++i)
        u *= 10;
    z = round_to_int(t * u);
    if(z >= 10 * u)         // this is to guard against a value of 9.999...  
    {					    // that is rounded to 10 giving one more digit 
        ++xp;			    // than expected.
        z = trunc(z / 10);
    } 
    
    s += (v < mp_real(0) ? '-' : '+');  // output the sign

    // output the floating point number in scientific format with an 
    // optional space after every 5 fractional digits for readability

    long count = 0, dg;
    char sch = '.';

    while(count <= width)
    {
        dg = to_long(mp_real(trunc(z / u)));
        z -= dg * u;
        u /= 10;
        
        s += static_cast<char>('0' + dg);	    // and output it
        
        // output decimal point or the optional digit group separator

        if(sch == '.' || sep && !(count % 5)) 
        {
            s += sch;
            sch = ' ';
        }
        count++;
    }

    s += (xp < 0 ? "e-" : "e+");
    long hi = 100;
    xp = abs(xp);
    while(xp >= hi)
        hi *= 10;
    while(hi /= 10)
    {
        s += static_cast<char>('0' + xp / hi);
        xp %= hi;
    }
    return s;
}

// output a number in the format used by Clenshaw

void out_mp_int(mp_real& n, std::string& s)
{
    mp_real r(trunc(n / 10));
    if(n >= mp_real(10))
        out_mp_int(r, s);
    s += static_cast<char>('0' + to_long(mp_real(n - 10 * r))); 
}

std::string clenshaw_to_str(const mp_real& v, int i_width, int f_width, const bool sep, const bool first)
{   std::string s;
    mp_real t(abs(v));
    mp_real int_part(trunc(t));
    t -= int_part;
    static int	ii_width;

    // prepare to output sign and integer part of FP number 
    // and compute fractional part

    mp_real u(1), z;
    for( int i = 0; i < f_width ; ++i)
        u *= 10;
    z = round_to_int(t * u);
//  std::cout << '\n' << scientific_to_str(z, 40, true);

    if(z >= u)	// this is to guard against a value of 0.9999..
    {			// that rounds up to 10...
        int_part = int_part + 1; z = 0;
    }
    
    if(int_part == mp_real(0) && z == mp_real(0))
        return s;

    if(first)
    {
        t = int_part; ii_width = 1;
        while(t >= mp_real(10))
        {
            t = trunc(t / 10); ++ii_width;
        }
    }

    ii_width = ii_width < i_width ? i_width : ii_width;

    mp_real tmp(int_part);
    int cnt = 0, i = ii_width;
    while(tmp != mp_real(0))
    {
        tmp = trunc(tmp / 10); ++cnt;
    }
    cnt =(cnt ? cnt : 1);
    while(i-- > cnt)
        s += ' '; 
    s += (v < mp_real(0) ? '-' : '+');
    out_mp_int(int_part, s);
    s += '.';

    int count = 0, zero_count = 0, dg;
    char ch = ' ', zch;

    while(count < f_width)
    {
        u = u / 10;
        dg = to_long(mp_real(trunc(z / u))); 
        z -= dg * u; 

        // if we have a non zero digit or we have already output one
        // or we are above the first 5 digit group

        if(dg || ch == '0' || count > 4)
        {
            // if the first 5 digit group is not empty, pad it
            // with zero rather than space characters
            zch = (zero_count < 5 ? '0' : ' ');

            while(zero_count)	// output any padding before the 
            {					// current digit
                s += zch; --zero_count;
            }

            s += (dg ? static_cast<char>('0' + dg) : ch);

            if(dg) ch = '0';
        }
        else	// count zeroes in first 5 digit group
            zero_count++;

        // count digits and insert separator if required

        if(!(++count % 5) && sep) 
            s += ' '; 
    }
    return s;
}

void coeffs_out(const vec_mp_real& c, const out_type oty, const tab_type ty, const int n)
{	bool	first = true;

    std::cout << "\n\n";
    if(oty  == out_type::clenshaw || oty == out_type::all)
        for(int i = 0; i < c.size() && i < n; ++i)
        {   std::string s;
            s = clenshaw_to_str(c[i], 0, 35, true, first);
            if(s.length())
            {
                int j = (ty == tab_type::both ? i : ty == tab_type::even ? i + i : i + i + 1); 
                std::cout << std::setw(4) << j << "    " << s << "\n";
            }
            first = false;
        }
    
    if(oty == out_type::fp80 || oty == out_type::all)
        for(int i = 0; i < c.size() && i < n; ++i)
        {
            std::cout << "\n" << fp80_to_str(c[i]) << ", // " << scientific_to_str(c[i], 20, true);
        }
    std::cout << "\n\n";
}

#if 0

int main(void)
{	bool first = true;
    Library.setPrecision(100);
    std::cout << "\n\n";
    mp_real t(mp_real_pi);
    for(int i = 0; i < 20; ++i)
    {
        std::cout << '\n';
        clenshaw_to_str(t, 3, 40, true, first);
//		scientific_to_str(t, 40, true);
//		fp80_to_str(t);
        first = false;
        t /= 10;
    }
    std::cout << "\n\n";
    return 0;
}

#endif
