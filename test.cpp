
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

int main(void)
{   
	mp_set_def_prec(200);
	vec_mp_real a, b;
	a.resize(max_terms);
	b.resize(max_terms);
#if 1
	coeff_bessel_ik0_lo(2.0, max_terms, a, b);
	coeffs_out(a, out_type::clenshaw, tab_type::even, max_terms);
	coeffs_out(b, out_type::clenshaw, tab_type::even, max_terms);
#endif
#if 1
	coeff_bessel_ik1_lo(2.0, max_terms, a, b);
	coeffs_out(a, out_type::clenshaw, tab_type::even, max_terms);
	coeffs_out(b, out_type::clenshaw, tab_type::even, max_terms);
#endif
}
