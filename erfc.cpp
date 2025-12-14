
#include "cheby_mpf.h"

void do_erf()
{
	vec_mp_real a, b, c;
	coeff_erf_hi(mp_real(4), max_terms, a);
	coeffs_out(a, clenshaw, even, max_terms);
}