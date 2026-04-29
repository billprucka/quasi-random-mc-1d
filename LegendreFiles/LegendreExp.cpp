//---------------------------------------------------------------------------------------
//
//LegendreExp Class -- IMPLEMENTATION FILE
//
//A very simple class to evaluate lp expansions of the form:
//
//	f(x) .= \sum_{n=0}^{N} \frac{2n+1}{2} P_{n} (x) f_{n}
//
//	Where N is a finite expansion order. -> _order
//	f_{n} is the nth lp moment of f(x)   -> _coef[]
//
//Last Modified:	June 1, 2000
//Author: 			William R. Prucka
//

#ifndef		_LEGENDREEXP_CPP_
#define		_LEGENDREEXP_CPP_

#include "Array.h"
#include "LegendreExp.h"

//CONSTRUCTOR -- Allocate necessary space
LegendreExp::LegendreExp( const Array<1,double> &coefs ) {
	_order = coefs.size() - 1;
	_coef = coefs;
	_lpVals.alloc(_order+1);
}

//Evaluates a given legendre polynomial expansion at a point X
//
// f_{0} is normalized to one, but the magnitude is retained. 
// The constant factor of 1/2 is put in front of the 
// series
//
double LegendreExp::eval( const double x ) {
	double returnVal = 0.0;

	_lp.evalRecursive( x, _lpVals );	//Generate P_{n}   n = [0,N]
		 	
	for( long i = 0; i <= _order; i++ ) {
		returnVal += (2.0*i+1.0)*_lpVals(i)*_coef(i);
	}
	
	return 0.5*returnVal;
}
		
double LegendreExp::sample( const Array<1,double> &randNum ) { return 1.0; }

#endif	// _LEGENDREEXP_CPP_