//---------------------------------------------------------------------------------------
//
//LegendreExp Class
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

#ifndef  _LEGENDREEXP_H_
#define  _LEGENDREEXP_H_

#include "Array.h"

class LegendreExp {	
	private:
		//Private default constructor. Prevents uninitialized use.
		LegendreExp() {}
		
	public:
		LegendreExp( const Array<1,double> &coefs );
		~LegendreExp() {};
		
		//Evaluates a given legendre polynomial expansion at a point X
		double eval( double x );
		
		//Samples a given legendre polynomial expansion give random numbers
		double sample( const Array<1,double> &randNum );
		
	protected:
		long 			_order;
		Array<1,double> _coef;
		Array<1,double> _lpVals;
		LegendrePoly	_lp;
};

#endif	// _LEGENDREEXP_H_