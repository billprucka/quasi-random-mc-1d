//---------------------------------------------------------------------------------------
//
//LegendrePoly Class -- IMPLEMENTATION FILE
//
//A very simple class to generate the values of legendre poly. evaluated at a
//given point. Its current function is to return a list of the lp values from 
//orders 0 up to a specified ORDER
//
//Last Modified:	June 3, 2000
//Author:			William R. Prucka
//

//Evaluate legendre polynomials recursively O up to ORDER at point X.
//The result is returned as:
//VALUES = [ P0, P1, P2, ..., PORDER ]; (order+1 components)

#ifndef  _LEGENDREPOLY_CPP_
#define  _LEGENDREPOLY_CPP_

#include "Array.h"
#include "LegendrePoly.h"

void LegendrePoly::evalRecursive( double x, Array<1,double> &values ) {
	long order = values.size()-1;
	
	values(0) = 1.0;		//Zeroth order. P0 = 1
	if ( order > 0 ) {
		values(1) = x;		//First order. P1 = x

		//Recursive construction using previous two LP.
		for( long i = 2; i <= order; i++ ) {
			values(i)=( (2.0*i-1.0)*x*values(i-1) - (i-1.0)*values(i-2) )/(double) i;
		}
	}
}

#endif  //  _LEGENDREPOLY_CPP_