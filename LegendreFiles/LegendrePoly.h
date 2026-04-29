//---------------------------------------------------------------------------------------
//
//LegendrePoly Class -- HEADER FILE
//
//A very simple class to generate the values of legendre poly. evaluated at a
//given point. Its current function is to return a list of the lp values from 
//orders 0 up to a specified ORDER
//
//Last Modified:		June 3, 2000
//Author:				William R. Prucka
//
#ifndef		_LEGENDREPOLY_H_
#define		_LEGENDREPOLY_H_

#include "Array.h"

class LegendrePoly {
public:
	//CONSTRUCTOR (do nothing)
	LegendrePoly() {}
	
	//DESTRUCTOR (do nothing)
	~LegendrePoly() {}
	
	//Evaluate legendre polynomials recursively O up to ORDER at point X.
	//The result is returned as:
	//VALUES = [ P0, P1, P2, ..., PORDER ]; (order+1 components)
	void evalRecursive( double x, Array<1,double> &values );
};

#endif	// _LEGENDREPOLY_H_
