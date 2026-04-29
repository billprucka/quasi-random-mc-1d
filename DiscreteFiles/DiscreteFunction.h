//---------------------------------------------------------------------------------------
//
//DiscreteDomain Class -- IMPLEMENTATION FILE
//
//Sets up a discrete set of points with center points and cell widths
//Allows for the general case of having off center cell points. 
//
//Last Modified:	June 3, 2000
//Author: 			William R. Prucka
//

#ifndef		_DISCRETEFUNCTION_H_
#define		_DISCRETEFUNCTION_H_

#include "Array.h"
#include "DiscreteDomain.h"

template<class KIND = double>
class DiscreteFunction : public DiscreteDomain {
	public:
		DiscreteFunction();
		DiscreteFunction( DiscreteDomain &dom, Array<1,KIND> heights ) : DiscreteDomain(dom);
		~DiscreteFunction();
	
		void setHeights( Array<1,KIND> heights );
		KIND sample( double randNum );
		KIND sample( double randNum[] );
		KIND discreteSample( double randNum );
		
		//ACCESSORS
		long cellHeight(long i);
		
	protected:
		Array<1,double>		_cellHeights;
		DiscreteCDF			_CDF;
};

ostream& operator<<( ostream &o, DiscreteFunction &dfunct );

#endif	// _DISCRETEFUNCTION_H_