//---------------------------------------------------------------------------------------
//
//DiscreteDomain Class -- HEADER FILE
//
//Sets up a discrete set of points with center points and cell widths
//Allows for the general case of having off center cell points. 
//
//Last Modified:	June 3, 2000
//Author: 			William R. Prucka
//

#ifndef		_DISCRETEDOMAIN_H_
#define		_DISCRETEDOMAIN_H_

#include "Array.h"

class DiscreteDomain {
	public:
		//CONSTRUCTOR
		DiscreteDomain();
		
		//DESTRUCTOR
		~DiscreteDomain();
		
		//Set up a uniform mesh
		void initUniform( double leftBound, double rightBound, long bins );
		void init( Array<1,double> &vals, Array<1,double> &weights, double startVal );

		//ACCESSORS
		long	numCells() const;
		double	cellVal( long i );
		double	cellWidth( long i );
		
	protected:
		void alloc( long bins );
		
		long			_cells;
		Array<1,double>	_cellVals;
		Array<1,double>	_edgeVals;
};
ostream& operator<<( ostream &o, DiscreteDomain &dpdf );

#endif	// _DISCRETEDOMAIN_H_
