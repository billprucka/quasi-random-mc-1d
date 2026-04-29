//---------------------------------------------------------------------------------------
//
//DiscreteCDF Class -- HEADER FILE
//
//Sets up a discrete set of points with center points and cell widths
//Allows for the general case of having off center cell points. 
//
//Last Modified:	June 3, 2000
//Author: 			William R. Prucka
//

#ifndef		_DISCRETECDF_H_
#define		_DISCRETECDF_H_

#include "Array.h"
#include "DiscreteFunction.h"

class DiscreteCDF {
	public:
		DiscreteCDF();
		DiscreteCDF( DiscreteFunction &funct );
		~DiscreteCDF(); 

		DiscreteCDF& operator=( const DiscreteCDF &assign_cdf );
		DiscreteCDF( const DiscreteCDF &copy_cdf );
		
		//Binary search works in k = log_{2} (N) iterations where N is the number of cells
		long sample( double findWeight ) const;

		long numCells();
		double cellWeight( long i );
	protected:
		long			_numCells;
		Array<1,double>	_cellWeights;
};

#endif	// _DISCRETECDF_H_