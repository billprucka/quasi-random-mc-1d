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

#ifndef		_DISCRETEDOMAIN_CPP_
#define		_DISCRETEDOMAIN_CPP_

#include "Array.h"
#include "DiscreteDomain.h"

DiscreteDomain::DiscreteDomain() {}
DiscreteDomain::~DiscreteDomain() {}
		
//Set up a uniform mesh
void DiscreteDomain::initUniform( double leftBound, double rightBound, long bins ) {
	alloc(bins);
			
	_edgeVals(0) = leftBound;
	for( long i = 0; i < _cells; i++ ) {
		_edgeVals(i+1) = _edgeVals(i) + (rightBound-leftBound)/_cells;
		_cellVals(i) = 0.5*(_edgeVals(i+1)+_edgeVals(i));
	}
}
		
void DiscreteDomain::init( Array<1,double> &vals, Array<1,double> &weights, double startVal ) {
	alloc(vals.size());
			
	_cellVals = vals;
	_edgeVals(0) = startVal;
	for( long i = 0; i < _cells; i++ ) {
		_edgeVals(i+1) = _edgeVals(i) + weights(i);
	}
}

//ACCESSORS
long	DiscreteDomain::numCells() const { return _cells; }
double	DiscreteDomain::cellVal( long i ) { return _cellVals(i); }
double	DiscreteDomain::cellWidth( long i ) { return 0.5*(_edgeVals(i+1)+_edgeVals(i)); }
		
void DiscreteDomain::alloc( long bins ) {
	_cells = bins;
	_cellVals.alloc(_cells);		_cellVals.setLabel("DiscreteCellVals");
	_edgeVals.alloc(_cells+1);		_edgeVals.setLabel("DiscreteEdgeVals");
}

ostream& operator<<( ostream &o, DiscreteDomain &dpdf ) {
	o << "%Discrete Domain Object\n" << dpdf._cellVals << dpdf._edgeVals;
	return o;
}

#endif	// _DISCRETEDOMAIN_CPP_



template<class KIND = double>
class DiscreteFunction : public DiscreteDomain {
	public:
		DiscreteFunction() {}
		DiscreteFunction( DiscreteDomain &dom, Array<1,KIND> heights ) : DiscreteDomain(dom) { 
			setHeights(heights);
			_CDF = new DiscreteCDF(this);
		}
		~DiscreteFunction() {}
	
		void setHeights( Array<1,KIND> heights ) { _cellHeights = heights; }
		
		KIND sample( double randNum ) { return _CDF.cellRemainderSample(randNum); }
		KIND sample( double randNum[] ) { return _CDF.cellUniformSample(randNum); }
		KIND discreteSample( double randNum ) { return _CDF.cellDiscreteSample(randNum); }
		
		//ACCESSORS
		long cellHeight(long i) { _cellHeight(i); }
		
	protected:
		Array<1,double>							_cellHeights;
		DiscreteCDF								_CDF;
};

ostream& operator<<( ostream &o, DiscreteFunction &dfunct ) {
	o << "%Discrete Function Object\n" << dfunct._cellVals << dfunct.edgeVals << dfunct._cellHeights;
	return o;
}

class DiscreteCDF {
	public:
		DiscreteCDF() {}
		DiscreteCDF( DiscreteFunction &funct ) {
			long i;
			
			_numCells = funct.numCells();
			_cellWeights.alloc(_numCells); _cellWeights.setLabel("CellWeights");
			
			//Add up the cells
			_cellWeights(0) = funct.cellHeight(0);
			for( i = 1; i < _numCells; i++ ) { _cellWeights(i) = funct.cellHeight(i) + _cellWeights(i-1); }
			
			//Normalize the cell weights by the final cell
			for( i = 0; i < _numCells; i++ ) { _cellWeights(i) /= _cellWeights(_numCells-1); }
		}
		~DiscreteCDF() {} 
		
		DiscreteCDF& operator=( const DiscreteCDF &assign_cdf ) {
			_numCells = assign_cdf._numCells;
			_cellWeights = assign_cdf._cellWeights;
			return (*this);
		}
		
		DiscreteCDF( const DiscreteCDF &copy_cdf ) {
			(*this) = copy_cdf;
		}
		
		//Binary search works in k = log_{2} (N) iterations where N is the number of cells
		long sample( double findWeight ) const {
			long startInd, endInd, midPoint;

			startInd = 0;
			endInd = _numCells-1;
			while(1) {
				if( startInd == endInd ) {
					return startInd;
				} else {
					midPoint = (endInd - startInd)/2 + startInd;
					if ( _cellWeights.ar_data[midPoint] >= findWeight ) {
						endInd = midPoint;
					} else {
						startInd = midPoint + 1;
					}
				}
			}
		}

		long numCells() { return _numCells; }
		double cellWeight( long i ) { return _cellWeights(i); }
	protected:
		long			_numCells;
		Array<1,double>	_cellWeights;
};