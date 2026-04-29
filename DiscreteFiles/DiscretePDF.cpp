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

#include "Discrete_PDF.h"

Discrete_PDF::Discrete_PDF() { num_bins = 0; }
Discrete_PDF::Discrete_PDF( long n_bins, Array<1,double> widths ) {
	init( n_bins, widths );
}
Discrete_PDF& Discrete_PDF::operator=( const Discrete_PDF &assign_dpdf ) {
	num_bins = assign_dpdf.num_bins;
	edge_weights = assign_dpdf.edge_weights;
	return (*this);
}
Discrete_PDF::Discrete_PDF( const Discrete_PDF &copy_dpdf ) {
	(*this) = copy_dpdf;
}
Discrete_PDF::~Discrete_PDF() {}

void Discrete_PDF::init( long n_bins, Array<1,double> widths ) {
	long i;
			
	num_bins = n_bins;
	edge_weights.alloc(num_bins);
	edge_weights(0) = widths(0);
	for( i = 1; i < num_bins; i++ ) {
		edge_weights(i) = edge_weights(i-1) + widths(i);
	}
}
long Discrete_PDF::sample( double find_weight ) const {
	long start_ind, end_ind, mid_point;

	start_ind = 0;
	end_ind = num_bins;
	while(1) {
		if( start_ind == end_ind ) {
			return start_ind;
		} else {
			mid_point = (end_ind - start_ind)/2 + start_ind;
			if ( edge_weights.ar_data[mid_point] >= find_weight ) {
				end_ind = mid_point;
			} else {
				start_ind = mid_point + 1;
			}
		}
	}
}
double Discrete_PDF::getBinWidth( long binNum ) const {
	if ( binNum == 0 ) {
		return edge_weights.ar_data[0];
	} else {
		return (edge_weights.ar_data[binNum] - edge_weights.ar_data[binNum-1]);
	}
}
long Discrete_PDF::getNumBins() const { return num_bins; }
double Discrete_PDF::getTotalWidth() const { return edge_weights.ar_data[num_bins-1]; }

ostream& operator<<( ostream &o, Discrete_PDF &dpdf ) {
	long i;
	o 	<< "|Discrete_PDF Object-->\n"
		<< "Number of Bins: " << dpdf.getNumBins();
		
	for( i = 0; i < dpdf.getNumBins(); i++ ) {
		o << "\n" << "Bin Num: " << i << " Width: " << dpdf.getBinWidth(i) << "\n";
	}
	o << endl;
	return o;
}

#endif