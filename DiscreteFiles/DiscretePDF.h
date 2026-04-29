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

#ifndef DISCRETE_PDF_H
#define DISCRETE_PDF_H
class Discrete_PDF {
	public:
		Discrete_PDF();
		Discrete_PDF( long n_bins, Array<1,double> widths );
		Discrete_PDF& operator=( const Discrete_PDF &assign_dpdf );
		Discrete_PDF( const Discrete_PDF &copy_dpdf );
		~Discrete_PDF();
		
		void init( long n_bins, Array<1,double> widths );
		long sample( double find_weight ) const;
		double getBinWidth( long binNum ) const;
		long getNumBins() const;
		double getTotalWidth() const;
		
	private:
		long			num_bins;
		Array<1,double>	edge_weights;
};
ostream& operator<<( ostream &o, Discrete_PDF &dpdf );

#endif
