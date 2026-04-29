#include <math.h>
// Algorithm header not found on UNIX. Only needed for max & min function. could just write my own.
//#include <algorithm.h>		

//***********************************************************************************************************
// The LegendrePolynomial Class.
// Written by: William R. Prucka
//
// Creates the LP into a third order function of x.
//
// Currently this class applies only to third order legendre polynomials. Recall:
// Function							(2n+1)/2
// --------                         ------------------------
// LP0 = 1                          1/2
// LP1 = x                          3/2
// LP2 = 1/2*(3x^2 - 1)             5/2
// LP3 = 1/2*(5x^3 - 3x)            7/2
//
// Adding these together with factors f[0->3] gives,
// LP = ( 35/4*f[3] )x^3 + ( 15/4*f[2] )x^2 + ( 3/2*f[1] - 21/4*f[3] )x + ( f[0]/2 - 5/4*f[2] )  
// LP = (    A     )x^3 + (     B    )x^2 + (       C         )x + (      D      )
//
// To find the max and min we look at the endpoints and any zeros of the first derivative of the polynomial
// Potential candidates, x = 1.0, -1.0 and,
// LP' = 3*A*x^2 + 2*B*x + C = 0
// Using the quadratic formula,
//
// MAX/MIN x = ( -B +/- sqrt( B*B - 3*A*C ) )/(3.0*A)
//
// if ( A == 0 ) ,  MAX/MIN x = -C/(2*B)
//
// if ( A && B == 0 ) Then the LP is linear and max and min can only occur at the endpoints.
//
// NOTE: This routine is probably not ideal due to the way that I sample the LP. I use
//       rejection and totally ignore any areas where the legendre polynomial goes negative.
//		 This is because I pick my Y guess between 0.0 and maxVal. This could be improved so
//       that the sampling conserves the mean scattering angle etc.
//
//#ifndef LEGENDRE_POLY_H
//#define LEGENDRE_POLY_H
class LegendrePolynomial {
	public:
   		LegendrePolynomial();
   		~LegendrePolynomial();
   		LegendrePolynomial( const LegendrePolynomial &copy_lp );
   		LegendrePolynomial& operator=( const LegendrePolynomial &assign_lp );
		LegendrePolynomial( int Or, double facts[] );
		
		double eval( double x );
		double sample();
		double get_factor( long fact ) const;
		int get_order() const;
		double get_max() const;
		double get_min() const;
	
	private:
		int order;
		double factors[4];
		double maxVal, minVal;
		double A,B,C,D;
};
//#endif

LegendrePolynomial::LegendrePolynomial() {}
LegendrePolynomial::LegendrePolynomial( const LegendrePolynomial &copy_lp ) {
	(*this) = copy_lp;
}
LegendrePolynomial& LegendrePolynomial::operator=( const LegendrePolynomial &assign_lp ){
	int i;
	order = assign_lp.order;
	for( i = 0; i < order+1; i++ ) { factors[i] = assign_lp.factors[i]; }
	maxVal = assign_lp.maxVal;
	minVal = assign_lp.minVal;
	A = assign_lp.A;
	B = assign_lp.B;
	C = assign_lp.C;
	D = assign_lp.D;
	return (*this);
}
LegendrePolynomial::~LegendrePolynomial() {}
LegendrePolynomial::LegendrePolynomial( int Or, double facts[] ) {
	int i;
    double max1 = 0.0, max2 = 0.0, endL = 0.0, endR = 0.0, det = 0.0;
	order = min(Or,3);

    for ( i = 0; i <= 3; i++ ) { factors[i] = 0.0; }
	for ( i = 0; i <= order; i++ ) {
		factors[i] = facts[i];
	}

	// See above commenting for description.
	A = 35.0*factors[3]/4.0;
	B = 15.0*factors[2]/4.0;
	C = (6.0*factors[1] - 21.0*factors[3])/4.0;
	D = (2.0*factors[0] - 5.0*factors[2])/4.0;

	endL = eval( 1.0 );
	endR = eval( -1.0 );
	maxVal = max(endL, endR);
	minVal = min(endL, endR);

	// Need to find Min and Max
	if ( A == 0.0 ) {
		if ( B != 0.0 ) {
			max1 = eval( -C/(2.0*B) );
			maxVal = max( max1, maxVal );
			minVal = min( max1, minVal );
		} 
	} else {
        det = B*B - 3.0*A*C;
        if ( det >= 0.0 ) {
			max1 = eval( (-B+sqrt(det))/(3.0*A) );
            maxVal = max( max1, maxVal );
			minVal = min( max1, minVal );

			max2 = eval( (-B-sqrt(det))/(3.0*A) );
			maxVal = max( max2, maxVal );
			minVal = min( max2, minVal );
		}
	}
}

// Evaluate the polynomial. Simply, say no more.
inline double LegendrePolynomial::eval( double x ) { return (A*x+B)*x*x + C*x + D; }
inline double LegendrePolynomial::get_factor( long fact ) const { return factors[fact]; }
inline int LegendrePolynomial::get_order() const { return order; }
inline double LegendrePolynomial::get_max() const { return maxVal; }
inline double LegendrePolynomial::get_min() const { return minVal; }
// Sample the legendre polynomial via rejection. Flawed see above.
// Will investigate another method.
double LegendrePolynomial::sample() {
	double xguess, yguess;

	while( 1 ) {
		xguess = 2.0*sprng(stream) - 1.0;
		yguess = maxVal*sprng(stream);
		
		if ( yguess <= eval(xguess) ) {
			return xguess;
		}
	}
}
