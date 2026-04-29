
#include <iostream.h>

#include "Array.cpp"
#include "LegendrePoly.cpp"
#include "LegendreExp.cpp"

void main() {
	Array<1,double> factors;
	Array<1,double> mu, f;
	const long NUM_POINTS = 100;
	long i;

	factors.alloc(4); factors.setLabel("HydrogenP3");
	
	factors(0) = 1.0;
	factors(1) = 2.0/3.0;
	factors(2) = 1.0/4.0;
	factors(3) = 0.0;
	
	LegendreExp p3hydro( factors );
		
	f.alloc(NUM_POINTS); f.setLabel("f");
	mu.alloc(NUM_POINTS); mu.setLabel("mu");
	
	for( i = 0; i < NUM_POINTS; i++ ) {
		mu(i) = -1.0 + 2.0/NUM_POINTS * ( 0.5 + i );
		f(i) = p3hydro.eval(mu(i));
	}

	cout << factors << mu << f;
}