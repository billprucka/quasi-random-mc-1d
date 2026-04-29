#include "Array.cpp"
#include "DiscreteDomain.cpp"

void main() {
	DiscreteDomain dom;
	Array<1,double> heights;
	long NUMCELLS = 100;
	
	long i;
	
	dom.initUniform(-1.0,1.0,NUMCELLS);	//Start at -1, end at 1, 100 cells
	heights.alloc(NUMCELLS); 
	
	for( i = 0; i < NUMCELLS; i++ ) {
		heights(i) = 2.0 - i*2.0/NUMCELLS;
	}
	
	DiscreteFunction funct( dom, heights);
	
	cout << funct;
}