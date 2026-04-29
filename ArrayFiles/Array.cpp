#include <iostream.h>
#include <string>
#include "Array.h"

template<long Dim, class kind>
Array<Dim,kind>::Array() {
	ar_data = 0;
	label = 0;
	elements = 0;
}	

template<long Dim, class kind>
Array<Dim,kind>::Array( const Array<Dim,kind> &orig_array ) {
	ar_data = 0;
	label = 0;
	elements = 0;
	copy( orig_array );
}	

template<long Dim, class kind>
Array<Dim,kind>& Array<Dim,kind>::operator=( const Array<Dim,kind> &copy_array ) {
	copy( copy_array );
	return (*this);		
}	

template<long Dim, class kind>
Array<Dim,kind>::~Array() {}

template<long Dim, class kind>
void Array<Dim,kind>::copy( const Array<Dim,kind> &copy_array ) {			// Will copy two arrays.
	long i;
	
	if ( elements != copy_array.elements ) {
		if ( elements ) {
			delete[] ar_data;
		}
		elements = copy_array.elements;
		ar_data = new kind[elements];
		
		for( i = 0; i < Dim; i++ ) {	// Copy all info about the array
			strides[i]   = copy_array.strides[i];	
			dim_sizes[i] = copy_array.dim_sizes[i];
		}
	}
	for( i = 0; i < elements; i++ ) {		// Copy all of the data to new Array
		ar_data[i] = copy_array.ar_data[i];
	}
}	
template<long Dim, class kind>
void Array<Dim,kind>::dealloc() {	
	if ( elements ) {
		delete[] ar_data;
	}
}	
template<long Dim, class kind>
Array<Dim,kind>& Array<Dim,kind>::operator=( kind value ) {
	long i;
		
	for( i = 0; i < elements; i++ ) {
		ar_data[i] = value;
	}
	return (*this);
}	
template<long Dim, class kind>
void Array<Dim,kind>::setLabel( char new_label[] ) {	
	label = new char[ strlen(new_label) + 1 ];
	strcpy( label, new_label ); 
}	
template<long Dim, class kind>
int Array<Dim,kind>::alloc( long i ) {
	dim_sizes[0] = i;
	strides[0] = 1;
      
	elements = i;
   	ar_data = new kind[elements];
	return 0;
}
template<long Dim, class kind>
int Array<Dim,kind>::alloc( long i, long j ) {
	dim_sizes[0] = i;
	dim_sizes[1] = j;
	strides[0] = 1;
	strides[1] = strides[0]*dim_sizes[0];
         
	elements = i*j;        
   	ar_data = new kind[elements];
	return 0;
}
template<long Dim, class kind>
int Array<Dim,kind>::alloc( long i, long j, long k ) {
		dim_sizes[0] = i;
		dim_sizes[1] = j;
		dim_sizes[2] = k;
         
		strides[0] = 1;
		strides[1] = strides[0]*dim_sizes[0];
		strides[2] = strides[1]*dim_sizes[1]; 
         
		elements = i*j*k;        
   	ar_data = new kind[elements];
		return 0;
}
template<long Dim, class kind>
int Array<Dim,kind>::alloc( long i, long j, long k, long m ) {
		dim_sizes[0] = i;
		dim_sizes[1] = j;
		dim_sizes[2] = k;
		dim_sizes[3] = m;
         
		strides[0] = 1;
		strides[1] = strides[0]*dim_sizes[0];
		strides[2] = strides[1]*dim_sizes[1];
		strides[3] = strides[2]*dim_sizes[2]; 
         
		elements = i*j*k*m;        
   	ar_data = new kind[elements];
		return 0;
}
template<long Dim, class kind>
int Array<Dim,kind>::alloc( long i, long j, long k, long m, long n ) {
		dim_sizes[0] = i;
		dim_sizes[1] = j;
		dim_sizes[2] = k;
		dim_sizes[3] = m;
		dim_sizes[4] = n;
         
		strides[0] = 1;
		strides[1] = strides[0]*dim_sizes[0];
		strides[2] = strides[1]*dim_sizes[1];
		strides[3] = strides[2]*dim_sizes[2];
		strides[4] = strides[3]*dim_sizes[3]; 
         
		elements = i*j*k*m*n;        

   	ar_data = new kind[elements];
		return 0;
}
template<long Dim, class kind>
int Array<Dim,kind>::alloc_col( long i ) {	//Unnec. for completeness.
	dim_sizes[0] = i;
	strides[0] = 1;
      
	elements = i;
   	ar_data = new kind[elements];
	return 0;
}
template<long Dim, class kind>
int Array<Dim,kind>::alloc_col( long i, long j ) {
	dim_sizes[0] = i;
	dim_sizes[1] = j;

	strides[1] = 1;
	strides[0] = strides[1]*dim_sizes[1];

	elements = i*j;        
   	ar_data = new kind[elements];
	return 0;
}
template<long Dim, class kind>
int Array<Dim,kind>::alloc_col( long i, long j, long k ) {
	dim_sizes[0] = i;
	dim_sizes[1] = j;
	dim_sizes[2] = k;

	strides[2] = 1;
	strides[1] = strides[2]*dim_sizes[2];
	strides[0] = strides[1]*dim_sizes[1];
          
	elements = i*j*k;        
   	ar_data = new kind[elements];
	return 0;
}
template<long Dim, class kind>
int Array<Dim,kind>::alloc_col( long i, long j, long k, long m ) {
	dim_sizes[0] = i;
	dim_sizes[1] = j;
	dim_sizes[2] = k;
	dim_sizes[3] = m;

	strides[3] = 1;
	strides[2] = strides[3]*dim_sizes[3];
	strides[1] = strides[2]*dim_sizes[2];
	strides[0] = strides[1]*dim_sizes[1];

	elements = i*j*k*m;        
	ar_data = new kind[elements];
	return 0;
}
template<long Dim, class kind>
int Array<Dim,kind>::alloc_col( long i, long j, long k, long m, long n ) {
	dim_sizes[0] = i;
	dim_sizes[1] = j;
	dim_sizes[2] = k;
	dim_sizes[3] = m;
	dim_sizes[4] = n;

	strides[4] = 1;	
	strides[3] = strides[4]*dim_sizes[4];
	strides[2] = strides[3]*dim_sizes[3];
	strides[1] = strides[2]*dim_sizes[2];
	strides[0] = strides[1]*dim_sizes[1];

	elements = i*j*k*m*n;
	ar_data = new kind[elements];
	return 0;
}
template<long Dim, class kind>
inline kind& Array<Dim,kind>::operator()( long i ) {
#ifdef ARRAY_BOUNDS_CHECKING
	if ( i > elements-1 || i < 0 ) {
		cout << "ERROR: Accessed out of bounds with array: " << label << " desired: " << i << " length: " << elements << endl;
	}
#endif
	return ar_data[i];
}	
template<long Dim, class kind>
inline kind& Array<Dim,kind>::operator()( long i, long j ) {
	return ar_data[strides[0]*i + strides[1]*j];
}	
template<long Dim, class kind>
inline kind& Array<Dim,kind>::operator()( long i, long j, long k ) {
	return ar_data[strides[0]*i + strides[1]*j + strides[2]*k];
}	
template<long Dim, class kind>
inline kind& Array<Dim,kind>::operator()( long i, long j, long k, long m ) {
	return ar_data[strides[0]*i + strides[1]*j + strides[2]*k + strides[3]*m];
}	
template<long Dim, class kind>
inline kind& Array<Dim,kind>::operator()( long i, long j, long k, long m, long n ) {
	return ar_data[strides[0]*i + strides[1]*j + strides[2]*k + strides[3]*m + strides[4]*n];
}	
template<long Dim, class kind>
inline long Array<Dim,kind>::size( long i ) const { return dim_sizes[i]; }
template<long Dim, class kind>
inline long Array<Dim,kind>::size() const { return elements; }
template<long Dim, class kind>
inline char* Array<Dim,kind>::getLabel() { return label; }

template<long Dim, class kind>
inline long Array<Dim,kind>::pos_1d( long i )  const {
	return i;
}	
template<long Dim, class kind>
inline long Array<Dim,kind>::pos_1d( long i, long j ) const {
	return strides[0]*i + strides[1]*j;
}	
template<long Dim, class kind>
inline long Array<Dim,kind>::pos_1d( long i, long j, long k ) const {
	return strides[0]*i + strides[1]*j + strides[2]*k;
}	
template<long Dim, class kind>
inline long Array<Dim,kind>::pos_1d( long i, long j, long k, long m ) const {
	return strides[0]*i + strides[1]*j + strides[2]*k + strides[3]*m;
}	
template<long Dim, class kind>
inline long Array<Dim,kind>::pos_1d( long i, long j, long k, long m, long n ) const {
	return strides[0]*i + strides[1]*j + strides[2]*k + strides[3]*m + strides[4]*n;
}

long MAX_ACROSS = 100;

template<class kind> ostream& operator<<( ostream &o, Array<1,kind> &ar ) {
	long i;

	o << ar.getLabel() << " = zeros(" << ar.size(0) << ", 1);\n";
  	o << ar.getLabel() << " = [";
	for( i = 0; i < ar.size(0); i++ ) {
   		o << "\n" << ar(i);
   	}
  	o	<< "];" << endl;
	return o;
}

template<class kind> ostream& operator<<( ostream &o, Array<2,kind> &ar ) {
	long i, j;

	o << ar.getLabel() << " = zeros(" << ar.size(0) << "," << ar.size(1) << ");\n";
	o	<< ar.getLabel() << " = [";   
	for( i = 0; i < ar.size(0); i++ ) {
		o << "\n";
		for( j = 0; j < ar.size(1); j++ ) { o << ar(i,j) << " "; }
	}
  	o	<< "];" << endl;
  	
	return o; 
}

template<class kind> ostream& operator<<( ostream &o, Array<3,kind> &ar ) {
	long i, j, k, m;
	long num_blocks;

	o << ar.getLabel() << " = zeros(" << ar.size(0) << "," << ar.size(1) << "," << ar.size(2) << ");\n";
	for( k = 0; k < ar.size(2); k++ ) {
		num_blocks = ceil( (double) ar.size(1)/(double) MAX_ACROSS );

		for( m = 0; m < num_blocks; m++) {
			o << ar.getLabel() << "(:," << m*MAX_ACROSS+1 << ":" << min((m+1)*MAX_ACROSS,ar.size(1)) << "," << k+1 << ") = [\n";   
   			for( i = 0; i < ar.size(0); i++ ) {
				for( j = m*MAX_ACROSS; j < min((m+1)*MAX_ACROSS,ar.size(1)); j++ ) { o << ar(i,j,k) << " "; }
				o << "\n";
			}
			o << "];" << endl;
		}
	}
	return o;
}
template<class kind> ostream& operator<<( ostream &o, Array<4,kind> &ar ) {
	long i, j, k, n;
	long num_blocks, m;

	o << ar.getLabel() << " = zeros(" << ar.size(0) << "," << ar.size(1) << "," << ar.size(2) << "," << ar.size(3) << ");\n";

	for( n = 0; n < ar.size(3); n++  ) {
		for( k = 0; k < ar.size(2); k++ ) {
			o	<< ar.getLabel() << "(:,:," << k+1 << "," << n+1 << ") = [\n";   
   			for( i = 0; i < ar.size(0); i++ ) {
   				for( j = 0; j < ar.size(1); j++ ) {
      				o << ar(i,j,k,n) << " ";
      			}
         		o << "\n";
   			}
  			o	<< "];" << endl;
		}
   	}
   return o;
}
template<class kind> ostream& operator<<( ostream &o, Array<5,kind> &ar ) {
	long i, j, k, n, m;
	long num_blocks, p;

	o << ar.getLabel() << " = zeros(" << ar.size(0) << "," << ar.size(1) << "," << ar.size(2) << "," << ar.size(3) << << "," << ar.size(4) << ");\n";

	for( m = 0; m < ar.size(4); m++ ) {
		for( n = 0; n < ar.size(3); n++ ) {
   			for( k = 0; k < ar.size(2); k++ ) {
   				o << ar.getLabel() << "(:,:," << k+1 << "," << n+1 << "," << m+1 << ") = [\n";

   				for( i = 0; i < ar.size(0); i++ ) {
   					for( j = 0; j < ar.size(1); j++ ) {
      					o << ar(i,j,k,n,m) << " ";
      				}
         			o << "\n";
   				}
  				o	<< "];" << endl;
   			}
		}
	}
   return o;
}

// Utility functions for the Array class.
template<long Dim, class kind> double sum( const Array<Dim,kind> &V ) {
	double answer = 0.0;
	long i;
	
	for( i = 0; i < V.num_elements; i++ ) {
		answer += V.ar_data[i];
	}
	return answer;
}

template<long Dim, class kind> double max_val( const Array<Dim,kind> &V ) {
	double answer;
	long i;
	
	answer = V.ar_data[0];
	for( i = 1; i < V.num_elements; i++ ) {
		if( answer < V.ar_data[i] ) { answer = V.ar_data[i]; }
	}
	return answer;
}

template<long Dim, class kind> double min_val( const Array<Dim,kind> &V ) {
	double answer;
	long i;
	
	answer = V.ar_data[0];
	for( i = 1; i < V.num_elements; i++ ) {
		if( answer > V.ar_data[i] ) { answer = V.ar_data[i]; }
	}
	return answer;
}
