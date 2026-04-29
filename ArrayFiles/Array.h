#ifndef ARRAY_H
#define ARRAY_H
#include <string>
int ARRAY_WIDTH = 14;
template<long Dim, class kind>		// Everything is public for performance reasons. My use only
class Array {
	public:
		kind	*ar_data;		// Only for MPI sends. Makes life easier.
		
		Array();
		Array( const Array<Dim,kind> &orig_array );
		Array<Dim,kind>& operator=( const Array<Dim,kind> &copy_array );
		Array<Dim,kind>& operator=( kind value );
		~Array();
		
		void copy( const Array<Dim,kind> &copy_array );
		void setLabel( char new_label[] );

		int alloc( long i );
		int alloc( long i, long j );
		int alloc( long i, long j, long k );
		int alloc( long i, long j, long k, long m );
		int alloc( long i, long j, long k, long m, long n );
		int alloc_col( long i );
		int alloc_col( long i, long j );
		int alloc_col( long i, long j, long k );
		int alloc_col( long i, long j, long k, long m );
		int alloc_col( long i, long j, long k, long m, long n );
		void dealloc();
		
		kind& operator()( long i );
		kind& operator()( long i, long j );
		kind& operator()( long i, long j, long k );
		kind& operator()( long i, long j, long k, long m );
		kind& operator()( long i, long j, long k, long m, long n );
		long size( long i ) const;
		long size() const;
		char* getLabel();
		long pos_1d( long i ) const;
		long pos_1d( long i, long j ) const;
		long pos_1d( long i, long j, long k ) const;
		long pos_1d( long i, long j, long k, long m ) const;
		long pos_1d( long i, long j, long k, long m, long n ) const;		
	private:
		long	dim_sizes[Dim];
		long	strides[Dim];
		long	elements;
      	char	*label;
};
#endif
