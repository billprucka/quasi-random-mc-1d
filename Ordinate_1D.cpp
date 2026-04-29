class Ordinate_1D {
	public:
        Ordinate_1D() {}
        ~Ordinate_1D() {}
        
        void init( double mu, double wgt ) {
			weight = wgt;
            cosine = mu;
		}
    	double get_cos() const { return cosine; }
        double get_weight() const { return weight; }
        void legendre( long order, double values[] ) {
			long i; 
			values[0] = 1.0;
			if ( order > 0 ) {
				values[1] = cosine;
				if ( order > 1 ) {
            		for( i = 2; i <= order; i++ ) {
                  		values[i]=( (2.0*i-1.0)*cosine*values[i-1] - (i-1.0)*values[i-2] )/(double) i;
            		}
				}
			}
		}
        
	private:
		double	cosine;
    	double	weight;
};