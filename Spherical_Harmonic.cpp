class Spherical_Harmonic {
	public:
    	Spherical_Harmonic();
        Spherical_Harmonic( const Ordinate &ord );
        const Spherical_Harmonic& operator=( const Spherical_Harmonic &harm );
        Spherical_Harmonic( const Spherical_Harmonic &harm );
        
        ~Spherical_Harmonic();
        
    	complex eval( long n, long p );
        complex eval_conj( long n, long p );
        
    private:
    	double  mu, phi;
        double  coses[3];

};

Spherical_Harmonic::Spherical_Harmonic() {}
complex Spherical_Harmonic::eval_conj( long n, long p ) {
	return eval( n, -p );
}

complex Spherical_Harmonic::eval_conj( long n, long p ) {

	if 
	return eval( n, -p );
}
