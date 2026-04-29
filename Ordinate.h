#ifndef ORDINATE_H
#define ORDINATE_H
class Ordinate {
	public:         		
		Ordinate();
		Ordinate( double cosx, double cosy, double cosz );
		Ordinate( double coses[] );
		Ordinate( double coses[], double wgt );
		Ordinate( double cosx, double cosy, double cosz, double wgt );
		Ordinate( const Ordinate &old_ordinate );
		Ordinate( double cosz, double wgt );
		~Ordinate();
      	const Ordinate& operator=( const Ordinate &assign_ordinate );
      	
      	void init( double cosx, double cosy, double cosz );
		void init( double cosx, double cosy, double cosz, double wgt );
		void rotate( double R_cos_theta, double R_phi );
		void normalize();
		double getCosine( int i ) const;
		double getCosine() const;
		void setWeight( double wgt );
		double getWeight() const;

	private:
		double cosines[3];
		double weight;
		double cos_theta;
		double sin_theta;
		double cos_phi;
		double sin_phi;
		double phi;
		
		void update();
};
#endif
