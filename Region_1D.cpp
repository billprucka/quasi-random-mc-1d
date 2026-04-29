#include <iostream.h>
#include <math.h>

class Weight_Window_1D {
	public:
		Weight_Window_1D() {}
		~Weight_Window_1D() {}
		
		void init( int type, double width, long n_groups, double max_flux, Array<2,double> &approx_psi ) {
			long 	g;
			double 	WW_EPSILON = 1e-5;
			double 	old_b, new_b, it_error, lamda;
			
			win_type = type;
			win_width = width;
			num_groups = n_groups;
			
			avg_wgt.alloc( num_groups );
			if ( win_type == AVATAR ) {
				A.alloc( num_groups );
				B.alloc( num_groups );
			}

			for( g = 0; g < num_groups; g++ ) {
				avg_wgt(g) = approx_psi(0,g)/max_flux;

	  			// Calculate an angle dependent AVATAR weight window.
      			if ( win_type == 1 ) {
            		lamda = fabs( approx_psi(1,g) )/approx_psi(0,g);
         
         			// NOW ITERATE ON EACH WW TO OBTAIN B, USING NEWTON'S METHOD
            		old_b = 1.0;
            		it_error = 1.0;
            		while ( it_error > WW_EPSILON ) {
               			new_b = old_b - ( 1.0/tanh(old_b) - 1.0/old_b - lamda )/(-1.0/(sinh(old_b)*sinh(old_b))+1.0/(old_b*old_b));
               			it_error = fabs( (old_b - new_b)/old_b );
               			old_b = new_b;
            		}
            		B(g) = new_b;
            		A(g) = approx_psi(0,g)*B(g)/( 4.0*PI*sinh(B(g) ) );

         			// THE VECTOR B NEEDS IT TO POINT IN THE SAME DIRECTION AS THE CURRENT            			
            		if ( approx_psi(1,g) < 0.0 ) { B(g) = -B(g); }
            		A(g) = ( A(g)/max_flux ) * 4.0*PI;	// NORMALIZE A TO OBTAIN THE WW VALUE
     			}
  			}
  		}
		void calc_weights( long g, double direction, double &lower_weight, double &center_weight, double &upper_weight ) {
			if ( win_type == ISO ) {
				upper_weight = avg_wgt(g);
				lower_weight = avg_wgt(g)/win_width;
				center_weight = avg_wgt(g)*win_width;
			} else if ( win_type == AVATAR ) {
				center_weight = A(g)*exp( B(g)*direction );
				upper_weight = center_weight*win_width;
				lower_weight = center_weight/win_width;
			}
		}
	private:
		int					win_type;
		double				win_width;
		long				num_groups;
		Array<1,double>		A, B;
		Array<1,double>		avg_wgt;
};

//***********************************************************************************************************
// The Region_1D Class
//
// This class is intended for use in a monte carlo code. Maybe someday it will be a base class for 
// any arbitrary Region_1D. Currently it is only for a rectangular Region_1D.
//
class Region_1D {
	public:
		double				PlaneH;
		double				PlaneL;		
		long				Region_H;	  	
		long				Region_L;		
		long				Region_ID;
		long				mat;
		Weight_Window_1D	wgt_win;
		
		Region_1D() {}
		Region_1D(long RegNum, long m, double Bounds[] ) { init( RegNum, m, Bounds ); }
		Region_1D( const Region_1D& copy_reg ) { copy( copy_reg ); }
		~Region_1D() {}
		
		const Region_1D& operator=( const Region_1D& right_reg ) {
         	copy( right_reg );
			return (*this);
		}
		
		void init( long RegNum, long m, double Bounds[] ) {
            PlaneH = Bounds[1];
			PlaneL = Bounds[0]; 
			Region_H = -1;
			Region_L = -1;

			Region_ID = RegNum;
			mat = m;
		}
		
		void copy( const Region_1D& copy_reg ) {
			PlaneH 	= copy_reg.PlaneH;
			PlaneL 	= copy_reg.PlaneL; 
			Region_H = copy_reg.Region_H;
			Region_L = copy_reg.Region_L;
			Region_ID 	= copy_reg.Region_ID;
			mat			= copy_reg.mat;
		}

		double get_upper_bound() { return PlaneH; }
		double get_lower_bound() { return PlaneL; }
		
		int is_inside( double pos ) const {		//Check to see if a coordinate is inside the Region_1D
			if( ( pos <= PlaneH && PlaneL <= pos )  ) {
				return 1;     
			}
			return 0;
		}

		//Particle tracking routine. Allows the Region_1D to determine where the neutron ends up.
		void track( Particle &part, double &dist ) const {
			int hit;
			double temp_dist = 0.0;
			double direction;

			// Calculate intersection with initialRegion_1Ds' bounding planes
			// NOTE: Assuming particle is inside the Region_1D. Therefore if it just entered the Region_1D, I am ignoring that the
			// particle may trivially intersect the boundary of entry...

            direction = part.get_dir();
			hit = 0;
			if ( direction > 0 ) {  
					plane( PlaneH, part.get_pos(), direction, temp_dist, 1, hit);
					if ( hit && (temp_dist <= dist) ) {
						dist = temp_dist;
						part.setRegion( Region_H );
					}    
			} else {    
					plane( PlaneL, part.get_pos(), direction, temp_dist, 0, hit);
					if ( hit && (temp_dist <= dist) ) {
						dist = temp_dist;
						part.setRegion( Region_L );
					}
			}
			part.translate( dist );
		}
		
	    // calculates intersections with planes, useful for this example
		void plane( double intercept, double pos, double dir, double &dist, int inside, int &hit) const {
			if( (inside && (dir > 0.0)) || ( ( !inside && (dir < 0.0)) )) {
				hit = 1;
				dist = max(0.0, (intercept - pos)/dir );
			} else {
				hit = 0;
			}
		}
		
		void setMaterial( long m ) { mat = m; }
		long getMaterial() const { return mat; }
};
