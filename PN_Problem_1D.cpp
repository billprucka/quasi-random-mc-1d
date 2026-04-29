#include <math.h>
class PN_Problem_1D : public Transport_Problem_1D {
	public:
		PN_Problem_1D() {};
		PN_Problem_1D( const Transport_Problem_1D &the_problem ) : Transport_Problem_1D(the_problem) {}
		~PN_Problem_1D() {};

		virtual void read_traits(istream &in) {};
		virtual void run_beam() {};
		virtual void run() {}; 
		virtual void print_solution( ostream &o ) {};
		
	protected:
		void modify_source();
		
      	double				epsilon_outer, epsilon_inner;
      	long				max_outer_it, max_inner_it;
		long				mod_type, quad_order;
		Array<3,double>		H;
};

void PN_Problem_1D::modify_source() {
	long p, g, i, j, k;
	double total_source;
    double alpha, phi, phi_prev;
    long start, finish, inc;
	long low_group, high_group;
    double *moments;
	double temp_error;
	double outer_error, outer_spect_rad_est, old_outer_error;
	long num_outer_it;
	Array<1,Ordinate_1D> ordinates;
	Array<2,double> inv_legendre, moment_matrix;
	Array<2,double> collapsed_source;
	Array<2,double> H_old;

    ordinates.alloc(quad_order);
    inv_legendre.alloc(num_moments, quad_order); inv_legendre.setLabel("inv_legendre");
    moment_matrix.alloc(num_moments, quad_order); moment_matrix.setLabel("moment_matrix");
 	collapsed_source.alloc(num_moments,num_cells); collapsed_source.setLabel("collapsed_source");
	
    if ( quad_order == 2 ) {
    	ordinates(0).init( -0.577350269189626, 1.0 );
    } else if ( quad_order == 4 ) {
		ordinates(0).init( -0.861136311594053, 0.347854845137454 );
		ordinates(1).init( -0.339981043584856, 0.652145154862546 );
    } else if ( quad_order == 8 ) {
		ordinates(0).init( -0.960289856497536, 0.101228536290376 );
		ordinates(1).init( -0.796666477413627, 0.222381034453374 );
		ordinates(2).init( -0.525532409916329, 0.313706645877887 );
		ordinates(3).init( -0.183434642495650, 0.362683783378362 );   
    } else if ( quad_order == 16 ) {
		ordinates(0).init( -0.989400934991650, 0.027152459411754 );
		ordinates(1).init( -0.944575023073233, 0.062253523938648 );
		ordinates(2).init( -0.865631202387832, 0.095158511682493 );
		ordinates(3).init( -0.755404408355003, 0.124628971255534 );
		ordinates(4).init( -0.617876244402644, 0.149595988816577 );
		ordinates(5).init( -0.458016777657227, 0.169156519395003 );
		ordinates(6).init( -0.281603550779259, 0.182603415044924 );
		ordinates(7).init( -0.095012509837637, 0.189450610455068 );
    } else if ( quad_order == 32 ) {
		ordinates( 0).init( -0.997263861849482, 0.007018610009470 );
		ordinates( 1).init( -0.985611511545268, 0.016274394730906 );
		ordinates( 2).init( -0.964762255587506, 0.025392065309062 );
		ordinates( 3).init( -0.934906075937740, 0.034273862913021 );
		ordinates( 4).init( -0.896321155766052, 0.042835898022227 );
		ordinates( 5).init( -0.849367613732570, 0.050998059262376 );
		ordinates( 6).init( -0.794483795967942, 0.058684093478536 );
		ordinates( 7).init( -0.732182118740209, 0.065822222776362 );
		ordinates( 8).init( -0.663044266930215, 0.072345794108849 );
		ordinates( 9).init( -0.587715757240762, 0.078193895787070 );
		ordinates(10).init( -0.506899908932229, 0.083311924226947 );
		ordinates(11).init( -0.421351276130635, 0.087652093004404 );
		ordinates(12).init( -0.331868602282128, 0.091173878695764 );
		ordinates(13).init( -0.239287362252137, 0.093844399080805 );
		ordinates(14).init( -0.144471961582796, 0.095638720079275 );
		ordinates(15).init( -0.048307665687738, 0.096540088514728 );  
    }			
      
    for( i = quad_order/2; i < quad_order; i++ ) {
    	ordinates(i).init( -1.0*ordinates(quad_order-(i + 1)).get_cos(), ordinates(quad_order-(i + 1)).get_weight() );
    }

	moments = new double[num_moments];
	for( i = 0; i < quad_order; i++ ) {
		ordinates(i).legendre( num_moments-1, moments );
		for( j = 0; j < num_moments; j++ ) {
			inv_legendre(j,i) = ( j + 0.5 )*moments[j];
			moment_matrix(j,i) = moments[j]*ordinates(i).get_weight();
		}      
	}
    delete[] moments;
            			
	H.alloc(num_moments, num_cells, num_groups);
	H_old.alloc(num_cells,num_groups);

	H.setLabel("H");
	H = 0.0;
	H_old = 0.0;

	cout << "%mod_type = " << mod_type << " quad_order = " << quad_order << endl;

	long num_mod_outer_it;
	if ( mod_type == FULL ) { num_mod_outer_it = max_outer_it; 
	} else { num_mod_outer_it = 1; }

	for( p = 0; p < num_mod_outer_it; p++ ) {	// Outer Iteration
		if ( p == 0 ) {	low_group = 0; } else { low_group = num_groups - num_upscatter; }
		for( g = low_group; g < num_groups; g++  ) {
			collapsed_source = 0.0;
			if ( mod_type == FULL ) {
				if ( g < num_groups - num_upscatter ) { high_group = g; } else { high_group = num_groups; }	//DWN only or DWN+UP scat.
   				for( k = 0; k < high_group; k++ ) {
   					if ( k != g ) {
						for( i = 0; i < num_cells; i++ ) {
							for( j = 0; j < num_moments; j++ ) {
            					collapsed_source(j,i) += ( mat(i)->XsecS(k,g,1)*H(j,i,k) );
							}
        				}
        			}
   				}
			}
			for( k = 0; k < num_cells; k++ ) { for( j = 0; j < num_moments; j++ ) { H(j,k,g) = 0.0; } }

			for( i = 0; i < quad_order; i++ ) {
				if ( ordinates(i).get_cos() < 0 ) {
					start = num_cells-1;
					finish = -1;
					inc = -1;
				} else {
					start = 0;
					finish = num_cells;
					inc = 1;
				}
				alpha = 2.0*fabs( ordinates(i).get_cos() )/cell_width;
				phi_prev = 0.0;
				for( k = start; k != finish; k += inc ) {
    				total_source = inv_legendre(0,i)*(source(0,k,g)+collapsed_source(0,k));
    				for( j = 1; j < num_moments; j++ ) { total_source += inv_legendre(j,i)*(source(j,k,g)+collapsed_source(j,k)); }
        			phi = (2.0*total_source + (alpha - mat(k)->XsecR(g,1))*phi_prev)/( alpha + mat(k)->XsecR(g,1));
					
					for( j = 0; j < num_moments; j++ ) { H(j,k,g) += 0.5*moment_matrix(j,i)*(phi+phi_prev); }
					phi_prev = phi;
				}  
    		}
		}
		//Check convergence criteria
		if ( p > 0 ) {	// Check convergence criteria, Max Group L1 Norm sum over all grid points
			outer_error = 0.0;
			for( g = low_group; g < num_groups; g++  ) {
				temp_error = 0.0;
				for( i = 0; i < num_cells; i++ ) { 
					temp_error += fabs( 1.0 - H(0,i,g)/H_old(i,g) ); 
				}
				outer_error = max( outer_error, temp_error );
			}
			outer_error = outer_error*cell_width;
			outer_spect_rad_est = outer_error/old_outer_error;
		} else {
			outer_error = 1.0;
			outer_spect_rad_est = 1.0;
		}

   		num_outer_it = p+1;	// KEEP THE NUMBER OF ITERATIONS PER GROUP 
        cout 	<< "%|PN-MOD--| Outer It: " << num_outer_it << " complete. Error: " << outer_error << " Est. Spec. Rad: " << outer_spect_rad_est << endl;
        
		if ( outer_error <= epsilon_outer || p == num_mod_outer_it-1 ) {
        	cout << "%|PN-MOD--| Outer it. converged after " << num_outer_it << endl;
			break;
		} else {
			old_outer_error = outer_error;
			for( j = low_group; j < num_groups; j++ ) {
				for( i = 0; i < num_cells; i++ ) {
					H_old(i,j) = H(0,i,j);
				}
			}
		}
	}
    ordinates.dealloc();
    inv_legendre.dealloc();
    moment_matrix.dealloc();
	collapsed_source.dealloc();
    cout << "%Source Modified" << endl;
}
