#include <math.h>
class SN_Problem_1D : public Transport_Problem_1D {
	public:
		SN_Problem_1D();
		SN_Problem_1D( const Transport_Problem_1D &the_problem ) : Transport_Problem_1D(the_problem) {}
		~SN_Problem_1D();
		
		virtual void read_traits( istream &in );
		virtual void run_beam();
		virtual void run(); 
		virtual void print_solution( ostream &o );

	private:
		double 	calc_inner_error();
		double 	calc_outer_error();
		void 	alloc();
		void 	converge_inner_group( long g );
		void	sweep( long g, long ord_num );
		void	init_dsa();
		void	dsa_inner_accel( long g );
		void	init_quadrature();
		
		Array<3,double>			edge_flux;
		Array<2,double>			fixed_source;
		Array<2,double>			psi_new;
		Array<2,double>			psi_parallel;
		Array<2,double>			psi_old;
		Array<1,Ordinate_1D>	ordinates;
		double					sph_hrm_const[10];
		long					num_ordinates;
		long					start_ord, end_ord;
		long					ordinates_per_octant;
		long					quad_order;
        Array<1,double>  		inner_spec_radius, inner_spec_radius_est, inner_factor;
        Array<1,double>			it_error;
        Array<1,long>			num_inner_it;
        double					old_it_error;
        long 					max_inner_it;
        double					epsilon_inner;
    	Array<2,double> 		moment_matrix;
        Array<2,double> 		inv_legendre;
      	
      	//Upscattering Variables
      	double					epsilon_outer, outer_error, old_outer_error;
      	double					outer_spec_radius, outer_spect_rad_est;
      	long					max_outer_it, num_outer_it;
		Array<2,double>			psi_outer_old;
		
		bool use_dsa, use_tgu;		//
		double dsa_gamma;			// Half sum of mu*weight (approx 0.5)
		Array<1,double> correction;   // Correction to be applied to the angular flux
		Array<1,double> main_diag;   
		Array<1,double> upper_diag;   
		Array<1,double> lower_diag;    
		Array<1,double> right_vector;  // Right Vector of the correction matrix system 
		Array<1,Tri_Diag_System>	systems;
};

SN_Problem_1D::SN_Problem_1D() {}
SN_Problem_1D::~SN_Problem_1D() {}

void SN_Problem_1D::read_traits( istream &in ) {
	long i, g;	
	long dsa, tgu;


	in >> quad_order >> max_inner_it >> epsilon_inner >> dsa >> max_outer_it >> epsilon_outer >> tgu >> base_label;
	cout << "%SN_TRAITS: quad_order = " << quad_order << " dsa = " << dsa << endl;
	if ( dsa ) { use_dsa = true; } else { use_dsa = false; }
	if ( tgu ) { use_tgu = true; } else { use_tgu = false; }

    init_quadrature();
    alloc();
	set_labels();

    inner_spec_radius = 0.0;
	cout << "%num_groups: " << num_groups << endl;
	cout << "%num_materials: " << num_materials << endl;
    for( g = 0; g < num_groups; g++ ) {
    	for( i = 0; i < num_materials; i++ ) {
			cout << "%spec rad: " << inner_spec_radius(g) << " sratio: " << materials(i).scatter_ratio(g) << endl;
    		inner_spec_radius(g) = max( inner_spec_radius(g), materials(i).scatter_ratio(g) );
    	}
		cout << "%final spec rad: " << inner_spec_radius(g) << endl;
    	if ( use_dsa ) { inner_spec_radius(g) *= 0.2247; }
		cout << "%dsa final spec rad: " << inner_spec_radius(g) << endl;
		inner_factor(g) = inner_spec_radius(g)/(1.0-inner_spec_radius(g));
		cout << "%inner_factor: " << inner_factor(g) << endl;
    }
    if ( use_dsa ) { init_dsa(); }
}
void SN_Problem_1D::print_solution( ostream &o ) { o << psi; }

void SN_Problem_1D::alloc() {
	psi_new.alloc( num_moments, num_cells);
	psi_old.alloc( num_moments, num_cells);
	fixed_source.alloc( num_moments, num_cells);
	psi_outer_old.alloc(num_cells,num_groups);
	
	psi = 0.0;
	psi_zero = 0.0;
	source = 0.0;
	fixed_source = 0.0;
	psi_new = 0.0;
	psi_old = 0.0;
	psi_outer_old = 0.0;
         
	edge_flux.alloc( num_cells );
    inner_spec_radius.alloc(num_groups);
    inner_spec_radius_est.alloc(num_groups);
    inner_factor.alloc(num_groups);
    it_error.alloc(num_groups);
    num_inner_it.alloc(num_groups);
}

void SN_Problem_1D::init_quadrature() {
    long i, j;
    double *moments;			
	
	num_ordinates = quad_order;
    ordinates.alloc(num_ordinates);
    moment_matrix.alloc(num_moments, num_ordinates);
    inv_legendre.alloc( num_moments, num_ordinates);
       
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
}

void SN_Problem_1D::run_beam() {
	build_beam_source();
    run();
    add_uncollided_flux();
}

void SN_Problem_1D::run() {
	long i, j, k, g, p, low_group, high_group;

	for( p = 0; p < max_outer_it; p++ ) {
		if ( p == 0 ) {	low_group = 0; } else { low_group = num_groups - num_upscatter; }
		for( g = low_group; g < num_groups; g++  ) {
   			fixed_source = 0.0;
   			psi_old = 0.0;
			if ( g < num_groups - num_upscatter ) { high_group = g; } else { high_group = num_groups; }	//DWN only or DWN+UP scat.
   			for( k = 0; k < high_group; k++ ) {
   				if ( k != g ) {
					for( j = 0; j < num_cells; j++ ) {
        				for( i = 0; i < num_moments; i++ ) {
            				fixed_source(i,j) += mat(j)->XsecS(k,g,i)*psi(i,j,k);
            			}
        			}
        		}
   			}
    		for( j = 0; j < num_cells; j++ ) {
				for( i = 0; i < num_moments; i++ ) {
					fixed_source(i,j) += source(i,j,g);
				}
    		}
			converge_inner_group(g);
		}

		if ( p > 0 ) {	// Check convergence criteria, Max Group L1 Norm sum over all grid points
			outer_error = calc_outer_error();
			outer_spect_rad_est = outer_error/old_outer_error;
		} else {
			outer_error = 1.0;
			outer_spect_rad_est = 1.0;
		}

   		num_outer_it = p;	// KEEP THE NUMBER OF ITERATIONS PER GROUP 
        
        if ( pid == 0 ) {
        	cout << "%PID: " << pid << " |Outer It: " << num_outer_it << " complete. Error: " 
        		<< outer_error << " Est. Spec. Rad: " << outer_spect_rad_est << endl;
        }
        
		if ( outer_error <= epsilon_outer ) {
		    if ( pid == 0 ) {
        		cout << "%PID: " << pid << " |Outer it. converged after " << num_outer_it << endl;
        	}
			return;
		} else {
			old_outer_error = outer_error;
			for( g = num_groups - num_upscatter; g < num_groups; g++  ) {
				for( i = 0; i < num_cells; i++ ) {
					psi_outer_old( i, g ) = psi( 0, i, g );
				}
			}
		}
	}
}

void SN_Problem_1D::converge_inner_group( long g ) {
	long n, i;
	long pos_1d;
		
    for( n = 0; n < max_inner_it; n++ ) {
		psi_new = 0.0;
		for( i = 0; i < num_ordinates; i++ ) {
    		sweep(g,i);
    	}
			
		if ( use_dsa ) { dsa_inner_accel(g); }
		if ( n > 0 ) {
			it_error(g) = inner_factor(g)*calc_inner_error();	//currently uses l1 error convergence.
			inner_spec_radius_est(g) = it_error(g)/old_it_error;
		} else {
			it_error(g) = inner_factor(g);
			inner_spec_radius_est(g) = 1.0;
		}
					
		if ( it_error(g) <= epsilon_inner || n == (max_inner_it-1) ) {
			num_inner_it(g) = n+1;
			if ( pid == 0 ) {
				if ( n == max_inner_it-1 ) {	// Possible Failure to converge
                		cout << "%Group " << g << " failed to converge after " << num_inner_it(g) << " its." 
                        	<< " Scaled It. Error: " << it_error(g) << " eps: " << epsilon_inner
                            << " Spec. Rad (EST,THEORY): (" << inner_spec_radius_est(g) << "," << inner_spec_radius(g) << ")" << endl;
				} else {
                		cout << "%Group " << g << " converged in " << num_inner_it(g) << " its." 
                        	<< " Scaled It. Error: " << it_error(g) << " eps: " << epsilon_inner
                            << " Spec. Rad (EST,THEORY): (" << inner_spec_radius_est(g) << "," << inner_spec_radius(g) << ")" << endl;                  
				}
			}
			pos_1d = psi.pos_1d(0,0,g); // Use row major nature of storage to speed up this copy.
			for( i = 0; i < psi_new.size(); i++ ) { psi(pos_1d + i) = psi_new(i); }
			break;
		} else {
			for( i = 0; i < psi_new.size(); i++ ) { psi_old(i) = psi_new(i); }
			old_it_error = it_error(g);
		}
	}
}
void SN_Problem_1D::sweep( long g, long ord_num ) {
	double total_source;
    long i, j;
    double alpha, phi, phi_prev;
    long start, finish, inc;
    
	if ( ordinates(ord_num).get_cos() < 0 ) {
		start = num_cells-1;
		finish = -1;
		inc = -1;
	} else {
		start = 0;
		finish = num_cells;
		inc = 1;
	}
	alpha = 2.0*fabs(ordinates(ord_num).get_cos())/cell_width;
	phi_prev = 0.0;
	for( i = start; i != finish; i += inc ) {
    	total_source = 0.0;
    	for( j = 0; j < num_moments; j++ ) {
			total_source += inv_legendre(j,ord_num)*( fixed_source(j,i) + mat(i)->XsecS(g,g,j)*psi_old(j,i) );
		}
        phi = (2.0*total_source + (alpha - mat(i)->XsecT(g))*phi_prev)/( alpha + mat(i)->XsecT(g));

		for( j = 0; j < num_moments; j++ ) { psi_new(j,i) += 0.5*moment_matrix(j,ord_num)*(phi+phi_prev); }
		phi_prev = phi;
	}         
}

double SN_Problem_1D::calc_inner_error() {	//currently use L1 relative error estimate of the scalar flu
	double answer = 0.0;
	double i;
	
	for( i = 0; i < num_cells; i++ ) { answer += fabs( 1.0 - psi_new(0,i)/psi_old(0,i) ); }
	return (answer*cell_width);
}

double SN_Problem_1D::calc_outer_error() {	//currently use L1 relative error estimate of the scalar flu
	double temp_error = 0.0;
	double error = 0.0;
	double i, g;
	
	for( g = num_groups - num_upscatter; g < num_groups; g++  ) {
		temp_error = 0.0;
		for( i = 0; i < num_cells; i++ ) { 
			temp_error += fabs( 1.0 - psi(0,i,g)/psi_outer_old(i,g) ); 
		}
		error = max( error, temp_error );
	}
	return (error*cell_width);
}

void SN_Problem_1D::init_dsa() {
	long i, j;
	
	dsa_gamma = 0.0;
	for( i = quad_order/2; i < quad_order; i++ ) {
		dsa_gamma += ordinates(i).get_cos()*ordinates(i).get_weight();
	}
	main_diag.alloc(num_cells+1);
	main_diag.setLabel("dsa_main_diag");
	lower_diag.alloc(num_cells);
	lower_diag.setLabel("dsa_lower_diag");
	upper_diag.alloc(num_cells);
	upper_diag.setLabel("dsa_upper_diag");
	correction.alloc(num_cells+1);
	correction.setLabel("dsa_correction");
	right_vector.alloc(num_cells+1);
	right_vector.setLabel("dsa_right_vector");
	systems.alloc(num_groups);
	
  	for( i = 0; i < num_groups; i++ ) {
     	// Handle left boundary conditions ( Cell widths to 0 )
     	main_diag(0) = dsa_gamma + mat(0)->D(i)/cell_width + cell_width*mat(0)->XsecR(i)/4.0;
     	upper_diag(0) = cell_width*mat(0)->XsecR(i)/4.0 - mat(0)->D(i)/cell_width;

     	// Handle Interior points
     	for( j = 1; j < num_cells; j++ ) {
        	main_diag(j) = mat(j)->D(i)/cell_width + cell_width*mat(j)->XsecR(i)/4.0 + mat(j-1)->D(i)/cell_width + cell_width*mat(j-1)->XsecR(i)/4.0;
        	upper_diag(j) = -mat(j)->D(i)/cell_width + cell_width*mat(j)->XsecR(i)/4.0;
        	lower_diag(j-1) = -mat(j-1)->D(i)/cell_width + cell_width*mat(j-1)->XsecR(i)/4.0;
		}

     	// Handle Right boundary conditions ( Cell widths to num_cells-1 )
     	main_diag(num_cells) = dsa_gamma + mat(num_cells-1)->D(i)/cell_width + cell_width*mat(num_cells-1)->XsecR(i)/4.0;
     	lower_diag(num_cells-1) = cell_width*mat(num_cells-1)->XsecR(i)/4.0 - mat(num_cells-1)->D(i)/cell_width;

		systems(i).alloc_matrix(num_cells+1);
		systems(i).set_matrix( lower_diag, main_diag, upper_diag );
  	}
}

void SN_Problem_1D::dsa_inner_accel( long g ) {
	long i;
      
	// NEED TO BUILD Q
	right_vector(0) = cell_width/2.0*mat(0)->XsecS(g,g,0)*( psi_new(0,0) - psi_old(0,0) );
	right_vector(num_cells) = cell_width/2.0*mat(num_cells-1)->XsecS(g,g,0)*( psi_new(0,num_cells-1) - psi_old(0,num_cells-1) );

	for( i = 1; i < num_cells; i++ ) {
		right_vector(i) =  cell_width/2.0*mat(i)->XsecS(g,g,0)*( psi_new(0,i) - psi_old(0,i) ) 
			+ cell_width/2.0*mat(i-1)->XsecS(g,g,0)*( psi_new(0,i-1) - psi_old(0,i-1) );
	}

    systems(g).solve_system( right_vector, correction );    // SOLVE TRIDIAGSYTEM FOR F

	// NEED TO UPDATE ScalarFlux
	for( i = 0; i < num_cells; i++ ) { psi_new(0,i) = psi_new(0,i) + 0.5*(correction(i+1) + correction(i)); }
}