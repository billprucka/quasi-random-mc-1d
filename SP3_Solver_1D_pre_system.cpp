

#include <math.h>
class SP3_Problem_1D : public Transport_Problem_1D {
	public:
		SP3_Problem_1D();
		SP3_Problem_1D( const Transport_Problem_1D &the_problem ) : Transport_Problem_1D(the_problem) {}
		~SP3_Problem_1D();

		virtual void read_traits(istream &in);
		virtual void run_beam();
		virtual void run(); 
		virtual void print_solution( ostream &o );
		
	private:
		double 	calc_outer_error();
		void	init_systems();
		void 	alloc();
		double	calc_inner_error();
		void	modify_source();
		
		double	r_bc[3], l_bc[3];
      	double	epsilon_outer, outer_error, old_outer_error;
      	double	outer_spec_radius, outer_spect_rad_est;
      	long	max_outer_it, num_outer_it;

		Array<3,double> 			edge_psi, old_outer_edge_psi;
		Array<2,double>				new_edge_psi;
		Array<2,double>				old_edge_psi;
        Array<1,double>  			inner_spec_radius, inner_spec_radius_est, inner_factor;
        Array<1,double>				inner_error;
        Array<1,long>				num_inner_it;
        double						epsilon_inner, old_inner_error;
        long 						max_inner_it;
		long						source_model;
		long						mod_type;
		long						quad_order;
		Array<2,Diffusion_EQ_1D>	systems;
		Array<1,double> 			solution;
		Array<3,double>				fixed_source;
		Array<2,double>				total_source;
		Array<3,double>				H;
};

enum SP3SourceModel { SP3_ISO, SP3_ANISO, SP3_MOD_ISO };

SP3_Problem_1D::SP3_Problem_1D() {}
SP3_Problem_1D::~SP3_Problem_1D() {}

void SP3_Problem_1D::read_traits(istream &in) {
	in >> source_model >> mod_type >> max_inner_it >> epsilon_inner >> max_outer_it >> epsilon_outer >> quad_order >> base_label;
	set_labels();
	alloc();
	init_systems();
}

void SP3_Problem_1D::alloc() {
	systems.alloc(2,num_groups);
    
    inner_spec_radius.alloc(num_groups);
    inner_spec_radius_est.alloc(num_groups);
    inner_factor.alloc(num_groups);
    inner_error.alloc(num_groups);
    num_inner_it.alloc(num_groups);
	
//Internal Mesh Storage. Edge valued.
	old_outer_edge_psi.alloc( num_cells+1, num_groups, 2 );
	edge_psi.alloc( num_cells+1, num_groups, 2 );

	solution.alloc(num_cells+1);
	new_edge_psi.alloc(num_cells+1,2);
	old_edge_psi.alloc(num_cells+1,2);

	fixed_source.alloc(num_cells,2,2);
	total_source.alloc(num_cells,2);
	fixed_source = 0.0;
	total_source = 0.0;

	psi = 0.0;
	source = 0.0;
	old_outer_edge_psi = 0.0;
	old_edge_psi = 0.0;
	edge_psi = 0.0;
	psi_zero = 0.0;
	source = 0.0;
}
void SP3_Problem_1D::modify_source() {
	long p, g, i, j, k;
	double total_source;
    double alpha, phi, phi_prev;
    long start, finish, inc;
	long low_group, high_group;
    double *moments;
	double temp_error;
	
	Array<1,Ordinate_1D> ordinates;
	Array<2,double> inv_legendre, moment_matrix;
	Array<2,double> collapsed_source;
	Array<2,double> H_old;

    ordinates.alloc(quad_order);
    inv_legendre.alloc(num_moments, quad_order);
    moment_matrix.alloc(num_moments, quad_order);
 	collapsed_source.alloc(num_moments,num_cells);
	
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
        cout 	<< "%|SP3-MOD--| Outer It: " << num_outer_it << " complete. Error: " << outer_error << " Est. Spec. Rad: " << outer_spect_rad_est << endl;
        
		if ( outer_error <= epsilon_outer || p == num_mod_outer_it-1 ) {
        	cout << "%|SP3-MOD--| Outer it. converged after " << num_outer_it << endl;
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
void SP3_Problem_1D::print_solution( ostream &o ) { o << psi; }
void SP3_Problem_1D::run_beam() {
	build_beam_source();
    run();
    add_uncollided_flux();
}

void SP3_Problem_1D::run() {
	long i, k, g, p, n, low_group, high_group;
	
	old_outer_edge_psi = 0.0;
	if( source_model == SP3_MOD_ISO ) { modify_source(); }
	if ( num_groups == 1 ) { max_outer_it = 1; }
	for( p = 0; p < max_outer_it; p++ ) {	// Outer Iteration
		if ( p == 0 ) {	low_group = 0; } else { low_group = num_groups - num_upscatter; }
		for( g = low_group; g < num_groups; g++  ) {
			if ( g < num_groups - num_upscatter ) { high_group = g; } else { high_group = num_groups; }	//DWN only or DWN+UP scat.
			fixed_source = 0.0;
//EQUATION 1//
   			for( k = 0; k < high_group; k++ ) {
   				if ( k != g ) {
					for( i = 0; i < num_cells; i++ ) {
            			fixed_source(i,0,0) += ( mat(i)->XsecS(k,g,0)*0.5*(edge_psi(i,k,0) + edge_psi(i+1,k,0))
												 -mat(i)->XsecS(k,g,0)*(edge_psi(i,k,1) + edge_psi(i+1,k,1)) );	// 2.0(coef) *0.5 (avg)
        			}
					if( source_model == SP3_MOD_ISO ) {
						if ( mod_type == FULL ) {
							for( i = 0; i < num_cells; i++ ) { fixed_source(i,0,0) += (mat(i)->XsecS(k,g,0) - mat(i)->XsecS(k,g,1))*H(0,i,k); }
						} else {
							for( i = 0; i < num_cells; i++ ) { fixed_source(i,0,0) += mat(i)->XsecS(k,g,0)*H(0,i,k); }
						}
        			}
        		}
   			}
			
			if( source_model == SP3_MOD_ISO ) {
				for( i = 0; i < num_cells; i++ ) { fixed_source(i,0,0) += (mat(i)->XsecS(g,g,0) - mat(i)->XsecS(g,g,1))*H(0,i,g); }
			} else {
				for( i = 0; i < num_cells; i++ ) { fixed_source(i,0,0) += source(0,i,g); }
    			if ( source_model == SP3_ANISO ) {	// Add in isotropic term
					for( i = 0; i < num_cells; i++ ) { fixed_source(i,1,0) += -3.0*mat(i)->D(g)*source(1,i,g); }
    			}
			}

 //EQUATION 2//
   			for( k = 0; k < high_group; k++ ) {
   				if ( k != g ) {
					for( i = 0; i < num_cells; i++ ) {
            			fixed_source(i,0,1) += -2.0/5.0*mat(i)->XsecS(k,g,0)*0.5*(edge_psi(i,k,0)-2.0*edge_psi(i,k,1) + edge_psi(i+1,k,0)-2.0*edge_psi(i+1,k,1))
												+ mat(i)->XsecS(k,g,2)*0.5*(edge_psi(i,k,1) + edge_psi(i+1,k,1));
        			}
					if( source_model == SP3_MOD_ISO ) {
						if ( mod_type == FULL ) {
							for( i = 0; i < num_cells; i++ ) { fixed_source(i,0,1) += -2.0/5.0*(mat(i)->XsecS(k,g,0) - mat(i)->XsecS(k,g,1))*H(0,i,k); }
						} else {
							for( i = 0; i < num_cells; i++ ) { fixed_source(i,0,1) += -2.0/5.0*mat(i)->XsecS(k,g,0)*H(0,i,k); }
						}
        			}
        		}
   			}
			if( source_model == SP3_MOD_ISO ) {
				for( i = 0; i < num_cells; i++ ) { fixed_source(i,0,1) += -2.0/5.0*(mat(i)->XsecS(g,g,0) - mat(i)->XsecS(g,g,1))*H(0,i,g); }
			} else {
				for( i = 0; i < num_cells; i++ ) { fixed_source(i,0,1) += -2.0/5.0*source(0,i,g); }
			}  		

    		for( k = 0; k < 2; k++ ) {
    			for( i = 0; i < num_cells+1; i++ ) {
    				old_edge_psi(i,k) = edge_psi(i,g,k);
    			}
    		}
 //BEGIN INNER ITERATIONS.
			for( n = 0; n < max_inner_it; n++ ) {
		//SOLVE EQ. 1
    			for( i = 0; i < num_cells; i++ ) {
					total_source(i,0) = fixed_source(i,0,0) + mat(i)->XsecR(g,0)*(old_edge_psi(i,1)+old_edge_psi(i+1,1));
    			}
				if ( source_model == SP3_ANISO ) {
					for( i = 0; i < num_cells; i++ ) { total_source(i,1) = fixed_source(i,1,0); }
				}
				l_bc[2] = 0.25*3.0/16.0*old_edge_psi(0,1);
				r_bc[2] = 0.25*3.0/16.0*old_edge_psi(num_cells,1);
				
    			systems(0,g).solve( l_bc[2], r_bc[2], total_source, solution );
				for( i = 0; i < num_cells+1; i++ ) { new_edge_psi(i,0) = solution(i); } //Transfer the changes EQ1.
			     		
    	//SOLVE EQ. 2
    			for( i = 0; i < num_cells; i++ ) {
					total_source(i,0) = fixed_source(i,0,1) + 2.0/5.0*mat(i)->XsecR(g,0)*0.5*(new_edge_psi(i,0)-2.0*old_edge_psi(i,1) + new_edge_psi(i+1,0)-2.0*old_edge_psi(i+1,1));
    			}
				l_bc[2] = 0.25*3.0/80.0*new_edge_psi(0,0);
				r_bc[2] = 0.25*3.0/80.0*new_edge_psi(num_cells,0);

				systems(1,g).solve( l_bc[2], r_bc[2], total_source, solution );
				for( i = 0; i < num_cells+1; i++ ) { new_edge_psi(i,1) = solution(i); } //Transfer the changes EQ2. 
			
		//Check for inner convergence.
				if ( n > 0 ) {	// Check convergence criteria, Max Group L1 Norm sum over all grid points
					inner_error(g) = calc_inner_error();
					inner_spec_radius_est(g) = inner_error(g)/old_inner_error;
				} else {
					inner_error(g) = 1.0;
					inner_spec_radius_est(g) = 1.0;
				}
			
   				num_inner_it(g) = n+1;	// KEEP THE NUMBER OF ITERATIONS PER GROUP 
        
				if ( inner_error(g) <= epsilon_inner || num_inner_it(g) == max_inner_it ) {
					if ( pid == 0 ) {
						if ( num_inner_it(g) == max_inner_it ) {	// Possible Failure to converge
                			cout << "%SP3--|Group " << g << " failed to converge after " << num_inner_it(g) << " its." 
                        		<< " Scaled It. Error: " << inner_error(g) << " eps: " << epsilon_inner
                            	<< " Spec. Rad: " << inner_spec_radius_est(g)  << endl;
						} else {
                			cout << "%SP3--|Group " << g << " converged in " << num_inner_it(g) << " its." 
                        		<< " Scaled It. Error: " << inner_error(g) << " eps: " << epsilon_inner
                           		<< " Spec. Rad: " << inner_spec_radius_est(g) << endl;                  
						}
        				for( k = 0; k < 2; k++ ) {
        					for( i = 0; i < num_cells+1; i++ ) {
        						edge_psi(i,g,k) = new_edge_psi(i,k);
        					}
        				}
					}
					break;
				} else {
					old_inner_error = inner_error(g);
					for( i = 0; i < new_edge_psi.size(); i++ ) { old_edge_psi(i) = new_edge_psi(i); }
				}
			}
		}

		if ( p > 0 ) {	// Check convergence criteria, Max Group L1 Norm sum over all grid points
			outer_error = calc_outer_error();
			outer_spect_rad_est = outer_error/old_outer_error;
		} else {
			outer_error = 1.0;
			outer_spect_rad_est = 1.0;
		}

   		num_outer_it = p+1;	// KEEP THE NUMBER OF ITERATIONS PER GROUP 
        cout 	<< "%|SP3--| Outer It: " << num_outer_it << " complete. Error: " << outer_error << " Est. Spec. Rad: " << outer_spect_rad_est << endl;
        
		if ( outer_error <= epsilon_outer ) {
        	cout << "%|SP3--| Outer it. converged after " << num_outer_it << endl;
			break;
		} else {
			old_outer_error = outer_error;
			for( i = 0; i < edge_psi.size(); i++ ) { old_outer_edge_psi(i) = edge_psi(i); }
		}
	}
	for( g = 0; g < num_groups; g++ ) {	// Transfer back to cell centered vals.
		for( i = 0; i < num_cells; i++ ) {
			psi(0,i,g) = 0.5*( edge_psi(i,g,0) - 2.0*edge_psi(i,g,1) + edge_psi(i+1,g,0) - 2.0*edge_psi(i+1,g,1) );	
		}
	}
	
	if ( source_model == SP3_MOD_ISO ) {
		for( g = 0; g < num_groups; g++ ) {	// Add in correction term.
			for( i = 0; i < num_cells; i++ ) {
				psi(0,i,g) += H(0,i,g);	
			}
		}
	}
}

double SP3_Problem_1D::calc_inner_error() {	//currently use L1 relative error estimate of the scalar flu
	double answer = 0.0;
	double i;
	
	for( i = 0; i < num_cells; i++ ) { answer += fabs( 1.0 - new_edge_psi(i,0)/old_edge_psi(i,0) ); }
	return (answer*cell_width);
}

double SP3_Problem_1D::calc_outer_error() {	//currently use L1 relative error estimate of the scalar flux
	double temp_error = 0.0, error = 0.0;
	double i, g;
	
	for( g = num_groups - num_upscatter; g < num_groups; g++  ) {
		temp_error = 0.0;
		for( i = 0; i < num_cells+1; i++ ) { 
			temp_error += fabs( 1.0 - edge_psi(i,g,0)/old_outer_edge_psi(i,g,0) ); 
		}
		error = max( error, temp_error );
	}
	return (error*cell_width);
}

void SP3_Problem_1D::init_systems() {
	long g, i, j;
	Array<1,double> D, XsecR;

	D.alloc(num_cells);
	XsecR.alloc(num_cells);
  	for( g = 0; g < num_groups; g++ ) {
		for( j = 0; j < 2; j++ ) {
			for( i = 0; i < num_cells; i++ ) {
				D(i) = mat(i)->D(g,j);
				XsecR(i) = mat(i)->XsecR(g,2*j);
			}
			l_bc[0] = -0.5*D(0);
			r_bc[0] = 0.5*D(num_cells-1); 
			if ( j == 0 ) {
				l_bc[1] = 0.25;
				r_bc[1] = 0.25;
			} else {
				l_bc[1] = 21.0/80.0;
				r_bc[1] = 21.0/80.0;
			}
			systems(j,g).define_problem( num_cells, cell_width, source_model, l_bc, r_bc, D, XsecR );
  		}
	}
	D.dealloc();
	XsecR.dealloc();
}