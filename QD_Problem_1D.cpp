#include <math.h>
enum QD_SourceModel { QD_ISO, QD_ANISO, QD_MOD_ISO };
 
class QD_Problem_1D : public Transport_Problem_1D {
	public:
		Array<2,double>			E;
				        
		QD_Problem_1D();
		QD_Problem_1D( const Transport_Problem_1D &the_problem ) : Transport_Problem_1D( the_problem ) {}
		//QD_Problem_1D( long Ngroups, long Nthermal, long NReg, long NMat, double t_width, long n_cells, double m_origin ) 
		//	: Transport_Problem_1D( Ngroups, Nthermal, NReg, NMat, t_width, n_cells, m_origin ) {}
		~QD_Problem_1D();

		void modify_source();
		void set_traits( int source_mod, long max_out_it, double out_eps, long q_order );
		void set_source( Array<3,double> &source );
		void build_ed_factor( Array<3,double> &ang_flux_est );
		void run_beam();
		void run(); 
		
	private:
		double 	calc_outer_error();
		void	init_systems();
		void 	alloc();
		
      	double						epsilon_outer, outer_error, old_outer_error;
      	double						outer_spec_radius, outer_spect_rad_est;
      	long						max_outer_it, num_outer_it;
		int							source_model;
		long 						quad_order, exp_order;
		Array<1,double> 			psi_new, collapsed_source;
		Array<2,double> 			edge_psi, old_edge_psi;
		Array<1,double> 			main_diag;   
		Array<1,double> 			upper_diag;   
		Array<1,double> 			lower_diag;
		Array<1,Tri_Diag_System>	systems;
		Array<2,double>				H;
};

QD_Problem_1D::QD_Problem_1D() {}
QD_Problem_1D::~QD_Problem_1D() {}

void QD_Problem_1D::set_traits( int source_mod, long max_out_it, double out_eps, long q_order ) {
	quad_order = q_order;
	source_model = source_mod;
    max_outer_it = max_out_it;
    epsilon_outer = out_eps;
    
	alloc();
}

void QD_Problem_1D::alloc() {
	main_diag.alloc(num_cells+1);
	main_diag.setLabel("main_diag");
	lower_diag.alloc(num_cells);
	lower_diag.setLabel("lower_diag");
	upper_diag.alloc(num_cells);
	upper_diag.setLabel("upper_diag");
	systems.alloc(num_groups);
	E.alloc( num_cells, num_groups);
	E.setLabel("eddington_factor");
	
//Internal Mesh Storage. Edge valued.
	old_edge_psi.alloc( num_cells+1, num_groups );
	edge_psi.alloc( num_cells+1, num_groups );
	psi_new.alloc(num_cells+1);
	collapsed_source.alloc( num_cells+1 );

//Initialize all the psi etc...
	E = 1.0;		//Standard Diffusion Equation.
	psi = 0.0;
	source = 0.0;
	old_edge_psi = 0.0;
	edge_psi = 0.0;
	psi_new = 0.0;
	collapsed_source = 0.0;
	psi_zero = 0.0;
	source = 0.0;
}

void QD_Problem_1D::set_source( Array<3,double> &src ) {
	long i;
	for( i = 0; i < src.size(); i++ ) { source(i) = src(i); }
	if( source_model == QD_MOD_ISO ) { modify_source(); }
}

void QD_Problem_1D::build_ed_factor( Array<3,double> &ang_flux_est ) {
	long i,g;
	
	for( g = 0; g < num_groups; g++ ) {
		for( i = 0; i < num_cells; i++ ) {
			if ( ang_flux_est(0,i,g) > 0 ) {	
				E(i,g) = 2.0*ang_flux_est(2,i,g)/ang_flux_est(0,i,g) + 1.0;
			} else {
				E(i,g) = 1.0;			
			}
		}
	}
	init_systems();
}

void QD_Problem_1D::modify_source() {
	long g, i, j, k;
	double total_source;
    double alpha, phi, phi_prev;
    long start, finish, inc;
    double weight;
    double *moments;			
	Array<1,Ordinate_1D> ordinates;
	Array<2,double>      inv_legendre;
	
	exp_order = source.size(0);
    ordinates.alloc(quad_order);
    inv_legendre.alloc( exp_order, quad_order);
       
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

	moments = new double[exp_order+1];
	for( i = 0; i < quad_order; i++ ) {
		ordinates(i).legendre( exp_order-1, moments );
		for( j = 0; j < exp_order; j++ ) {
			inv_legendre(j,i) = ( j + 0.5 )*moments[j];
		}      
	}
    delete[] moments;
            			
	H.alloc(num_cells,num_groups);
	H.setLabel("H");
	H = 0.0;
	for( g = 0; g < num_groups; g++ ) {
		for( i = 0; i < quad_order; i++ ) {
			weight = ordinates(i).get_weight();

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
    			total_source = 0.0;
    			for( j = 0; j < exp_order; j++ ) { total_source += inv_legendre(j,i)*source(j,k,g); }
        		phi = (2.0*total_source + (alpha - (materials(cell_comp(k)).XsecT(g) - materials(cell_comp(k)).XsecS(g,g,1)))*phi_prev)/( alpha + (materials(cell_comp(k)).XsecT(g) - materials(cell_comp(k)).XsecS(g,g,1)));
				H(k,g) += 0.5*weight*(phi+phi_prev);
				phi_prev = phi;
			}  
    	}
    }
    ordinates.dealloc();
    inv_legendre.dealloc();
}

void QD_Problem_1D::run_beam() {
	build_beam_source();
	if( source_model == QD_MOD_ISO ) { modify_source(); }
    run();
    add_uncollided_flux();
}

void QD_Problem_1D::run() {
	long i, k, g, p, low_group, high_group;
	for( p = 0; p < max_outer_it; p++ ) {
		if ( p == 0 ) {	low_group = 0; } else { low_group = num_groups - num_upscatter; }
		for( g = low_group; g < num_groups; g++  ) {
			collapsed_source = 0.0;
			if ( g < num_groups - num_upscatter ) { high_group = g; } else { high_group = num_groups; }	//DWN only or DWN+UP scat.
   			for( k = 0; k < high_group; k++ ) {
   				if ( k != g ) {
					for( i = 1; i < num_cells; i++ ) {
            			collapsed_source(i) += (0.5*cell_width*cell_width*( materials( cell_comp(i) ).XsecS(k,g,0) +
            				materials( cell_comp(i-1) ).XsecS(k,g,0))*edge_psi(i,k));
        			}
        			 if( source_model == QD_MOD_ISO ) {
						for( i = 1; i < num_cells; i++ ) {
            				collapsed_source(i) += (0.5*cell_width*cell_width*( materials( cell_comp(i) ).XsecS(k,g,0)*H(i,k) +
            					materials( cell_comp(i-1) ).XsecS(k,g,0)*H(i-1,k) ));
        				}
        			} 
        			/* if( source_model == QD_MOD_ISO ) {
						for( i = 1; i < num_cells; i++ ) {
            				collapsed_source(i) += (0.5*cell_width*cell_width*( (materials( cell_comp(i)).XsecS(k,g,0) - materials(cell_comp(i)).XsecS(k,g,1))*H(i,k) +
            					(materials(cell_comp(i-1)).XsecS(k,g,0) - materials(cell_comp(i-1)).XsecS(k,g,1))*H(i-1,k) ));
        				}
        			} */
        		}
   			}

   			if( source_model == QD_MOD_ISO ) {
				for( i = 1; i < num_cells; i++ ) {
            		collapsed_source(i) += (0.5*cell_width*cell_width*((materials( cell_comp(i)).XsecS(g,g,0) - materials(cell_comp(i)).XsecS(g,g,1))*H(i,g) +
            			(materials(cell_comp(i-1)).XsecS(g,g,0) - materials(cell_comp(i-1)).XsecS(g,g,1))*H(i-1,g) ));
        		} 
   			} else {
    			for( i = 1; i < num_cells; i++ ) {
					collapsed_source(i) += (0.5*cell_width*cell_width*(source(0,i,g) + source(0,i-1,g)));
    			}
    			if ( source_model == QD_ANISO ) {	// Add in isotropic term
    				for( i = 1; i < num_cells; i++ ) {
						collapsed_source(i) += (-3.0*cell_width*( materials(cell_comp(i)).D(g)*source(1,i,g) -
            					materials(cell_comp(i-1)).D(g)*source(1,i-1,g) ) );
    				}
    				collapsed_source(0) = -0.75*materials(cell_comp(0)).D(g)*source(1, 0, g)*cell_width;
					collapsed_source(num_cells) = 0.75*materials(cell_comp(num_cells-1)).D(g)*source(1, num_cells-1, g)*cell_width;
    			}
    		}

    		systems(g).solve_system( collapsed_source, psi_new );
			for( i = 0; i < num_cells+1; i++ ) { edge_psi(i,g) = psi_new(i); } 
		}

		if ( p > 0 ) {	// Check convergence criteria, Max Group L1 Norm sum over all grid points
			outer_error = calc_outer_error();
			outer_spect_rad_est = outer_error/old_outer_error;
		} else {
			outer_error = 1.0;
			outer_spect_rad_est = 1.0;
		}

   		num_outer_it = p+1;	// KEEP THE NUMBER OF ITERATIONS PER GROUP 
        
        if ( pid == 0 ) {
        	cout 	<< "%|QD--| Outer It: " << num_outer_it << " complete. Error: " 
        			<< outer_error << " Est. Spec. Rad: " << outer_spect_rad_est << endl;
        }
        
		if ( outer_error <= epsilon_outer || (p+1) == max_outer_it ) {
		    if ( pid == 0 ) {
        		cout << "%|QD--| Outer it. converged after " << num_outer_it << endl;
        	}
			break;
		} else {
			old_outer_error = outer_error;
			old_edge_psi = edge_psi;
		}
	}
	for( g = 0; g < num_groups; g++ ) {	// Transfer back to cell centered vals.
		for( i = 0; i < num_cells; i++ ) {
			psi(0,i,g) = 0.5*(edge_psi(i,g) + edge_psi(i+1,g));	
		}
	}
	if ( source_model == QD_MOD_ISO ) {
		for( g = 0; g < num_groups; g++ ) {	// Add in correction term.
			for( i = 0; i < num_cells; i++ ) {
				psi(0,i,g) += H(i,g);	
			}
		}
		cout << H;
	}
}

double QD_Problem_1D::calc_outer_error() {	//currently use L1 relative error estimate of the scalar flux
	double temp_error = 0.0, error = 0.0;
	double i, g;
	
	for( g = num_groups - num_upscatter; g < num_groups; g++  ) {
		temp_error = 0.0;
		for( i = 0; i < num_cells+1; i++ ) { 
			temp_error += fabs( 1.0 - edge_psi(i,g)/old_edge_psi(i,g) ); 
		}
		error = max( error, temp_error );
	}
	return (error*cell_width);
}

void QD_Problem_1D::init_systems() {
	long i, j;
  	for( i = 0; i < num_groups; i++ ) {
     	// Handle left boundary conditions ( Cell widths to 0 )
     	main_diag(0) = (0.25*cell_width + 0.5*materials(cell_comp(0)).D(i)*E(0,i));
     	upper_diag(0) = -0.5*materials(cell_comp(0)).D(i)*E(0,i);
     	
     	// Handle Interior points
     	for( j = 1; j < num_cells; j++ ) {
        	main_diag(j) = materials(cell_comp(j)).D(i)*E(j,i) + materials(cell_comp(j-1)).D(i)*E(j-1,i) 
        				+ 0.5*cell_width*cell_width*(materials(cell_comp(j)).XsecR(i) + materials(cell_comp(j-1)).XsecR(i));
        	upper_diag(j) = -materials( cell_comp(j) ).D(i)*E(j,i);
        	lower_diag(j-1) = -materials( cell_comp(j-1) ).D(i)*E(j-1,i);
		}
        
     	// Handle Right boundary conditions ( Cell widths to num_cells-1 )
     	main_diag(num_cells) = (0.25*cell_width + 0.5*materials(cell_comp(num_cells-1)).D(i)*E(num_cells-1,i));
     	lower_diag(num_cells-1) = -0.5*materials(cell_comp(num_cells-1)).D(i)*E(num_cells-1,i);
    	
		systems(i).alloc_matrix(num_cells+1);
		systems(i).set_matrix( lower_diag, main_diag, upper_diag);
  	}
}