class SN_Problem : public Transport_Problem {
	public:
		Array<5,double> 		psi;

		SN_Problem();
		~SN_Problem();

		void alloc();
		void set_traits( long q_order, long scat_order, long max_in_it, double in_eps, long in_type, long max_o_it, double o_eps, long o_type );
		void init_quadrature( long q_order );
		void run_beam();
		void set_source( Array<5,double> &src );
		void run();
		void sweep( long g, const Ordinate &ord );
		
	private:
		void init_parallel();
		double calc_inner_error();
		double calc_outer_error();
		double build_source( const Ordinate &ord, long i, long j, long k, long g );
		void update_psi( const Ordinate &ord, long i, long j, long k, double phi );
		void init_inner_iterations();
		void converge_inner_group(long g);
				
		Array<5,double>		source;
		Array<4,double>		edge_flux;
		Array<4,double>		fixed_source;
		Array<4,double>		psi_new;
		Array<4,double>		psi_parallel;
		Array<4,double>		psi_old;
		Array<1,Ordinate>	ordinates;
		Array<4,double>		psi_outer_old;

		double				sph_hrm_const[10];
		long				num_ordinates;
		long				start_ord, end_ord;
		long				ordinates_per_octant;
		long				quad_order;
        Array<1,double>  	inner_spec_radius, inner_spec_radius_est, inner_factor;
        Array<1,double>		it_error;
        Array<1,long>		num_inner_it;
        double				old_it_error;
        long 				max_inner_it;
        double				epsilon_inner;
		bool				use_dsa, use_tgu;
		double				epsilon_outer, outer_error, old_outer_error;
      	double				outer_spec_radius, outer_spec_rad_est;
      	long				max_outer_it, num_outer_it;
};

SN_Problem::SN_Problem() {}
SN_Problem::~SN_Problem() {}

void SN_Problem::init_parallel() {
	if( pid < num_ordinates%num_processors ) {
		start_ord = pid*(num_ordinates/num_processors + 1);
		end_ord = start_ord + (num_ordinates/num_processors + 1);
	} else {
		start_ord = num_ordinates%num_processors*(num_ordinates/num_processors + 1) +
				(pid - num_ordinates%num_processors)*num_ordinates/num_processors;
		end_ord = start_ord + (num_ordinates/num_processors);
	}
}

void SN_Problem::set_traits( long q_order, long scat_order, long max_in_it, double in_eps, long inner_type, long max_out_it, double out_eps, long outer_type ) {
	long i;
			
	max_inner_it = max_in_it;
	epsilon_inner = in_eps;
	if ( inner_type ) { use_dsa = true; }
	
    max_outer_it = max_out_it;
    epsilon_outer = out_eps;
	if ( outer_type ) { use_tgu = true; }

	scatter_order = scat_order;
	num_moments = 0;
    for( i = 0; i <= scatter_order; i++ ) { num_moments += (1 + 2*i); }
            
    init_quadrature(q_order);
    init_inner_iterations();
    alloc();
    
#ifdef RUN_PARALLEL
	init_parallel();
#else
	start_ord = 0; 
	end_ord = num_ordinates;
#endif

}
void SN_Problem::init_inner_iterations() {
	long i,g;
	
    inner_spec_radius.alloc(num_groups);
    inner_spec_radius_est.alloc(num_groups);
    inner_factor.alloc(num_groups);
    it_error.alloc(num_groups);
    num_inner_it.alloc(num_groups);
    
    inner_spec_radius = 0.0;
    for( g = 0; g < num_groups; g++ ) {
    	for( i = 0; i < num_materials; i++ ) {
    		inner_spec_radius(g) = max( inner_spec_radius(g), materials(i).scatter_ratio(g) );

    	}
		inner_factor(g) = inner_spec_radius(g)/(1.0-inner_spec_radius(g));
    }
}
    
void SN_Problem::alloc() {
	psi.alloc( num_moments, num_cells[0], num_cells[1], num_cells[2], num_groups );
	source.alloc( num_moments, num_cells[0], num_cells[1], num_cells[2], num_groups );
	psi_new.alloc( num_moments, num_cells[0], num_cells[1], num_cells[2] );
	psi_old.alloc( num_moments, num_cells[0], num_cells[1], num_cells[2] );
	fixed_source.alloc( num_moments, num_cells[0], num_cells[1], num_cells[2] );
	psi_outer_old.alloc( num_cells[0], num_cells[1], num_cells[2], num_groups );
	edge_flux.alloc( 3, num_cells[0], num_cells[1] );
			
#ifdef RUN_PARALLEL
	psi_parallel.alloc( num_moments, num_cells[0], num_cells[1], num_cells[2] );   
#endif
}

void SN_Problem::init_quadrature( long q_order ) {
	long i, j;
	double dirx, diry, dirz;
			
	quad_order = q_order;
	num_ordinates = quad_order*(quad_order+2);
	ordinates_per_octant = num_ordinates/8;
			
	ordinates.alloc(num_ordinates);
	sph_hrm_const[0] = 1.0/(4.0*PI);	// C_{0}^{0}
	sph_hrm_const[1] = 3.0/(4.0*PI); 	// C_{1}^{0}
	sph_hrm_const[2] = 3.0/(8.0*PI); 	// C_{1}^{1}
	sph_hrm_const[3] = 5.0/(4.0*PI); 	// C_{2}^{0}
	sph_hrm_const[4] = 15.0/(8.0*PI); 	// C_{2}^{1}
	sph_hrm_const[5] = 15.0/(32.0*PI); 	// C_{2}^{2}
	sph_hrm_const[6] = 7.0/(4.0*PI); 	// C_{3}^{0}
	sph_hrm_const[7] = 21.0/(64.0*PI); 	// C_{3}^{1}
	sph_hrm_const[8] = 105.0/(32.0*PI); // C_{3}^{2}
	sph_hrm_const[9] = 35.0/(64.0*PI);	// C_{3}^{3}

	// Inititialize direction cosines
	if ( quad_order == 2 ) {      		// 1 angle per octant
		ordinates( 0 ).init( 1.0/sqrt(3.0), 1.0/sqrt(3.0), 1.0/sqrt(3.0), 1.0 );
	} else if( quad_order == 4 ) {	  	// 3 angles per octant
		ordinates(0).init( 0.3500212, 0.3500212, 0.8688903, 1.0/3.0 );
		ordinates(1).init( 0.3500212, 0.8688903, 0.3500212, 1.0/3.0 );
		ordinates(2).init( 0.8688903, 0.3500212, 0.3500212, 1.0/3.0 ); 				
	} else if( quad_order == 8 ) {	  // 10 angles per octant
		// Levels 1,1,4
		ordinates(0).init( 0.2182179, 0.2182179, 0.7600210, 0.1209877);
		ordinates(1).init( 0.2182179, 0.7600210, 0.2182179, 0.1209877);
		ordinates(2).init( 0.7600210, 0.2182179, 0.2182179, 0.1209877);
            
		// Levels 1, 2, 3
		ordinates(3).init( 0.5773503, 0.7867958, 0.2182179, 0.0907407);
		ordinates(4).init( 0.7867958, 0.5773503, 0.2182179, 0.0907407);
		ordinates(5).init( 0.7867958, 0.2182179, 0.5773503, 0.0907407);
		ordinates(6).init( 0.5773503, 0.2182179, 0.7867958, 0.0907407);
		ordinates(7).init( 0.2182179, 0.7867958, 0.5773503, 0.0907407);
		ordinates(8).init( 0.2182179, 0.5773503, 0.7867958, 0.0907407);
		ordinates(9).init( 0.5773503, 0.5773503, 0.5773503, 0.0925926);
	}
	// 	Now initialize for all other octants
	dirx = 1.0; diry = 1.0; dirz = 1.0;
	for( i = 1; i < 8; i++ ) {
		if( i%2 ) { dirx *= -1.0;
		} else { diry *= -1.0; }
		if( i > 3 ) { dirz = -1.0; }

		for( j = 0; j < ordinates_per_octant; j++ ) {
			ordinates( i*ordinates_per_octant + j ).init( dirx*ordinates(j).getCosine(0), 
				diry*ordinates(j).getCosine(1), dirz*ordinates(j).getCosine(2), ordinates(j).getWeight() );
		}
	}
}
void SN_Problem::run_beam() {}
void SN_Problem::set_source( Array<5,double> &src ) { 
	for( long i = 0; i < src.size(); i++ ) { source(i) = src(i); }
}

void SN_Problem::run() {
	long i, j, k, m, n, p, g, r, low_group, high_group;
	long current_moment, pos_1d;

	for( r = 0; r < max_outer_it; r++ ) {
		if ( r == 0 ) {	low_group = 0; } else { low_group = num_groups - num_upscatter; }
		for( g = low_group; g < num_groups; g++  ) {
   			fixed_source = 0.0;
			if ( g < num_groups - num_upscatter ) { high_group = g; } else { high_group = num_groups; }	//DWN only or DWN+UP scat.
   			for( m = 0; m < high_group; m++ ) {
   				if ( m != g ) {
					for( k = 0; k < num_cells[2]; k++ ) {
						for( j = 0; j < num_cells[1]; j++ ) {
							for( i = 0; i < num_cells[0]; i++ ) {
                    			current_moment = 0; 
                        		for( n = 0; n <= scatter_order; n++ ) {
                        			for( p = 0; p < (1 + 2*n); p++ ) {
            							fixed_source(current_moment,i,j,k) += materials(cell_comp(i,j,k)).XsecS(m,g,n)*psi(current_moment,i,j,k,m);
            							current_moment++;
            						}
            					}
            				}
            			}
        			}
        		}
   			}
        	pos_1d = source.pos_1d(0,0,0,0,g); // Use row major nature of storage to speed up this copy.
			for( i = 0; i < fixed_source.size(); i++ ) { fixed_source(i) += source(pos_1d + i); }	
			converge_inner_group(g);
		}

		if ( r > 0 ) {	// Check convergence criteria, Max Group L1 Norm sum over all grid points
			outer_error = calc_outer_error();
			outer_spec_rad_est = outer_error/old_outer_error;
		} else {
			outer_error = 1.0;
			outer_spec_rad_est = 1.0;
		}

   		num_outer_it = r+1;	// KEEP THE NUMBER OF ITERATIONS PER GROUP 
        
        if ( pid == 0 ) {
        	cout << "%SN-->|Outer It: " << num_outer_it << " complete. Error: " 
        		<< outer_error << " Est. Spec. Rad: " << outer_spec_rad_est << endl;
        }
        
		if ( outer_error <= epsilon_outer || num_outer_it == max_outer_it ) {
			if ( pid == 0 ) {
				if ( num_outer_it == max_outer_it && outer_error > epsilon_outer ) {	// Possible Failure to converge
					cout 	<< "%SN-->|Outer It. failed to converge after " << num_outer_it << " its." 
                        	<< " it_error: " << outer_error << " eps: " << epsilon_outer
                            << " est_spec_rad: " << outer_spec_rad_est << endl;
				} else {
					cout 	<< "%SN-->|Outer It. converged after " << num_outer_it << " its." 
                        	<< " it_error: " << outer_error << " eps: " << epsilon_outer
                            << " est_spec_rad: " << outer_spec_rad_est << endl;                  
                }
			}
			return;
		} else {
			old_outer_error = outer_error;
			for( g = num_groups - num_upscatter; g < num_groups; g++  ) {
				for( k = 0; k < num_cells[2]; k++ ) {
					for( j = 0; j < num_cells[1]; j++ ) {
						for( i = 0; i < num_cells[0]; i++ ) {
							psi_outer_old( i, j, k, g ) = psi( 0, i, j, k, g );
						}
					}
				}
			}
		}
	}
}

void SN_Problem::converge_inner_group(long g) {
	long    i, n, p;
    long	pos_1d;
   
   	psi_old = 0.0;
   	
	for( n = 0; n < max_inner_it; n++ ) {
#ifdef RUN_PARALLEL
		psi_parallel = 0.0;
#else
		psi_new = 0.0;
#endif
		for( p = start_ord; p < end_ord; p++ ) {
			sweep(g,ordinates(p));
		}
#ifdef RUN_PARALLEL
		MPI_Allreduce( psi_parallel.ar_data, psi_new.ar_data, psi_new.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD );
#endif
		if ( n > 0 ) {
			it_error(g) = inner_factor(g)*calc_inner_error();	//currently uses l1 error convergence.
			inner_spec_radius_est(g) = it_error(g)/old_it_error;
		} else {
			it_error(g) = 1.0;
			inner_spec_radius_est(g) = 1.0;
		}
					
		if ( it_error(g) <= epsilon_inner || n == (max_inner_it-1) ) {
			num_inner_it(g) = n+1;
			if ( pid == 0 ) {
				if ( n == max_inner_it-1 ) {	// Possible Failure to converge
					cout 	<< "%SN-->|Group " << g << " failed to converge after " << n+1 << " its." 
                        	<< " it_error: " << it_error(g) << " eps: " << epsilon_inner
                            << " Spec. Rad (EST,THEORY): (" << inner_spec_radius_est(g) << "," << inner_spec_radius(g) << ")" << endl;
				} else {
                	cout 	<< "%SN-->|Group " << g << " converged in " << n+1 << " its." 
                        	<< " it_error: " << it_error(g) << " eps: " << epsilon_inner
                            << " Spec. Rad (EST,THEORY): (" << inner_spec_radius_est(g) << "," << inner_spec_radius(g) << ")" << endl;                 
                }
			}
            pos_1d = psi.pos_1d(0,0,0,0,g); // Use row major nature of storage to speed up this copy.
			for( i = 0; i < psi_new.size(); i++ ) { psi(pos_1d + i) = psi_new(i); }
			break;
		} else {
			for( i = 0; i < psi_new.size(); i++ ) { psi_old(i) = psi_new(i); };
			old_it_error = it_error(g);
		}
	}
}
void SN_Problem::sweep( long g, const Ordinate &ord ) {
	long i,j,k;
	long start[3], finish[3], inc[3];
	double alpha[3], alpha_sum = 0.0, phi;

	for( i = 0; i < 3; i++ ) {	// Loop over x,y,z
		if ( ord.getCosine(i) < 0 ) {
			start[i] = num_cells[i]-1;
			finish[i] = -1;
			inc[i] = -1;
		} else {
			start[i] = 0;
			finish[i] = num_cells[i];
			inc[i] = 1;
		}
		alpha[i] = 2.0*fabs(ord.getCosine(i))/cell_width[i];
		alpha_sum += alpha[i];
	}
	
	edge_flux = 0.0;	// Initialize Edge Fluxes to Zero, (VACUUM BC)
	for( k = start[2]; k != finish[2]; k += inc[2] ) {
		for( j = start[1]; j != finish[1]; j += inc[1] ) {
			for( i = start[0]; i != finish[0]; i += inc[0] ) {
				phi = ( alpha[0]*edge_flux(0,i,j) + alpha[1]*edge_flux(1,i,j) + alpha[2]*edge_flux(2,i,j)
					+ build_source( ord, i, j, k, g ) )/( alpha_sum + materials(cell_comp(i,j,k)).XsecT(g) );
				update_psi( ord, i, j, k, phi );
				
				if ( i+inc[0] != finish[0] ) { edge_flux(0,i+inc[0],j) = 2.0*phi - edge_flux(0,i,j); }
				if ( j+inc[1] != finish[1] ) { edge_flux(1,i,j+inc[1]) = 2.0*phi - edge_flux(1,i,j); }
				if ( k+inc[2] != finish[2] ) { edge_flux(2,i,j) = 2.0*phi - edge_flux(2,i,j); }
			}
		}
	}        
}
double SN_Problem::calc_inner_error() {	//currently use L1 relative error estimate of the scalar flux
	double answer = 0.0;
	double cell_volume = cell_width[0]*cell_width[1]*cell_width[2];
	double i,j,k;

	for( k = 0; k < num_cells[2]; k++ ) {	
		for( j = 0; j < num_cells[1]; j++ ) {		
			for( i = 0; i < num_cells[0]; i++ ) {
				answer += fabs( 1.0 - psi_new(0,i,j,k)/psi_old(0,i,j,k) );
			}
		}
	}
	return (answer*cell_volume);
}
double SN_Problem::calc_outer_error() {	//currently use L1 relative error estimate of the scalar flu
	double temp_error = 0.0, error = 0.0;
	double cell_volume = cell_width[0]*cell_width[1]*cell_width[2];
	double i, j, k, g;
	
	for( g = num_groups - num_upscatter; g < num_groups; g++  ) {
		temp_error = 0.0;
		for( k = 0; k < num_cells[2]; k++ ) {
			for( j = 0; j < num_cells[1]; j++ ) {
				for( i = 0; i < num_cells[0]; i++ ) {
					temp_error += fabs( 1.0 - psi(0,i,j,k,g)/psi_outer_old(i,j,k,g) );
				}
			}
		}
		error = max( error, temp_error );
	}
	return (error*cell_volume);
}

double SN_Problem::build_source( const Ordinate &ord, long i, long j, long k, long g ) {
	double scatter_source;

	scatter_source = materials(cell_comp(i,j,k)).XsecS(g,g,0)*psi_old(0,i,j,k)  + fixed_source(0,i,j,k);
	if ( scatter_order >= 1 ) {
		scatter_source += 4.0*PI*sph_hrm_const[1]*( materials(cell_comp(i,j,k)).XsecS(g,g,1)
			*(ord.getCosine(0)*psi_old(1,i,j,k) + ord.getCosine(1)*psi_old(2,i,j,k) + ord.getCosine(2)*psi_old(3,i,j,k))
			+(ord.getCosine(0)*fixed_source(1,i,j,k) + ord.getCosine(1)*fixed_source(2,i,j,k) + ord.getCosine(2)*fixed_source(3,i,j,k)));
	}
	return scatter_source;
}
void SN_Problem::update_psi( const Ordinate &ord, long i, long j, long k, double phi ) { 
	double wgt = ord.getWeight();
	long m;
            
#ifndef RUN_PARALLEL
	// Zeroth order moment (0.125 is 1/8 as in 8 octants)
	psi_new(0,i,j,k) += 0.125*wgt*phi;

	// Calculate the higher order moments
	if ( scatter_order >= 1 ) {
		for( m = 1; m < 4; m++ ) {
			psi_new(m,i,j,k) += 0.125*wgt*phi*ord.getCosine(m-1);
		}
	}
#else
	psi_parallel(0,i,j,k) += 0.125*wgt*phi;

	// Calculate the higher order moments
	if ( scatter_order >= 1 ) {
		for( m = 1; m < 4; m++ ) {
			psi_parallel(m,i,j,k) += 0.125*wgt*phi*ord.getCosine(m-1);
		}
	}
#endif
}
