

#include <math.h>
class SP3_Problem_1D : public PN_Problem_1D {
	public:
		SP3_Problem_1D();
		SP3_Problem_1D( const Transport_Problem_1D &the_problem ) : PN_Problem_1D(the_problem) {}
		~SP3_Problem_1D();

		virtual void read_traits(istream &in);
		virtual void run_beam();
		virtual void run(); 
		virtual void print_solution( ostream &o );
		
	private:
		void	init_system();
		void 	alloc();
		
		double	r_bc[3], l_bc[3];
		long						source_model, xsec_type;
		Diffusion_System_1D			system[2];
};

enum SP3SourceModel { SP3_ISO, SP3_ANISO, SP3_MOD_ISO };
enum SP3XsecType { SP3_STD, SP3_ASYM, SP3_ASYM_D1 };

SP3_Problem_1D::SP3_Problem_1D() {}
SP3_Problem_1D::~SP3_Problem_1D() {}

void SP3_Problem_1D::read_traits(istream &in) {
	in >> source_model >> mod_type >> xsec_type >> max_inner_it >> epsilon_inner >> max_outer_it >> epsilon_outer >> quad_order >> base_label;
	set_labels();
	alloc();
	init_system();
}

void SP3_Problem_1D::alloc() {
	psi = 0.0;
	psi_zero = 0.0;
	source = 0.0;
}

void SP3_Problem_1D::print_solution( ostream &o ) { o << psi; if ( SP3_MOD_ISO == source_model) { o << H;} }
void SP3_Problem_1D::run_beam() {
	build_beam_source();
    run();
    add_uncollided_flux();
}

void SP3_Problem_1D::run() {
	long i, k, g, p;
	Array<1,double> l_bc_src, r_bc_src;
	Array<3,double>	total_source;
	Array<2,double> edge_psi[2], old_edge_psi[2];
	double error, temp_error, old_error;

	edge_psi[0].alloc( num_cells+1, num_groups ); edge_psi[0].setLabel("Edge_Psi_1");
	edge_psi[1].alloc( num_cells+1, num_groups ); edge_psi[1].setLabel("Edge_Psi_2");
	old_edge_psi[0].alloc( num_cells+1, num_groups ); old_edge_psi[0].setLabel("Old_Edge_Psi_1");
	old_edge_psi[1].alloc( num_cells+1, num_groups ); old_edge_psi[1].setLabel("Old_Edge_Psi_2");

	total_source.alloc(num_cells,2,num_groups); total_source.setLabel("src");
	l_bc_src.alloc(num_groups);
	r_bc_src.alloc(num_groups);
	l_bc_src = 0.0; r_bc_src = 0.0;	total_source = 0.0; psi = 0.0; total_source = 0.0; edge_psi[0] = 0.0; edge_psi[1] = 0.0; old_edge_psi[0] = 0.0; old_edge_psi[1] = 0.0;

	if( source_model == SP3_MOD_ISO ) { modify_source(); }
	
	for ( p = 0; p < max_outer_it; p++ ) {	//Iteration counter
		total_source = 0.0;
		for( g = 0; g < num_groups; g++  ) {	//Equation 1 of the SP3 Equations
   			for( k = 0; k < num_groups; k++ ) {
				if( source_model == SP3_MOD_ISO ) {
					for( i = 0; i < num_cells; i++ ) { total_source(i,0,g) += (mat(i)->XsecS(k,g,0)-mat(i)->XsecS(k,g,1))*H(0,i,k); } 
				}
				if ( source_model == SP3_ANISO ) {	// Add in isotropic term
					for( i = 0; i < num_cells; i++ ) { total_source(i,1,g) += -3.0*mat(i)->D_full(k,g,0)*source(1,i,k); }
				}
				if ( k != g ) {
					for( i = 0; i < num_cells; i++ ) {
            			total_source(i,0,g) += -mat(i)->XsecS(k,g,0)*(edge_psi[1](i,k) + edge_psi[1](i+1,k));
        			}
				} else {
					for( i = 0; i < num_cells; i++ ) {
            			total_source(i,0,g) += (mat(i)->XsecT(k)-mat(i)->XsecS(k,g,0))*(edge_psi[1](i,k) + edge_psi[1](i+1,k));
        			}
				}
   			}
			l_bc_src(g) = -3.0/8.0*edge_psi[1](0,g);
			r_bc_src(g) =  3.0/8.0*edge_psi[1](num_cells,g);
			
			if ( source_model == SP3_ANISO ) {
				l_bc_src(g) =  3.0*mat(0)->D_full(k,g,0)*source(1,0,k);
				r_bc_src(g) =  3.0*mat(num_cells-1)->D_full(k,g,0)*source(1,num_cells-1,k);
			}

			if( source_model != P1_MOD_ISO ) { for( i = 0; i < num_cells; i++ ) { total_source(i,0,g) += source(0,i,g); } }
		}
		system[0].solve( l_bc_src, r_bc_src, total_source, edge_psi[0], epsilon_outer, max_outer_it );

		total_source = 0.0;
		for( g = 0; g < num_groups; g++  ) {	//Equation 1 of the SP3 Equations
   			for( k = 0; k < num_groups; k++ ) {
        		if( source_model == SP3_MOD_ISO ) {
					for( i = 0; i < num_cells; i++ ) { total_source(i,0,g) += -2.0/5.0*(mat(i)->XsecS(k,g,0)-mat(i)->XsecS(k,g,1))*H(0,i,k); }
        		}
				if ( k != g ) {
					for( i = 0; i < num_cells; i++ ) {
            			total_source(i,0,g) += -2.0/5.0*mat(i)->XsecS(k,g,0)*0.5*(edge_psi[0](i,k)-2.0*edge_psi[1](i,k) + edge_psi[0](i+1,k)-2.0*edge_psi[1](i+1,k));
        			}
				} else {
					for( i = 0; i < num_cells; i++ ) {
            			total_source(i,0,g) += 2.0/5.0*(mat(i)->XsecT(k)-mat(i)->XsecS(k,g,0))*0.5*(edge_psi[0](i,k)-2.0*edge_psi[1](i,k) + edge_psi[0](i+1,k)-2.0*edge_psi[1](i+1,k));
        			}
				}
   			}
			l_bc_src(g) = -3.0/40.0*edge_psi[0](0,g);
			r_bc_src(g) =  3.0/40.0*edge_psi[0](num_cells,g);
			if( source_model != SP3_MOD_ISO ) { for( i = 0; i < num_cells; i++ ) { total_source(i,0,g) += -2.0/5.0*source(0,i,g); } }
		}
		system[1].solve( l_bc_src, r_bc_src, total_source, edge_psi[1], epsilon_outer, max_outer_it );

		//Check convergence criteria
		if ( p > 0 ) {
			error = 0.0;
			for( g = 0; g < num_groups; g++  ) {
				temp_error = 0.0;
				for( i = 0; i < num_cells+1; i++ ) { if ( old_edge_psi[0](i,g) != 0.0 ) { temp_error += fabs( 1.0 - edge_psi[0](i,g)/old_edge_psi[0](i,g) ); } }
				error = max( error, temp_error );
			}
			cout << "%SP3--Iteration " << p+1 << " error: " << error << " spec_rad: " << error/old_error << endl;
		} else { error = 1.0; } 
		if ( error <= epsilon_outer || p == max_outer_it-1 ) {
			cout << "%SP3 Equations Converged after " << p+1 << " iterations. Error: " << error << " spec_rad: " << error/old_error << endl;
			break;
		} else {
			old_edge_psi[0] = edge_psi[0]; old_edge_psi[1] = edge_psi[1];
			old_error = error;
		}
	}

	cout << "%Finished Solving the SP3 Equations." << endl;
	for( g = 0; g < num_groups; g++ ) {	// Transfer back to cell centered vals.
		for( i = 0; i < num_cells; i++ ) { psi(0,i,g) = 0.5*( edge_psi[0](i,g) - 2.0*edge_psi[1](i,g) + edge_psi[0](i+1,g) - 2.0*edge_psi[1](i+1,g) );}
		if ( source_model == SP3_MOD_ISO ) {
			for( i = 0; i < num_cells; i++ ) { psi(0,i,g) += H(0,i,g); }
		}
	}
	l_bc_src.dealloc(); r_bc_src.dealloc(); total_source.dealloc(); edge_psi[0].dealloc(); edge_psi[1].dealloc(); old_edge_psi[0].dealloc(); old_edge_psi[1].dealloc();
}
void SP3_Problem_1D::init_system() {
	long g, i, j, n;
	Array<3,double> D, XsecR;
	Array<3,double>	l_bc, r_bc;

	D.alloc(num_cells,num_groups,num_groups);
	XsecR.alloc(num_cells,num_groups,num_groups);
	l_bc.alloc(2,num_groups,num_groups);
	r_bc.alloc(2,num_groups,num_groups);

	for ( n = 0; n < 2; n++ ) {
		D = 0.0; XsecR = 0.0; l_bc = 0.0; r_bc = 0.0;
		cout << "%Initializing SP3 Equation " << n+1 << "." << endl;
  		for( g = 0; g < num_groups; g++ ) {
			for( j = 0; j < num_groups; j++ ) {
				for( i = 0; i < num_cells; i++ ) {

					if ( xsec_type == SP3_ASYM ) {
						if ( n == 0 ) { D(i,j,g) = mat(i)->D_full(j,g,n); } else { D(i,j,g) = mat(i)->D_asym(j,g,n); } 
					} else if ( xsec_type == SP3_ASYM_D1 ) {
						if ( n == 0 ) {
							double temp1 = mat(i)->trans_relax_rate(j)*mat(i)->trans_relax_rate(j);
							double temp2 = 1.0 - mat(i)->scatter_ratio(j);

							D(i,j,g) = 3.0*mat(i)->D_full(j,j,0)*(-temp2 + 9.0/35.0*temp2*temp1)/(9.0/35.0*temp1*temp1-(1.0+0.8*temp2)*temp1);
						} else { 
							D(i,j,g) = mat(i)->D_full(j,g,n);
						}
					} else { D(i,j,g) = mat(i)->D_full(j,g,n); }

					XsecR(i,j,g) = -mat(i)->XsecS(j,g,2*n);
				}
				l_bc(0,j,g) = D(0,j,g);
				r_bc(0,j,g) = D(num_cells-1,j,g); 
			}
			for( i = 0; i < num_cells; i++ ) { XsecR(i,g,g) += mat(i)->XsecT(g);}
			if ( n == 0 ) {
				l_bc(1,g,g) = -0.5;
				r_bc(1,g,g) =  0.5;
			} else {
				l_bc(1,g,g) = -21.0/40.0;
				r_bc(1,g,g) =  21.0/40.0;				
			}
		}
		system[n].define_problem( num_groups, num_cells, cell_width, source_model, l_bc, r_bc, D, XsecR );
	}
	D.dealloc(); XsecR.dealloc(); l_bc.dealloc(); r_bc.dealloc();
}
