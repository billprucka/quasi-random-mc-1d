class P1_Problem_1D : public PN_Problem_1D {
	public:		        
		P1_Problem_1D();
		P1_Problem_1D( const Transport_Problem_1D &the_problem ) : PN_Problem_1D(the_problem) {}
		~P1_Problem_1D();

		virtual void read_traits( istream &in );
		virtual void run_beam();
		virtual void run(); 
		virtual void print_solution( ostream &o );
		
	private:
		void init_system();
		
		long						source_model, xsec_type;
		Diffusion_System_1D			system;
};		

#include <math.h>
//#include "P1_Problem_1D.h"
enum SourceModel { P1_ISO, P1_ANISO, P1_MOD_ISO };
enum XsecType { P1_STD, P1_ASYM };

P1_Problem_1D::P1_Problem_1D() {}
P1_Problem_1D::~P1_Problem_1D() {}

void P1_Problem_1D::read_traits(istream &in) {
	in >> source_model >> mod_type >> xsec_type >> max_outer_it >> epsilon_outer >> quad_order >> base_label;
	set_labels();    
	init_system();
}
void P1_Problem_1D::print_solution( ostream &o ) { o << psi; if(source_model == P1_MOD_ISO) {cout << H;} }

void P1_Problem_1D::run_beam() {
	build_beam_source();
	if( source_model == P1_MOD_ISO ) { modify_source(); }
    run();
    add_uncollided_flux();
}

void P1_Problem_1D::run() {
	long i, j, k, g;
	Array<1,double> l_bc_src, r_bc_src;
	Array<3,double>	total_source;
	Array<2,double> edge_psi;

	edge_psi.alloc( num_cells+1, num_groups ); edge_psi.setLabel("Edge_Psi");
	total_source.alloc(num_cells,2,num_groups); total_source.setLabel("SRC");
	l_bc_src.alloc(num_groups);
	r_bc_src.alloc(num_groups);
	l_bc_src = 0.0; r_bc_src = 0.0;	total_source = 0.0; psi = 0.0; total_source = 0.0; edge_psi = 0.0;

	if( source_model == P1_MOD_ISO ) { modify_source(); }
	for( g = 0; g < num_groups; g++  ) {
   		for( k = 0; k < num_groups; k++ ) {
        	if( source_model == P1_MOD_ISO ) {
				for( i = 0; i < num_cells; i++ ) { total_source(i,0,g) += (mat(i)->XsecS(k,g,0)-mat(i)->XsecS(k,g,1))*H(0,i,k); }
        	}
			if ( source_model == P1_ANISO ) {	// Add in isotropic term
				for( i = 0; i < num_cells; i++ ) { total_source(i,1,g) += -3.0*mat(i)->D_full(k,g,0)*source(1,i,k); }
				l_bc_src(g) =  3.0*mat(0)->D_full(k,g,0)*source(1,0,k);
				r_bc_src(g) =  3.0*mat(num_cells-1)->D_full(k,g,0)*source(1,num_cells-1,k);
			}
   		}
		if( source_model != P1_MOD_ISO ) { for( i = 0; i < num_cells; i++ ) { total_source(i,0,g) += source(0,i,g); } }
	}
	cout << "%Solving system of Diffusion eqns." << endl;
    system.solve( l_bc_src, r_bc_src, total_source, edge_psi, epsilon_outer, max_outer_it );
	cout << "%Finished solving system." << endl;
	for( g = 0; g < num_groups; g++ ) {	// Transfer back to cell centered vals.
		for( i = 0; i < num_cells; i++ ) { psi(0,i,g) = 0.5*(edge_psi(i,g) + edge_psi(i+1,g)); }
		if ( source_model == P1_MOD_ISO ) { 
			for( i = 0; i < num_cells; i++ ) {
				for( j = 0; j < num_moments; j++ ) {
					psi(j,i,g) += H(j,i,g); 
				}
			}
		}
	}
	l_bc_src.dealloc(); r_bc_src.dealloc(); total_source.dealloc(); edge_psi.dealloc();
}

void P1_Problem_1D::init_system() {
	long g, i, j;
	Array<3,double> D, XsecR;
	Array<3,double>	l_bc, r_bc;

	D.alloc(num_cells,num_groups,num_groups);
	XsecR.alloc(num_cells,num_groups,num_groups);
	l_bc.alloc(2,num_groups,num_groups);
	r_bc.alloc(2,num_groups,num_groups);

	D = 0.0; XsecR = 0.0; l_bc = 0.0; r_bc = 0.0;
	cout << "%Constructing Diffusion Coef. For the P1 Equations." << endl;
  	for( g = 0; g < num_groups; g++ ) {
		for( j = 0; j < num_groups; j++ ) {
			for( i = 0; i < num_cells; i++ ) {
				if ( xsec_type == P1_STD ) {
					D(i,j,g) = mat(i)->D_full(j,g,0);
				} else if ( xsec_type == P1_ASYM ) {
					D(i,j,g) = mat(i)->D_asym(j,g,0);
				}
				XsecR(i,j,g) = -mat(i)->XsecS(j,g,0);

			}
			l_bc(0,j,g) = D(0,j,g);
			r_bc(0,j,g) = D(num_cells-1,j,g); 
		}
		for( i = 0; i < num_cells; i++ ) { XsecR(i,g,g) += mat(i)->XsecT(g);}
		l_bc(1,g,g) = -0.5;
		r_bc(1,g,g) =  0.5;
	}
	cout << "%Defining the problem." << endl;
	system.define_problem( num_groups, num_cells, cell_width, source_model, l_bc, r_bc, D, XsecR );
	cout << "%Deallocating temp_vars." << endl;
	D.dealloc(); XsecR.dealloc(); l_bc.dealloc(); r_bc.dealloc();
}
