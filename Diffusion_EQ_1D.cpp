//Solves Equations of the form -D_x A(x) D_x V(x) + B(x)V(x) = source_0 (x) + D_x source_1(x)
//Left BC:
//  a_0 D_x V(x) + a_1 V(x) = a_2
//Right BC:
//  b_0 D_x V(x) + b_1 V(x) = b_2
class Diffusion_EQ_1D : Tri_Diag_System {
	public:		        
		Diffusion_EQ_1D() {}
		~Diffusion_EQ_1D(){}

		void define_problem(long Ncells, double Cwidth, long src_type, double l_bc[], double r_bc[], Array<1,double> &A, Array<1,double> &B);
		void solve( double l_bc, double r_bc, Array<2,double> &source, Array<1,double> &solution ); 
		
	private:
		Array<1,double>		A,B,C;		// The source term interpolated to the cell edges.
		long				n_cells;
		long				source_type;
		double				c_width;
		double				a[3];
		double				b[3];
};

void Diffusion_EQ_1D::define_problem( long Ncells, double Cwidth, long src_type, double l_bc[], double r_bc[], Array<1,double> &A_in, Array<1,double> &B_in ) {
	long i;
	for( i = 0; i < 3; i++ ) { a[i] = l_bc[i]; b[i] = r_bc[i]; }
	n_cells = Ncells;
	c_width = Cwidth;
	source_type = src_type;

	alloc_matrix(Ncells+1);
	A.alloc(n_cells);
	A.setLabel("A");
	B.alloc(n_cells);
	B.setLabel("B");
	C.alloc(n_cells+1);
	C.setLabel("interpolated_src");

	A = A_in;
	B = B_in;
    //Handle left boundary conditions ( Cell widths to 0 )
	if( a[0] == 0.0 ) {
		main_diag(0) = a[1];
		upper_diag(0) = 0.0;
	} else {
		main_diag(0) = 2.0*A(0) + B(0)*c_width*c_width - 2.0*c_width*A(0)*a[1]/a[0];
		upper_diag(0) = -2.0*A(0);
	}

    //Handle Interior points
    for( i = 1; i < n_cells; i++ ) {
		main_diag(i) = A(i) + A(i-1) + 0.5*c_width*c_width*(B(i) + B(i-1));
		upper_diag(i) = -A(i);
		lower_diag(i-1) = -A(i-1);
	}
        
    //Handle Right boundary conditions
	if( b[0] == 0.0 ) {
		main_diag(n_cells) = b[1];
		lower_diag(n_cells-1) = 0.0;
	} else {
		main_diag(n_cells) = 2.0*A(n_cells-1) + B(n_cells-1)*c_width*c_width + 2.0*c_width*A(n_cells-1)*b[1]/b[0];
		lower_diag(n_cells-1) = -2.0*A(n_cells-1);
	}

    factor();	//Factor the Tridiagonal system for an easy solution.
}

void Diffusion_EQ_1D::solve( double l_bc_src, double r_bc_src, Array<2,double> &source, Array<1,double> &solution ) {
	//The source is sent to this routine cell centered. (0:n_cells-1)
	//The solution is given as edge values (0:n_cells)
	long i;
	
	for( i = 1; i < n_cells; i++ ) { C(i) = 0.5*c_width*c_width*(source(i-1,0) + source(i,0)); }
	if ( source_type == 1 ) {	
		for( i = 1; i < n_cells; i++ ) { 
			C(i) += c_width*( source(i,1) - source(i-1,1) ); 
		} 
	}
	if( a[0] == 0 ) { C(0) = l_bc_src; } else { 
		C(0) = source(0,0)*c_width*c_width - 2.0*c_width*A(0)*l_bc_src/a[0]; 
		if ( source_type == 1 ) {
			C(0) += c_width*(source(1,1)-source(0,1));
		}
	}
	if( b[0] == 0 ) { C(n_cells) = r_bc_src; } else { 
		C(n_cells) = source(n_cells-1,0)*c_width*c_width + 2.0*c_width*A(n_cells-1)*r_bc_src/b[0];
		if ( source_type == 1 ) {
			C(n_cells) += c_width*(source(n_cells-1,1)-source(n_cells-2,1));
		}
	}
	solve_system(C,solution);
}
