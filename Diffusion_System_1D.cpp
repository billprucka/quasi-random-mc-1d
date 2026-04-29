//Solves Equations of the form -D_x A(x) D_x V(x) + B(x)V(x) = source_0 (x) + D_x source_1(x)
//Left BC:
//  a_0 D_x V(x) + a_1 V(x) = a_2
//Right BC:
//  b_0 D_x V(x) + b_1 V(x) = b_2
class Diffusion_System_1D {
	public:		        
		Diffusion_System_1D() {}
		~Diffusion_System_1D() {}

		void define_problem(long eqs, long Ncells, double Cwidth, long src_type, Array<3,double> l_bc, Array<3,double> r_bc, Array<3,double> &A, Array<3,double> &B);
		void solve( Array<1,double> l_bc_src, Array<1,double> r_bc_src, Array<3,double> &source, Array<2,double> &phi, double OUTER_EPSILON, long MAX_OUTER_IT ); 
		
	private:
		Array<3,double>				A, B;		// The source term interpolated to the cell edges.
		Array<3,double>				a,b;
		Array<1,Tri_Diag_System>	systems;
		long						n_cells;
		long						n_equations;
		long						source_type;
		double						c_width;
};

void Diffusion_System_1D::define_problem( long Neqs, long Ncells, double Cwidth, long src_type, Array<3,double> l_bc, Array<3,double> r_bc, Array<3,double> &A_in, Array<3,double> &B_in ) {
	long i,j;
	Array<1,double>		upper_diag;       
    Array<1,double>		main_diag;            
    Array<1,double>		lower_diag; 

	n_equations = Neqs;
	n_cells = Ncells;
	c_width = Cwidth;
	source_type = src_type;

	systems.alloc(n_equations);
	a.alloc(2, n_equations, n_equations);
	b.alloc(2, n_equations, n_equations);
	A.alloc(n_cells, n_equations, n_equations);
	B.alloc(n_cells, n_equations, n_equations);
	upper_diag.alloc(n_cells); upper_diag.setLabel("UD");
	lower_diag.alloc(n_cells); lower_diag.setLabel("LD");
	main_diag.alloc(n_cells+1); main_diag.setLabel("MD");

	A.setLabel("A");
	B.setLabel("B");

	A = A_in;
	B = B_in;
	a = l_bc;
	b = r_bc;

	for ( j = 0; j < n_equations; j++ ) {
		//Handle left boundary conditions ( Cell widths to 0 )
		if( a(0,j,j) == 0.0 ) {
			main_diag(0) = a(1,j,j);
			upper_diag(0) = 0.0;
		} else {
			main_diag(0) = A(0,j,j) + 0.5*B(0,j,j)*c_width*c_width - c_width*a(1,j,j);
			upper_diag(0) = -A(0,j,j);
		}

		//Handle Interior points
		for( i = 1; i < n_cells; i++ ) {
			lower_diag(i-1) = -A(i-1,j,j);
			main_diag(i) = A(i,j,j) + A(i-1,j,j) + 0.5*c_width*c_width*(B(i,j,j) + B(i-1,j,j));
			upper_diag(i) = -A(i,j,j);
		}
        
		//Handle Right boundary conditions
		if( b(0,j,j) == 0.0 ) {
			main_diag(n_cells) = b(1,j,j);
			lower_diag(n_cells-1) = 0.0;
		} else {
			main_diag(n_cells) = A(n_cells-1,j,j) + 0.5*B(n_cells-1,j,j)*c_width*c_width + c_width*b(1,j,j);
			lower_diag(n_cells-1) = -A(n_cells-1,j,j);
		}
		systems(j).alloc_matrix(n_cells+1);
		systems(j).set_matrix( lower_diag, main_diag, upper_diag);
	}
	upper_diag.dealloc(); main_diag.dealloc(); lower_diag.dealloc();
}

void Diffusion_System_1D::solve( Array<1,double> l_bc_src, Array<1,double> r_bc_src, Array<3,double> &source, Array<2,double> &phi, double OUTER_EPSILON, long MAX_OUTER_IT ) {
	//The source is sent to this routine cell centered. (0:n_cells-1)
	//The solution is given as edge values (0:n_cells). Also it is taken as the initial guess.
	long i,j,k,n;
	Array<1,double> solution, C;
	double outer_error, old_outer_error, temp_error;

	solution.alloc(n_cells+1);	solution.setLabel("solution");
	C.alloc(n_cells+1);			C.setLabel("C");
	for( n = 0; n < MAX_OUTER_IT; n++ ) {
		outer_error = 0.0;
		for( k = 0; k < n_equations; k++ ) {
			for( i = 1; i < n_cells; i++ ) { C(i) = 0.5*c_width*c_width*(source(i-1,0,k) + source(i,0,k)); }			
			if ( source_type == 1 ) { for( i = 1; i < n_cells; i++ ) { C(i) += c_width*( source(i,1,k) - source(i-1,1,k) ); } }
			for( j = 0; j < n_equations; j++ ) {	//Inscattering Source Terms
				if ( j != k ) {
					for( i = 1; i < n_cells; i++ ) {
						C(i) += A(i,j,k)*(phi(i+1,j)-phi(i,j)) - A(i-1,j,k)*(phi(i,j)-phi(i-1,j)) +
							    -0.5*c_width*c_width*(B(i,j,k) + B(i-1,j,k))*phi(i,j);
					}
				}
			}
			if( a(0,k,k) == 0 ) { C(0) = l_bc_src(k); } else { 
				C(0) = 0.5*source(0,0,k)*c_width*c_width - c_width*l_bc_src(k);
				for ( j = 0; j < n_equations; j++ ) {
					if ( j != k ) {
						C(0) += A(0,j,k)*phi(1,j) - (A(0,j,k) + 0.5*c_width*c_width*B(0,j,k) - a(1,j,k)*c_width)*phi(0,j);
					}
				}
			}
			if( b(0,k,k) == 0 ) { C(n_cells) = r_bc_src(k); } else { 
				C(n_cells) = 0.5*source(n_cells-1,0,k)*c_width*c_width + c_width*r_bc_src(k);
				for ( j = 0; j < n_equations; j++ ) {
					if ( j != k ) {
						C(n_cells) += A(n_cells-1,j,k)*phi(n_cells-1,j) - (A(n_cells-1,j,k) + 0.5*c_width*c_width*B(n_cells-1,j,k) - b(1,j,k)*c_width)*phi(n_cells,j);
					}
				}
			}

			systems(k).solve_system(C,solution);
			//Calculate Error & Transfer Changes
			if ( n > 0 ) {
				temp_error = 0.0;
				for( i = 0; i < n_cells+1; i++ ) { if ( phi(i,k) != 0.0 ) { temp_error += fabs(1.0-solution(i)/phi(i,k)); } }
				outer_error = max( outer_error, temp_error );
			} else { outer_error = 1.0; old_outer_error = 1.0; }
			for( i = 0; i < n_cells+1; i++ ) { phi(i,k) = solution(i); }
		}

		cout << "%Diff_System-Outer Iteration: " << n << " outer_error = " << outer_error << " spec_rad_est = " << outer_error/old_outer_error << endl;
		if ( outer_error <= OUTER_EPSILON || n == MAX_OUTER_IT-1 ) {		//Check Convergence Criteria
			cout << "%Diff_System-Outer Its. Converged after " << n+1 << " iterations. Error: " << outer_error << endl;
			break;
		} else { old_outer_error = outer_error; }
	}
	solution.dealloc(); C.dealloc();
}
