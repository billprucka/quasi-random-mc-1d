class Tri_Diag_System {
	public:
		Tri_Diag_System() { factored = 0; }
		Tri_Diag_System( long NumEq ) { alloc_matrix( NumEq ); }
		~Tri_Diag_System() {}
		
		void alloc_matrix( long NumEq ) {
			size = NumEq;
      
			upper_diag.alloc(size-1);
			main_diag.alloc(size);            
			lower_diag.alloc(size-1);  
			alpha.alloc(size);           
			beta.alloc(size-1);
			alpha.setLabel("td_alpha");
			beta.setLabel("td_beta");
			upper_diag.setLabel("td_upper_diag");
			lower_diag.setLabel("td_lower_diag");
			main_diag.setLabel("td_main_diag");
		}
		void set_matrix( Array<1,double> &LD, Array<1,double> &MD, Array<1,double> &UD ) {
			long i;
			for( i = 0; i < size-1; i++ ) {
				main_diag(i) = MD(i);
				lower_diag(i) = LD(i);
				upper_diag(i) = UD(i);
			}
			main_diag(size-1) = MD(size-1);
			factor();
		}
		void factor() {
			long i;
			alpha(0) = main_diag(0);
			for( i = 1; i < size; i++ ) {
				beta(i-1) = lower_diag(i-1)/alpha(i-1);
				alpha(i) = main_diag(i) - beta(i-1)*upper_diag(i-1);
			}
			factored = true;
		}
		void solve_system( Array<1,double> &right_vector, Array<1,double> &solution ) {
			long i;
			if ( ! factored ) { factor(); }

			// SOLVE LY = F (lower triangular)
			solution(0) = right_vector(0);
			for( i = 1; i < size; i++ ) { solution(i) = right_vector(i) - beta(i-1)*solution(i-1); }
            
			// SOLVE UX = Y (upper triangular)
			solution(size-1) = solution(size-1)/alpha(size-1);		//&&&&&&&&
			for( i = size-2; i >= 0; i-- ) {
				solution(i) = ( solution(i) - upper_diag(i)*solution(i + 1) )/alpha(i);
			}
		}
		long get_size() const { return size; }
		void set_size( long num_eq ) { 
			size = num_eq;
			alpha.alloc(size);
			beta.alloc(size-1); 
			alpha.setLabel("tridiag_alpha");
			beta.setLabel("tridiag_beta");
			upper_diag.setLabel("tridiag_upper_diag");
			lower_diag.setLabel("tridiag_lower_diag");
			main_diag.setLabel("tridiag_main_diag");
		}
		bool is_factored() const { return factored; }
		
	protected:
		long				size;
        bool				factored;
        Array<1,double>		upper_diag;       
        Array<1,double>		main_diag;            
        Array<1,double>		lower_diag;  
        Array<1,double>		alpha;           
        Array<1,double>		beta;   
};