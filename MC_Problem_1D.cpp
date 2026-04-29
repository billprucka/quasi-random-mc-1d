class MC_Problem_1D : public Transport_Problem_1D {
	public:
		Voxel_Mesh_1D					psi_mesh;
				    
		MC_Problem_1D();
		MC_Problem_1D( const Transport_Problem_1D &the_problem ) : Transport_Problem_1D(the_problem) {}

		virtual void read_traits(istream &in);
		virtual void run_beam();   	
		virtual void run();
		virtual void print_solution( ostream &o );

		long get_histories() const;
		void build_ncol_source();
		void build_wgt_win( long win_type, double win_width, Array<3,double> approx_psi );

	private:
		Particle						part;
		Particle						particleBank[MAX_BANK_SIZE];
		long							bank_size;
		int 							mc_type;
		int								tally_type;
		long							tally_order;
		long							num_histories;
		long							num_collisions;
		long							batch_size;
};

MC_Problem_1D::MC_Problem_1D() {
	bank_size = 0;
    pid = 0;
    mc_type = ANALOG;
}

void MC_Problem_1D::read_traits(istream &in) {
	in >> num_histories >> batch_size >> mc_type >> tally_type >> tally_order >> num_collisions >> base_label;
	set_labels();
	psi_mesh.init(tally_type, num_collisions, num_groups, tally_order, num_cells, cell_width*num_cells, mesh_origin);
	psi_mesh.setLabel( base_label );	
}

long MC_Problem_1D::get_histories() const { return num_histories; }

void MC_Problem_1D::build_ncol_source() {
	long g,n,i,m;
    long tally_order = psi_mesh.get_tally_order();
            
	source = 0.0;
	for( g = 0; g < num_groups - num_upscatter; g++ ) {	// Handles all down & self scatter	
		for( n = 0; n <= g; n++ ) {
			for( i = 0; i < num_cells; i++ ) {
				for( m = 0; m <= tally_order; m++ ) {
					source(m,i,g) += mat(i)->XsecS(n,g,m)*psi_mesh.psi_ncol(m,i,n);
				}
			}
		}
	}
	// Handle all upscatter groups
	for( g = num_groups - num_upscatter; g < num_groups; g++ ) {			
		for( n = 0; n < num_groups; n++ ) {
			for( i = 0; i < num_cells; i++ ) {
                for( m = 0; m <= tally_order; m++ ) {
					source(m,i,g) += mat(i)->XsecS(n,g,m)*psi_mesh.psi_ncol(m,i,n);
				}
			}
		}
	}
}

void MC_Problem_1D::build_wgt_win( long win_type, double win_width, Array<3,double> approx_psi ) {
	double max_flux;
	Array<2,double> reg_psi;
	long g, i;

	// Need to determine the max over all energies to normalize
	// the weight window. (Importance map: max should be 1)			
	max_flux = 0.0;
	for( g = 0; g < num_groups; g++ ) {
		for( i = 0; i < num_regions; i++ ) {
			if( max_flux < approx_psi(0,i,g) ) { max_flux = approx_psi(0,i,g); }
		}
	}

	reg_psi.alloc(2,num_groups);
	for ( i = 0; i < num_regions; i++ ) {
		for( g = 0; g < num_groups; g++ ) {	
			reg_psi(0,g) = approx_psi(0,i,g);
			reg_psi(1,g) = approx_psi(i,i,g);
		}
		regions(i).wgt_win.init( win_type, win_width, num_groups, max_flux, reg_psi );
	}
	reg_psi.dealloc();
}

void MC_Problem_1D::print_solution( ostream &o ) { 
	o << psi_mesh.psi << psi_mesh.psi_error; 
	if ( tally_type == NCOL ) { o << psi_mesh.psi_ncol << psi_mesh.psi_ncol_error; }
}
void MC_Problem_1D::run_beam() { run(); }    	

void MC_Problem_1D::run() {
	bool 		inside;
	long 		init_region, init_energy, histories_remaining;
	double 		init_pos;
	double		mu, phi, dist;
    Material	*cur_mat;
    double		upper_weight, lower_weight, center_weight, remain_weight;
    long		num_split, i;
    long		batch_remaining, num_batches;

	histories_remaining = num_histories/num_processors;
	if( pid < num_histories%num_processors ) { histories_remaining++; }	// Accounts for non divisible numbers of histories

	num_batches = histories_remaining/batch_size;
	if ( histories_remaining%batch_size ) { num_batches++; }
	batch_remaining = min( histories_remaining, batch_size );

	while ( histories_remaining > 0 || bank_size > 0 ) {	
		if ( bank_size > 0 ) {     
			if ( bank_size >= MAX_BANK_SIZE ) {
				cout << "Maximum Particle Bank size exceeded!! \n";
			}
			part = particleBank[ bank_size-1 ];	// Remember C++ array indicies start at 0!
			inside = true;
			bank_size--; 
		} else {	
			part = part_beam.sample();		//Need to tell it which region you are in.
			init_pos = part.get_pos();
			part.setRegion( which_region( init_pos ) );
			inside = true;
		}
		while ( inside ) {
			init_region = part.getRegion();	// Save the initial state of the particle
			init_energy = part.getEnergy();
			cur_mat = &materials(regions(init_region).getMaterial());
			init_pos = part.get_pos();
            dist = -1.0*log( sprng(stream) )/cur_mat->XsecT(init_energy);
			regions( init_region ).track( part, dist );
			psi_mesh.clip( init_pos, part );

					if ( part.getRegion() < 0 ) {
						break;
					} else {		
						if ( init_region == part.getRegion() ) {		// If the particle does not change regions, interact it.
							if ( mc_type == ANALOG ) {		
								if ( sprng(stream) > ( cur_mat -> total_scatter_ratio(init_energy) ) ) {
									inside = false;
									break;
								}
							} else {  // Non-Analog MC |--> Apply Survival Biasing       
								part.setWeight( part.getWeight()*cur_mat -> total_scatter_ratio(init_energy) );
								if ( part.getWeight() == 0.0 ) { // This will never happen you say? What about the purely absorbing case?
									inside = false;
									break;
								}	
							}
							
							if ( tally_type == NCOL  && part.getCollisions() == ( num_collisions - 1 ) ) {
								inside = false;
								break;
							} else {
								part.setEnergy( cur_mat -> Scatter_Group(init_energy).sample(sprng(stream)*cur_mat -> total_XsecS(init_energy)));
								mu = cur_mat -> Scatter_Matrix(init_energy, part.getEnergy()).sample();
                     			phi = 2.0*PI*sprng(stream);
								part.scatter( mu, phi );
							}
						} else {
							if ( mc_type == WGT_WIN ) {
								regions( part.getRegion() ).wgt_win.calc_weights( init_energy, part.get_dir(), lower_weight, center_weight, upper_weight );
								
								if ( part.getWeight() > upper_weight) {	// PARTICLE WEIGHT IS TOO HIGH, SPLIT
									num_split = (long) ( part.getWeight()/center_weight );
									remain_weight = part.getWeight() - num_split*center_weight;
							
									part.setWeight( center_weight );
									for( i = 0; i < num_split; i++ ) {
										bank_size++;
										particleBank[bank_size] = part;
									}
									part.setWeight( remain_weight );
								}
						
								if ( part.getWeight() < lower_weight ) {	// PARTICLE WEIGHT IS TO LOW, RUSSIAN ROULETTE
									if ( sprng(stream) < ( part.getWeight() / center_weight ) ) {
										part.setWeight( center_weight );
									} else {
										inside = false;
									}
								}
							}
                        }	// Particle has changed regions, apply weight windows or do nothing.                      
					}	// end of if still inside the system.
				} // end of while inside geometry.
				if ( bank_size == 0 ) {
					histories_remaining--;
					batch_remaining--;			
					if ( batch_remaining == 0  ) {
						psi_mesh.tally();
						batch_remaining = min( histories_remaining, batch_size );
					}
				}
			} // end of outer while loop	
            cout << "%Building MC angular flux." << endl;
			psi_mesh.build_flux( num_histories, num_batches, part_beam.get_current() );
			if ( tally_type == NCOL ) { build_ncol_source(); }
		}