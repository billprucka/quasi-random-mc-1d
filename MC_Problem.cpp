class MC_Problem : public Transport_Problem {
	private:
		Particle						part;
		Particle						particleBank[ MAX_BANK_SIZE ];
		long							BankSize;
		long 							mc_type;
		long							num_histories;
		long							batch_size;
		long							num_collisions;
		long							tally_type;
	public:
		Voxel_Mesh						psi_mesh;
		Array<5,double>					source;
				    
		MC_Problem() {
      		BankSize = 0;
      		pid = 0;
         	mc_type = ANALOG;
		}
		MC_Problem(  long Ngroups, long Nthermal, long NReg, long NMat, double t_width[], long n_cells[], double m_origin[]  ) 
			: Transport_Problem( Ngroups, Nthermal, NReg, NMat, t_width, n_cells, m_origin ) {}
			
		void set_mesh( long p_type, long t_type, long num_col, long t_order, char label[] ) {
			mc_type = p_type;
			tally_type = t_type;
			tally_order = t_order;
			num_collisions = num_col;
			
			psi_mesh.init(tally_type, num_collisions, num_groups, tally_order, num_cells, cell_width, mesh_origin );
			psi_mesh.setLabel( label );	
            source.setLabel( "MC_Source" );
		}
		void set_histories( long NumHistories, long NumInBatch ) { 
			num_histories = NumHistories; 
			batch_size = NumInBatch;	
		}
      	long get_histories() const { return num_histories; }

		void build_ncol_source() {
			long g,n,k,j,i,m,p;
            long current_moment, upper_group;
            
			source.alloc( psi_mesh.get_num_moments(), num_cells[0], num_cells[1], num_cells[2], num_groups );
			cout << "%PID: " << pid << " constructing source n_group: " << num_groups << " n_ups: " << num_upscatter << endl;

			for( g = 0; g < num_groups; g++ ) {	// Handles all down & self scatter
				if ( g < num_groups - num_upscatter ) { upper_group = g+1; } else { upper_group = num_groups; }
				for( n = 0; n <= g; n++ ) {
					for( k = 0; k < num_cells[2]; k++ ) {
						for( j = 0; j < num_cells[1]; j++ ) {
							for( i = 0; i < num_cells[0]; i++ ) {
                            	current_moment = 0;
                        		for( m = 0; m <= tally_order; m++ ) {
                        			for( p = 0; p < (1 + 2*m); p++ ) {
										source(current_moment,i,j,k,g) += 
                                        	materials(0).XsecS(n,g,m)*psi_mesh.psi_ncol(current_moment,i,j,k,n);
                                        current_moment++;
									}
								}
                        	}
						}
					}
				}
			}
		}
		void calc_weight_win() {}
			
// We track the particle in the region until it collides. It is returned with
// possible modifications to its "region" and "position" variables.
// If the particle leaves the system, region number is set to -1.      	
		void run() {
			bool 		inside;
			long 		i, init_region, init_energy, histories_remaining;
			double 		initialPosition[3];
			double		mu, phi, dist;
         	Material	*cur_mat;
         	long 		num_batches, batch_remaining;
         	
			histories_remaining = num_histories/num_processors;
			if( pid < num_histories%num_processors ) { histories_remaining++; }	// Accounts for non divisible numbers of histories

			num_batches = histories_remaining/batch_size;
			if ( histories_remaining%batch_size ) { num_batches++; }
			batch_remaining = min( histories_remaining, batch_size );
			
			while ( histories_remaining > 0 || BankSize > 0 ) {	
				if ( BankSize > 0 ) {     
					if ( BankSize >= MAX_BANK_SIZE ) {
						cout << "Maximum Particle Bank size exceeded!! \n";
					}
					part = particleBank[ BankSize-1 ];	// Remember C++ array indicies start at 0!
					inside = true;
					BankSize--; 
				} else {	
					part = part_beam.sample();		//Need to tell it which region you are in.
					for( i = 0; i < 3; i++ ) { initialPosition[i] = part.getPosition(i); }
					part.setRegion( which_region( initialPosition ) );
					inside = true;
				}

				while ( inside ) {
					init_region = part.getRegion();
					init_energy = part.getEnergy();
					cur_mat = &materials(regions(init_region).getMaterial());
					for( i = 0; i < 3; i++ ) { initialPosition[i] = part.getPosition(i); }
						
               		dist = -1.0*log( sprng(stream) )/materials( regions(init_region).getMaterial() ).XsecT(init_energy);

					regions(init_region).track( part, dist );
					psi_mesh.clip( initialPosition, part );

					if ( part.getRegion() < 0 ) {
						break;
					} else {		
						if ( init_region == part.getRegion() ) {		// If the particle does not change regions, interact it.
							if ( mc_type == ANALOG ) {
								if ( sprng(stream) > ( cur_mat -> total_scatter_ratio(init_energy) ) ) {
									inside = false;
								}
							} else {  // Non-Analog MC --> Apply Survival Biasing       

								part.setWeight( part.getWeight()*cur_mat -> total_scatter_ratio(init_energy) );
								if ( part.getWeight() == 0.0 ) { inside = false; }	// This will never happen you say? What about the purely absorbing case?
							}
							
							if ( tally_type == NCOL  && part.getCollisions() == (num_collisions-1) ) {
								inside = false;
							} else {
								part.setEnergy( cur_mat -> Scatter_Group(init_energy).sample(sprng(stream)*cur_mat -> total_XsecS(init_energy)));
								mu = cur_mat -> Scatter_Matrix(init_energy, part.getEnergy() ).sample();
                     			phi = 2.0*PI*sprng(stream);
								part.scatter( mu, phi );
							}
						} else {
							if ( mc_type == WGT_WIN ) {}
                        }	// Particle has changed regions, apply weight windows or do nothing.                      
					}	// end of if still inside the system.
				} // end of while inside geometry.
				if ( BankSize == 0 ) {
					histories_remaining--;
					batch_remaining--;			
					if ( batch_remaining == 0  ) {	
						psi_mesh.tally();
						batch_remaining = min( histories_remaining, batch_size );
					}
				}
			} // end of outer while loop	
            cout << "%PID: " << pid << " building MC angular flux." << endl;
			psi_mesh.build_flux( num_histories );
			if( tally_type == NCOL ) { 
				cout << "%PID: " << pid << " calculating remaining flux." << endl;
				build_ncol_source(); 
            }
		}
};
