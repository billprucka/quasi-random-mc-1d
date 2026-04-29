//***********************************************************************************************************
// The Voxel_Mesh Class
class Voxel_Mesh {
	private:
		char				*base_label;
		long				num_groups;
		long				tally_order;
		long				num_moments;
		long				num_cells[3];
		long				tally_type;
		long				num_collisions;
		double				cell_width[3];
		double				total_width[3];
		double				mesh_origin[3];
		double				cell_comp[3];
							
	public:
		Array<5,double>		psi;
		Array<5,double>		psi_error;
		Array<5,double>		psi_ncol;
		Array<5,double>		psi_ncol_error;
		Array<5,double>		path;
      	Array<1,double> 	x_center;
      	Array<1,double> 	y_center;
      	Array<1,double> 	z_center;
		      
		Voxel_Mesh();
		Voxel_Mesh(  long t_type, long num_col, long Ngroups, long Torder, long NCell[], double TWidth[], double TOrigin[] );
		~Voxel_Mesh();
        
		long get_num_cells( long i ) const;
		long get_cell_width( long i ) const;
		long get_num_moments() const;
        long get_tally_order() const;
		long get_num_groups() const;
		void setLabel( const char mesh_label[] );	
		void init( long t_type, long num_col, long Ngroups, long Torder, long NCell[], double CWidth[], double TOrigin[] );
		void clip( const double init_pos[], const Particle &part );
		void tally();
		void build_flux( double num_histories );
};

Voxel_Mesh::Voxel_Mesh() {}
Voxel_Mesh::Voxel_Mesh(  long t_type, long num_col, long Ngroups, long Torder, long NCell[], double TWidth[], double TOrigin[] ) {
	init( t_type, num_col, Ngroups, Torder, NCell, TWidth, TOrigin );    
}
Voxel_Mesh::~Voxel_Mesh() {}
inline long Voxel_Mesh::get_num_cells( long i ) const { return num_cells[i]; }
inline long Voxel_Mesh::get_cell_width( long i ) const { return cell_width[i]; }
inline long Voxel_Mesh::get_num_moments() const { return num_moments; }
inline long Voxel_Mesh::get_tally_order() const { return tally_order; }
inline long Voxel_Mesh::get_num_groups() const { return num_groups; }
void Voxel_Mesh::setLabel( const char mesh_label[] ) {
	base_label = new char[ strlen(mesh_label) + 80 ];
	strcpy( base_label, mesh_label );
	x_center.setLabel( strcat(base_label,"_x") );
	strcpy( base_label, mesh_label );
	y_center.setLabel( strcat(base_label,"_y") );
	strcpy( base_label, mesh_label );
	z_center.setLabel( strcat(base_label,"_z") );
	strcpy( base_label, mesh_label );
    psi.setLabel( strcat(base_label,"_psi") );
    strcpy( base_label, mesh_label );
    psi_error.setLabel( strcat(base_label,"_psi_error") );
    strcpy( base_label, mesh_label );
    path.setLabel( strcat(base_label,"_path") );
    strcpy( base_label, mesh_label );
    psi_ncol.setLabel( strcat(base_label,"_psi_ncol") );
    strcpy( base_label, mesh_label );
    psi_ncol_error.setLabel( strcat(base_label,"_psi_ncol_error") );
    strcpy( base_label, mesh_label );
}

void Voxel_Mesh::init( long t_type, long num_col, long Ngroups, long Torder, long NCell[], double CWidth[], double TOrigin[] ) {
	int i;
         
    tally_type = t_type;
    num_collisions = num_col;
         	
	tally_order = Torder;
	num_moments = 0;
	for( i = 0; i < tally_order+1; i++ ) {
		num_moments += (2*i + 1);
	}
	num_groups = Ngroups;

	for( i = 0; i < 3; i++ ) {		 // Save the number of cells
		num_cells[i] = NCell[i];
		total_width[i] = NCell[i]*CWidth[i];
		cell_width[i] = CWidth[i];
		mesh_origin[i] = TOrigin[i];
	}
			
	x_center.alloc( num_cells[0] );
	y_center.alloc( num_cells[1] );
	z_center.alloc( num_cells[2] );
	for( i = 0; i < num_cells[0]; i++ ) { x_center(i) = (i+0.5)*cell_width[0] + mesh_origin[0]; }
	for( i = 0; i < num_cells[1]; i++ ) { y_center(i) = (i+0.5)*cell_width[1] + mesh_origin[1]; }
	for( i = 0; i < num_cells[2]; i++ ) { z_center(i) = (i+0.5)*cell_width[2] + mesh_origin[2]; }
							
	psi.alloc(			num_moments, num_cells[0], num_cells[1], num_cells[2], num_groups );
	psi_error.alloc(	num_moments, num_cells[0], num_cells[1], num_cells[2], num_groups );
 	path.alloc(			num_moments, num_cells[0], num_cells[1], num_cells[2], num_groups );
 			
 	if( tally_type == NCOL ) {
 		psi_ncol.alloc( num_moments, num_cells[0], num_cells[1], num_cells[2], num_groups );
 		psi_ncol_error.alloc( num_moments, num_cells[0], num_cells[1], num_cells[2], num_groups );
 	}
}

//---------------------------------------------------------------------------------------------------------
// Clip the Pathlength of the particle into cells during a MC calculation.
//
void Voxel_Mesh::clip( const double init_pos[], const Particle &part ) {
	double 	total_dist;			// Total distance traveled by the particle
	double 	dist, prev_dist;		// Current distances travelled by the particle as it traverses the geometry
	double 	scaler[3];				// Scaler required in the calc.
	double 	int_dist[3];			// The intersection distance till the next plane.
	long   	step[3];				// Current plane to calculate intersection.
	long   	cell[3];				// Current cell to add the info to.
	double 	stat_weight;			// The statistical weight of the data.
	long	eGroup;					// Energy group of the particle.
	double 	weighted_path;		// Path calculated each time through
	double	cosines[3];
	int 	i;
	double  PATH_EPSILON = 1.0e-14;
	bool	tally_ncol = false;
	long	one_d_pos;
			
	if ( tally_type == NCOL ) {
		if ( ( num_collisions > 1 ) && ( part.getCollisions() == (num_collisions-1) ) ) {
			tally_ncol = true;
		} else { tally_ncol = false; }
	}
			
	stat_weight = part.getWeight();
	eGroup = part.getEnergy();
         	
	total_dist = 0.0;
	for( i = 0; i < 3; i++ ) {
		cosines[i] = part.getDirection(i);
		scaler[i] = ( part.getPosition(i) - init_pos[i] );
		total_dist += ( scaler[i]*scaler[i] );				// The total distance traveled by the particle.
		cell[i] = (long) floor( (init_pos[i]-mesh_origin[i])/cell_width[i] );	// Current mesh cell position.
	}
	total_dist = sqrt( total_dist );		// Finalize the total distance calc. sqrt( sum of squares ).

	for( i = 0; i < 3; i++ ) {
    	scaler[i] = total_dist/scaler[i];
		if ( scaler[i] > 0 ) {		// This translates cell position into plane position
			int_dist[i] = ( (cell[i]+1)*cell_width[i] - init_pos[i] )*scaler[i];	//	Calc first plane int.
			step[i] = 1;
		} else {
			int_dist[i] = ( cell[i]*cell_width[i] - (init_pos[i]-mesh_origin[i]) )*scaler[i];	//	Calc first plane int.
			step[i] = -1;
		}
		scaler[i] = fabs( scaler[i]*cell_width[i] );
	}
			     				
	prev_dist = 0.0;
	while(1) {
		dist = total_dist;
		for ( i = 0; i < 3; i++ ) { if ( int_dist[i] < dist ) { dist = int_dist[i]; } }

		weighted_path = stat_weight*(dist - prev_dist);
		one_d_pos = path.pos_1d( 0, cell[0], cell[1], cell[2], eGroup );
				
		path( one_d_pos ) += weighted_path;
		for( i = 1; i < num_moments; i++ ) { path(one_d_pos + i) += (cosines[i-1]*weighted_path); }
				
		if( tally_ncol ) {
			psi_ncol( one_d_pos ) += weighted_path;
			psi_ncol_error( one_d_pos ) += weighted_path*weighted_path;
			for( i = 1; i < num_moments; i++ ) {
				psi_ncol(i + one_d_pos) += (cosines[i-1]*weighted_path);
				psi_ncol_error(i + one_d_pos) += (cosines[i-1]*weighted_path)*(cosines[i-1]*weighted_path);
			}
		}
				
		if ( fabs( total_dist - dist ) < PATH_EPSILON*dist ) { 
            break;
		} else {
            for ( i = 0; i < 3; i++ ) {		// If this plane was hit, calc. next int.
				if ( dist == int_dist[i] ) {
					int_dist[i] += scaler[i];
					cell[i] += step[i];
				}
				prev_dist = dist;
			}
		}
	}
}

//--------------------------------------------------------------------------------------------		
// After the particle history is concluded, it is necessary to add everything in. (for error calc.)
void Voxel_Mesh::tally() {
	long i;
	for( i = 0; i < path.size(); i++ ) {
		if ( path(i) != 0.0 ) {
			psi(i) += path(i);
			psi_error(i) += path(i)*path(i);
			path(i) = 0.0;
        }
	}
}

//--------------------------------------------------------------------------------------------
// Use the information gathered on path length to create the monte carlo angular flux.
void Voxel_Mesh::build_flux( double num_histories ) {
	double cell_volume, n_hist;
	int i;

	cell_volume = cell_width[0]*cell_width[1]*cell_width[2];
	n_hist = (double) num_histories;

#ifdef RUN_PARALLEL
	if ( num_processors > 1 ) {
		MPI_Allreduce( psi.ar_data, path.ar_data, psi.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD );
    	for( i = 0; i < psi.size(); i++ ) {
    		psi(i) = path(i);
    	}
    	if( tally_type == NCOL ) {
    		if ( num_collisions > 1 ) {
				MPI_Allreduce( psi_ncol.ar_data, path.ar_data, psi_ncol.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD );
    			for( i = 0; i < psi_ncol.size(); i++ ) {
    				psi_ncol(i) = path(i);
    			}
    		}    
    	}
    }
#endif
	for( i = 0; i < psi.size(); i++ ) {
		psi(i)       /= (cell_volume*n_hist);
        psi_error(i)  = sqrt( ( psi_error(i)/(cell_volume*(cell_volume*n_hist)) - psi(i)*psi(i) )/(n_hist-1.0));	
	}
    if( tally_type == NCOL ) {
    	if ( num_collisions > 1 ) {
			for( i = 0; i < psi.size(); i++ ) {
				psi_ncol(i)       /= (cell_volume*n_hist);
        		psi_ncol_error(i)  = sqrt( ( psi_ncol_error(i)/(cell_volume*(cell_volume*n_hist)) - psi_ncol(i)*psi_ncol(i) )/(n_hist-1.0));	
			}
		} else {
			for( i = 0; i < psi.size(); i++ ) {
				psi_ncol(i) = psi(i);
        		psi_ncol_error(i) = psi_error(i);	
			}
		}
    }    
}
