//***********************************************************************************************************
// The Voxel_Mesh Class
class Voxel_Mesh_1D {
	private:
		char				*base_label;
		long				num_groups;
		long				tally_order;
		long				num_moments;
		long				num_cells;
		long				tally_type;
		long				num_collisions;
		double				cell_width;
		double				total_width;
		double				mesh_origin;
							
	public:
		Array<3,double>		psi;
		Array<3,double>		psi_error;
		Array<3,double>		psi_ncol;
		Array<3,double>		psi_ncol_error;
		Array<3,double>		path;
      	Array<1,double> 	x_center;
		      
		Voxel_Mesh_1D();
		Voxel_Mesh_1D(  long t_type, long num_col, long Ngroups, long Torder, long NCell, double TWidth, double TOrigin );
		~Voxel_Mesh_1D();
        
		long get_num_cells() const;
		double get_cell_width() const;
		long get_num_moments() const;
        long get_tally_order() const;
		long get_num_groups() const;
		void setLabel( const char mesh_label[] );	
		void init( long t_type, long num_col, long Ngroups, long Torder, long NCell, double TWidth, double TOrigin );
		void legendre( long order, double x, double moments[]);
		void clip( const double init_pos, const Particle &part );
		void tally();
		void build_flux( long num_histories, long num_batches, double current );
};

Voxel_Mesh_1D::Voxel_Mesh_1D() {}
Voxel_Mesh_1D::Voxel_Mesh_1D(  long t_type, long num_col, long Ngroups, long Torder, long NCell, double TWidth, double TOrigin ) {
	init( t_type, num_col, Ngroups, Torder, NCell, TWidth, TOrigin );    
}
Voxel_Mesh_1D::~Voxel_Mesh_1D() {}
inline long Voxel_Mesh_1D::get_num_cells() const { return num_cells; }
inline double Voxel_Mesh_1D::get_cell_width() const { return cell_width; }
inline long Voxel_Mesh_1D::get_num_moments() const { return num_moments; }
inline long Voxel_Mesh_1D::get_tally_order() const { return tally_order; }
inline long Voxel_Mesh_1D::get_num_groups() const { return num_groups; }
void Voxel_Mesh_1D::setLabel( const char mesh_label[] ) {
	base_label = new char[ strlen(mesh_label) + 80 ];
	strcpy( base_label, mesh_label );
	x_center.setLabel( strcat(base_label,"_x") );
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

void Voxel_Mesh_1D::init( long t_type, long num_col, long Ngroups, long Torder, long NCell, double TWidth, double TOrigin ) {
	int i;
         
    tally_type = t_type;
    num_collisions = num_col;
         	
	tally_order = Torder;
	num_moments = Torder+1;
	num_groups = Ngroups;
    
	num_cells = NCell;
	total_width = TWidth;
	cell_width = TWidth/ ( (double) NCell );
	mesh_origin = TOrigin;
			
	x_center.alloc( num_cells );
	for( i = 0; i < num_cells; i++ ) { x_center(i) = (i+0.5)*cell_width + mesh_origin; }
							
	psi.alloc(			num_moments, num_cells, num_groups );
	psi_error.alloc(	num_moments, num_cells, num_groups );
 	path.alloc(			num_moments, num_cells, num_groups );
 			
 	psi = 0.0;
 	psi_error = 0.0;
 	path = 0.0;
 	
 	if( tally_type == NCOL ) {
 		psi_ncol.alloc( num_moments, num_cells, num_groups );
 		psi_ncol_error.alloc( num_moments, num_cells, num_groups );
 		
 		psi_ncol = 0.0;
 		psi_ncol_error = 0.0;
 	}
}

inline void Voxel_Mesh_1D::legendre( long order, double x, double moments[]) {
	long i; 
      
	moments[0] = 1.0;
      
	if ( order > 0 ) {
		moments[1] = x;
		if ( order > 1 ) {
            for( i = 2; i <= order; i++ ) {
                  moments[i]=( (2.0*i-1.0)*x*moments[i-1] - (i-1.0)*moments[i-2] )/(double) i;
            }
		}
	}
}

//---------------------------------------------------------------------------------------------------------
// Clip the Pathlength of the particle into cells during a MC calculation.
//
void Voxel_Mesh_1D::clip( const double init_pos, const Particle &part ) {
	double 	total_dist;			// Total distance traveled by the particle
	double 	dist, prev_dist;	// Current distances travelled by the particle as it traverses the geometry
	double 	scaler;				// Scaler required in the calc.
	double 	int_dist;			// The intersection distance till the next plane.
	long   	step;			// Current plane to calculate intersection.
	long   	cell;				// Current cell to add the info to.
	double 	stat_weight;		// The statistical weight of the data.
	long	eGroup;				// Energy group of the particle.
	double 	weighted_path;		// Path calculated each time through
	double	cosine;
	int 	i;
	double  PATH_EPSILON = 1.0e-14;
	double  moments[ 10 ];
    		
	stat_weight = part.getWeight();
	eGroup = part.getEnergy();
    cosine = part.get_dir();
    cell = (long) floor( (init_pos-mesh_origin)/cell_width );
	legendre( tally_order, cosine, moments);
	total_dist = fabs( (part.get_pos() - init_pos)/cosine );
	scaler = fabs( cell_width/cosine );
                   
	if ( cosine > 0 ) {		// This translates cell position into plane position
		int_dist = ( (cell+1) + (mesh_origin - init_pos)/cell_width)*scaler;	//	Calc first plane int.
		step = 1;
	} else if ( cosine < 0 ) {
		int_dist = -1.0*( cell + (mesh_origin - init_pos)/cell_width )*scaler;	//	Calc first plane int.
		step = -1;
	} else {
		return;	// Particle is travelling at a right angle to the planes.
	}
                
	prev_dist = 0.0;
	while(1) {
		dist = total_dist;
		if ( int_dist < dist ) { dist = int_dist; }

		weighted_path = stat_weight*(dist - prev_dist);
		for( i = 0; i < tally_order+1; i++ ) {
			path(  i, cell, eGroup ) += (moments[i]*weighted_path);
			psi(   i, cell, eGroup ) += (moments[i]*weighted_path);
		}
        
		if( (tally_type == NCOL) && ( part.getCollisions() == (num_collisions-1) ) ) {
			for( i = 0; i < tally_order+1; i++ ) {
				psi_ncol( i, cell, eGroup ) += (moments[i]*weighted_path);
				psi_ncol_error( i, cell, eGroup ) += (moments[i]*weighted_path)*(moments[i]*weighted_path);
			}
		}
				
		if ( fabs( total_dist - dist ) < PATH_EPSILON*dist ) { 
            break;
		} else {
			if ( dist == int_dist ) {
				int_dist += scaler;
				cell += step;
			}
            prev_dist = dist;
		}
	}
}

//--------------------------------------------------------------------------------------------		
// After the particle history is concluded, it is necessary to add everything in. (for error calc.)
void Voxel_Mesh_1D::tally() {
	long i;
	for( i = 0; i < path.size(); i++ ) {
		if ( path(i) != 0.0 ) {
			psi_error(i) += path(i)*path(i);
			path(i) = 0.0;
        }
	}
}

//--------------------------------------------------------------------------------------------
// Use the information gathered on path length to create the monte carlo angular flux.
void Voxel_Mesh_1D::build_flux( long num_histories, long num_batches, double current ) {
	double cell_volume, n_hist, n_batch;
	int i;
			
	cell_volume = cell_width;
	n_hist = (double) num_histories;
	n_batch = (double) num_batches;

#ifdef RUN_PARALLEL
	if ( num_processors > 1 ) {
		MPI_Allreduce( psi.ar_data, path.ar_data, psi.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD );
		cout 	<< "%PID: " << pid << " back from all reduce." << endl;
    	for( i = 0; i < psi.size(); i++ ) {
    		psi(i) = path(i);
    	}
    	if( tally_type == NCOL ) {
			MPI_Allreduce( psi_ncol.ar_data, path.ar_data, psi_ncol.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD );
    		for( i = 0; i < psi_ncol.size(); i++ ) {
    			psi_ncol(i) = path(i);
    		}    
    	}
    }
#endif

	for( i = 0; i < psi.size(); i++ ) {
	    psi_error(i)  = current*n_batch/(n_hist*cell_volume)*sqrt( fabs(psi_error(i)/n_batch - psi(i)*psi(i)/(n_batch*n_batch) )/(n_batch-1.0));	
		psi(i)       *= current/(cell_volume*n_hist);
	}
    if( tally_type == NCOL ) {
		for( i = 0; i < psi.size(); i++ ) {
        	psi_ncol_error(i)  = current*n_batch/(n_hist*cell_volume)*sqrt( fabs(psi_ncol_error(i)/n_batch - psi_ncol(i)*psi_ncol(i)/(n_batch*n_batch) )/(n_batch-1.0));
			psi_ncol(i)       *= current/(cell_volume*n_hist);
		}   
    }    
}
