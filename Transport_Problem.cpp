//#ifndef TRANSPORT_PROB_H
//#define TRANSPORT_PROB_H

//#include "Ordinate.h"
//#include "Array.h"
//#include "Beam.h"

class Transport_Problem {
	public:
		Transport_Problem();
		Transport_Problem( long Ngroups, long Nthermal, long NReg, long NMat, double t_width[], long n_cells[], double m_origin[] );
		Transport_Problem( const Transport_Problem &the_problem );
		~Transport_Problem();
		
		void   copy( const Transport_Problem &the_problem );
		double get_num_groups() const;
		double get_num_thermal() const;
		double get_num_regions() const;
		double get_num_materials() const;
		void   add_region( long RegNum, long MatID, double Bounds[] );
      	void   add_material( int MatNum, int scat_order, char Xsec_File[], int File_Format, long buffer_size );
      	void   set_beam( double cur, double pos[], const Ordinate &ord, double rad, Array<1,double> &spec);
		int    which_region( double Coords[] );
		int    verify_geometry();

	protected:
		long				current_region;
		long				current_material;
		long				num_regions;
		long				num_materials;
		long				num_groups;
		long				num_upscatter;
		long				num_thermal;
		long				tally_order;
		long				num_moments;
		long				scatter_order;
		Beam				part_beam;
		Array<1,Region>		regions;
		Array<1,Material>	materials;
		long				num_cells[3];
		double				cell_width[3];
		double				mesh_origin[3];			
		Array<3,long>		cell_comp;
};
//#endif

//#include "Ordinate.h"
//#include "Array.h"
//#include "Beam.h"
//#include "Transport_Problem.h"

Transport_Problem::Transport_Problem() {
    current_material = 0;
    current_region = 0;
}
Transport_Problem::Transport_Problem( long Ngroups, long Nthermal, long NReg, long NMat, double t_width[], long n_cells[], double m_origin[] ) { 
	long i;
	
	num_groups = Ngroups;
	num_thermal = Nthermal;
	num_regions = NReg;
	num_materials = NMat;
	
	for ( i = 0; i < 3; i++ ) {
		num_cells[i] = n_cells[i];
		cell_width[i] = t_width[i]/(double) n_cells[i];
		mesh_origin[i] = m_origin[i];
	}
		
	if( num_thermal > 0 ) { num_upscatter = num_thermal + 1; 
    } else {
    	num_upscatter = 0;
    }
    
    current_material = 0;
    current_region = 0;
	regions.alloc(num_regions);
	materials.alloc( num_materials );
	cell_comp.alloc( num_cells[0], num_cells[1], num_cells[2] );
}
Transport_Problem::Transport_Problem( const Transport_Problem &the_problem ) { 
	copy( the_problem ); 
}
Transport_Problem::~Transport_Problem() {}

void Transport_Problem::copy( const Transport_Problem &the_problem ) {
	long i;
	
	current_region = the_problem.current_region;
	current_material = the_problem.current_material;
	num_regions = the_problem.num_regions;
	num_materials = the_problem.num_materials;
	num_groups = the_problem.num_groups;
	num_upscatter = the_problem.num_upscatter;
	num_thermal = the_problem.num_thermal;
	tally_order = the_problem.tally_order;
	num_moments = the_problem.num_moments;
	scatter_order = the_problem.scatter_order;
	part_beam = the_problem.part_beam;
	regions = the_problem.regions;
	materials = the_problem.materials;
	cell_comp = the_problem.cell_comp;
		
	for ( i = 0; i < 3; i++ ) {
		num_cells[i] = the_problem.num_cells[i];
		cell_width[i] = the_problem.cell_width[i];
		mesh_origin[i] = the_problem.mesh_origin[i];
	}
}
		
inline double Transport_Problem::get_num_groups() const { return num_groups; }
inline double Transport_Problem::get_num_thermal() const { return num_thermal; }
inline double Transport_Problem::get_num_regions() const { return num_regions; }
inline double Transport_Problem::get_num_materials() const { return num_materials; }
						
void Transport_Problem::add_region( long RegNum, long MatID, double Bounds[] ) {
	regions(current_region).init( RegNum, MatID, Bounds );
	current_region++;  // Add another region to the tally
}
		
void Transport_Problem::add_material( int MatNum, int scat_order, char Xsec_File[], int File_Format=1, long buffer_size=4096 ) {
	materials(current_material).init( MatNum, num_groups, num_thermal, scat_order, Xsec_File, File_Format, buffer_size );
	current_region++;
}
void Transport_Problem::set_beam( double cur, double pos[], const Ordinate &ord, double rad, Array<1,double> &spec) {
	part_beam.init( cur, pos, ord, rad, num_groups, spec );
}

int Transport_Problem::which_region( double Coords[] ) {
	int i;
	for( i = 0; i < num_regions; i++ ) {
		if ( regions(i).isInside( Coords ) ) {
			return i;
		}
	}
	return -1;		// if nothing is found
}

int Transport_Problem::verify_geometry() {
	int i,j,k,m,n;
	long temp_mat_id;
	long start_cell[3], end_cell[3];

	for( i = 0; i < num_regions; i++ ) {		// Assign the correct numbers
		temp_mat_id = regions(i).getMaterial();
		for( j = 0; j < num_materials; j++ ) {
			if( temp_mat_id == materials(j).getMatID() ) {
				regions(i).setMaterial(j);
				for( k = 0; k < 3; k++ ) {
					start_cell[k] = (long) ( (regions(i).get_lower_bound(k) - mesh_origin[k] )/cell_width[k] );
					end_cell[k] = (long) ( (regions(i).get_upper_bound(k) - mesh_origin[k] )/cell_width[k] );
				}

				for( k = start_cell[2]; k < end_cell[2]; k++ ) {
					for( m = start_cell[1]; m < end_cell[1]; m++ ) {
						for( n = start_cell[0]; n < end_cell[0]; n++ ) {
							cell_comp(n,m,k) = j;
						}
					}
				}
				break;
			}
		}
	}
			// Set up connections for the MC Geometry. If no connection is found, the region is left -1
			// this indicates leaving the bounding volume of the geometry.
	for( i = 0; i < num_regions; i++ ) {
		for( j = 0; j < 3; j++ ) {
			regions(i).RegionH[j] = -1;
			regions(i).RegionL[j] = -1;
		}

		for( j = 0; j < num_regions; j++ ) {
			if ( i != j ) {
					   // Determine Region encountered when passing through plane XH
					   if ( regions(j).PlaneH[1] == regions(i).PlaneH[1] &&  regions(j).PlaneH[2] == regions(i).PlaneH[2] && 
						   regions(j).PlaneH[0] == regions(i).PlaneL[0] ) {
						
						   regions(i).RegionL[0] = j;
					   }

					   // Determine Region encountered when passing through plane XH
					   if ( regions(j).PlaneH[1] == regions(i).PlaneH[1] &&  regions(j).PlaneH[2] == regions(i).PlaneH[2] && 
						   regions(j).PlaneL[0] == regions(i).PlaneH[0] ) {
						
						   regions(i).RegionH[0] = j;
					   }

					   // Determine Region encountered when passing through plane YH
					   if ( regions(j).PlaneH[0] == regions(i).PlaneH[0] && regions(j).PlaneH[2] == regions(i).PlaneH[2] &&
						     regions(j).PlaneL[1] == regions(i).PlaneH[1] ) {
						
						   regions(i).RegionH[1] = j;
					   }

					   // Determine Region encountered when passing through plane YL
					   if ( regions(j).PlaneH[0] == regions(i).PlaneH[0] && regions(j).PlaneH[2] == regions(i).PlaneH[2] &&
						     regions(j).PlaneH[1] == regions(i).PlaneL[1] ){
						
						   regions(i).RegionL[1] = j;
					   }

					   // Determine Region encountered when passing through plane ZH
					   if ( regions(j).PlaneH[1] == regions(i).PlaneH[1] && regions(j).PlaneH[0] == regions(i).PlaneH[0] &&
						     regions(j).PlaneL[3] == regions(i).PlaneH[3] ) {
						
						   regions(i).RegionH[2] = j;
					   }

					   // Determine Region encountered when passing through plane ZL
				if ( regions(j).PlaneH[1] == regions(i).PlaneH[1] && regions(j).PlaneH[0] == regions(i).PlaneH[0] &&
					regions(j).PlaneH[3] == regions(i).PlaneL[3] ) {
					
					regions(i).RegionL[2] = j;
				}
			}
		}
	}
	// cout << regions(0) << endl;
	return 1;
}
