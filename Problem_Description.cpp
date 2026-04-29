//#ifndef TRANSPORT_PROB_H
//#define TRANSPORT_PROB_H

//#include "Ordinate.h"
//#include "Array.h"
//#include "Beam.h"

class Mesh_1D {
	public:
		Mesh_1D() {}
		~Mesh_1D() {}

		void set_mesh( Array<1,double> &start_x, Array<1,double> &end_x, Array<1,long> &nCells, Array<1,Material> &m ) {
			cells = sum(nCells);
			center.alloc(cells);
			vertex.alloc(cells+1);
			width.alloc(cells);
			mat.alloc(cells);
			mat.setLabel("mat_ptr");
			center.setLabel("x_center");
			vertex.setLabel("x_edge");	
			
			current_cell = 0;
			for( i = 0; i < start_x.size(); i++ ) {
				for( j = 0; j < nCells(i); j++ ) {
					width(current_cell) = (end_x(i)-start_x(i))/( (double) nCells(i) );
					vertex(current_cell) = start_x(i) + j*width(current_cell)
					center(current_cell) = start_x(i) + (j + 0.5)*width(current_cell);
					mat(current_cell) = &m(i);
					current_cell++;
				}
			}
			vertex(current_cell) = end_x(start_x.size()-1);	//Must fill in final vertex.
		}

		long num_cells() { return cells; }
		double origin() { return vertex(0); }
		double cell_width(long i) { return width(i); }
		Material* material(long i) { return mat(i); }

		void print_mesh( ostream &o ) { o << center << vertex << width; }
	protected:
		Array<1,double> 	center;
		Array<1,double> 	vertex;
		Array<1,double>		width;
		Array<1,Material*>	mat;	
		long				cells;
};

class Problem_Description {
	public:
		Array<1,Region_1D>	regions;
		Array<1,Material>	materials;

		long				current_region;
		long				current_material;
		long				num_regions;
		long				num_materials;
		long				num_groups;
		long				num_upscatter;
		long				num_thermal;
		long				num_moments;
		long				expansion_order;
		Beam				part_beam;
		Mesh_1D				mesh;
								
		Problem_Description();
		Problem_Description( long Ngroups, long Nthermal, long ExOrder, long NReg, long NMat, double t_width, long n_cells, double m_origin );
		~Problem_Description();

		double	get_num_groups() const;
		double	get_num_thermal() const;
		double	get_num_regions() const;
		double	get_num_materials() const;
		long	get_num_cells() const;
		double	get_cell_width() const;
		double	get_mesh_origin() const;

		void	copy( const Transport_Problem_1D &the_problem );
		void	init_mesh( double t_width, long n_cells, double m_origin );
		void	add_region( long RegNum, long MatID, double Bounds[] );
      	void	add_material( int MatNum, int scat_order, long aniso_transfer, char Xsec_File[], int File_Format , long buffer_size );
      	void	set_beam( double current, double pos, const Ordinate &ord, Array<1,double> spec);
		void	set_source( Array<3,double> &src );
		void	build_beam_source();
		void	add_uncollided_flux();
		int 	which_region( double pos );
		int		verify_geometry();

	protected:

};

const long LABEL_LENGTH = 100;
class Transport_Problem_1D {
	public:
		Array<1,double> 	x_center;
		Array<1,double> 	x_edge;
		Array<1,long>		cell_comp;
		Array<1,Region_1D>	regions;
		Array<1,Material>	materials;
		Array<3,double> 	psi;
		Array<3,double>		source;
		Array<3,double>		psi_zero;
		Array<1,Material*>	mat;
								
		Transport_Problem_1D();
		Transport_Problem_1D( long Ngroups, long Nthermal, long ExOrder, long NReg, long NMat, double t_width, long n_cells, double m_origin  );
		Transport_Problem_1D( const Transport_Problem_1D &the_problem );
		~Transport_Problem_1D();

		virtual void read_traits( istream &in ) {}
		virtual void run_beam() {}
		virtual void run() {}
		virtual void print_solution( ostream &o ) {}

		void set_labels() {
			char *temp_label;
			temp_label = new char[ strlen(base_label) + 80 ];
			strcpy( temp_label, base_label );
			psi.setLabel( strcat(temp_label,"_psi") );
			strcpy( temp_label, base_label );
			source.setLabel( strcat(temp_label,"_source") );
			strcpy( temp_label, base_label );
			psi_zero.setLabel( strcat(temp_label,"_psi_zero") );
		}

		double	get_num_groups() const;
		double	get_num_thermal() const;
		double	get_num_regions() const;
		double	get_num_materials() const;
		long	get_num_cells() const;
		double	get_cell_width() const;
		double	get_mesh_origin() const;

		void	copy( const Transport_Problem_1D &the_problem );
		void	init_mesh( double t_width, long n_cells, double m_origin );
		void	add_region( long RegNum, long MatID, double Bounds[] );
      	void	add_material( int MatNum, int scat_order, long aniso_transfer, char Xsec_File[], int File_Format , long buffer_size );
      	void	set_beam( double current, double pos, const Ordinate &ord, Array<1,double> spec);
		void	set_source( Array<3,double> &src );
		void	build_beam_source();
		void	add_uncollided_flux();
		int 	which_region( double pos );
		int		verify_geometry();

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
		long				expansion_order;
		long				scatter_order;
		Beam				part_beam;
		long				num_cells;
		double				cell_width;
		double				mesh_origin;
		char				base_label[LABEL_LENGTH];
};
//#endif

//#include "Ordinate.h"
//#include "Array.h"
//#include "Beam.h"
//#include "Transport_Problem_1D.h"

void Transport_Problem_1D::set_source( Array<3,double> &src ) {
	long i;
	for( i = 0; i < src.size(); i++ ) { source(i) = src(i); }
}

void Transport_Problem_1D::build_beam_source() {
	Ordinate_1D		beam_dir;
	double			*poly_mu_zero;
	long            i, j, k, g;

	beam_dir.init( part_beam.get_cos(), 1.0 );
	poly_mu_zero = new double[num_moments];
	beam_dir.legendre( num_moments-1, poly_mu_zero );
	
    for( i = 0; i < num_groups; i++ ) {	// Calc phi_zero.
    	for( k = 0; k < num_moments; k++ ) {
			psi_zero(k,0,i) = poly_mu_zero[k]*part_beam.get_current()*part_beam.get_group_wgt(i)/part_beam.get_cos()
				*exp( -materials(cell_comp(0)).XsecT(i)*cell_width/(2.0*part_beam.get_cos()));
		}
		for( j = 1; j < num_cells; j++ ) {
    		for( k = 0; k < num_moments; k++ ) {
				psi_zero(k,j,i) = psi_zero(k,j-1,i)
					*exp( (double) (-0.5*cell_width/part_beam.get_cos()*(materials(cell_comp(j-1)).XsecT(i) + materials(cell_comp(j)).XsecT(i))));
			}
		}
    }
    delete[] poly_mu_zero;
    
    long max_group;
	for( g = 0; g < num_groups; g++  ) {    //Now make phi_zero into a source for the problem.
		if ( g < num_groups - num_upscatter ) { 
			max_group = g+1;
		} else { 
			max_group = num_groups; 
		}
   		for( k = 0; k < max_group; k++ ) {
			for( j = 0; j < num_cells; j++ ) {
        		for( i = 0; i < num_moments; i++ ) {
            		source(i,j,g) += materials(cell_comp(j)).XsecS(k,g,i)*psi_zero(i,j,k);
            	}
        	}
   		}
   	}
}
    
void Transport_Problem_1D::add_uncollided_flux() {
	long i;
	for( i = 0; i < psi.size(); i++ ) { psi(i) += psi_zero(i); }
}
Transport_Problem_1D::Transport_Problem_1D() {
	current_region = 0;
	current_material = 0;
}
Transport_Problem_1D::Transport_Problem_1D( const Transport_Problem_1D &the_problem ) {
	copy( the_problem );
}
void Transport_Problem_1D::copy( const Transport_Problem_1D &the_problem ) {
	num_regions = the_problem.num_regions;
	num_materials = the_problem.num_materials;
	num_groups = the_problem.num_groups;
	num_upscatter = the_problem.num_upscatter;
	num_thermal = the_problem.num_thermal;
	tally_order = the_problem.tally_order;
	num_moments = the_problem.num_moments;
	scatter_order = the_problem.scatter_order;
	num_cells = the_problem.num_cells;
	cell_width = the_problem.cell_width;
	mesh_origin = the_problem.mesh_origin;
	part_beam = the_problem.part_beam;
	regions.copy( the_problem.regions );
	materials.copy( the_problem.materials );
	mat.copy(the_problem.mat);
	cell_comp.copy( the_problem.cell_comp );
	x_center.copy( the_problem.x_center );
	x_edge.copy( the_problem.x_edge );
	psi.copy( the_problem.psi );
	source.copy( the_problem.source );
	psi_zero.copy( the_problem.psi_zero );
	expansion_order = the_problem.expansion_order;
}
Transport_Problem_1D::Transport_Problem_1D( long Ngroups, long Nthermal, long ExOrder, long NReg, long NMat, double t_width, long n_cells, double m_origin ) { 
	long i;
	
	expansion_order = ExOrder;
	num_moments = ExOrder+1;
	tally_order = ExOrder;
	num_groups = Ngroups;
	num_thermal = Nthermal;
	num_regions = NReg;
	num_materials = NMat;
	cell_width = t_width/ (double) n_cells;
	mesh_origin = m_origin;
	num_cells = n_cells;
		
	if( num_thermal > 0 ) { num_upscatter = num_thermal + 1; 
    } else { num_upscatter = 0; }

	x_center.alloc(num_cells);
	x_center.setLabel("x_center");
	for( i = 0; i < num_cells; i++ ) { x_center(i) = cell_width*(0.5 + i); }
	
	x_edge.alloc(num_cells+1);
	x_edge.setLabel("x_edge");
	for( i = 0; i < num_cells+1; i++ ) { x_edge(i) = cell_width*i; }

	psi.alloc( num_moments, num_cells, num_groups);
	source.alloc( num_moments, num_cells, num_groups);
	psi_zero.alloc( num_moments, num_cells, num_groups );
				
	cell_comp.alloc(num_cells);
	cell_comp.setLabel("cell_comp");
	mat.alloc(num_cells);
	mat.setLabel("mat_ptr");
	regions.alloc(num_regions);
	materials.alloc(num_materials);
	current_region = 0;
	current_material = 0;
}
Transport_Problem_1D::~Transport_Problem_1D() {}

inline double Transport_Problem_1D::get_num_groups() const { return num_groups; }
inline double Transport_Problem_1D::get_num_thermal() const { return num_thermal; }
inline double Transport_Problem_1D::get_num_regions() const { return num_regions; }
inline double Transport_Problem_1D::get_num_materials() const { return num_materials; }
inline long   Transport_Problem_1D::get_num_cells() const { return num_cells; }
inline double Transport_Problem_1D::get_cell_width() const { return cell_width; }
inline double Transport_Problem_1D::get_mesh_origin() const { return mesh_origin; }
		
void Transport_Problem_1D::add_region( long RegNum, long MatID, double Bounds[] ) {
	regions(current_region).init( RegNum, MatID, Bounds );
	current_region++;
}

void Transport_Problem_1D::add_material( int MatNum, int scat_order, long aniso_transfer, char Xsec_File[], int File_Format=1, long buffer_size=4096 ) {
	if ( current_material == 0 ) { scatter_order = scat_order; }
	materials(current_material).init( MatNum, num_groups, num_thermal, scat_order, Xsec_File, File_Format, buffer_size );
	if ( !aniso_transfer ) { materials(current_material).iso_group_transfer(); }
	current_material++;
}

void Transport_Problem_1D::set_beam( double current, double pos, const Ordinate &ord, Array<1,double> spec) {
	double beam_pos[3];
    beam_pos[0] = 0.0;
    beam_pos[1] = 0.0;
    beam_pos[2] = pos;
	part_beam.init( current, beam_pos, ord, 0.0, num_groups, spec );
}

int Transport_Problem_1D::which_region( double pos ) {
	int i;
	for( i = 0; i < num_regions; i++ ) {
		if ( regions(i).is_inside( pos ) ) {
			return i;
		}
	}
	return -1;		// if nothing is found
}

int Transport_Problem_1D::verify_geometry() {
	int i,j,k;
	long temp_mat_id;
	long start_cell, end_cell;

	for( i = 0; i < num_regions; i++ ) {		// Assign the correct numbers
		temp_mat_id = regions(i).getMaterial();
		for( j = 0; j < num_materials; j++ ) {
			if( temp_mat_id == materials(j).getMatID() ) {
				regions(i).setMaterial(j);

				start_cell = (long) floor( (regions(i).get_lower_bound()+cell_width/2.0 - mesh_origin)/cell_width );
				end_cell    = (long) ceil( (regions(i).get_upper_bound()-cell_width/2.0 - mesh_origin)/cell_width );
				for( k = start_cell; k < end_cell; k++ ) {
					cell_comp(k) = j;
					mat(k) = &materials(j);
				}
				break;
			}
		}
	}
	// Set up region connections for the geometry. If no connection is found, the region is left -1
	// this indicates leaving the bounding volume of the geometry.
	for( i = 0; i < num_regions; i++ ) {
		for( j = 0; j < 3; j++ ) {
			regions(i).Region_H = -1;
			regions(i).Region_L = -1;
		}

		for( j = 0; j < num_regions; j++ ) {
			if ( i != j ) {
				// Determine Region encountered when passing through plane XH
				if ( regions(j).PlaneH == regions(i).PlaneL ) {
					regions(i).Region_L = j;
				}

				// Determine Region encountered when passing through plane XH
				if ( regions(j).PlaneL == regions(i).PlaneH ) {
					regions(i).Region_H = j;
				}
			}
		}
	}
	return 1;
}
