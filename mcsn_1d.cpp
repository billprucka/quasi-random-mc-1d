#include <math.h>
#include <iostream.h>
#include <stdarg.h>
#include <stdio.h>
#include <string>
#include <fstream.h>
#include <iomanip.h>

#include <time.h>

const double PI	= 3.14159265358979;
enum FileType	{ ANISN };
enum TallyType  { STD, NCOL };
enum MCType 	{ ANALOG, SURV_BIAS, WGT_WIN };
enum WinType	{ ISO, AVATAR };
enum ModType	{ FULL, PARTIAL };

const long MAX_BANK_SIZE = 10000;

int *stream;
int pid = 0;
int num_processors = 1;

//#define NO_BOOL
//#define DEBUG_MC
#define DEBUG_SN
#define ARRAY_BOUNDS_CHECKING

//UNIX doesn't have the algorithm header that contains this function
template<class T> inline T max( T first, T second ) {
	if ( first > second ) {
   	return first;
   }
   return second;
}
template<class T> inline T min( T first, T second ) {
	if ( first < second ) {
   	return first;
   }
   return second;
}

#ifdef NO_BOOL
	typedef int  bool;
    const  int  true = 1;
    const  int  false = 0;
#endif

#ifdef RUN_PARALLEL
	#include "mpi.h"            // MPI header file
	#include "sprng.h"          // SPRNG header file
	#define SEED 985456376
#else
	long seedValue = 123456789;
	inline double sprng( int *stream ) {
		seedValue *= 663608941;
		return 0.5 + seedValue * 0.23283064e-09;
	}
#endif

#include "Array.cpp"
#include "Tri_Diag_System.cpp"
#include "Diffusion_EQ_1D.cpp"
#include "Discrete_PDF.cpp"
#include "Ordinate.cpp"
#include "Ordinate_1d.cpp"
#include "Particle.cpp"
#include "LegendrePolynomial.cpp"
#include "Beam.cpp"
#include "Material.cpp"
#include "Region_1D.cpp"
#include "Voxel_Mesh_1D.cpp"
#include "Transport_Problem_1D.cpp"
#include "PN_Problem_1D.cpp"
#include "SN_Solver_1D.cpp"
#include "MC_Problem_1D.cpp"
#include "Diffusion_System_1D.cpp"
#include "P1_Solver_1D.cpp"
#include "SP3_Solver_1D.cpp"
#include "QD_Problem_1D.cpp"

int main( int argc, char **argv ) {
	long			i;
	char			card_title[80];
	char			Xsec_File[80];
	int				file_format = 0;
	long			num_groups, num_thermal;
	long			num_regions = 0, num_materials = 0, num_spectra = 1;
	long			MtlID, RegID;
	double			t_width;
	long			n_cells;
	double			m_origin;
	int				mc_type, t_type;
	long			scatter_order;			// The max scattering order of the problem
	long			t_order;		// The number of angular flux moments to tally
   	double			Reg_Bounds[2];
   	Material    	theMat;
   	Beam			beam;
   	long			MatNum;
	time_t			tm_start[6];
    double			etas[5], total_eta;
	int				win_type;
	double			win_width;
	Array<1,double> beam_spectrum;
	double 			beam_position;
	double 			beam_cosine, beam_other_cosines;
	double			beam_current = 0.0;
	long			expansion_order;
	long			aniso_transfer;
   	
	Array<1,Transport_Problem_1D*>	trans_problems;
	Array<1,clock_t> clock_times;
	long							num_problems;

	tm_start[0] = time(NULL);

	cout 	<< "%NCOL1D++, A HDMC Code for Neutron Transport | Author: William R. Prucka |\n"
			<< "%Starting to read input file." << endl;

   	cin >> card_title;
	if( strcmp(card_title,"problem") ) { 
		cout << "%PID: " << pid << " |Error when reading -problem- card. Found: " << card_title << endl;
		return 1;
	} else {
		cin >> expansion_order >> num_regions >> num_materials >> num_problems;
   	}

	trans_problems.alloc(num_problems);
	clock_times.alloc(2*num_problems);

	cout	<< "%'problem' card data.\n"
			<< "expansion_order = " << expansion_order << ";\n"
			<< "num_regions = " << num_regions << ";\n"
			<< "num_materials = " << num_materials << ";\n"
			<< "num_problems = " << num_problems << ";" << endl;

//Find the number of groups for 
	cin >> card_title;
	if( strcmp(card_title,"groups") ) { 
		cout << "%PID: " << pid << " |Error when reading -groups- card. Found: " << card_title << endl;
		return 1;
	} else {
		cin >> num_groups >> num_thermal;
	}

	cout	<< "%'groups' card data.\n"
			<< "num_groups = " << num_groups << ";\n"
			<< "num_thermal = " << num_thermal << ";" << endl;
			
//Read the Voxel Mesh Parameters   	   	
	cin >> card_title;		// Read the mesh card	
	if( strcmp( card_title, "mesh" ) ) { 
		cout << "%PID: " << pid << " |Error when reading -mesh- card. Found: " << card_title << endl;
		return 1;
	} else {
		cin >> t_width >> n_cells >> m_origin;
	}

	cout	<< "%'mesh' card data.\n"
			<< "total_width = " << t_width << ";\n"
			<< "num_cells = " << n_cells << ";\n"
			<< "mesh_origin = " << m_origin << ";\n" 
			<< "cell_width = " << t_width/(double) n_cells << ";" << endl;
				
	cout << "%Initializing Transport Problem." << endl;

	Transport_Problem_1D the_problem( num_groups, num_thermal, expansion_order, num_regions, num_materials,  t_width, n_cells, m_origin  );

//Read all the region information		
	for( i = 0; i < num_regions; i++ ) {
		cout << "%Adding Region: " << i << endl;
		cin >> card_title;
		if( strcmp(card_title,"region") != 0 ) { 
			cout << "%PID: " << pid << " |Error when reading -region- card. Found: " << card_title << endl;
			return 1;
		} else {
			cin >> RegID >> MtlID >> Reg_Bounds[0] >> Reg_Bounds[1];
			cout	<< "%'region' card data.\n"
					<< "RegID = " << RegID << ";\n"
					<< "MtlID = " << MtlID << ";\n"
					<< "Lower_bound = " << Reg_Bounds[0] << ";\n"
					<< "Upper_bound = " << Reg_Bounds[1] << ";" << endl;
			the_problem.add_region( RegID, MtlID, Reg_Bounds );
		}
	}

//Read all the material information
	for( i = 0; i < num_materials; i++ ) {
		cout << "%Adding Material: " << i << endl;
		cin >> card_title;
		if( strcmp(card_title,"material") != 0 ) { 
			cout << "%PID: " << pid << " |Error when reading -material- card. Found: " << card_title << endl;
			return 1;
		} else {		
			cin >> MatNum >> Xsec_File >> scatter_order >> aniso_transfer >> file_format;
			cout	<< "%'material' card data.\n"
					<< "MatNum = " << MatNum << ";\n"
					<< "Xsec_File = '" << Xsec_File << "';\n"
					<< "scatter_order = " << scatter_order << ";\n"
					<< "aniso_transfer = '" << aniso_transfer << "';\n"
					<< "file_format = " << file_format << ";" << endl;
			the_problem.add_material( MatNum, scatter_order, aniso_transfer, Xsec_File, file_format, 4096 );
			cout << the_problem.materials(i);
		}
	}

//*********Spawn other transport solvers.
	cout << "%Verifying geometry" << endl;
	the_problem.verify_geometry();
   	
//Read the beam description
	beam_spectrum.alloc(num_groups);
	cin >> card_title;
	if( strcmp(card_title,"beam" ) ) { 
		cout << "%PID: " << pid << " |Error when reading -beam- card. Found: " << card_title << endl; 
		return 1;
	} else {
		cin >> beam_current >> beam_position >> beam_cosine;
		cout	<< "%'beam' card data.\n"
				<< "beam_current = " 		<< beam_current << ";\n"
				<< "beam_position = " 	<< beam_position << ";\n"
				<< "beam_cosine = " << beam_cosine << ";" << endl;
	}
	
//Read the beam spectrum
	cin >> card_title;
	if( strcmp(card_title,"spectrum" ) ) { 
		cout << "%PID: " << pid << " |Error when reading -spectrum- card. Found: " << card_title << endl; 
		return 1;
	} else {
		for( i = 0; i < num_groups; i++ ) { cin >> beam_spectrum(i); }
		beam_spectrum.setLabel("beam_spectrum");
		cout	<< "%'spectrum' card data.\n" << beam_spectrum;
		beam_other_cosines = sqrt( (1.0-beam_cosine*beam_cosine)/2.0 );
	}
	the_problem.set_beam( beam_current, beam_position, Ordinate( beam_other_cosines, beam_other_cosines, beam_cosine), beam_spectrum);

//Read Weight Window Information
	cin >> card_title;
	if( strcmp(card_title,"wgt_win") != 0 ) { 
		cout << "%PID: " << pid << " |Error when reading -wgt_win- card. Found: " << card_title << endl;
		return 1;
	} else {	
		cin >> win_type >> win_width;
		cout	<< "%'wgt_win' card data.\n"
				<< "win_type = " 	<< win_type << ";\n"
				<< "win_width = " 	<< win_width << ";" << endl;
	}

	int trans_type;
	long trans_link;
	enum TransType { PRE_MC, POST_MC };
	cout << the_problem.x_center << the_problem.x_edge;

	for ( i = 0; i < num_problems; i++ ) {
		cin >> card_title >> trans_type >> trans_link;
		if( strcmp(card_title,"sp3") == 0 ) { 
			trans_problems(i) = new SP3_Problem_1D;
		} else if ( strcmp(card_title,"p1") == 0 ) {
			trans_problems(i) = new P1_Problem_1D;
		} else if ( strcmp(card_title,"sn") == 0 ) {
			trans_problems(i) = new SN_Problem_1D;
		} else if ( strcmp(card_title,"mc") == 0 ) {
			trans_problems(i) = new MC_Problem_1D;
		}
		cout << "%Copying Transport Problem " << i << endl;
		trans_problems(i)->copy(the_problem);
		cout << "%Reading Traits Transport Problem " << i << endl;
		trans_problems(i)->read_traits(cin);

		clock_times(2*i) = clock();	//Get start time
		if( trans_type == PRE_MC ) {
			cout << "%Running Beam Transport Problem " << i << endl;
			trans_problems(i)->run_beam();
		} else if ( trans_type == POST_MC ) {
			cout << "%Setting Source Transport Problem " << i << endl;
			trans_problems(i)->set_source( trans_problems(trans_link)->source );
			cout << "%Running Source Transport Problem " << i << endl;
			trans_problems(i)->run();
		}
		clock_times(2*i+1) = clock();	//Get end time

		if( trans_type == PRE_MC ) {
			cout << "run_time(" << i+1 << ") = " << (double) ( clock_times(2*i+1)-clock_times(2*i) )/CLOCKS_PER_SEC << ";\n";
		} else if ( trans_type == POST_MC ) {
			cout << "run_time(" << i+1 << ") = " << (double) ( clock_times(2*trans_link+1)-clock_times(2*trans_link) )/CLOCKS_PER_SEC + (double) ( clock_times(2*i+1)-clock_times(2*i) )/CLOCKS_PER_SEC << ";\n";
		}


		trans_problems(i)->print_solution(cout);
    }

	return(0);
}
