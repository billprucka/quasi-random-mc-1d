#include <math.h>
#include <iostream.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>
#include <fstream.h>
#include <iomanip.h>
#include <time.h>

const double PI	= 3.14159265358979;
enum FileType	{ ANISN };
enum TallyType  { STD, NCOL };
enum MCType 	{ ANALOG, SURV_BIAS, WGT_WIN };
enum WinType	{ ISO, AVATAR };

const long MAX_BANK_SIZE = 10000;

int *stream;
int pid;
int num_processors;

//#define RUN_PARALLEL
//#define NO_BOOL
//#define DEBUG_MC
#define DEBUG_SN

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
#include "Discrete_PDF.cpp"
#include "Ordinate.cpp"
#include "Particle.cpp"
#include "LegendrePolynomial.cpp"
#include "Beam.cpp"
#include "Material.cpp"
#include "Region.cpp"
#include "Voxel_Mesh.cpp"
#include "Transport_Problem.cpp"
#include "SN_Problem.cpp"
#include "MC_Problem.cpp"

int main( int argc, char **argv ) {
	long					i;
	char					card_title[80];
	char					Xsec_File[80];
	int						file_format = 0;
	
	//Variables needed for the problem
	long					num_groups, num_thermal;
	long					num_regions = 0, num_materials = 0, num_spectra = 1;
	long					MtlID, RegID;
	long					num_histories;
	long					num_batches;
	long					num_collisions;
	double					t_width[3];
	long					n_cells[3];
	double					m_origin[3];
	long					scat_order;			// The max scattering order of the problem
   	double					Reg_Bounds[6];
   	Material    			theMat;
   	long					MatNum;
	time_t					tm_start[6];
    double					total_eta;
    double					etas[5];
	Array<1,double>			beam_spectrum;
	double 					beam_position[3];
	double 					beam_cosines[3];
	double 					beam_radius, beam_current;
	long 					quad_order, max_inner_it, max_outer_it;
	double 					inner_eps, outer_eps;
	long					win_type;
	double					win_width;
	long					run_prelim_sn, run_mc, run_post_sn;
	long					inner_type, outer_type, mc_type, t_type, t_order;
	MC_Problem 				mc_problem;
	SN_Problem 				pre_sn_problem;
	SN_Problem 				post_sn_problem;

#ifdef RUN_PARALLEL   	
   	MPI_Init( &argc, &argv);							// Initialize MPI.
	MPI_Comm_rank( MPI_COMM_WORLD, &pid );				// Determine my pid.
	MPI_Comm_size( MPI_COMM_WORLD, &num_processors   );	// Determine how many processors there are.
  	stream = init_sprng( pid, num_processors, SEED, SPRNG_DEFAULT );
#else
	pid = 0; num_processors = 1;
#endif

	tm_start[0] = time(NULL);
        
//Read the general problem information
	cout << "%PID: " << pid << " starting to read input file.\n" << flush;
   	cin >> card_title;
	if( strcmp(card_title,"problem") ) { 
		cout << "%PID: " << pid << " |Error when reading -problem- card. Found: " << card_title << endl;
		return 1;
	} else {
		cin >> scat_order >> num_regions >> num_materials;
   	}

//Find the number of groups for 
	cin >> card_title;
	if( strcmp(card_title,"groups") ) { 
		cout << "%PID: " << pid << " |Error when reading -groups- card. Found: " << card_title << endl;
		return 1;
	} else {
		cin >> num_groups >> num_thermal;
	}

//Read the Voxel Mesh Parameters 
	cin >> card_title;		// Read the mesh card	
	if( strcmp(card_title,"mesh") ) { 
		cout << "Error when reading -mesh- card. Found: " << card_title << endl; 
		return 1;
	} else {
		for( i = 0; i < 3; i++ ) { cin >> t_width[i]; }
		for( i = 0; i < 3; i++ ) { cin >> n_cells[i]; }
		for( i = 0; i < 3; i++ ) { cin >> m_origin[i]; }
	}
	cout << "%PID: " << pid << " initializing the common transport problem.\n" << flush;
   	Transport_Problem	the_problem( num_groups, num_thermal, num_regions, num_materials, t_width, n_cells, m_origin );
   	
   	cout << "%PID: " << pid << " adding regions.\n" << flush;
//Read all the region information
	for( i = 0; i < num_regions; i++ ) {
		cin >> card_title;
		if( strcmp(card_title,"region") != 0 ) { 
			cout << "Error when reading -region- card. Found: " << card_title << endl; 
			return 1;
		} else {
			cin >> RegID >> MtlID;
			for ( i = 0; i < 6; i++ ) { cin >> Reg_Bounds[i]; }
			the_problem.add_region( RegID, MtlID, Reg_Bounds );
		}
	}

   	cout << "%PID: " << pid << " adding materials.\n" << flush;
//Read all the material information
	for( i = 0; i < num_materials; i++ ) {
		cin >> card_title;
		if( strcmp(card_title,"material") != 0 ) { 
			cout << "Error when reading -material- card. Found: " << card_title << endl; 
			return 1;	
		} else {
			cin >> MatNum >> Xsec_File >> file_format;
			the_problem.add_material( MatNum, scat_order, Xsec_File, file_format, 4096 );
		}
	}
//*********Spawn other transport solvers.
	beam_spectrum.alloc(num_groups);
	cin >> card_title;
	if( strcmp(card_title,"beam" ) ) { 
		cout << "Error when reading -beam- card. Found: " << card_title << endl;
		return 1;
	} else {
		cin >> beam_current >> beam_position[0] >> beam_position[1] >> beam_position[2] >> beam_cosines[0] >> beam_cosines[1] >> beam_cosines[2] >> beam_radius;
		cin >> card_title;
	}
    
	if( strcmp(card_title,"spectrum" ) ) { 
		cout << "Error when reading -spectrum- card. Found: " << card_title << endl; 
	} else {
		for( i = 0; i < num_groups; i++ ) { cin >> beam_spectrum(i); }
	}

//Read Weight Window Information
	cin >> card_title;
	if( strcmp(card_title,"wgt_win") != 0 ) { 
		cout << "%PID: " << pid << " |Error when reading -wgt_win- card. Found: " << card_title << endl;
		return 1;
	} else {	
		cin >> win_type >> win_width;
	}
	
//BEGIN READING THE TRANSPORT PROBLEMS
	the_problem.verify_geometry();
			
// Pre SN Problem Parameters
	cin >> card_title;
	if( strcmp(card_title,"prelim_sn") != 0 ) { 
		cout << "%PID: " << pid << " |Error when reading -prelim_sn- card. Found: " << card_title << endl; 
		return 1;
	} else {		
		cin >> run_prelim_sn >> quad_order >> max_inner_it >> inner_eps >> inner_type >> max_outer_it >> outer_eps >> outer_type;
		if ( run_prelim_sn ) {
			pre_sn_problem.copy(the_problem);
    		pre_sn_problem.set_traits( quad_order, min( 1L,scat_order), max_inner_it, inner_eps, inner_type, max_outer_it, outer_eps, outer_type );
    		cout << "%PID: " << pid << " |Prelim SN. Initialized." << endl;
    	}
    }

// Read Monte Carlo Parameters
	cin >> card_title;
	if( strcmp(card_title,"mc") != 0 ) { 
		cout << "Error when reading -mc- card. Found: " << card_title << endl; 
	} else {	
		cin >> run_mc >> num_histories >> num_batches >> mc_type >> t_type >> t_order >> num_collisions;
		if ( run_mc ) {
			mc_problem.copy(the_problem);
			mc_problem.set_mesh( mc_type, t_type, num_collisions, t_order, "MC" );
    		cout << "%PID: " << pid << " |MC. Initialized." << endl;
		}
	}

// Post SN Problem Parameters
	cin >> card_title;
	if( strcmp(card_title,"post_sn") != 0 ) { 
		cout << "%PID: " << pid << " |Error when reading -post_sn- card. Found: " << card_title << endl; 
		return 1;
	} else {
		cin >> run_post_sn >> quad_order >> max_inner_it >> inner_eps >> inner_type >> max_outer_it >> outer_eps >> outer_type;	
		if ( run_post_sn ) {
			post_sn_problem.copy(the_problem);
    		post_sn_problem.set_traits( quad_order, min( 1L,scat_order), max_inner_it, inner_eps, inner_type, max_outer_it, outer_eps, outer_type );
    		cout << "%PID: " << pid << " |Post SN. Initialized." << endl;
    	}
    }
    
    tm_start[1] = time(NULL);
	if ( run_prelim_sn ) {
	    pre_sn_problem.set_beam(beam_current, beam_position, Ordinate(beam_cosines[0], beam_cosines[1], beam_cosines[2]), beam_radius, beam_spectrum);
		cout << "%PID: " << pid << " |Running Prelim SN." << endl;
		pre_sn_problem.run();
	}
	
	tm_start[2] = time(NULL);
	if( run_mc ) {
	    mc_problem.set_beam(beam_current, beam_position, Ordinate(beam_cosines[0], beam_cosines[1], beam_cosines[2]), beam_radius, beam_spectrum);
		mc_problem.set_histories(num_histories, num_batches);
		cout << "%PID: " << pid << " |Running MC." << endl;
		mc_problem.run();
	}
	
	tm_start[3] = time(NULL);
	if( run_post_sn ) {
		post_sn_problem.set_source( mc_problem.source );
		cout << "%PID: " << pid << " |Running Post SN." << endl;
    	post_sn_problem.run();
	}
	
     tm_start[4] = time(NULL);
        
	if( pid == 0 ) {	// Only let pid 
		cout 	<< "%_______________________________________________\n"	
			    << "%| NCOL3D++, A HDMC | Author: William R. Prucka |\n"
			    << "%|__________________|___________________________|\n" << endl;
		cout	<< "processors = " << num_processors  << ";\n"
        		<< "num_groups = " << num_groups  << ";\n"
                << "num_thermal = " << num_thermal << ";\n"
                << "histories = " << num_histories << ";\n";
                
		cout 	<< mc_problem.psi_mesh.x_center 
        		<< mc_problem.psi_mesh.y_center 
                << mc_problem.psi_mesh.z_center 
                << mc_problem.psi_mesh.psi;
                
        if( t_type == NCOL ) {
        	post_sn_problem.psi.setLabel("SN_psi");
            cout << post_sn_problem.psi;
            cout << mc_problem.source;
        }
        tm_start[5] = time(NULL);  
 		
 		total_eta = 0.0;
 		for( i = 0; i < 5; i++ ) {
 			etas[i] = difftime( tm_start[i+1], tm_start[i] );
 			total_eta += etas[i];
 		}
		cout 	<< "et_init = " << etas[0] << ";\n"
				<< "et_pre_det = " << etas[1] << ";\n"
				<< "et_mc = " << etas[2] << ";\n"
				<< "et_post_det = " << etas[3] << ";\n"
				<< "et_output = " << etas[4] << ";\n"
				<< "et_total = " << etas[0] + etas[1] + etas[2] + etas[3] + etas[4] << ";" << endl;
	}
	
	#ifdef RUN_PARALLEL
    	free_sprng(stream);
   		MPI_Finalize();			// Close down MPI
	#endif
	
	return(0);
}
