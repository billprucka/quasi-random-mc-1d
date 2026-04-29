#include <iostream.h>
#include <fstream.h>
#include <string.h>
#include <stdio.h>

const long MAX_D_IT = 100;
const double D_EPSILON = 1.0e-4;

class Material {
	public:
		Material();
		Material(long MatNum, long Ngroups, long Nthermal, long scat_order, char Xsec_File[], int File_Format, long buffer_size );
		Material( Material &copy_mat );
		Material& operator=( Material &copy_mat );
		~Material();
		friend ostream& operator<<( ostream &o, Material &m );

		void init(long MatNum, long Ngroups, long Nthermal, long scat_order, char Xsec_File[], int File_Format, long buffer_size );
		void set_labels();
		void copy( Material &copy_mat );
		long getMatID();
		long get_num_groups();
		long get_num_thermal();
		long get_scatter_order();
		void iso_group_transfer();

		double XsecT(long g);
		double XsecS(long g_from, long g_to, long s_order);
		double XsecA(long g);
		double XsecR(long g, long s_order = 0);
		double vXsecF(long g);
		double D(long g, long coef_num = 0);
		double D_full(long g_from, long g_to, long coef_num = 0);
		double D_asym(long g_from, long g_to, long coef_num = 0);
		double total_XsecS(long g);
		double scatter_ratio(long g);
		double total_scatter_ratio(long g);
		double trans_relax_rate(long g);

		LegendrePolynomial&	Scatter_Matrix(long g_from, long g_to);
		Discrete_PDF&		Scatter_Group(long g);

	private: 
		void readANISN();
		void readASCII();
		void getValues();
		void buildScatterGroup();
		void buildScatterMatrix();
		void buildFullD();
		void buildAsymD();

		Array<1,double> 			mat_XsecT;
		Array<3,double> 			mat_XsecS;
		Array<1,double> 			mat_XsecA;
		Array<2,double> 			mat_XsecR;
		Array<1,double> 			mat_vXsecF;
		Array<3,double> 			mat_D;
		Array<3,double> 			mat_D_asym;
		Array<2,double> 			mat_D_std;
		Array<1,double> 			mat_total_XsecS, mat_scatter_ratio, mat_total_scatter_ratio;
		Array<1,double>				mat_trans_relax_rate;

		Array<2,LegendrePolynomial>	mat_Scatter_Matrix;
		Array<1,Discrete_PDF>		mat_Scatter_Group;
		char 						*file_name;	
		long						file_format, num_groups, num_thermal;
		long						scatter_order;
		double 						*values;
		long 						max_count;
		ifstream  					xsec_file;
		char						*buffer;
		long						buffer_length, mat_id;
		bool						aniso_group_trans;
};


Material::Material() { values = 0; }     
Material::Material(long MatNum, long Ngroups, long Nthermal, long scat_order, char Xsec_File[], int File_Format=1, long buffer_size=4096 ) {
	values = 0;
	init( MatNum, Ngroups, Nthermal, scat_order, Xsec_File, File_Format, buffer_size );
}
Material::Material( Material &copy_mat ) { copy( copy_mat ); }
Material& Material::operator=( Material &copy_mat ) {
	copy( copy_mat ); return (*this);
}
Material::~Material(){}
  
void Material::init(long MatNum, long Ngroups, long Nthermal, long scat_order, char Xsec_File[], int File_Format=1, long buffer_size=4096 ) {
	int i,j;

	aniso_group_trans = true;
	mat_id 			= MatNum;
	num_groups 		= Ngroups;
	num_thermal 	= Nthermal;
	file_format 	= File_Format;
	buffer_length 	= buffer_size;
	scatter_order	= scat_order;
			
	mat_XsecT.alloc(num_groups); mat_XsecS.alloc(num_groups,num_groups,scatter_order+1); mat_XsecA.alloc(num_groups); mat_vXsecF.alloc(num_groups);
	mat_XsecR.alloc(num_groups,scatter_order+1); mat_D.alloc(num_groups,num_groups,2); mat_D_asym.alloc(num_groups,num_groups,2); mat_D_std.alloc(num_groups,2);
	mat_total_XsecS.alloc(num_groups); mat_scatter_ratio.alloc(num_groups); mat_total_scatter_ratio.alloc(num_groups);
	mat_trans_relax_rate.alloc(num_groups);

	set_labels();

	mat_XsecT = 0.0; mat_XsecS = 0.0; mat_XsecA = 0.0;  mat_XsecR = 0.0;  mat_vXsecF = 0.0;
	mat_D = 0.0; mat_D_std = 0.0; mat_D_asym = 0.0; mat_total_XsecS = 0.0; mat_scatter_ratio = 0.0; mat_total_scatter_ratio = 0.0;

	file_name 	= new char[ strlen(Xsec_File) + 1 ];
	buffer		= new char[ buffer_length ];
			
	strcpy( file_name, Xsec_File ); // copy the file name.
			
	if ( File_Format == 0 ) { //ASCII File format
		readASCII();
	} else if ( File_Format == 1 ) {  // ANISN format. Comes from the combine/PC ENDF/B 5 code.
		readANISN();
	}

	for( i = 0; i < num_groups; i++ ) {			// generate computed cross section data.
		for( j = 0; j < num_groups; j++ ) { mat_total_XsecS(i) += mat_XsecS(i,j,0); }
		mat_total_scatter_ratio(i) 	= mat_total_XsecS(i)/mat_XsecT(i);					// prob scatter occurs to any group given col.
		mat_scatter_ratio(i) 		= mat_XsecS(i,i,0)/mat_XsecT(i);					// prob ingroup scatter given col.
		for( j = 0; j < scatter_order+1; j++ ) { mat_XsecR(i,j) = mat_XsecT(i) - mat_XsecS(i,i,j); }

		mat_D_std(i,0) = 1.0/(3.0*XsecR(i,1));	//Function calls Valid even for scatter_order == 0
		mat_D_std(i,1) = 9.0/(35.0*XsecR(i,3));
	}
	buildScatterMatrix(); cout << "%Built Scatter Matrix" << endl;
	buildScatterGroup(); cout << "%Built Scatter Group" << endl;
	buildFullD(); cout << "%Built Full Diffusion Matrix" << endl;
	buildAsymD(); cout << "%Built Asym Diffusion Matrix" << endl;
}

void Material::set_labels() {
	mat_XsecT.setLabel( "XsecT" );
	mat_XsecS.setLabel( "XsecS" );
	mat_XsecA.setLabel( "XsecA" );
	mat_XsecR.setLabel( "XsecR" );
	mat_vXsecF.setLabel( "vXsecF" );
	mat_D.setLabel( "D" );
	mat_D_std.setLabel( "D_std" );
	mat_D_asym.setLabel( "D_asym" );
	mat_total_XsecS.setLabel( "total_XsecS" );
	mat_scatter_ratio.setLabel( "scatter_ratio" );
	mat_total_scatter_ratio.setLabel( "total_scatter_ratio" );
	mat_trans_relax_rate.setLabel( "trans_relax_rate" );
}

void Material::buildScatterGroup() {
	long i,j;
	Array<1,double> weights;
	
	mat_Scatter_Group.alloc(num_groups);
	weights.alloc(num_groups);
	for ( i = 0; i < num_groups; i++ ) {
		for ( j = 0; j < num_groups; j++ ) {
			weights(j) = mat_XsecS(i,j,0);
		}
		mat_Scatter_Group(i).init(num_groups,weights);
	}
	weights.dealloc();
}

void Material::buildScatterMatrix() {
	long i, j, k;
	double	*factors;

	mat_Scatter_Matrix.alloc(num_groups,num_groups);
	factors = new double[ scatter_order + 1 ];
	for ( i = 0; i < num_groups; i++ ) {
		for ( j = 0; j < num_groups; j++ ) {
			for( k = 0; k < scatter_order + 1; k++ ) {
				factors[k] = mat_XsecS(i,j,k);
			}
			mat_Scatter_Matrix(i,j) = LegendrePolynomial( scatter_order, factors );
		}
	}
	delete[] factors;
}

void Material::buildFullD() {	//No attempt is made here to make this efficient. It could be improved but is not very important speedwise.
	long p, i, j, k, n;
	double old_error, error, temp_error;
	Array<2,double> D_new, D_current, M, A_new, A;

	D_new.alloc(num_groups,num_groups);
	D_current.alloc(num_groups,num_groups);
	M.alloc(num_groups,num_groups);
	A_new.alloc(num_groups,num_groups);
	A.alloc(num_groups,num_groups);

	for( p = 0; p < 2; p++ ) {
		D_new = 0.0; A = 0.0;
		for( i = 0; i < num_groups; i++ ) {
			for( j = 0; j < num_groups; j++ ) {
				M(i,j) = XsecS(i,j,2*p+1)/XsecT(i);	
			}
			A(i,i) = 1.0;	//Identity to start
		}
		D_current = A;
		old_error = 0.0;

		for( n = 0; n < MAX_D_IT; n++ ) {
			A_new = 0.0;
			for( i = 0; i < num_groups; i++ ) {
				for( j = 0; j < num_groups; j++ ) {
					for( k = 0; k < num_groups; k++ ) { A_new(i,j) += A(i,k)*M(k,j); }
					D_new(i,j) = D_current(i,j) + A_new(i,j);
				}
			}
			//Compute Error (1 Norm)
			error = 0.0;
			for( i = 0; i < num_groups; i++ ) {
				temp_error = 0.0;
				for( j = 0; j < num_groups; j++ ) {
					temp_error += fabs(D_current(i,j)-D_new(i,j));
				}
				error = max( temp_error, error );
			}
			if ( error <= D_EPSILON || n == MAX_D_IT-1 ) {
				if ( p == 0 ) {
					for( i = 0; i < num_groups; i++ ) {
						for( j = 0; j < num_groups; j++ ) {
							mat_D(i,j,p) = D_new(i,j)/(3.0*XsecT(j));
						}
					}
				} else {
					for( i = 0; i < num_groups; i++ ) {
						for( j = 0; j < num_groups; j++ ) {
							mat_D(i,j,p) = 9.0*D_new(i,j)/(35.0*XsecT(j));
						}
					}							
				}
				break;
			} else {
				old_error = error;
				D_current = D_new;
				A = A_new;
			}
		}
	}
	D_new.dealloc(); D_current.dealloc(); M.dealloc(); A.dealloc(); A_new.dealloc();
}

void Material::buildAsymD() {
	long	i, j;
	double	chi_t, chi_t_old, e;
	double  MAX_IT = 100, EPSILON = 1.0e-15;

	for( i = 0; i < num_groups; i++ ) {
		e = 1.0 - scatter_ratio(i);
		//chi_t_old = sqrt(3.0*e - 12.0/5.0*e*e + 12.0/175.0*e*e*e);
		chi_t_old = 1.0 - 1.0e-4;

		for( j = 0; j < MAX_IT; j++ ) { 
			chi_t = chi_t_old - (scatter_ratio(i)*log((1.0+chi_t_old)/(1.0-chi_t_old))- 2.0*chi_t_old)/(2.0*(scatter_ratio(i)/(1.0 - chi_t_old*chi_t_old) - 1.0));
			if ( fabs(chi_t - chi_t_old) <= EPSILON ) { break; } else { chi_t_old = chi_t; }
		}
		mat_trans_relax_rate(i) = chi_t;
		chi_t = chi_t*chi_t; //We need the squared value of this.

		mat_D_asym(i,i,0) = mat_D(i,i,0)*3.0*(e/chi_t);
		mat_D_asym(i,i,1) = mat_D(i,i,1)*35.0/9.0*(3.0*e-(1.0 + 0.8*e)*chi_t)/((3.0*e-chi_t)*chi_t);
	}
}

void Material::copy( Material &copy_mat ) {
	mat_id 					= copy_mat.mat_id;
	num_groups 				= copy_mat.num_groups;
	num_thermal 			= copy_mat.num_thermal;
	file_format 			= copy_mat.file_format;
	buffer_length 			= copy_mat.buffer_length;
	scatter_order			= copy_mat.scatter_order;
	mat_XsecT 				= copy_mat.mat_XsecT;
	mat_XsecS 				= copy_mat.mat_XsecS;
	mat_XsecA 				= copy_mat.mat_XsecA;
	mat_XsecR 				= copy_mat.mat_XsecR;
	mat_vXsecF 				= copy_mat.mat_vXsecF;
	mat_D 					= copy_mat.mat_D;
	mat_D_std 				= copy_mat.mat_D_std;
	mat_D_asym 				= copy_mat.mat_D_asym;
	mat_total_XsecS 		= copy_mat.mat_total_XsecS;
	mat_scatter_ratio 		= copy_mat.mat_scatter_ratio;
	mat_total_scatter_ratio = copy_mat.mat_total_scatter_ratio;	
	mat_Scatter_Matrix		= copy_mat.mat_Scatter_Matrix;
	mat_Scatter_Group		= copy_mat.mat_Scatter_Group;
	aniso_group_trans		= copy_mat.aniso_group_trans;
	mat_trans_relax_rate 		= copy_mat.mat_trans_relax_rate;
	set_labels();	
}
		

//--------------------------------------------------------------------------------------------------------------
// A function to read ANISN format input decks. This is where the cross sections are stored.
void Material::readANISN()  {
	long counter;
	int i,j,k;

	xsec_file.open( file_name );	// Open the file for reading			
	max_count 	= num_groups*(3+num_thermal+num_groups);
	values 		= new double[max_count];	// allocate an array to store the cross section values.
		
	getValues();	// Get values from the file
		
	counter = 0;
	for( i = 0; i < num_groups; i++ ) {  // Read group data
		mat_XsecA(i) = values[counter];
		counter++;
		mat_vXsecF(i) = values[counter];
		counter++;
		mat_XsecT(i) = values[counter];
		counter++;
						
		for( j = num_thermal; j > 0; j-- ) {
			if ( (i+j) < num_groups ) {
				mat_XsecS(i+j,i,0) = values[counter];
			}
			counter++;
		}
		mat_XsecS(i,i,0) = values[counter];
		counter++;
		  
		for( j = 1; j < num_groups; j++ ) {
			if ( (i-j) > -1 ) {
				mat_XsecS(i-j,i,0) = values[counter];
			}
			counter++;
		}
	}
	delete[] values;	// deallocate values. will rescale later.
	
	if ( scatter_order > 0 ) {		// Extract all higher order scattering matricies
		max_count = 2*num_groups*num_groups;
		values = new double[max_count];
		for( i = 1; i < scatter_order+1; i++ ) {
			getValues();
			counter = -1;
			for( j = 0; j < num_groups; j++ ) {
				for( k = num_groups; k > 0; k-- ) {
					counter++;
					if ( (k+j) < num_groups ) {
						mat_XsecS(k+j,j,i) = values[counter];
					}
				}
				counter++;
				mat_XsecS(j,j,i) = values[counter];

				for( k = 1; k < num_groups; k++ ) {
					counter++;
					if ( (j-k) > -1 ) {
						mat_XsecS(j-k,j,i) = values[counter];
					}
				}
			}
		}
		delete[] values;
	}
}
//Read a hand entered file
void Material::readASCII()  {
	int i,j,k;
	char card_title[80];
			
	xsec_file.open( file_name );
	xsec_file >> card_title;
	for( i = 0; i < num_groups; i++ ) { xsec_file >> mat_XsecT(i); }
	xsec_file >> card_title;
	for( i = 0; i < scatter_order+1; i++ ) {
		for( j = 0; j < num_groups; j++ ) { 
			for( k = 0; k < num_groups; k++ ) { xsec_file >> mat_XsecS(k,j,i); }
		}
	}
	for( i = 0; i < num_groups; i++ ) { mat_XsecA(i) = mat_XsecT(i)-mat_XsecS(i,i,0); }
}	

void Material::getValues() {
    int index, i,j;
	char col[4][18];
	int repeat;
	char *number_ptr;
	char *repeat_ptr;
	char *split_ptr;
	char temp_storage[18];
			
	index = 0;	// Initialize counter		
	while ( index < max_count ) {
		xsec_file.getline( buffer, buffer_length+1 );	// Read in an entire line (removes newline char)
		sscanf( buffer, "    %17s%17s%17s%17s", &col[0], &col[1], &col[2], &col[3] );
		for( i = 0; i < 4; i++ ) {
			//Search for repeat char
			strcpy( temp_storage, col[i] );
					
			number_ptr = temp_storage;
			repeat_ptr = temp_storage;
					
			split_ptr = strchr( temp_storage, 'R' );
			if( split_ptr ) {	// Then there is a repeat
				number_ptr = split_ptr + 1;
				sscanf( repeat_ptr, "%d", &repeat );
			} else {
				repeat = 0;
				sscanf( col[i],"%lf)", &values[index] ); // Read number				
			}
			sscanf( number_ptr,"%lf)", &values[index] ); // Read number
			if ( repeat ) { // Is there a repeat statement???
				for( j = 1; j < repeat; j++ ) {
					values[index + j] = values[index];
				}
				index = index + repeat - 1;
			}
			index++;
			if ( index >= max_count ) {	// Break loop to avoid writing past the bounds of value
				break;
			}
		}
	}
}

inline void Material::iso_group_transfer() { aniso_group_trans = false; }		
inline double Material::XsecT(long g) { return mat_XsecT(g); }
inline double Material::XsecA(long g) { return mat_XsecA(g); }
inline double Material::total_XsecS(long g) { return mat_total_XsecS(g); }
inline double Material::scatter_ratio(long g) { return mat_scatter_ratio(g); }
inline double Material::total_scatter_ratio(long g) { return mat_total_scatter_ratio(g); }
inline double Material::vXsecF(long g) { return mat_vXsecF(g); }
inline double Material::trans_relax_rate(long g) { return mat_trans_relax_rate(g); }
inline double Material::XsecS(long g_from, long g_to, long s_order) { 
	if ( aniso_group_trans || (s_order == 0) || (g_from == g_to) ) {
		return ( s_order > scatter_order ? 0.0 : mat_XsecS(g_from,g_to,s_order) ); } else { return 0.0; }
}
inline double Material::XsecR(long g, long s_order )  { return ( s_order > scatter_order ? mat_XsecT(g) : mat_XsecR(g,s_order) ); }
inline double Material::D(long g, long coef_num ) { return mat_D_std(g,coef_num); }
inline double Material::D_full(long g_from, long g_to, long coef_num) { return mat_D(g_from,g_to,coef_num); }
inline double Material::D_asym(long g_from, long g_to, long coef_num) { return mat_D_asym(g_from,g_to,coef_num); }
inline LegendrePolynomial& Material::Scatter_Matrix(long g_from, long g_to) { return mat_Scatter_Matrix(g_from, g_to); }
inline Discrete_PDF& Material::Scatter_Group(long g) { return mat_Scatter_Group(g); }
inline long Material::getMatID() { return mat_id; }

//ostream& operator<<( ostream &o, Material &m );
ostream& operator<<( ostream &o, Material &m ) {
	o << m.mat_XsecT << m.mat_XsecS << m.mat_XsecA << m.mat_XsecR << m.mat_vXsecF << m.mat_D << m.mat_D_std << m.mat_D_asym << m.mat_total_XsecS << m.mat_scatter_ratio << m.mat_total_scatter_ratio << m.mat_trans_relax_rate;
	return o;
}