//------------------------------------------------------------------------------
// The Beam Class.
// Written by William R. Prucka
//
// A particle beam. Contains a spectrum that can be sampled to yield particles. 
// It is by default a cylindrical beam centered at "position" with 
// "orientation". It has a radius that can be set to zero for pencil beam 
// calculations.
//
//
#include "Beam.h"
#include <math.h>
#include "Particle.h"
#include "Ordinate.h"
#include "Discrete_PDF.h"

Beam::Beam() {}
Beam::Beam( double cur, double pos[], const Ordinate &orien, double rad, long Ngroups, Array<1,double> &spect ) { 
	init( cur, pos, orien, rad, Ngroups, spect );
}
Beam::~Beam() {}
const Beam& Beam::operator=( const Beam &assign_beam ) {
	position[0] = assign_beam.position[0];
	position[1] = assign_beam.position[1];
	position[2] = assign_beam.position[2];

	orientation = assign_beam.orientation;
	spectrum = assign_beam.spectrum;
	radius = assign_beam.radius;
	current = assign_beam.current;
	return (*this); 
}
Beam::Beam( const Beam &copy_beam ) { 
	(*this) = copy_beam;
}
void Beam::init( double cur, double pos[], const Ordinate &orien, double rad, long Ngroups, Array<1,double> spect ) {
	position[0] = pos[0];
	position[1] = pos[1];
	position[2] = pos[2];
	
	current = cur;
	spectrum.init(Ngroups, spect);
	orientation = orien;
	radius = rad;

	cos_theta = orientation.getCosine(2);
	sin_theta = sqrt( 1.0 - orientation.getCosine(2)*orientation.getCosine(2) );
	cos_phi = orientation.getCosine(0)/sin_theta;
	sin_phi = orientation.getCosine(1)/sin_theta;
}
// Extract a particle from the beam. Calculated position of particle by assuming a scattering angle of pi/2 and a variable
// azimuthal angle.
Particle Beam::sample() {
	double rad;
	double cosThetaPrime, sinThetaPrime;
	double StartPosition[3];

	if ( radius ) {
		rad = radius*sqrt( sprng(stream) );
		cosThetaPrime = 2.0*sprng(stream)-1.0;
		sinThetaPrime = sqrt(1.0-cosThetaPrime*cosThetaPrime);

		StartPosition[0] = rad*( cos_theta*cosThetaPrime*cos_phi - sin_phi*sinThetaPrime ) + position[0];
		StartPosition[1] = rad*( cos_theta*cosThetaPrime*sin_phi + cos_phi*sinThetaPrime ) + position[1];
		StartPosition[2] = rad*( -cosThetaPrime*sin_theta ) + position[2];
	} else {
		StartPosition[0] = position[0];
		StartPosition[1] = position[1];
		StartPosition[2] = position[2];				
	}
			
	//Started in region 0 with weight 1.0. Energy group is sampled from the spectrum.
	return Particle( StartPosition, orientation, 1.0, 0, spectrum.sample( sprng(stream) ) );
}
inline double Beam::get_radius() const { return radius; }
inline double Beam::get_current() const { return current; }
inline Ordinate Beam::get_orientation() const { return orientation; }
inline double Beam::get_cos() const { return orientation.getCosine(2); }
inline double Beam::get_cos(long i) const { return orientation.getCosine(i); }
inline double Beam::get_pos(long i) const { return position[i]; }
inline double Beam::get_group_wgt( long g ) const { return spectrum.getBinWidth(g); }


ostream& operator<<( ostream &o, const Beam &beam ) {
	o 	<< "|Beam Object-->\n" 
		<< "Position: (" << beam.get_pos(0) << "," << beam.get_pos(1) << "," << beam.get_pos(2) << ") " 
		<< "Orientation: (" << beam.get_cos(0) << "," << beam.get_cos(1) << "," << beam.get_cos(2) << ")\n "
		<< "Current: " << beam.get_current() << " Radius: " << beam.get_radius() << endl;
	return o;
}
