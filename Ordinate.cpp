//**********************************************************************************************************
// Ordinate class to handle direction. This class is currently used for both monte carlo and the
// transport solvers. It should be general enough for most people's purposes.
//
#include <math.h>
#include "Ordinate.h"

Ordinate::Ordinate() {}
Ordinate::Ordinate( double cosx, double cosy, double cosz ) { 
	init( cosx, cosy, cosz );
	setWeight(0.0);
}
Ordinate::Ordinate( double coses[] ) {
	init( coses[0], coses[1], coses[2] );
	setWeight(0.0);
}
Ordinate::Ordinate( double coses[], double wgt ) {
	init( coses[0], coses[1], coses[2] );
	setWeight(wgt);
}
Ordinate::Ordinate( double cosx, double cosy, double cosz, double wgt ) { 
	init( cosx, cosy, cosz ); 
	setWeight(wgt);
}
Ordinate::Ordinate( const Ordinate &old_ordinate ) { 
	init( old_ordinate.cosines[0], old_ordinate.cosines[1], old_ordinate.cosines[2] );
	setWeight( old_ordinate.weight );
}
Ordinate::Ordinate( double cosz, double wgt ) {
	double other_cos = sqrt( 0.5*(1.0 - cosz*cosz) );
	init( other_cos, other_cos, cosz );
	setWeight( wgt );
}
Ordinate::~Ordinate() {}
const Ordinate& Ordinate::operator=( const Ordinate &assign_ordinate ) { 
	init( assign_ordinate.cosines[0], assign_ordinate.cosines[1], assign_ordinate.cosines[2] );
	setWeight( assign_ordinate.weight );
	return (*this);
}
void Ordinate::init( double cosx, double cosy, double cosz ) {
	cosines[0] = cosx;
	cosines[1] = cosy;
	cosines[2] = cosz;
	normalize();
}
void Ordinate::init( double cosx, double cosy, double cosz, double wgt ) {
	init( cosx, cosy, cosz );
	setWeight( wgt );
}
// Updates the other stored quantities after a rotation has occured.
void Ordinate::update() {
	cos_theta = cosines[2];
	sin_theta = sqrt( 1.0 - cosines[2]*cosines[2] );
	cos_phi = cosines[0]/sin_theta;
	sin_phi = cosines[1]/sin_theta;
}
// Rotates an Ordinate by a specified angle theta and phi measured from the ordinate.
void Ordinate::rotate( double R_cos_theta, double R_phi ) {
	double R_cos_phi, R_sin_phi;
	double R_sin_theta;
	
	R_sin_theta = sqrt( 1.0 - R_cos_theta*R_cos_theta );
	R_cos_phi = cos(R_phi);
	R_sin_phi = sin(R_phi);
			
	if ( cos_theta != 1 ) {
		cosines[0] = cosines[0]*R_cos_theta + R_sin_theta*(cosines[2]*cos_phi*R_cos_phi - R_sin_phi*sin_phi);
		cosines[1] = cosines[1]*R_cos_theta + R_sin_theta*(cosines[2]*sin_phi*R_cos_phi + R_sin_phi*cos_phi);
		cosines[2] = cosines[2]*R_cos_theta - R_sin_theta*sin_theta*R_cos_phi;
	}
	else {
		cosines[0] = R_sin_theta*R_cos_phi;
		cosines[1] = R_sin_theta*R_sin_phi;
		cosines[2] = R_cos_theta;
	}
    update();	// calculates new sin theta, cos theta, sin phi, cos phi
}
void Ordinate::normalize() {		// allows the user to renormalize the ordinate if nec.
	double factor = sqrt( cosines[0]*cosines[0] + cosines[1]*cosines[1] + cosines[2]*cosines[2] );
	cosines[0] /= factor;
	cosines[1] /= factor;
	cosines[2] /= factor;
	update();
}
inline double Ordinate::getCosine( int i ) const { return cosines[i]; }
inline double Ordinate::getCosine() const { return cos_theta; }
inline void Ordinate::setWeight( double wgt ) { weight = wgt; }
inline double Ordinate::getWeight() const { return weight; }
		
