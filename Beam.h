#ifndef BEAM_H
#define BEAM_H

#include "Particle.h"
#include "Ordinate.h"
#include "Discrete_PDF.h"
class Beam {
	public:
		Beam();
		Beam( double cur, double pos[], const Ordinate &orien, double rad, long Ngroups, Array<1,double> &spect );
		const Beam& operator=( const Beam &assign_beam );
		Beam( const Beam &copy_beam );
		~Beam();

		void init( double cur, double pos[], const Ordinate &orien, double rad, long Ngroups, Array<1,double> spect );
		Particle sample();

		double get_radius() const;
		double get_current() const;
		Ordinate get_orientation() const;
		double get_cos() const;
		double get_group_wgt( long g ) const;
		double get_cos(long i) const;
		double get_pos(long i) const;	
			
	private:
		double			cos_theta, sin_theta, cos_phi, sin_phi;
		double 			position[3];
		Ordinate 		orientation;
		double 			radius;
		Discrete_PDF	spectrum;
		double			current;
};

ostream& operator<<( ostream &o, const Beam &beam );

#endif
