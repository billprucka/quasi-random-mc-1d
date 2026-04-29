#ifndef PARTICLE_H
#define PARTICLE_H
#include "Ordinate.h"
class Particle {
	public:
		Particle();
		Particle( double pos[], Ordinate &ord, double W, long R, long en );
		Particle(const Particle &old_Particle);
		Particle& operator=( const Particle &assign_particle );
		~Particle();

		void scatter( double mu, double phi );
		void translate( double dist );
		void setWeight( double newWeight );
		void setEnergy( long newEnergy );
		void setRegion( long RegID );
		void setPosition(int pos, double new_pos);
		long getEnergy() const;
		double getWeight() const;
		long getRegion() const;
		long getCollisions() const;
		double getPosition(int pos) const;
		double getDirection(int pos) const;
		double get_pos() const;	//used for 1d
		double get_dir() const;	// used for 1d
	private:
 		double position[3];
		Ordinate direction;
		double weight;
		long region;
		long numCol;
		long energy;
};
#endif
