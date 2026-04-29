//***********************************************************************************************************
// The Particle Class. 
// Written by William R. Prucka
//
// This particle is used in the monte carlo portion of the code. It contains a pointer to
// the random number function so that it can access it.
//

#include "Particle.h"
#include "Ordinate.h"
#include <iostream.h>

Particle::Particle() {
	numCol = 0;
}
Particle::Particle( double pos[], Ordinate &ord, double W, long R, long en ) {
	position[0] = pos[0]; 
	position[1] = pos[1]; 
	position[2] = pos[2];
	direction = ord;
	weight = W;
	region = R;
	numCol = 0;
	energy = en;
}
Particle::Particle(const Particle &old_Particle) {
	(*this) = old_Particle;
}
Particle& Particle::operator=( const Particle &assign_particle ) {
	int i;
            
	for( i = 0; i < 3; i++ ) {
		position[i] = assign_particle.position[i];
	}
	direction = assign_particle.direction;
	weight  = assign_particle.weight;
	region  = assign_particle.region;
	numCol  = assign_particle.numCol;
	energy  = assign_particle.energy;	
	return (*this);
}
Particle::~Particle() {}
void Particle::scatter( double mu, double phi ) { 
	direction.rotate( mu, phi); 
    numCol++;	
}
inline void Particle::translate( double dist ) {
	position[0] += direction.getCosine(0)*dist;
	position[1] += direction.getCosine(1)*dist;
	position[2] += direction.getCosine(2)*dist;
}
inline void Particle::setWeight( double newWeight ) { weight = newWeight; }
inline void Particle::setEnergy( long newEnergy ) { energy = newEnergy; }
inline void Particle::setRegion( long RegID ) { region = RegID; }
inline void Particle::setPosition(int pos, double new_pos) { position[pos] = new_pos; };
inline long Particle::getEnergy() const { return energy; }
inline double Particle::getWeight() const { return weight; }  
inline long Particle::getRegion() const { return region; }
inline long Particle::getCollisions() const { return numCol; }
inline double Particle::getPosition(int pos) const { return position[pos]; };
inline double Particle::getDirection(int pos) const { return direction.getCosine(pos); }
inline double Particle::get_pos() const { return position[2]; };
inline double Particle::get_dir() const { return direction.getCosine(2); }
		
ostream& operator<<( ostream &o, Particle &part );
ostream& operator<<( ostream &o, Particle &part ) {
	o 	<< "|Particle Object-->\n"
      	<< "Region: " << part.getRegion() << " Energy: " << part.getEnergy() << " Weight: " 
        << part.getWeight() << " NumCol: " << part.getCollisions() << "\n"
      	<< "Position: (" << part.getPosition(0) << "," << part.getPosition(1) 
  		<< "," << part.getPosition(2) << ")\n"
		<< "Direction: (" << part.getDirection(0) << "," << part.getDirection(1) 
		<< "," << part.getDirection(2) << ")\n"
 		<< endl;
	return o;
}
