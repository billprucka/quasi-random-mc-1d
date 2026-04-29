#include <iostream.h>

//***********************************************************************************************************
// The Region Class
//
// This class is intended for use in a monte carlo code. Maybe someday it will be a base class for 
// any arbitrary region. Currently it is only for a rectangular region.
//
class Region {
	public:
		double		PlaneH[3];		// UPPER Planar Boundaries (x,y,z)
		double		PlaneL[3];		// LOWER Planar Boundaries (x,y,z)
		long		RegionH[3];	  	// REGION entered crossing UPPER Planar Boundaries (x,y,z)
		long		RegionL[3];		// REGION entered crossing LOWER Planar Boundaries (x,y,z)
		long		RegionID;
		long		mat;
		
		Region() {}
		Region(long RegNum, long m, double Bounds[] ) { init( RegNum, m, Bounds ); }
		Region( const Region& copy_reg ) { copy( copy_reg ); }
		~Region() {}
		
		const Region& operator=( const Region& right_reg ) {
         	copy( right_reg );
			return (*this);
		}
				
		void init( long RegNum, long m, double Bounds[] ) {
			int i;
			for( i = 0; i < 3; i++ ) {
				PlaneH[i] = Bounds[2*i+1];
				PlaneL[i] = Bounds[2*i]; 
				RegionH[i] = -1;
				RegionL[i] = -1;
			}
			RegionID = RegNum;
			mat = m;
		}
		
		void copy( const Region& copy_reg ) {
			int i;
			for( i = 0; i < 3; i++ ) {
				PlaneH[i] 	= copy_reg.PlaneH[i];
				PlaneL[i] 	= copy_reg.PlaneL[i]; 
				RegionH[i] 	= copy_reg.RegionH[i];
				RegionL[i] 	= copy_reg.RegionL[i];
			}
			RegionID 	= copy_reg.RegionID;
			mat			= copy_reg.mat;
		}

		int isInside( double Coords[] ) const {		//Check to see if a coordinate is inside the region
			if( ( Coords[0] <= PlaneH[0] && PlaneL[0] <= Coords[0] ) &&
				( Coords[1] <= PlaneH[1] && PlaneL[1] <= Coords[1] ) &&
				( Coords[2] <= PlaneH[2] && PlaneL[2] <= Coords[2] ) ) {
				return 1;     
			}
			return 0;
		}

		//Particle tracking routine. Allows the region to determine where the neutron ends up.
		void track( Particle &part, double &dist ) const {
			int hit;
			double temp_dist = 0.0;
			double direction;
			int i;

			// Calculate intersection with initialRegions' bounding planes
			// NOTE: Assuming particle is inside the region. Therefore if it just entered the region, I am ignoring that the
			// particle may trivially intersect the boundary of entry...
			for( i = 0; i < 3; i++ ) {
            direction = part.getDirection(i);
				hit = 0;
				if ( direction > 0 ) {  
					plane(  PlaneH[i],  part.getPosition(i), direction, temp_dist, 1, hit);
					if ( hit && (temp_dist <= dist) ) {
						dist = temp_dist;
						part.setRegion( RegionH[i] );
					}    
				} else {    
					plane( PlaneL[i], part.getPosition(i), direction, temp_dist, 0, hit);
					if ( hit && (temp_dist <= dist) ) {
						dist = temp_dist;
						part.setRegion( RegionL[i] );
					}
				}
			}
			part.translate( dist );
		}
		
	    // calculates intersections with planes, useful for this example
		void plane( double intercept, double pos, double dir, double &dist, int inside, int &hit) const {
			if( (inside && (dir > 0.0)) || ( ( !inside && (dir < 0.0)) )) {
				hit = 1;
				dist = max(0.0, (intercept - pos)/dir );
			} else {
				hit = 0;
			}
		}
		
		void setMaterial( long m ) { mat = m; }
		long getMaterial() const { return mat; }
		double get_upper_bound( long i ) const { return PlaneH[i]; }
		double get_lower_bound( long i ) const { return PlaneL[i]; }
};
ostream& operator<<( ostream &o, const Region &reg );
//Debugging op.
ostream& operator<<( ostream &o, const Region &reg ) {
	o 	<< "|________________________________________________________________________________|\n"
   	<< "|Region Object\n"
      << "I am region " << reg.RegionID << ".\n"
      << "My high planes are (" << reg.PlaneH[0] << "," << reg.PlaneH[1] << "," << reg.PlaneH[2] << ")\n"
      << "Hits send you to reg ("  << reg.RegionH[0] << "," << reg.RegionH[1] << "," << reg.RegionH[2] << ")\n"
		<< "My low planes are (" << reg.PlaneL[0] << "," << reg.PlaneL[1] << "," << reg.PlaneL[2] << ")\n"
      << "Hits send you to reg ("  << reg.RegionL[0] << "," << reg.RegionL[1] << "," << reg.RegionL[2] << ")\n"
 		<< endl;
	return o;
}