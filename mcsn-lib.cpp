#include <math.h>
#include <iostream.h>
#include "Array.cpp"
#include "Discrete_PDF.cpp"
#include "LegendrePolynomial.cpp"
#include "Beam.cpp"
#include "Material.cpp"
#include "Region_1D.cpp"
#include "Voxel_Mesh_1D.cpp"
#include "Transport_Problem_1D.cpp"

//------------------------------------------------------------------------------------------------/
template<class T> inline T max( T first, T second ) { return ( first > second ? first : second ); }
template<class T> inline T min( T first, T second ) { return ( first < second ? first : second ); }
//------------------------------------------------------------------------------------------------/
template<class RAY_TYPE>
class Ray_Tracker {
	public:
		Ray_Tracker() {}
		~Ray_Tracker() {}
		void set_material(Material *mat) { m = mat; }
		double	transport_dist( RAY_TYPE &r );
		bool	interact( RAY_TYPE &r );			//Return Value: TRUE-Alive, FALSE-Terminated

	private:
		Material	*m;
};
double Ray_Tracker<Particle>::transport_dist() { return = -1.0*log( sprng(stream) )/m->XsecT(init_energy); }
bool Ray_Tracker<Particle>::interact() {}

//------------------------------------------------------------------------------------------------/
template<long DIM>
class Vector {
	public:
		Vector() {}
		Vector( double v[] ) { 
			for( long i = 0; i < DIM; i++ ) { coords[i] = v[i]; } 
		}
		double dot_product( Vector<DIM> &a ) {
			double dp = coords[0]*a.coords[0];
			for( long i = 1; i < DIM; i++ ) { dp += coords[i]*a.coords[i]; }
			return dp;
		}
		double magnitude() {
			double mag = coords[0]*coords[0];
			for( long i = 1; i < DIM; i++ ) { mag += coords[i]*coords[i]; }
			return sqrt(mag);
		}
		double component(long i) { return coords[i]; }
	private:
		double coords[DIM];
};
//------------------------------------------------------------------------------------------------/
class Point {
	public:
		Point() {}
		Point( double coords[] ) { set_position(coords); }
		void set_position( double coords[] ) { 
			for( long i = 0; i < 3; i++ ) { xyz_coords[i] = coords[i]; } 
		}
		double position(long i) const { return xyz_coords[i]; }

		friend ostream &operator<<(ostream &o, Point &p);
	protected:
		double xyz_coords[3];
};
ostream &operator<<(ostream &o, Point &p) {
	o << "%BASE CLASS| Point | Coords = (" << p.xyz_coords[0] << "," << p.xyz_coords[1] 
			<< ","<< p.xyz_coords[2] << ")" << endl;
	return o;
}
//------------------------------------------------------------------------------------------------/
class Direction {
	public:
		Direction() {}
		Direction( double coords[] ) { set_direction(coords); }
		void set_direction( double coords[] ) { 
			for( long i = 0; i < 3; i++ ) { cosines[i] = coords[i]; }
			update();
		}
		double direction(long i) const { return cosines[i]; }

		void rotate( double R_cos_theta, double R_phi ) {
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

		friend ostream &operator<<(ostream &o, Direction &p);
	protected:
		double cosines[3];
	private:
		void update() {
			cos_theta = cosines[2];
			sin_theta = sqrt( 1.0 - cosines[2]*cosines[2] );
			cos_phi = cosines[0]/sin_theta;
			sin_phi = cosines[1]/sin_theta;
		}
		double cos_theta;
		double sin_theta;
		double cos_phi;
		double sin_phi;
};
ostream &operator<<(ostream &o, Direction &d) {
	o << "%BASE CLASS| Direction | Cosines = (" << d.cosines[0] << "," << d.cosines[1] << "," << d.cosines[2] << ")" << endl;
	return o;
}
//------------------------------------------------------------------------------------------------/
class Ray : public Point, public Direction {
	public:
		Ray() {}
		Ray( double coords[], double cosines[] ) : Point(coords), Direction(cosines) {}
		Ray( Point &init_pnt, Direction &init_dir ) : Point(init_pnt), Direction(init_dir) {}
		void translate(double dist) {
			xyz_coords[0] += cosines[0]*dist; 
			xyz_coords[1] += cosines[1]*dist;
			xyz_coords[2] += cosines[2]*dist;
		}
};
ostream &operator<<(ostream &o, Ray &r) {
	o << "%CLASS| Ray->Point,Direction | Member Vars:\n" << "     " << static_cast<Point>(r) << "     " << static_cast<Direction>(r);
	return o;
}
//------------------------------------------------------------------------------------------------/
class Particle : public Ray {
	public:
		Particle() {}
		
		void setEnergy( long new_en ) { energy = new_en; }
		long getEnergy() const { return energy; }
		long setCollisions(long num_col) { num_collisions = num_col; }
		long getCollisions() const { return energy; }
		void scatter( double mu, double phi ) {
			rotate(mu,phi);
			num_collisions++;
		}
		friend ostream &operator<<(ostream &o, Particle &p);
	protected:
		long	energy;
		long	num_collisions;
		double	weight;
};
ostream &operator<<(ostream &o, Particle &p) {
	o << "%CLASS| Particle->Ray->Point,Direction | Member Vars:\n" << static_cast<Ray>(p) 
		<< "%Energy = " << p.energy << " Num_Col = " << p.num_collisions << " Weight = " << p.weight << endl;
	return o;
}
//------------------------------------------------------------------------------------------------/
class Surface {
public:
	virtual void print( ostream &o ) {}
	virtual void intersect( Ray &d_pnt, double &distance, bool &inside, bool &hit) {}
	virtual bool is_inside( Point &pnt ) { return false; }
protected:
};
//------------------------------------------------------------------------------------------------/
class Quadric : public Surface {
	public:
		virtual void print( ostream &o ) {}
		virtual void intersect( Ray &d_pnt, double &distance, bool &inside, bool &hit) {}
		virtual bool is_inside( Point &pnt ) { return false; }

	protected:
		void quadric( double A, double B, double C, double &distance, bool inside, bool &hit ) {
			double Q;

			Q = B*B - A*C;
			if ( Q < 0.0 ) {
				hit = false;
				return;
			}

			if (inside) { //inside the surface
				if ( B <= 0.0 ) { //headed away from surface
					if (A > 0.0) { //but, surface curving up
						hit = true; //always a hit in this case
						distance = (sqrt(Q) - B)/A;
						return;
					} else { //surface curving away and headed in
						hit = false; //never a hit in this case
						return;
					}
				} else { //headed toward the surface
					hit = true; //always a hit in this case
					distance = max( 0.0, -C/(sqrt(Q) + B));
					return;
				}
			}
			//Must be outside the surface
			if (B >= 0) { //headed away
				if (A >= 0) { //surface curves away
					hit = false; //never a hit in this case
					return;
				} else { //surface curves up
					hit = true; //always a hit in this case
					distance = -(sqrt(Q) + B)/A;
					return;
				}
			} else { //headed toward the surface
				hit = true; //always a hit in this case
				distance = max(0.0, C/(sqrt(Q) - B));
				return;
			}
		}
};
//----------------------------------------------------------------------------------------------------------------------------/
class Sphere : public Quadric {
public:
	Sphere() {};
	Sphere(double origin[], double rad ) : center(origin) {
		radius = rad;
	}
	virtual void print( ostream &o ) {
		o	<< "%CLASS| Sphere->Arb_Quadric->Surface | Values:\n" << "     " << center
			<< "     %Radius = " << radius << endl;
	}
	virtual void intersect( Ray &r, double &distance, bool &inside, bool &hit) {
		double A = 1.0, B = 0.0, C = 0.0;

		for ( long i = 0; i < 3; i++ ) {
			B += r.direction(i)*( r.position(i) - center.position(i) );
			C += ( r.position(i) - center.position(i) )*( r.position(i) - center.position(i) );
		}
		C = C - radius*radius;

		cout << A << " " << B << " " << C << endl;
		quadric(A,B,C,distance,inside,hit); // Get the generic quadric solution
	}
	virtual bool is_inside( Point &pnt ) {
		if ( ((pnt.position(0) - center.position(0))*(pnt.position(0) - center.position(0)) +
			  (pnt.position(1) - center.position(1))*(pnt.position(1) - center.position(1)) +
			  (pnt.position(2) - center.position(2))*(pnt.position(2) - center.position(2)) + radius*radius) > 0.0 ) {
			return false;
		} else {
			return true;
		}
	}
private:
	double				radius;
	Point				center;
};
//----------------------------------------------------------------------------------------------------------------------------/
class Cylinder : public Quadric {
public:
	Cylinder() {};
	Cylinder(double origin[], double orient[], double rad ) : center(origin), axis(orient) { radius = rad; }

	virtual void print( ostream &o ) {
		o	<< "%CLASS| Cylinder->Arb_Quadric->Surface | Values:\n" << "     " << center
			<< "     %Radius = " << radius << endl;
	}
	virtual void intersect( Ray &r, double &distance, bool &inside, bool &hit) {
		double A, B, C;
		double dif[3];
		double temp1;

		dif[0] = r.position(0)-center.position(0);
		dif[1] = r.position(1)-center.position(1);
		dif[2] = r.position(2)-center.position(2);

		temp1 = (dif[0]*axis.direction(0) + dif[1]*axis.direction(1) + dif[2]*axis.direction(2));
			
		A = 1.0 - (   r.direction(0)*axis.direction(0) 
					+ r.direction(1)*axis.direction(1)
				    + r.direction(2)*axis.direction(2) );

		B =   r.direction(0)*(dif[0]-axis.direction(0)*temp1)
			+ r.direction(1)*(dif[1]-axis.direction(1)*temp1)
			+ r.direction(2)*(dif[2]-axis.direction(2)*temp1);

		C = (dif[0]*dif[0] + dif[1]*dif[1] + dif[2]*dif[2]) - temp1*temp1 - radius*radius;
		quadric(A,B,C,distance,inside,hit); // Get the generic quadric solution
	}
	virtual bool is_inside( Point &pnt ) {
		double dif[3];
		double temp1;

		dif[0] = r.position(0)-center.position(0);
		dif[1] = r.position(1)-center.position(1);
		dif[2] = r.position(2)-center.position(2);
		temp1 = (dif[0]*axis.direction(0) + dif[1]*axis.direction(1) + dif[2]*axis.direction(2));

		if( (dif[0]*dif[0] + dif[1]*dif[1] + dif[2]*dif[2]) - temp1*temp1 - radius*radius > 0.0 ) {
			return false;
		} else {
			return true;
		}
	}
	double getRadius() const { return radius; }
private:
	double				radius;
	Point				center;
	Direction			axis;
};

class Plane : public Quadric {
public:
	Plane() {};
	Plane( double origin[], double orient[] ) : center(origin), normal(orient) {}
	virtual void print( ostream &o ) {
		o	<< "%CLASS| Plane->Arb_Quadric->Surface | Values:\n" << "     " << center << "     " << normal;
	}
	virtual void intersect( Ray &r, double &distance, bool &inside, bool &hit) {
		double A, B, C;

		A = 0.0;
		B = (   r.direction(0)*normal.direction(0) 
				+ r.direction(1)*normal.direction(1)
				+ r.direction(2)*normal.direction(2) );
		C =		normal.direction(0)*r.position(0)-center.position(0)
				+ normal.direction(1)*r.position(1)-center.position(1)
				+ normal.direction(2)*r.position(2)-center.position(2);

		quadric(A,B,C,distance,inside,hit); // Get the generic quadric solution
	}
	virtual bool is_inside( Point &pnt ) {
		if( ((pnt.position(0)-center.position(0))*normal.direction(0) +
			(pnt.position(1)-center.position(1))*normal.direction(1) +
			(pnt.position(2)-center.position(2))*normal.direction(2)) > 0.0 ) { 
			return false; // Particle Outside
		} else { return true; }	//On surface is deemed inside.
	}
private:
	Point				center;
	Direction			normal;
};
/*

class Region {	//Simply Connected Only.
public:
	Region() : surf(0), surf_orientation(0), num_surfaces(0), current_surface(0) {}
	Region(long num_surf) : num_surfaces(num_surf), current_surface(0) {
		surf = new Surface*[num_surfaces];
		surf_orientation = new bool[num_surfaces];
	}
	~Region() {
		if ( num_surfaces ) {
			delete[] surf;
			delete[] surf_orientation;
		}
	}
	void add_surface( Surface *s, bool orient ) {
		surf[current_surface] = s;
		surf_orientation[current_surface] = orient;
		current_surface++;
	}
	void track( RAY_TYPE &r, double trans_dist ) {
		double dist;
		bool hit;
		long surf_hit

		for( long i = 0; i < num_surfaces; i++ ) {
			surf[i] -> intersect( r, dist, surf_orientation[i], hit);
			if ( hit && (dist < trans_dist) ) { 
				trans_dist = dist;
				surf_hit = i;
			} 
		}
	}

private:
	Surface **surf;
	bool	*surf_orientation;
	long	next_region;
	long	num_surfaces;
	long	current_surface;
	MESH_TYPE		*mesh;
	TRACK_ENGIN		*engin;
};
 */
template<class RAY_TYPE, class MESH_TYPE>
class Region {	//Simply Connected Only.
public:
	Region() : surf(0), surf_orientation(0), num_surfaces(0), current_surface(0) {}
	Region(long num_surf) : num_surfaces(num_surf), current_surface(0) {
		surf = new Surface*[num_surfaces];
		surf_orientation = new bool[num_surfaces];
	}
	~Region() {
		if ( num_surfaces ) {
			delete[] surf;
			delete[] surf_orientation;
		}
	}
	void add_surface( Surface *s, bool orient ) {
		surf[current_surface] = s;
		surf_orientation[current_surface] = orient;
		current_surface++;
	}
	void track( RAY_TYPE &r ) {
		double	dist;
		bool	hit;
		long	surf_hit;
		bool	inside_region = true;
		double	trans_dist;
		long	i;

		while( inside_region ) {
			trans_dist = tracker.transport_dist();	// Step 1: Get Distance Travelled

			for( i = 0; i < num_surfaces; i++ ) {
				surf[i] -> intersect(r, dist, surf_orientation[i], hit);
				if ( hit && (dist < trans_dist) ) { 
					trans_dist = dist;
					surf_hit = i;
					inside_region = false;
				} 
			}
			tally_mesh->tally(r,trans_dist);
			r.translate(trans_dist);
			if ( ! inside_region ) {
				region(i)->track(r);
				return;
			}
			inside_region = tracker.interact(r);
		}
	}

private:
	Array<1,Surface*>	surf;
	Array<1,Region*>	region;
	Array<1,bool>		surf_orientation;
	Mesh*				tally_mesh;
	Ray_Tracker<RAY_TYPE>	tracker;
	Mesh<MESH_TYPE>			*tally_mesh;
	Material				*mat;
	long	num_surfaces;
	long	current_surface;
};
//A simple program to test my Ray Tracing system
int main() {
	Surface *surf;
	double  center[] = { 0.0, 0.0, 0.0 };
	double  position[] = { 5.0, 0.0, 0.0 };
	double  direction[] = { -1.0, 0.0, 0.0 };
	double	radius = 1.0;
	bool	inside = false;
	bool	hit = false;
	double  dist;
	Ray		r(position,direction);

	surf = new Sphere(center,radius);
	surf -> print(cout);
	surf ->intersect(r,dist,inside,hit);

	cout << "Hit = " << hit << " Inside = " << inside << " Dist = " << dist << endl;
	cout << r;
	return 0;
}