/*
 * System.cpp
 *
 *  Created on: Nov 8 2012
 *      Author: dh4gan
 */

#include "System.h"
#include "Constants.h"
#include <iostream>
#include <stdio.h>
#include <algorithm>
#include <stdexcept>

namespace {
struct Disc {
    double x, y, r;
};

double occultedArea(const vector<Disc> &discs)
{
    const double circle = 2.0 * acos(-1.0);
    double area = 0.0;
    for (size_t i = 1; i < discs.size(); ++i)
        if (hypot(discs[i].x, discs[i].y) + discs[0].r <= discs[i].r)
            return 1.0;
    for (size_t i = 0; i < discs.size(); ++i)
    {
        const Disc &a = discs[i];
        bool duplicate = false;
        for (size_t j = 1; j < i; ++j)
            if (discs[j].x == a.x && discs[j].y == a.y && discs[j].r == a.r)
                duplicate = true;
        if (duplicate) continue;
        vector<double> angles;
        angles.push_back(0.0);
        angles.push_back(circle);
        for (size_t j = 0; j < discs.size(); ++j)
        {
            if (i == j) continue;
            const Disc &b = discs[j];
            double dx = b.x - a.x, dy = b.y - a.y;
            double d = hypot(dx, dy);
            if (d == 0.0 || d >= a.r + b.r || d <= fabs(a.r - b.r)) continue;
            double mid = atan2(dy, dx);
            double offset = acos(max(-1.0, min(1.0, (a.r*a.r + d*d - b.r*b.r)/(2.0*a.r*d))));
            for (int sign = -1; sign <= 1; sign += 2)
            {
                double angle = fmod(mid + sign * offset + circle, circle);
                if (angle < 0.0) angle += circle;
                angles.push_back(angle);
            }
        }
        sort(angles.begin(), angles.end());
        for (size_t k = 1; k < angles.size(); ++k)
        {
            double lo = angles[k-1], hi = angles[k], mid = (lo + hi) / 2.0;
            double x = a.x + a.r*cos(mid), y = a.y + a.r*sin(mid);
            bool insideSource = hypot(x - discs[0].x, y - discs[0].y) <= discs[0].r;
            bool insideBlocker = false;
            for (size_t j = 1; j < discs.size(); ++j)
            {
                if (j == i) continue;
                double d = hypot(x - discs[j].x, y - discs[j].y);
                if (d < discs[j].r && !(discs[j].x == a.x && discs[j].y == a.y && discs[j].r == a.r))
                    insideBlocker = true;
            }
            if ((i == 0 && insideBlocker) || (i != 0 && insideSource && !insideBlocker))
                area += 0.5 * (a.r*a.r*(hi-lo) + a.r*a.x*(sin(hi)-sin(lo))
                               + a.r*a.y*(cos(lo)-cos(hi)));
        }
    }
    return max(0.0, min(1.0, area / (acos(-1.0)*discs[0].r*discs[0].r)));
}

vector<int> orbitOrder(const vector<int> &centre, int count)
{
    if (centre.size() != static_cast<size_t>(count))
        throw invalid_argument("OrbitCentre must be specified for every body");
    vector<int> state(count, 0), order;
    for (int i = 0; i < count; ++i)
    {
        if (centre[i] > count || centre[i] == i + 1)
            throw invalid_argument("Invalid OrbitCentre for body " + to_string(i + 1));
    }
    for (int i = 0; i < count; ++i)
    {
        vector<int> path;
        int body = i;
        while (body >= 0 && state[body] == 0)
        {
            state[body] = 1;
            path.push_back(body);
            body = centre[body] > 0 ? centre[body] - 1 : -1;
        }
        if (body >= 0 && state[body] == 1)
            throw invalid_argument("OrbitCentre references contain a cycle");
        for (vector<int>::reverse_iterator it = path.rbegin(); it != path.rend(); ++it)
        {
            state[*it] = 2;
            order.push_back(*it);
        }
    }
    return order;
}
}

System::System()
    {
    name = "System";
    bodies = vector<Body*> (0);
    bodyCount = 0;
    Vector3D zeroVector;

    totalMass = 0.0;
    initialEnergy = 0.0;
    totalEnergy = 0.0;

    timeStep = 0.0;
    timeControl = 0.00002;

    G = 1.0;
    softeningLength = 1.0e-5;

    initialAngularMomentum = zeroVector;
    totalAngularMomentum = zeroVector;

    deltaAngularMomentum = 0.0;
    deltaEnergy = 0.0;

    positionCOM = zeroVector;
    velocityCOM = zeroVector;
    accelerationCOM = zeroVector;

    planetaryIlluminationOn = false;


    }

System::System(string &namestring, vector<Body*> &bodyarray)
    {

    name = namestring;
    bodies = bodyarray;
    bodyCount = bodies.size();
    Vector3D zeroVector;
    totalMass = 0.0;
    for (int i = 0; i < bodyCount; i++)
	{
	totalMass = totalMass + bodies[i]->getMass();
	}

    initialEnergy = 0.0;
    totalEnergy = 0.0;

    timeStep = 0.0;
    timeControl = 0.00002;

    G = 1.0;
    softeningLength = 1.0e-5;

    initialAngularMomentum = zeroVector;
    totalAngularMomentum = zeroVector;

    deltaAngularMomentum = 0.0;
    deltaEnergy = 0.0;

    positionCOM = zeroVector;
    velocityCOM = zeroVector;
    accelerationCOM = zeroVector;

    planetaryIlluminationOn = false;
    }

System::~System()
    {

    for (int i = 0; i << bodies.size(); i++)
	{
	delete bodies[i];
	bodies[i] = 0;
	}

    }

double safeAcos(double x) {
	if (x < -1.0)
		x = -1.0;
	else if (x > 1.0)
		x = 1.0;
	return acos(x);
}

/* Methods for Controlling Population of Bodies */

void System::addBody(Body* &newBody)
    {/* Author: dh4gan
     Adds a Body object to the System object */

    bodies.push_back(newBody);
    bodyCount = bodies.size();

    totalMass = totalMass + newBody->getMass();

    }

void System::removeBody(int bodyindex)
    {
    /* Author: dh4gan
     * removes Body (bodyindex) from the system
     */

    bodies.erase(bodies.begin() + bodyindex);

    // As a body has been deleted, must recalculate initial values of Energy, Angular Momentum
    calcInitialProperties();

    }


void System::setHostBodies(vector<int> orbitCentre)
    {
    /*
     * Written 19/8/14 by dh4gan
     * Sets up Host Bodies for Worlds where appropriate
     * Catalogue how much mass is orbiting each body
     */

    orbitOrder(orbitCentre, bodyCount);
    for (int i=0; i<bodyCount; i++)
    {
        bodies[i]->setHostBody(0);
        bodies[i]->setHostMass(bodies[i]->getMass());
    }
    for (int i=0; i<bodyCount; i++)
	{
	    if(orbitCentre[i]>0)
		{
		bodies[i]->setHostBody(bodies[orbitCentre[i]-1]);
		bodies[orbitCentre[i]-1]->setHostMass(bodies[orbitCentre[i]-1]->getHostMass() + bodies[i]->getMass());
		}
	}

    }

/* Calculation Methods */




void System::calcCOMFrame(vector<int> participants)
    {/* Author: dh4gan
     * Calculates the position and velocity of the centre of mass
     * for a limited range of participants
     */

    int i;
    double m, participantMass;
    Vector3D pos, vel, zerovector;

    positionCOM = zerovector;
    velocityCOM = zerovector;

    participantMass = 0.0;

    for (i = 0; i < bodyCount; i++)
	{

	if (participants[i] == 1)
	    {
	    pos = bodies[i]->getPosition();
	    vel = bodies[i]->getVelocity();
	    m = bodies[i]->getMass();
	    participantMass +=m;
	    positionCOM = positionCOM.addVector(pos.scaleVector(m));
	    velocityCOM = velocityCOM.addVector(vel.scaleVector(m));

	    }
	}

    if(participantMass>0.0)
    {
    participantMass = 1.0/participantMass;
    }

    positionCOM = positionCOM.scaleVector(participantMass);
    velocityCOM = velocityCOM.scaleVector(participantMass);

    }



void System::calcCOMFrame()
    {/* Author: dh4gan
     Calculates the position and velocity of the centre of mass
     for all bodies */

    vector<int> participants(bodyCount,1);

    calcCOMFrame(participants);

    }
void System::transformToCOMFrame(vector<int> participants)
    {
    /* Author: dh4gan
     * Calculates Centre of Mass Frame and transforms the system to it
     * Calls the System method calcCOMFrame first */

    int i;
    Vector3D pos, vel;

    // Calculate Centre of Mass Vectors

    calcCOMFrame(participants);

    // Subtract these from Body vectors

    for (i = 0; i < bodyCount; i++)
	{
	if(participants[i]==1)
	    {
	pos = bodies[i]->getPosition();
	vel = bodies[i]->getVelocity();

	pos = pos.subtractVector(positionCOM);
	vel = vel.subtractVector(velocityCOM);

	bodies[i]->setPosition(pos);
	bodies[i]->setVelocity(vel);
	    }

	}
    //end of module
    }

void System::transformToCOMFrame()
    {
    /* Author: dh4gan
     * Calculates Centre of Mass Frame and transforms the system to it
     * Calls the System method calcCOMFrame first */

    vector<int> participants(bodyCount,1);

    transformToCOMFrame(participants);

    }


void System::transformToBodyFrame(int bodyIndex)
    {
    /* Author: dh4gan
     * Transforms system to the frame where body bodyIndex is at rest*/


    int i;
    Vector3D pos, vel;

    // Calculate Frame's vectors
    Vector3D framepos = bodies[bodyIndex]->getPosition();
    Vector3D framevel = bodies[bodyIndex]->getVelocity();


    // Subtract these from Body vectors

    for (i = 0; i < bodyCount; i++)
	{
	pos = bodies[i]->getPosition();
	vel = bodies[i]->getVelocity();

	pos = pos.subtractVector(framepos);
	vel = vel.subtractVector(framevel);

	bodies[i]->setPosition(pos);
	bodies[i]->setVelocity(vel);

	}
    //end of module
    }


void System::calcHostCOMFrame(Body* host, Vector3D &hostCOM, Vector3D &hostvelCOM)
{
	/*
	 * Written 8/1/14 by dh4gan
	 * Transforms system so that COM of system belonging to body host is at centre
	 */

	vector<int> participants(bodyCount,0);
	double m, participantMass;
	Vector3D pos, vel, zerovector;


	// Find all bodies with this host
	for(int i=0; i<bodyCount; i++)
	{
		if(bodies[i]==host)
		{
			participants[i]=1;
		}
		if(bodies[i]->getHostBody()==host)
		{
			participants[i]=1;
		}

	}

	// Calculate COM frame of these bodies

	hostCOM = zerovector;
	hostvelCOM = zerovector;
	participantMass = 0.0;
	    for (int i = 0; i < bodyCount; i++)
		{

		if (participants[i] == 1)
		    {
		    pos = bodies[i]->getPosition();
		    vel = bodies[i]->getVelocity();
		    m = bodies[i]->getMass();
		    participantMass +=m;
		    hostCOM = hostCOM.addVector(pos.scaleVector(m));
		    hostvelCOM = hostvelCOM.addVector(vel.scaleVector(m));

		    }
		}

	    if(participantMass>0.0)
	    {
	    participantMass = 1.0/participantMass;
	    }

	    hostCOM = hostCOM.scaleVector(participantMass);
	    hostvelCOM = hostvelCOM.scaleVector(participantMass);

	    }

void System::transformToArbitraryFrame(Vector3D framePosition, Vector3D frameVelocity, vector<int> participants)
{
	/*
	 * Written 8/1/14 by dh4gan
	 * Transforms part of the system to arbitrary reference frame
	 * Bodies taking part in the transformation have non-zero entries in participant array
	 */

	// Find all bodies with this host
	for(int i=0; i<bodyCount; i++)
	{
		if(participants[i]==1)
		{
		bodies[i]->setPosition(bodies[i]->getPosition().subtractVector(framePosition));
		bodies[i]->setVelocity(bodies[i]->getVelocity().subtractVector(frameVelocity));
		}
	}

}

void System::transformToArbitraryFrame(Vector3D framePosition, Vector3D frameVelocity)
{
	/*
	 * Written 8/1/14 by dh4gan
	 * Transforms entire system to arbitrary reference frame
	 */
	vector<int> participants(bodyCount,1);

	transformToArbitraryFrame(framePosition,frameVelocity,participants);

}




void System::calcTotalEnergy()
    {
    /* Author: David the legend Harvey
     *
     * Purpose :
     * 		Calculate the total energy of the system
     *
     * Method :
     *      The total energy is the kinetic plus the gravitational potential
     *      so will need to loop through each body and work out the total of
     *      each
     *
     */

    int body;
    int other_body;
    int number_bodies;

    double r_distance;
    double body_ref_mass;
    double body_question_mass;
    double gravitational_potential = 0.0;
    double kinetic_energy = 0.0;
    double velocity;

    Vector3D r_vector;
    Vector3D body_ref_vel;
    Vector3D body_ref_pos;
    Vector3D body_question_pos;
    Vector3D r_hat;
    Vector3D force_total;

    //Should Test this as this could be faulty
    number_bodies = bodies.size();

    for (body = 0; body < number_bodies; body++)
	{

	//This is the body that is the reference for calc
	//the velocity
	body_ref_pos = bodies[body]->getPosition();
	body_ref_mass = bodies[body]->getMass();
	body_ref_vel = bodies[body]->getVelocity();

	for (other_body = body + 1; other_body < number_bodies; other_body++)
	    {
	    if (body != other_body)
		{
		//Need to loop through the other bodies in order to
		//find the gravitational potential

		body_question_pos = bodies[other_body]->getPosition();
		body_question_mass = bodies[other_body]->getMass();

		r_vector = body_question_pos.relativeVector(body_ref_pos);

		r_distance = r_vector.magVector();

		gravitational_potential += -G * body_ref_mass
			* body_question_mass / r_distance;

		}
	    }
	velocity = body_ref_vel.magVector();
	kinetic_energy += 0.5 * body_ref_mass * velocity * velocity;
	}

    totalEnergy = kinetic_energy + gravitational_potential;

    deltaEnergy = (totalEnergy - initialEnergy) / initialEnergy;

    }

void System::calcTotalAngularMomentum()
    {
    /*Author: dh4gan
     * Calculates the total Angular Momentum in the System, where the rotation axis is at the origin
     * Also calculates the deviation from the initial value.
     */

    Vector3D angularMomentum;
    Vector3D pos, vel, zerovector;

    double magTotalAngularMomentum, magInitialAngularMomentum;

    totalAngularMomentum = zerovector;

    for (int i = 0; i < bodyCount; i++)
	{
	pos = bodies[i]->getPosition().scaleVector(bodies[i]->getMass()); // multiply r by mass here
	vel = bodies[i]->getVelocity();

	totalAngularMomentum = totalAngularMomentum.addVector(pos.crossProduct(
		vel));

	}

    magTotalAngularMomentum = totalAngularMomentum.magVector();
    magInitialAngularMomentum = initialAngularMomentum.magVector();

    if (magInitialAngularMomentum != 0.0)
	{
	deltaAngularMomentum = (magInitialAngularMomentum
		- magTotalAngularMomentum) / magInitialAngularMomentum;
	}

    }

void System::calcNBodyTimestep(vector<Body*> &bodyarray, double dtmax)
    {/* Author: dh4gan
     Calls the calcTimestep method for every Body object in the System object,
     and finds the minimum value */

    int i;
    vector<double> dt(bodyCount,0.0);
    double dtarraymax;

#pragma omp parallel default(none) \
	shared(dt) \
	private(i)
	{
	for (i = 0; i < bodyCount; i++)
	    {

	    bodyarray[i]->calcTimestep(timeControl);

	    dt[i] = bodyarray[i]->getTimestep();
	    }

	}
    dtarraymax = *(min_element(dt.begin(), dt.end()));

    if(dtarraymax>dtmax)
	{
	dtarraymax = dtmax;
	}
    timeStep = dtarraymax;

    }


void System::calcNBodyTimestep(double dtmax)
{/* Author: dh4gan
  overloaded Timestep method - defaults to the object's own body array
  the calcTimestep method for every Body object in the System object,
  and finds the minimum value */
    
    calcNBodyTimestep(bodies,dtmax);
    
}

void System::setupOrbits(vector<int> orbitCentre)
    {
    vector<int> order = orbitOrder(orbitCentre, bodyCount);
    vector<int> root(bodyCount);
    vector<double> subtreeMass(bodyCount);
    vector<Vector3D> offsetPosition(bodyCount), offsetVelocity(bodyCount);
    vector<Vector3D> rootPosition(bodyCount), rootVelocity(bodyCount);
    vector<Vector3D> weightedPosition(bodyCount), weightedVelocity(bodyCount);

    for (int i = 0; i < bodyCount; ++i)
        subtreeMass[i] = bodies[i]->getMass();
    for (vector<int>::reverse_iterator it = order.rbegin(); it != order.rend(); ++it)
        if (orbitCentre[*it] > 0)
            subtreeMass[orbitCentre[*it] - 1] += subtreeMass[*it];

    double barycentricMass = 0.0;
    for (int i = 0; i < bodyCount; ++i)
        if (orbitCentre[i] == 0)
            barycentricMass += subtreeMass[i];

    for (size_t i = 0; i < order.size(); ++i)
    {
        int b = order[i];
        if (orbitCentre[b] > 0)
        {
            int host = orbitCentre[b] - 1;
            root[b] = root[host];
            bodies[b]->calcVectorFromOrbit(G, bodies[host]->getMass() + bodies[b]->getMass());
            offsetPosition[b] = offsetPosition[host].addVector(bodies[b]->getPosition());
            offsetVelocity[b] = offsetVelocity[host].addVector(bodies[b]->getVelocity());
        }
        else
        {
            root[b] = b;
            double otherMass = orbitCentre[b] == 0 ? barycentricMass - subtreeMass[b] :
                                                      totalMass - subtreeMass[b];
            double effectiveMass = otherMass;
            if (orbitCentre[b] == 0 && barycentricMass > 0.0)
                effectiveMass = otherMass * otherMass * otherMass /
                                (barycentricMass * barycentricMass);
            bodies[b]->calcVectorFromOrbit(G, effectiveMass);
            rootPosition[b] = bodies[b]->getPosition();
            rootVelocity[b] = bodies[b]->getVelocity();
        }
        weightedPosition[root[b]] = weightedPosition[root[b]].addVector(
            offsetPosition[b].scaleVector(bodies[b]->getMass()));
        weightedVelocity[root[b]] = weightedVelocity[root[b]].addVector(
            offsetVelocity[b].scaleVector(bodies[b]->getMass()));
    }

    Vector3D baryPosition, baryVelocity;
    for (int b = 0; b < bodyCount; ++b)
        if (orbitCentre[b] == 0)
        {
            baryPosition = baryPosition.addVector(rootPosition[b].scaleVector(subtreeMass[b]));
            baryVelocity = baryVelocity.addVector(rootVelocity[b].scaleVector(subtreeMass[b]));
        }
    if (barycentricMass > 0.0)
    {
        baryPosition = baryPosition.scaleVector(1.0 / barycentricMass);
        baryVelocity = baryVelocity.scaleVector(1.0 / barycentricMass);
    }

    for (int b = 0; b < bodyCount; ++b)
    {
        int r = root[b];
        Vector3D position = rootPosition[r].addVector(offsetPosition[b]);
        Vector3D velocity = rootVelocity[r].addVector(offsetVelocity[b]);
        if (subtreeMass[r] > 0.0)
        {
            position = position.subtractVector(weightedPosition[r].scaleVector(1.0 / subtreeMass[r]));
            velocity = velocity.subtractVector(weightedVelocity[r].scaleVector(1.0 / subtreeMass[r]));
        }
        if (orbitCentre[r] == 0)
        {
            position = position.subtractVector(baryPosition);
            velocity = velocity.subtractVector(baryVelocity);
        }
        bodies[b]->setPosition(position);
        bodies[b]->setVelocity(velocity);
    }
}


void System::calcForces(vector<Body*> &bodyarray)
    {
    /* Author: dh4gan
     This is a wrapper method, which abstracts the process of
     calculating accelerations, jerks, snaps and crackles of an array of bodies
     */

    int i;
    int length = bodyarray.size();
    Vector3D zeroVector;

#pragma omp parallel default(none) \
	shared(length,zeroVector) \
	private(i)
	{
#pragma omp for schedule(runtime) ordered
	for (i = 0; i < length; i++)
	    {
	    bodyarray[i]->setAcceleration(zeroVector);
	    bodyarray[i]->setJerk(zeroVector);
	    bodyarray[i]->calcAccelJerk(G, bodyarray, softeningLength);

	    }
	}
#pragma omp parallel default(none) \
	shared(length,zeroVector) \
	private(i)
	{
#pragma omp for schedule(runtime) ordered
	for (i = 0; i < length; i++)
	    {
	    bodyarray[i]->setSnap(zeroVector);
	    bodyarray[i]->setCrackle(zeroVector);
	    bodyarray[i]->calcSnapCrackle(G, bodyarray, softeningLength);
	    }
	}

    }

void System::calcInitialProperties()
    {
    /* Author: dh4gan
     * Calculates initial energy and angular momentum
     * and stores it for later evaluation
     *
     */

    // Update total number of bodies
    bodyCount = bodies.size();

    // Total Mass
    totalMass = 0.0;

    for (int i = 0; i < bodyCount; i++)
	{
	totalMass += bodies[i]->getMass();
	}

    // Put the system in the Centre of Mass Frame
    transformToCOMFrame();

    // Calculate initial forces
    calcForces(bodies);


    // Calculate Total Energy, and define initial value

    calcTotalEnergy();
    initialEnergy = totalEnergy;
    deltaEnergy = 0.0;


    //Calculate Total Angular Momentum, and define initial value
    calcTotalAngularMomentum();
    initialAngularMomentum = totalAngularMomentum;
    deltaAngularMomentum = 0.0;


    }

vector<double> System::checkForEclipses(int bodyIndex)
{
    vector<double> eclipsefrac(bodyCount, 0.0);
    Vector3D observer = bodies[bodyIndex]->getPosition();
    for (int i = 0; i < bodyCount; ++i)
    {
        if (i == bodyIndex) continue;
        Vector3D source = bodies[i]->getPosition().subtractVector(observer);
        double distance = source.magVector();
        double radius = bodies[i]->getRadius() * solradToAU;
        if (distance <= 0.0 || radius <= 0.0) continue;
        Vector3D axis = source.scaleVector(1.0 / distance);
        Vector3D reference = fabs(axis.elements[2]) < 0.9 ? Vector3D(0, 0, 1) : Vector3D(0, 1, 0);
        Vector3D xaxis = reference.crossProduct(axis).unitVector();
        Vector3D yaxis = axis.crossProduct(xaxis);
        vector<Disc> discs;
        discs.push_back(Disc{0.0, 0.0, asin(min(1.0, radius / distance))});
        for (int j = 0; j < bodyCount; ++j)
        {
            if (j == i || j == bodyIndex) continue;
            Vector3D blocker = bodies[j]->getPosition().subtractVector(observer);
            double d = blocker.magVector();
            double r = bodies[j]->getRadius() * solradToAU;
            if (d <= 0.0 || d >= distance || r <= 0.0) continue;
            Vector3D direction = blocker.scaleVector(1.0 / d);
            double cosine = max(-1.0, min(1.0, axis.dotProduct(direction)));
            double x = direction.dotProduct(xaxis), y = direction.dotProduct(yaxis);
            double transverse = hypot(x, y);
            double separation = atan2(transverse, cosine);
            double apparentRadius = asin(min(1.0, r / d));
            if (separation >= discs[0].r + apparentRadius) continue;
            discs.push_back(Disc{transverse > 0.0 ? separation*x/transverse : 0.0,
                                 transverse > 0.0 ? separation*y/transverse : 0.0,
                                 apparentRadius});
        }
        if (discs.size() > 1) eclipsefrac[i] = occultedArea(discs);
    }
    return eclipsefrac;
}


void System::evolveSystem(double tbegin, double tend)
    {
    /* Author: dh4gan
     This method evolves the System of Body Objects using a 4th order Hermite integrator
     This is a predictor-corrector algorithm:
     the method stores predicted data in a vector of body objects
     */

    int i;
    double time;
    double dtmax = (tend-tbegin)/2.0;

    Vector3D pos, vel, acc, jerk, snap, crack; // Holders for the body state vectors
    Vector3D pos_p, vel_p, acc_p, jerk_p, snap_p, crack_p; // Holders for the predicted body state vectors
    Vector3D pos_c, vel_c, acc_c, jerk_c, snap_c, crack_c; // Holders for the predicted body state vectors

    Vector3D velterm, accterm, jerkterm;
    vector<Body*> predicted; // Vector to store the predicted body properties

    /* i. Calculate initial accelerations, jerks, snaps and crackles for all particles */

    calcInitialProperties();

    calcForces(bodies);

    /* ii. Calculate initial global timestep, total energy and total angular momentum */

    calcNBodyTimestep(bodies, dtmax);
    calcTotalEnergy();
    calcTotalAngularMomentum();

    /* iii Set predicted body array equal to the current body array */
    for (i=0;i<bodyCount; i++){
	predicted.push_back(bodies[i]->nBodyClone());
    }

    /* Begin loop over time */
    time = tbegin;

    while (time < tend)
	{
	timeStep = min(timeStep, tend - time);


#pragma omp parallel default(none) \
	shared(predicted)\
	private(i,pos,vel,acc,jerk,pos_p,vel_p)
	{
#pragma omp for schedule(runtime) ordered
	/* Calculate predicted positions and velocities */
	for (i = 0; i < bodyCount; i++)
	    {

	    // Pull the body object's data //
	    pos = bodies[i]->getPosition();
	    vel = bodies[i]->getVelocity();
	    acc = bodies[i]->getAcceleration();
	    jerk = bodies[i]->getJerk();


	    // 1. Calculate predicted position and velocity //
	    pos_p = pos.addVector(vel.scaleVector(timeStep), acc.scaleVector(
		    0.5 * timeStep * timeStep), jerk.scaleVector(timeStep
		    * timeStep * timeStep / 6.0));

	    vel_p = vel.addVector(acc.scaleVector(timeStep), jerk.scaleVector(
		    0.5 * timeStep * timeStep));

	    // Update the object holding the predicted data
	    predicted[i]->setPosition(pos_p);
	    predicted[i]->setVelocity(vel_p);

	    }
	}

	/* 2. Use predicted positions and velocities to calculate
	 * predicted accelerations, jerks, snaps and crackles */

	calcForces(predicted);



#pragma omp parallel default(none) \
	shared(predicted)\
	private(i,pos,vel,acc,jerk)\
	private(pos_p,vel_p,acc_p,jerk_p)\
	private(velterm,accterm,jerkterm,vel_c,pos_c)
	{
#pragma omp for schedule(runtime) ordered
	for (i = 0; i < bodyCount; i++)
	    {

	    pos_p = predicted[i]->getPosition();
	    vel_p = predicted[i]->getVelocity();
	    acc_p = predicted[i]->getAcceleration();
	    jerk_p = predicted[i]->getJerk();

	    pos = bodies[i]->getPosition();
	    vel = bodies[i]->getVelocity();
	    acc = bodies[i]->getAcceleration();
	    jerk = bodies[i]->getJerk();

	    accterm = acc_p.addVector(acc).scaleVector(0.5 * timeStep);

	    jerkterm = jerk_p.relativeVector(jerk).scaleVector(timeStep
		    * timeStep / 12.0);

	    vel_c = vel.addVector(accterm, jerkterm);

	    accterm = acc_p.relativeVector(acc).scaleVector(timeStep * timeStep
		    / 12.0);
	    velterm = vel_c.addVector(vel).scaleVector(0.5 * timeStep);
	    pos_c = pos.addVector(velterm, accterm);

	    // update appropriate object with these new vectors

	    bodies[i]->setPosition(pos_c);
	    bodies[i]->setVelocity(vel_c);



	    }
	}

	/* 5. Calculate acceleration, jerk, snap and crackle for next step */

	calcForces(bodies);

	/* 5. Increase time by dt */
	time = time + timeStep;

	/* 6. Calculate new timestep, total energy, angular momentum and orbital data */
	calcNBodyTimestep(bodies, dtmax);
	calcTotalEnergy();
	calcTotalAngularMomentum();


	}
    // End of loop over time

    // Garbage collection on predicted pointers
    for(i=0; i< bodyCount; i++)
	{
	delete predicted[i];
	predicted[i]=0;
	}

    }

void System::evolveSystem(double dt)
    {

    double tbegin = 0.0;
    double tstop = dt;
    evolveSystem(tbegin,tstop);

    }

void System::calcPlanetaryEquilibriumTemperatures()
    {
    /*
     * Written 11/8/14 by dh4gan
     * Takes all Planets in the System, and calculates their equilibrium temperature
     * given the Stars in the System
     * Also calculates reflected starlight and thermal luminosity
     */

    double sep, temp, lum, rad, albedo;

    for (int j=0; j< bodyCount; j++)
	{
	if(bodies[j]->getType()=="Planet")
	    {

	    rad = bodies[j]->getRadius()*rsol/AU;
	    albedo = bodies[j]->getAlbedo();
	    temp = 0.0;
	    lum = 0.0;
	    vector<double> eclipsefrac = checkForEclipses(j);

	    for (int i=0; i<bodyCount; i++)
		{
		if(bodies[i]->getType() =="Star" and i!=j)
		    {

		    // Calculate separation between each star and planet
		    sep = bodies[j]->getPosition().subtractVector(bodies[i]->getPosition()).magVector();
		    if (sep <= 0.0) continue;
		    double visibleLuminosity = bodies[i]->getLuminosity() * (1.0 - eclipsefrac[i]);

		    // Add contribution to equilibrium temperature
		    temp = temp + visibleLuminosity*lsol*(1.0-albedo)/(16.0*pi*stefan*sep*sep*AU*AU);

		    //Calculate reflected starlight
		    lum = lum + visibleLuminosity*rad*rad*albedo/(4.0*sep*sep);

		    }
		}

	    temp = pow(temp,0.25);

	    // Set Planet's Equilibrium temperature
	    bodies[j]->setEquilibriumTemperature(temp);

	    // Set Planet's Reflective Luminosity
	    bodies[j]->setReflectiveLuminosity(lum);

	    // Calculate Planet's total luminosity
	    bodies[j]->calcLuminosity();

	    }

	}



    }

void System::calcLongitudesOfNoon()
{
    for (int j = 0; j < bodyCount; j++)
    {
        
        // If body is a PlanetSurface Object, loop through other bodies
        // and calculate the flux they emit onto its surface
        
        if (bodies[j]->getType() == "PlanetSurface")
        {
            
            for (int i = 0; i < bodyCount; i++)
            {
                
                if (bodies[i]->getType() == "Star")
                {
                    bodies[j]->calcLongitudeOfNoon(bodies[i], i);
                }
                
                if (bodies[i]->getType() == "Planet"
                    and planetaryIlluminationOn)
                {
                    bodies[j]->calcLongitudeOfNoon(bodies[i], i);
                }
            }
            
        }
    }
    
    
}

void System::calc2DFlux(double &time, double &dt)
{
    /*
     * Written 11/12/14 by dh4gan
     * Method allows PlanetSurface Objects to call their flux calculation routines
     *
     */
    
    vector<double> eclipsefrac;
    vector<vector<double> > planetEclipses(bodyCount);
    if (planetaryIlluminationOn)
    {
        calcPlanetaryEquilibriumTemperatures();
        for (int i = 0; i < bodyCount; ++i)
            if (bodies[i]->getType() == "Planet")
                planetEclipses[i] = checkForEclipses(i);
    }
    
    for (int j=0; j<bodyCount; j++)
    {
        
        // If body is a PlanetSurface Object, loop through other bodies
        // and calculate the flux they emit onto its surface
        
        if(bodies[j]->getType()=="PlanetSurface")
        {
            
            bodies[j]->resetFluxTotals();
            eclipsefrac = checkForEclipses(j);
            for(int i=0; i< bodyCount; i++)
            {
                
                if(i==j) continue; // PlanetSurface can't emit flux onto itself
                
                
                if(bodies[i]->getType()=="Star")
                {
                    bodies[j]->calcFlux(i, bodies[i], eclipsefrac[i], time, dt);
                }
                
                if(bodies[i]->getType()=="Planet" && planetaryIlluminationOn)
                {
                    Vector3D toObserver = bodies[j]->getPosition().subtractVector(bodies[i]->getPosition());
                    double observerDistance = toObserver.magVector();
                    if (observerDistance <= 0.0) continue;
                    double luminosity = bodies[i]->getLuminosity() - bodies[i]->getReflectiveLuminosity();
                    double radius = bodies[i]->getRadius() * solradToAU;
                    for (int s = 0; s < bodyCount; ++s)
                    {
                        if (bodies[s]->getType() != "Star") continue;
                        Vector3D toStar = bodies[s]->getPosition().subtractVector(bodies[i]->getPosition());
                        double distance = toStar.magVector();
                        if (distance <= 0.0) continue;
                        double cosine = max(-1.0, min(1.0, toStar.dotProduct(toObserver)/(distance*observerDistance)));
                        double phase = acos(cosine);
                        double phaseFunction = max(0.0, (sin(phase) + (acos(-1.0)-phase)*cosine)/acos(-1.0));
                        luminosity += (2.0/3.0)*bodies[i]->getAlbedo()*bodies[s]->getLuminosity()
                            * (1.0-planetEclipses[i][s])*radius*radius/(distance*distance)*phaseFunction;
                    }
                    bodies[j]->calcFlux(i, bodies[i], eclipsefrac[i], time, dt, luminosity);
                }
                
            }
            
            bodies[j]->calcIntegratedQuantities(dt);
        }
        
    }
    
    
}


void System::initialise2DFluxOutput(string prefixString)
{
    /*
     * Written 12/12/14 by dh4gan
     * Initialises files for all PlanetSurface objects in the system
     *
     */
    
    for (int j = 0; j < bodyCount; j++)
    {
        
        if (bodies[j]->getType() == "PlanetSurface")
        {
            bodies[j]->initialiseOutputVariables(prefixString, bodies);
        }
        
    }
    
    calcLongitudesOfNoon();
    
}

void System::outputNBodyData(FILE *outputfile, double &time, vector<int> orbitCentre)
{
    /*
     * Written 10/1/14 by dh4gan
     * Method writes N Body information to
     * already open file pointer
     * orbitCentre vector determines where the orbits are calculated from
     */
    
    Vector3D position, velocity;
    vector<int> order = orbitOrder(orbitCentre, bodyCount);
    vector<double> subtreeMass(bodyCount);
    vector<int> root(bodyCount);
    for (int j = 0; j < bodyCount; ++j)
        subtreeMass[j] = bodies[j]->getMass();
    for (vector<int>::reverse_iterator it = order.rbegin(); it != order.rend(); ++it)
        if (orbitCentre[*it] > 0)
            subtreeMass[orbitCentre[*it] - 1] += subtreeMass[*it];
    double barycentricMass = 0.0;
    for (int j = 0; j < bodyCount; ++j)
        if (orbitCentre[j] == 0)
            barycentricMass += subtreeMass[j];
    // Transform to the Centre of Mass Frame
    transformToCOMFrame();
    Vector3D baryPosition, baryVelocity;
    for (size_t i = 0; i < order.size(); ++i)
    {
        int j = order[i];
        root[j] = orbitCentre[j] > 0 ? root[orbitCentre[j] - 1] : j;
        if (orbitCentre[root[j]] == 0)
        {
            baryPosition = baryPosition.addVector(bodies[j]->getPosition().scaleVector(bodies[j]->getMass()));
            baryVelocity = baryVelocity.addVector(bodies[j]->getVelocity().scaleVector(bodies[j]->getMass()));
        }
    }
    if (barycentricMass > 0.0)
    {
        baryPosition = baryPosition.scaleVector(1.0 / barycentricMass);
        baryVelocity = baryVelocity.scaleVector(1.0 / barycentricMass);
    }
    //transformToBodyFrame(0);
    
    for (int j = 0; j < bodyCount; j++)
    {
        
        if(orbitCentre[j]>0)
        {
            bodies[j]->calcOrbitFromVector(G, bodies[orbitCentre[j]-1]);
        }
        
        else if (orbitCentre[j] == 0 && barycentricMass > 0.0)
        {
            double otherMass = barycentricMass - subtreeMass[j];
            bodies[j]->changeFrame(baryPosition, baryVelocity);
            bodies[j]->calcOrbitFromVector(G, otherMass * otherMass * otherMass /
                                              (barycentricMass * barycentricMass));
            bodies[j]->changeFrame(baryPosition.scaleVector(-1.0), baryVelocity.scaleVector(-1.0));
        }
        else
        {
            bodies[j]->calcOrbitFromVector(G, totalMass - subtreeMass[j]);
        }
        
        position = bodies[j]->getPosition();
        velocity = bodies[j]->getVelocity();
        
        //Write out the data
        //Output format  CSV
        // mass,position_x,position_y,position_z,velocity_x,velocity_y,velocity_z
        
        fprintf(outputfile,
                "%+.4E,%+.4E, %s,%+.4E,%+.4E,%+.4E,%+.4E,%+.4E,%+.4E,%+.4E,%+.4E,"
                "%+.4E,%+.4E,%+.4E,%+.4E,%+.4E,%+.4E\n", time,
                totalEnergy, bodies[j]->getName().c_str(), bodies[j]->getMass(),
                bodies[j]->getRadius(), position.elements[0],
                position.elements[1], position.elements[2],
                velocity.elements[0], velocity.elements[1],
                velocity.elements[2], bodies[j]->getSemiMajorAxis(),
                bodies[j]->getEccentricity(), bodies[j]->getInclination(),
                bodies[j]->getLongitudeAscendingNode(),
                bodies[j]->getArgumentPeriapsis(), bodies[j]->getMeanAnomaly());
        
    }
    fflush(outputfile);
    
}

void System::output2DFluxData(int &snapshotNumber, double &tSnap, string prefixString)
{
    
    /*
     * Written 10/1/14 by dh4gan
     * Requires Worlds to write their LEBM data to files
     *
     */
    
    for (int b=0; b < bodyCount; b++)
    {
        if(bodies[b]->getType()=="PlanetSurface")
        {
            
            if(fullOutput){
                bodies[b]->writeFluxFile(snapshotNumber, nTime, tSnap, prefixString);
            }
            
            bodies[b]->writeToLocationFiles(tSnap, bodies);
            
        }
        
    }
    
}

void System::outputIntegratedFluxData() {
    /*
     * Written 4/12/14 by dh4gan
     * Writes the integrated flux data to files
     *
     */
    
    for (int b = 0; b < bodyCount; b++) {
        if (bodies[b]->getType() == "PlanetSurface") {
            
            bodies[b]->writeIntegratedFile();
            
        }
        
    }
    
}

void System::outputInfoFile(int nSnaps)
{
    
    /*
     * Written 17/12/14 by dh4gan
     * Writes an info file for use in plotting 2D flux data
     *
     */
    
    string fileString = getName()+".info";
    infoFile = fopen(fileString.c_str(), "w");
    
    double globalFluxMax= 0.0;
    int nStars = countStars();
    
    fprintf(infoFile,"%i \n", nSnaps);
    fprintf(infoFile,"%i \n", nStars);
    
    for (int s = 0; s < bodyCount; s++)
    {
        if (bodies[s]->getType() == "Star")
        {
            fprintf(infoFile, "%s \n", bodies[s]->getName().c_str());
            fprintf(infoFile, "%+.4E %+.4E %+.4E \n", bodies[s]->getRadius(),
                    bodies[s]->getTeff(),
                    bodies[s]->calculatePeakWavelength());
        }
        
        if (bodies[s]->getType() == "PlanetSurface")
        {
            if (bodies[s]->getFluxMax() > globalFluxMax)
            {
                globalFluxMax = bodies[s]->getFluxMax();
            }
            
        }
    }
    
    fprintf(infoFile, "%+.4E \n", globalFluxMax);
    fclose(infoFile);
    
    
}

int System::countStars()
{
    /*
     * Written 11/12/14 by dh4gan
     * Returns the number of Body objects with Type Star
     */
    
    int nStars = 0;
    for (int j = 0; j < bodyCount; j++)
    {
        if (bodies[j]->getType() == "Star")
        nStars++;
    }
    return nStars;
}

int System::countPlanets()
{
    /*
     * Written 11/12/14 by dh4gan
     * Returns the number of Body objects with Type Star
     */
    
    int nPlanets = 0;
    for (int j = 0; j < bodyCount; j++)
    {
        if (bodies[j]->getType() == "Planet")
        nPlanets++;
    }
    return nPlanets;
}

int System::countPlanetSurfaces()
{
    /*
     * Written 11/12/14 by dh4gan
     * Returns the number of Body objects with Type Star
     */
    
    int nPlanetSurfaces = 0;
    for (int j = 0; j < bodyCount; j++)
    {
        if (bodies[j]->getType() == "PlanetSurface")
        nPlanetSurfaces++;
    }
    return nPlanetSurfaces;
}
