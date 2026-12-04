/*
 * PlanetSurface.cpp
 *
 *  Created on: Nov 28 2014
 *      Author: dh4gan
 */



#include "PlanetSurface.h"
#include "System.h"

#include <stdio.h>
#include <sstream>



PlanetSurface::PlanetSurface() :
		Body() {
	nStars = 1;
	nLatitude = 100;
	nLongitude = 100;
	Pspin = 1.0/year;
	obliquity = 0.5123;
	fluxmax = 0.0;

	initialiseArrays();

	// By default, prepicked surface location is on the equator/prime meridian
	findSurfaceLocation();

}
PlanetSurface::PlanetSurface(string &namestring, double &m,
		double &rad, Vector3D &pos, Vector3D &vel, int &nstar, int &nlat,
		int &nlong, double &spin, double &obliq) :
		Body(namestring, m, rad, pos, vel) {
	type = "PlanetSurface";
	nStars = nstar;
	nLatitude = nlat;
	nLongitude = nlong;
	Pspin = spin;
	obliquity = obliq;
	fluxmax = 0.0;

	initialiseArrays();

	// By default, prepicked surface location is on the equator/prime meridian
	findSurfaceLocation();

}

PlanetSurface::PlanetSurface(string &namestring, double &m,
		double &rad, double semimaj, double ecc, double inc, double trueAnom,
		double longascend, double argper, double G, double totalMass,
		int &nstar, int &nlat, int &nlong, double &spin, double &obliq) :
		Body(namestring, m, rad, semimaj, ecc, inc, trueAnom,
				longascend, argper, G, totalMass) {

	type = "PlanetSurface";
	nStars = nstar;
	nLatitude = nlat;
	nLongitude = nlong;
	Pspin = spin;
	obliquity = obliq;
	fluxmax = 0.0;

	initialiseArrays();

	// By default, prepicked surface location is on the equator/prime meridian
	findSurfaceLocation();

}


PlanetSurface::PlanetSurface(parFile &input, int &bodyIndex, double &G):
Body(input,bodyIndex,G)
{
    
    type = "PlanetSurface";
    nStars = input.getIntVariable("Number_Bodies");
    nLatitude = input.getIntVariable("NLatitude");
    nLongitude = input.getIntVariable("NLongitude");
    Pspin = input.getDoubleVariable("RotationPeriod",bodyIndex)/yearInDays;
    obliquity = input.getDoubleVariable("Obliquity", bodyIndex);
    fluxmax = 0.0;
    
    initialiseArrays();
    
    // By default, prepicked surface location is on the equator/prime meridian
    findSurfaceLocation();
    
    
}

PlanetSurface::~PlanetSurface() {

}

void PlanetSurface::initialiseArrays() {
	/**
	 * Written 01/12/14 by dh4gan
	 * Initialises 1D, 2D and 3D arrays to store information
	 *
	 */

	// Initialise array values
	double pi = 3.14159265285;
	double dlat = pi / float(nLatitude);
	double dlong = 2.0 * pi / float(nLongitude);

	// 1D arrays
	for (int j = 0; j < nLongitude; j++) {
		longitude[j] = j * dlong;
	}

	for (int k = 0; k < nLatitude; k++) {
		latitude[k] = k * dlat;
	}

	// 2D arrays

	for (int j = 0; j < nLongitude; j++) {

		for (int istar = 0; istar < nStarMax; istar++) {
			hourAngle[istar][j] = 0.0;
		}

		for (int k = 0; k < nLatitude; k++) {
			fluxtot[j][k] = 0.0;
			integratedflux[j][k] = 0.0;
			darkness[j][k] = 0.0;

		}
	}

	//3D arrays

	for (int istar = 0; istar < nStarMax; istar++) {
		for (int j = 0; j < nLongitude; j++) {

			for (int k = 0; k < nLatitude; k++) {
				flux[istar][j][k] = 0.0;
				altitude[istar][j][k] = 0.0;
				azimuth[istar][j][k] = 0.0;

			}

		}

	}

	cout << "Arrays initialised " << endl;

}

void PlanetSurface::initialiseOutputVariables(string prefixString, vector<Body*> bodies)

{
	/*
	 * Written 4/12/14 by dh4gan
	 *
	 * This sets up the FILE pointers for writing later on
	 *
	 */


	string fileString;
	int nBodies = int(bodies.size());

	for (int istar=0; istar<nBodies; istar++){

		if(bodies[istar]->getType()=="Star"){

		// Location Files
		fileString= prefixString+"_"+getName()+"_"+bodies[istar]->getName()+".location";
		locationFile[istar]=fopen(fileString.c_str(),"w");
		}
	}

	fileString = prefixString+"_"+getName()+".integrated";
	integratedFile = fopen(fileString.c_str(),"w");

}

void PlanetSurface::resetFluxTotals() {
	/*
	 * Written 1/12/14 by dh4gan
	 * This resets the flux arrays so they can be used in the next timestep
	 *
	 */

	for (int j = 0; j < nLongitude; j++) {
		for (int k = 0; k < nLatitude; k++) {
			fluxtot[j][k] = 0.0;
			for (int istar = 0; istar < nStars; istar++) {
				flux[istar][j][k] = 0.0;

			}
		}
	}

}

// Simple function to find array indices corresponding with input longitude and latitude
void PlanetSurface::findSurfaceLocation(double &longitude, double &latitude) {

	int j;
	double longtry, lattry, delta_long, delta_lat;
	double dlat = pi / float(nLatitude);
	double dlong = 2.0 * pi / float(nLongitude);

	delta_long = 1.0e30;
	delta_lat = 1.0e30;

	for (j = 0; j < nLongitude; j++) {
		longtry = j * dlong;

		if (fabs(longitude - longtry) < delta_long) {
			delta_long = fabs(longitude - longtry);
			iLongPick = j;
		}

	}

	for (j = 0; j < nLatitude; j++) {
		lattry = j * dlat;

		if (fabs(latitude - lattry) < delta_lat) {
			delta_lat = fabs(latitude - lattry);
			iLatPick = j;
		}

	}

}

void PlanetSurface::findSurfaceLocation() {

    double longPick = pi;
    double latPick = pi/2.0;

    findSurfaceLocation(longPick,latPick);

}

void PlanetSurface::calcLongitudeOfNoon(Body* &star, int &istar) {
	/*
	 * Written 01/12/14 by dh4gan
	 * Calculates the initial longitude of noon of a star on the planet's surface
	 *
	 */

	// Calculate current noon longitudes for each star on planet's surface
	Vector3D planetpos = getPosition();
	Vector3D starpos = star->getPosition();

	// Find relative vector from planet to star
	planetpos = planetpos.relativeVector(starpos);

	// Decompose this to find longitude of noon

	noon[istar] = atan2(planetpos.elements[1], planetpos.elements[0]);

	cout << "Star " << star->getName()
			<< " is initially overhead for longitude " << noon[istar] << endl;

}

void PlanetSurface::writeFluxFile(int &snapshotNumber, int &nTime, double &time, string prefixString)

{
	/**
	 * Written 01/12/14 by dh4gan
	 * Writes a snapshot of the total flux to file
	 *
	 */
	ostringstream convert;
	convert << snapshotNumber;

	string numString = convert.str();

	ostringstream count;
	count << nTime;
	int nzeros = count.str().length();

	while (int(numString.length()) < nzeros) {
		numString = "0" + numString;
	}


	string snapshotFileName = prefixString+"_"+getName()+"_"+numString+".flux";

	fluxFile = fopen(snapshotFileName.c_str(), "w");

	fprintf(fluxFile, "%+.4E %i %i \n", time, nLatitude, nLongitude);
	for (int j = 0; j < nLongitude; j++) {
		for (int k = 0; k < nLatitude; k++) {
			fprintf(fluxFile, "%+.4E %+.4E %+.4E %+.4E \n", longitude[j],
					latitude[k], fluxtot[j][k], darkness[j][k]);
		}
	}
	fflush(fluxFile);
	fclose(fluxFile);

}

void PlanetSurface::writeSkyFile(FILE* outputSky, int &istar, double &time) {

	fprintf(outputSky, "%+.4E %i %i \n", time, nLatitude, nLongitude);
	for (int j = 0; j < nLongitude; j++) {
		for (int k = 0; k < nLatitude; k++) {
			fprintf(outputSky, "%+.4E  %+.4E  %+.4E %+.4E %+.4E %+.4E \n",
					longitude[j], latitude[k], flux[istar][j][k],
					altitude[istar][j][k], azimuth[istar][j][k],
					hourAngle[istar][j]);
		}
	}
	fflush(outputSky);
	fclose(outputSky);

}

void PlanetSurface::writeToLocationFiles(double &time, vector<Body*> bodies) {
	/*
	 * Written 01/12/14 by dh4gan
	 * writes prepicked location data for a timestep
	 */


	for (int istar = 0; istar < nStars; istar++)
	{
	if (bodies[istar]->getType() == "Star")
	    {

	      Vector3D starpos = bodies[istar]->getPosition().subtractVector(getPosition());
	    fprintf(locationFile[istar],
		    "%+.4E  %+.4E  %+.4E %+.4E  %+.4E  %+.4E  %+.4E  %+.4E  %+.4E  %+.4E \n",
		    time, starpos.elements[0], starpos.elements[1], starpos.elements[2],
		    longitude[iLongPick], latitude[iLatPick],
		    flux[istar][iLongPick][iLatPick],
		    altitude[istar][iLongPick][iLatPick],
		    azimuth[istar][iLongPick][iLatPick],
		    hourAngle[istar][iLongPick]);
	    fflush(locationFile[istar]);
	    }
	}

}

void PlanetSurface::writeIntegratedFile() {

	fprintf(integratedFile, "%i %i \n", nLatitude, nLongitude);

	for (int j = 0; j < nLongitude; j++) {
		for (int k = 0; k < nLatitude; k++) {
			fprintf(integratedFile, "%+.4E  %+.4E  %+.4E  %+.4E \n", longitude[j],
					latitude[k], integratedflux[j][k], darkness[j][k]);
		}
	}
	fflush(integratedFile);
	fclose(integratedFile);
}



void PlanetSurface::calcFlux(int &istar, Body* &star, double &eclipseFraction,
		double &time, double &dt, System *system, int observerIndex) {
	/*
	 * Written 1/12/14 by dh4gan
	 * Calculates the flux received from one star over the entire surface
	 */

	double rdotn, long_apparent;
	double magpos, lstar, fluxtemp;
	Vector3D pos, unitpos, planetpos, starpos;

	double pi = 3.14159265285;

	// Get position of planet relative to star
	planetpos = getPosition();
	starpos = star->getPosition();
	pos = planetpos.relativeVector(starpos);
	magpos = pos.magVector();
	unitpos = pos.unitVector();
	lstar = star->getLuminosity();

	Vector3D decVector(unitpos.elements[0], unitpos.elements[1],
			unitpos.elements[2]);
	decVector.rotateX(-obliquity);

	// Now begin calculation over latitude and longitude points

	// Loop over longitude and latitude

    for (int j = 0; j < nLongitude; j++)
	{

	// Rotate planet according to its spin period

	long_apparent = fmod(longitude[j] + twopi * time / Pspin, twopi);

	// Calculate hour angle - distance between current longitude and noon

	// Distance between longitude and noon = hourAngle
	// hour angle between -180 and +180

	hourAngle[istar][j] = remainder(long_apparent -
		atan2(decVector.elements[1], decVector.elements[0]), twopi);

#pragma omp parallel default(none) \
shared(j,longitude,latitude,hourAngle,flux,nLatitude)\
shared(noon,altitude,azimuth,time,obliquity,nStars) \
shared(fluxsol,eclipseFraction,darkness,integratedflux,dt) \
	private(k,s,fluxtemp) \
	reduction(max: fluxmax)
	{
#pragma omp for schedule(runtime) ordered

			for (int k = 0; k < nLatitude; k++) {

				// construct surface normal vector at this longitude and latitude

				Vector3D surface(sin(latitude[k]) * cos(long_apparent),
						sin(latitude[k]) * sin(long_apparent),
						cos(latitude[k]));

				surface = surface.unitVector();

				// If necessary, rotate surface vector by obliquity

				if (obliquity != 0.0) {
					surface.rotateX(obliquity);
				}

				// take the dot product with the unit position vector

				rdotn = unitpos.dotProduct(surface);
                
				// Calculate fluxes
				// if position.surface is less than zero, long/lat location is not illuminated

                
				if (rdotn > 0.0) {

					fluxtemp = lstar * rdotn / (magpos * magpos);

				}
				else
				    {
				    fluxtemp = 0.0;
				    }

                
				double obscured = eclipseFraction;
				if (system && rdotn > 0.0) {
					Vector3D point = planetpos.addVector(surface.scaleVector(getRadius() * solradToAU));
					obscured = system->eclipseFraction(point, observerIndex, istar);
				}
				flux[istar][j][k] = fluxtemp * (1.0 - obscured) * fluxsol;

				fluxtot[j][k] = fluxtot[j][k] + flux[istar][j][k];


				if (fluxtot[j][k] > fluxmax) {
					fluxmax = fluxtot[j][k];
				}

				altitude[istar][j][k] = asin(max(-1.0, min(1.0, rdotn)));
				Vector3D north(-cos(latitude[k]) * cos(long_apparent),
						-cos(latitude[k]) * sin(long_apparent), sin(latitude[k]));
				Vector3D east(-sin(long_apparent), cos(long_apparent), 0.0);
				north.rotateX(obliquity);
				east.rotateX(obliquity);
				azimuth[istar][j][k] = atan2(unitpos.dotProduct(east),
						unitpos.dotProduct(north));
				if (azimuth[istar][j][k] < 0.0)
					azimuth[istar][j][k] += twopi;

			}
		}

	}
}

void PlanetSurface::calcIntegratedQuantities(double &dt) {
	/*
	 * Written 03/12/14 by dh4gan
	 * Updates the darkness array based on the total flux received at a given timestep
	 *
	 */

	for (int j = 0; j < nLongitude; j++) {
#pragma omp parallel default(none) \
	shared(j,longitude,latitude,hourAngle,flux,nLatitude)\
	shared(noon,altitude,azimuth,time,obliquity,nStars) \
	shared(fluxsol,eclipseFraction,darkness,integratedflux,dt) \
		private(k,s,fluxtemp) \
		reduction(max: fluxmax)
		{
#pragma omp for schedule(runtime) ordered
			for (int k = 0; k < nLatitude; k++) {

				integratedflux[j][k] = integratedflux[j][k]
						+ fluxtot[j][k] * dt;

				// If flux zero, add to darkness counter
				if (fluxtot[j][k] < 1.0e-6) {

					darkness[j][k] = darkness[j][k] + dt;
				}
			}
		}
	}

}
