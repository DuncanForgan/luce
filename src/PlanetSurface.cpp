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
	winterSolstice = frameInclination = frameAscendingNode = 0.0;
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
	winterSolstice = frameInclination = frameAscendingNode = 0.0;
	fluxmax = 0.0;

	initialiseArrays();

	// By default, prepicked surface location is on the equator/prime meridian
	findSurfaceLocation();

}

PlanetSurface::PlanetSurface(string &namestring, double &m,
		double &rad, double semimaj, double ecc, double inc, double meanAnom,
		double longascend, double argper, double G, double totalMass,
		int &nstar, int &nlat, int &nlong, double &spin, double &obliq) :
		Body(namestring, m, rad, semimaj, ecc, inc, longascend,
				argper, meanAnom, G, totalMass) {

	type = "PlanetSurface";
	nStars = nstar;
	nLatitude = nlat;
	nLongitude = nlong;
	Pspin = spin;
	obliquity = obliq;
	winterSolstice = 0.0;
	frameInclination = inc;
	frameAscendingNode = longascend;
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
    winterSolstice = input.getDoubleVariable("WinterSolstice", bodyIndex);
    frameInclination = input.getStringVariable("ParType") == "Orbital" ?
        input.getSurfaceFrameInclination(bodyIndex) : 0.0;
    frameAscendingNode = input.getStringVariable("ParType") == "Orbital" ?
        input.getSurfaceFrameAscendingNode(bodyIndex) : 0.0;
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

void PlanetSurface::rotateToInertial(Vector3D &vector) {
	vector.rotateZ(-winterSolstice);
	vector.rotateY(obliquity);
	vector.rotateZ(winterSolstice);
	vector.rotateX(frameInclination);
	vector.rotateZ(frameAscendingNode);
}

void PlanetSurface::rotateToEquatorial(Vector3D &vector) {
	vector.rotateZ(-frameAscendingNode);
	vector.rotateX(-frameInclination);
	vector.rotateZ(-winterSolstice);
	vector.rotateY(-obliquity);
	vector.rotateZ(winterSolstice);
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

	Vector3D centreToSource = getPosition().relativeVector(star->getPosition());
	Vector3D equatorialSource = centreToSource;
	rotateToEquatorial(equatorialSource);
	double lstar = star->getLuminosity();

	for (int j = 0; j < nLongitude; j++) {
		double long_apparent = remainder(longitude[j] + twopi * time / Pspin, twopi);
		hourAngle[istar][j] = remainder(long_apparent -
			atan2(equatorialSource.elements[1], equatorialSource.elements[0]), twopi);

		for (int k = 0; k < nLatitude; k++) {
			Vector3D surface(sin(latitude[k]) * cos(long_apparent),
					sin(latitude[k]) * sin(long_apparent), cos(latitude[k]));
			Vector3D north(-cos(latitude[k]) * cos(long_apparent),
					-cos(latitude[k]) * sin(long_apparent), sin(latitude[k]));
			Vector3D east(-sin(long_apparent), cos(long_apparent), 0.0);
			rotateToInertial(surface);
			rotateToInertial(north);
			rotateToInertial(east);
			Vector3D ray = centreToSource.subtractVector(surface.scaleVector(radius * solradToAU));
			double distance = ray.magVector();
			Vector3D direction = distance > 0.0 ? ray.scaleVector(1.0 / distance) : Vector3D();
			double rdotn = direction.dotProduct(surface);
			double fluxtemp = 0.0;
			if (rdotn > 0.0 && distance > 0.0)
				fluxtemp = lstar * rdotn / (distance * distance);

			double obscured = eclipseFraction;
			if (system && rdotn > 0.0) {
				Vector3D point = getPosition().addVector(surface.scaleVector(radius * solradToAU));
				obscured = system->eclipseFraction(point, observerIndex, istar);
			}
			flux[istar][j][k] = fluxtemp * (1.0 - obscured) * fluxsol;
			fluxtot[j][k] += flux[istar][j][k];
			if (fluxtot[j][k] > fluxmax)
				fluxmax = fluxtot[j][k];

			altitude[istar][j][k] = asin(max(-1.0, min(1.0, rdotn)));
			azimuth[istar][j][k] = atan2(direction.dotProduct(east),
					direction.dotProduct(north));
			if (azimuth[istar][j][k] < 0.0)
				azimuth[istar][j][k] += twopi;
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
