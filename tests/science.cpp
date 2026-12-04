#include "PlanetSurface.h"
#include "Star.h"
#include "System.h"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <unistd.h>

class TestSurface : public PlanetSurface {
public:
    TestSurface(string &name, double &mass, double &radius, Vector3D &position,
                Vector3D &velocity, int &sources, int &latitudes, int &longitudes,
                double &spin, double &tilt)
        : PlanetSurface(name, mass, radius, position, velocity, sources, latitudes,
                        longitudes, spin, tilt) {}

    TestSurface(parFile &input, int &index, double &G)
        : PlanetSurface(input, index, G) {}

    TestSurface(string &name, double &mass, double &radius, double inclination,
                double node, int &sources, int &latitudes, int &longitudes,
                double &spin, double &tilt)
        : PlanetSurface(name, mass, radius, 1.0, 0.0, inclination, 0.0,
                        node, 0.0, 1.0, 2.0, sources, latitudes, longitudes,
                        spin, tilt) {}

    double total(int longitude, int latitude) { return fluxtot[longitude][latitude]; }
    double sourceFlux(int source, int longitude, int latitude) { return flux[source][longitude][latitude]; }
    double accumulated(int longitude, int latitude) { return integratedflux[longitude][latitude]; }
    double dark(int longitude, int latitude) { return darkness[longitude][latitude]; }
    double elevation(int source, int longitude, int latitude) { return altitude[source][longitude][latitude]; }
    double bearing(int source, int longitude, int latitude) { return azimuth[source][longitude][latitude]; }
    double hour(int source, int longitude) { return hourAngle[source][longitude]; }
    void frame(double solstice, double inclination, double node) {
        winterSolstice = solstice;
        frameInclination = inclination;
        frameAscendingNode = node;
    }
};

class TestSystem : public System {
public:
    TestSystem(string &name, vector<Body*> &bodies, double control)
        : System(name, bodies) { timeControl = control; }
};

static void close_to(const char *label, double actual, double expected, double tolerance)
{
    if (!std::isfinite(actual) || std::fabs(actual - expected) > tolerance) {
        std::cerr << label << ": expected " << expected << ", got " << actual << std::endl;
        std::exit(1);
    }
}

static double quarter_orbit_error(double control)
{
    string leftName = "left", rightName = "right", name = "binary";
    double mass = 0.5, radius = 1.0;
    Vector3D lp(-0.5, 0, 0), rp(0.5, 0, 0), lv(0, -0.5, 0), rv(0, 0.5, 0);
    Body left(leftName, mass, radius, lp, lv), right(rightName, mass, radius, rp, rv);
    vector<Body*> bodies;
    bodies.push_back(&left);
    bodies.push_back(&right);
    TestSystem system(name, bodies, control);
    system.evolveSystem(0.0, pi / 2);
    Vector3D position = right.getPosition();
    return std::hypot(position.elements[0], position.elements[1] - 0.5);
}

static void surface_geometry()
{
    string surfaceName = "geometry", starName = "source", otherName = "opposite";
    double mass = 1.0, starRadius = 1.0, surfaceRadius = 1.0 / solradToAU;
    double luminosity = 1.0, temperature = 5700.0, spin = 1.0, tilt = 0.0;
    int sources = 2, latitudes = 4, longitudes = 8, wavelengths = 10;
    Vector3D zero(0, 0, 0), x(2, 0, 0), opposite(-2, 0, 0);
    Star first(starName, mass, starRadius, x, zero, luminosity, temperature, wavelengths);
    Star second(otherName, mass, starRadius, opposite, zero, luminosity, temperature, wavelengths);
    TestSurface *surface = new TestSurface(surfaceName, mass, surfaceRadius, zero, zero,
                                           sources, latitudes, longitudes, spin, tilt);
    Body *source = &first;
    int index = 0;
    double eclipse = 0.0, time = 0.0, dt = 0.0;
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("surface distance flux", surface->sourceFlux(0, 0, 2), fluxsol, fluxsol * 1e-8);
    close_to("zenith altitude", surface->elevation(0, 0, 2), pi / 2, 1e-8);
    double distance = std::sqrt(5.0 - 2.0 * std::sqrt(2.0));
    double incidence = (std::sqrt(2.0) - 1.0) / distance;
    close_to("parallax incidence", surface->elevation(0, 1, 2), std::asin(incidence), 1e-8);
    close_to("parallax flux", surface->sourceFlux(0, 1, 2),
             fluxsol * incidence / (distance * distance), fluxsol * 1e-8);
    close_to("parallax azimuth west", surface->bearing(0, 1, 2), 3 * pi / 2, 1e-8);
    close_to("centre horizon below local horizon", surface->elevation(0, 2, 2),
             -std::atan(0.5), 1e-8);
    close_to("below horizon flux", surface->sourceFlux(0, 2, 2), 0.0, 1e-8);
    first.setPosition(Vector3D(1, 2, 0));
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("grazing altitude", surface->elevation(0, 0, 2), 0.0, 1e-8);
    close_to("grazing flux", surface->sourceFlux(0, 0, 2), 0.0, fluxsol * 1e-8);
    close_to("grazing azimuth east", surface->bearing(0, 0, 2), pi / 2, 1e-8);
    first.setPosition(x);
    surface->resetFluxTotals();
    surface->calcFlux(index, source, eclipse, time, dt);
    source = &second;
    index = 1;
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("opposing source dark", surface->sourceFlux(1, 0, 2), 0.0, 1e-8);
    close_to("opposing source overhead", surface->sourceFlux(1, 4, 2), fluxsol, fluxsol * 1e-8);
    for (int s = 0; s < 2; ++s)
        for (int j = 0; j < longitudes; ++j)
            for (int k = 0; k < latitudes; ++k)
                if (std::fabs(surface->elevation(s, j, k)) > 1e-8 &&
                    (surface->elevation(s, j, k) > 0.0) !=
                    (surface->sourceFlux(s, j, k) > 0.0)) {
                    std::cerr << "altitude and illumination disagree" << std::endl;
                    std::exit(1);
                }
    surface->resetFluxTotals();
    source = &first;
    index = 0;
    time = 0.25;
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("quarter spin noon", surface->sourceFlux(0, 6, 2), fluxsol, fluxsol * 1e-8);
    close_to("quarter spin hour angle", surface->hour(0, 0), pi / 2, 1e-8);
    eclipse = 0.25;
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("eclipse scales surface flux", surface->sourceFlux(0, 6, 2),
             0.75 * fluxsol, fluxsol * 1e-8);
    eclipse = 0.0;
    delete surface;

    surfaceRadius = 0.0;
    tilt = pi / 6;
    surface = new TestSurface(surfaceName, mass, surfaceRadius, zero, zero,
                              sources, latitudes, longitudes, spin, tilt);
    surface->frame(0.0, pi / 3, pi / 2);
    time = 0.0;
    first.setPosition(Vector3D(-std::sin(tilt) * std::sin(pi / 3),
                               std::cos(tilt), -std::sin(tilt) * std::cos(pi / 3)));
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("inclined tilted normal", surface->elevation(0, 0, 2), pi / 2, 1e-8);
    first.setPosition(Vector3D(0, -1, 0));
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("winter pole altitude", surface->elevation(0, 0, 0), -tilt, 1e-8);
    first.setPosition(Vector3D(0, 1, 0));
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("summer pole altitude", surface->elevation(0, 0, 0), tilt, 1e-8);
    surface->frame(pi / 2, pi / 3, pi / 2);
    first.setPosition(Vector3D(std::cos(pi / 3), 0, -std::sin(pi / 3)));
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("shifted solstice pole altitude", surface->elevation(0, 0, 0), -tilt, 1e-8);
    delete surface;

    char directory[] = "/tmp/luce-surface-XXXXXX";
    if (!mkdtemp(directory)) {
        std::cerr << "could not create test directory" << std::endl;
        std::exit(1);
    }
    string filename = string(directory) + "/surface.params";
    string restartFilename = string(directory) + "/restart.nbody";
    std::ofstream file(filename.c_str());
    file << "ParType Orbital\nNumber_Bodies 1\nNLatitude 4\nNLongitude 8\n--\nBodyName surface\n"
            "BodyType PlanetSurface\nMass 1\nRadius 0\nInclination 1.047197551\n"
            "LongAscend 1.570796327\nRotationPeriod 365.24\nObliquity 30\nWinterSolstice 90\n";
    file.close();
    parFile input;
    input.readFile(filename);
    int bodyIndex = 0;
    double G = 1.0;
    surface = new TestSurface(input, bodyIndex, G);
    surface->setPosition(zero);
    first.setPosition(Vector3D(std::cos(pi / 3), 0, -std::sin(pi / 3)));
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("configured winter solstice", surface->elevation(0, 0, 0), -tilt, 1e-8);
    close_to("configured spin units", surface->getPSpin(), 1.0, 1e-12);
    delete surface;

    std::ofstream restart(restartFilename.c_str());
    restart << "0.5 0 surface 1 0 0 0 0 0 0 0 1 0 0 0 0 0\n";
    restart.close();
    std::ofstream append(filename.c_str(), std::ios::app);
    append << "Restart T\nNBodyOutput " << restartFilename << "\n";
    append.close();
    input.readFile(filename);
    surface = new TestSurface(input, bodyIndex, G);
    surface->setPosition(zero);
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("restart preserves surface frame", surface->elevation(0, 0, 0), -tilt, 1e-8);
    delete surface;
    std::remove(filename.c_str());
    std::remove(restartFilename.c_str());
    rmdir(directory);

    surface = new TestSurface(surfaceName, mass, surfaceRadius, pi / 3, pi / 2,
                              sources, latitudes, longitudes, spin, tilt);
    Vector3D orbitalPosition = surface->getPosition();
    close_to("orbital constructor node x", orbitalPosition.elements[0], 0.0, 1e-8);
    close_to("orbital constructor node y", orbitalPosition.elements[1], 1.0, 1e-8);
    surface->setPosition(zero);
    first.setPosition(Vector3D(0, -1, 0));
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("orbital constructor frame", surface->elevation(0, 0, 0), -tilt, 1e-8);
    delete surface;
}

int main()
{
    surface_geometry();
    string surfaceName = "surface", starName = "star", secondName = "second";
    double mass = 1.0, radius = 1.0, surfaceRadius = 0.0, luminosity = 1.0, temperature = 5700.0;
    double spin = 1.0, tilt = 0.0;
    int sources = 2, latitudes = 4, longitudes = 8, wavelengths = 10;
    Vector3D origin(0, 0, 0), velocity(0, 0, 0), x(1, 0, 0), y(0, 2, 0);
    Star first(starName, mass, radius, x, velocity, luminosity, temperature, wavelengths);
    Star second(secondName, mass, radius, y, velocity, luminosity, temperature, wavelengths);
    TestSurface *surface = new TestSurface(surfaceName, mass, surfaceRadius, origin, velocity,
                                           sources, latitudes, longitudes, spin, tilt);
    Body *source = &first;
    int index = 0;
    double eclipse = 0.0, time = 0.0, dt = 0.0;
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("solar flux at substellar point", surface->total(0, 2), fluxsol, fluxsol * 1e-8);
    close_to("stellar altitude at substellar point", surface->elevation(0, 0, 2), pi / 2, 1e-8);
    close_to("night-side flux", surface->total(4, 2), 0.0, 1e-8);
    source = &second;
    index = 1;
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("second star at twice the distance", surface->total(2, 2), fluxsol / 4, fluxsol * 1e-8);
    close_to("second star does not move first star's noon", surface->total(0, 2), fluxsol, fluxsol * 1e-8);
    delete surface;

    surface = new TestSurface(surfaceName, mass, surfaceRadius, origin, velocity,
                              sources, latitudes, longitudes, spin, tilt);
    source = &first;
    index = 0;
    const int steps = 4000;
    dt = spin / steps;
    for (int i = 0; i < steps; ++i) {
        time = (i + 0.5) * dt;
        surface->resetFluxTotals();
        surface->calcFlux(index, source, eclipse, time, dt);
        surface->calcIntegratedQuantities(dt);
    }
    // Integral of max(cos(2*pi*t), 0) over one rotation is 1/pi.
    close_to("rotation-integrated flux", surface->accumulated(0, 2), fluxsol / pi, fluxsol * 1e-6);
    close_to("night duration", surface->dark(0, 2), 0.5, 1e-10);
    delete surface;

    // Equal masses of 1/2 at separation 1 have angular frequency 1 in code units.
    string leftName = "left", rightName = "right", systemName = "binary";
    double halfMass = 0.5;
    Vector3D leftPosition(-0.5, 0, 0), rightPosition(0.5, 0, 0);
    Vector3D leftVelocity(0, -0.5, 0), rightVelocity(0, 0.5, 0);
    Body left(leftName, halfMass, radius, leftPosition, leftVelocity);
    Body right(rightName, halfMass, radius, rightPosition, rightVelocity);
    vector<Body*> bodies;
    bodies.push_back(&left);
    bodies.push_back(&right);
    TestSystem binary(systemName, bodies, 0.00002);
    binary.calcInitialProperties();
    binary.calcTotalEnergy();
    close_to("binary energy", binary.getTotalEnergy(), -0.125, 1e-12);
    binary.evolveSystem(0.0, pi / 2);
    close_to("quarter orbit x", right.getPosition().elements[0], 0.0, 2e-6);
    close_to("quarter orbit y", right.getPosition().elements[1], 0.5, 2e-6);
    close_to("quarter orbit energy", binary.getTotalEnergy(), -0.125, 1e-8);
    double coarse = quarter_orbit_error(0.04);
    double fine = quarter_orbit_error(0.01);
    if (!(fine < coarse * 0.3)) {
        std::cerr << "orbit did not converge: coarse " << coarse << ", fine " << fine << std::endl;
        return 1;
    }
    return 0;
}
