#include "PlanetSurface.h"
#include "Star.h"
#include "System.h"

#include <cmath>
#include <cstdlib>
#include <iostream>

class TestSurface : public PlanetSurface {
public:
    TestSurface(string &name, double &mass, double &radius, Vector3D &position,
                Vector3D &velocity, int &sources, int &latitudes, int &longitudes,
                double &spin, double &tilt)
        : PlanetSurface(name, mass, radius, position, velocity, sources, latitudes,
                        longitudes, spin, tilt) {}

    double total(int longitude, int latitude) { return fluxtot[longitude][latitude]; }
    double accumulated(int longitude, int latitude) { return integratedflux[longitude][latitude]; }
    double dark(int longitude, int latitude) { return darkness[longitude][latitude]; }
    double elevation(int source, int longitude, int latitude) { return altitude[source][longitude][latitude]; }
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

int main()
{
    string surfaceName = "surface", starName = "star", secondName = "second";
    double mass = 1.0, radius = 1.0, luminosity = 1.0, temperature = 5700.0;
    double spin = 1.0, tilt = 0.0;
    int sources = 2, latitudes = 4, longitudes = 8, wavelengths = 10;
    Vector3D origin(0, 0, 0), velocity(0, 0, 0), x(1, 0, 0), y(0, 2, 0);
    Star first(starName, mass, radius, x, velocity, luminosity, temperature, wavelengths);
    Star second(secondName, mass, radius, y, velocity, luminosity, temperature, wavelengths);
    TestSurface *surface = new TestSurface(surfaceName, mass, radius, origin, velocity,
                                           sources, latitudes, longitudes, spin, tilt);
    Body *source = &first;
    int index = 0;
    double eclipse = 0.0, time = 0.0, dt = 0.0;
    surface->calcLongitudeOfNoon(source, index);
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("solar flux at substellar point", surface->total(0, 2), fluxsol, fluxsol * 1e-8);
    close_to("stellar altitude at substellar point", surface->elevation(0, 0, 2), pi / 2, 1e-8);
    close_to("night-side flux", surface->total(4, 2), 0.0, 1e-8);
    source = &second;
    index = 1;
    surface->calcLongitudeOfNoon(source, index);
    surface->calcFlux(index, source, eclipse, time, dt);
    close_to("second star at twice the distance", surface->total(2, 2), fluxsol / 4, fluxsol * 1e-8);
    close_to("second star does not move first star's noon", surface->total(0, 2), fluxsol, fluxsol * 1e-8);
    delete surface;

    surface = new TestSurface(surfaceName, mass, radius, origin, velocity,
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
