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

static void close_to(const char *label, double actual, double expected, double tolerance)
{
    if (!std::isfinite(actual) || std::fabs(actual - expected) > tolerance) {
        std::cerr << label << ": expected " << expected << ", got " << actual << std::endl;
        std::exit(1);
    }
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
    return 0;
}
