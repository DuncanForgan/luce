#include "Planet.h"
#include "PlanetSurface.h"
#include "Star.h"
#include "System.h"

#include <cmath>
#include <iostream>
#include <string>

class TestSurface : public PlanetSurface {
public:
    TestSurface(string &name, double &mass, double &radius, Vector3D &position,
                Vector3D &velocity, int &sources, int &latitudes, int &longitudes,
                double &spin, double &tilt)
        : PlanetSurface(name, mass, radius, position, velocity, sources, latitudes,
                        longitudes, spin, tilt) {}
    double total(int longitude, int latitude) { return fluxtot[longitude][latitude]; }
};

static bool near(const char *label, double actual, double expected, double tolerance)
{
    if (!std::isfinite(actual) || std::fabs(actual - expected) > tolerance) {
        std::cerr << label << ": expected " << expected << ", got " << actual << '\n';
        return false;
    }
    return true;
}

static bool eclipse(const string &scenario)
{
    string observerName = "observer", sourceName = "source", blockerName = "blocker", name = "eclipse";
    string otherBlockerName = "other-blocker";
    double mass = 1.0, observerRadius = 0.01, sourceRadius = 1.0, blockerRadius = 0.5;
    Vector3D origin(0, 0, 0), zero(0, 0, 0), sourcePosition(10, 0, 0);
    // At 5 AU, half a solar radius has the same apparent radius as one at 10 AU.
    double angle = std::asin(solradToAU / 10.0);
    Vector3D blockerPosition(5, 0, 0);
    if (scenario == "partial")
        blockerPosition = Vector3D(5 * std::cos(angle), 5 * std::sin(angle), 0);
    if (scenario == "annular") blockerRadius *= 0.5;
    if (scenario == "multiple") {
        blockerRadius *= 0.25;
        blockerPosition = Vector3D(5 * std::cos(angle / 2), 5 * std::sin(angle / 2), 0);
    }
    if (scenario == "behind") blockerPosition = Vector3D(-5, 0, 0);
    Body observer(observerName, mass, observerRadius, origin, zero);
    Body source(sourceName, mass, sourceRadius, sourcePosition, zero);
    Body blocker(blockerName, mass, blockerRadius, blockerPosition, zero);
    Vector3D otherPosition(5 * std::cos(angle / 2), -5 * std::sin(angle / 2), 0);
    Body otherBlocker(otherBlockerName, mass, blockerRadius, otherPosition, zero);
    vector<Body*> bodies;
    bodies.push_back(&observer);
    bodies.push_back(&source);
    bodies.push_back(&blocker);
    if (scenario == "multiple") bodies.push_back(&otherBlocker);
    System system(name, bodies);
    double expected = scenario == "total" ? 1.0 :
                      scenario == "annular" ? 0.25 :
                      scenario == "multiple" ? 0.125 :
                      scenario == "partial" ? 2.0 / 3.0 - std::sqrt(3.0) / (2.0 * pi) : 0.0;
    // The overlap of equal apparent discs separated by one radius is
    // 2/3 - sqrt(3)/(2*pi); angular-disc approximation error is below 1e-6.
    return near("eclipsed fraction", system.checkForEclipses(0)[1], expected, 1e-6);
}

static bool thermal()
{
    string name = "planet";
    double mass = 1.0, radius = 1.0, albedo = 0.0;
    Vector3D origin(0, 0, 0);
    Planet planet(name, mass, radius, origin, origin, albedo);
    planet.setEquilibriumTemperature(300.0);
    planet.calcLuminosity();
    double expected = 4.0 * pi * rsol * rsol * stefan * std::pow(300.0, 4) / lsol;
    return near("thermal luminosity in solar units", planet.getLuminosity(), expected, expected * 1e-10);
}

static bool planetary_illumination(double albedo)
{
    string starName = "star", planetName = "planet", surfaceName = "surface", name = "system";
    double mass = 1.0, starRadius = 1.0, planetRadius = 1.0, surfaceRadius = 0.01;
    double luminosity = 1.0, temperature = 5700.0, spin = 1.0, tilt = 0.0;
    int wavelengths = 10, sources = 3, latitudes = 4, longitudes = 8;
    Vector3D zero(0, 0, 0), starPosition(2, 1, 0), planetPosition(1, 0, 0), surfacePosition(1, 1, 0);
    Star star(starName, mass, starRadius, starPosition, zero, luminosity, temperature, wavelengths);
    Planet planet(planetName, mass, planetRadius, planetPosition, zero, albedo);
    TestSurface *surface = new TestSurface(surfaceName, mass, surfaceRadius, surfacePosition, zero,
                                           sources, latitudes, longitudes, spin, tilt);
    vector<Body*> bodies;
    bodies.push_back(&star);
    bodies.push_back(&planet);
    bodies.push_back(surface);
    System system(name, bodies);
    system.setIllumination(true);
    double time = 0.0, dt = 0.0;
    system.calc2DFlux(time, dt);
    // Full absorption or reflection reradiates the intercepted power:
    // L_planet/L_star = R_planet^2/(4 a^2), with a=sqrt(2) AU.
    // Radiation is isotropic in Luce.
    double expectedLuminosity = solradToAU * solradToAU / 8.0;
    bool ok = near(albedo == 0 ? "absorbed and thermally reradiated luminosity" :
                   "reflected luminosity", planet.getLuminosity(), expectedLuminosity,
                   expectedLuminosity * 1e-8);
    // At longitude 3pi/2 the planet is overhead, while the star is on the horizon.
    ok = near("planetary flux", surface->total(6, 2), fluxsol * expectedLuminosity,
              fluxsol * expectedLuminosity * 1e-5) && ok;
    delete surface;
    return ok;
}

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    string scenario(argv[1]);
    if (scenario == "total" || scenario == "annular" || scenario == "partial" ||
        scenario == "behind" || scenario == "multiple")
        return eclipse(scenario) ? 0 : 1;
    if (scenario == "thermal") return thermal() ? 0 : 1;
    if (scenario == "planet-reflection") return planetary_illumination(1.0) ? 0 : 1;
    if (scenario == "planet-thermal") return planetary_illumination(0.0) ? 0 : 1;
    return 2;
}
