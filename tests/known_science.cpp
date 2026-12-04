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
    double sourceFlux(int source, int longitude, int latitude) { return flux[source][longitude][latitude]; }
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
    if (scenario == "multiple" || scenario == "overlap" || scenario == "duplicate") {
        blockerRadius *= 0.25;
        double offset = scenario == "multiple" ? angle / 2 : angle / 8;
        blockerPosition = Vector3D(5 * std::cos(offset), 5 * std::sin(offset), 0);
    }
    if (scenario == "behind") blockerPosition = Vector3D(-5, 0, 0);
    Body observer(observerName, mass, observerRadius, origin, zero);
    Body source(sourceName, mass, sourceRadius, sourcePosition, zero);
    Body blocker(blockerName, mass, blockerRadius, blockerPosition, zero);
    double otherOffset = scenario == "multiple" ? angle / 2 : angle / 8;
    Vector3D otherPosition(5 * std::cos(otherOffset), -5 * std::sin(otherOffset), 0);
    if (scenario == "duplicate") otherPosition = blockerPosition;
    Body otherBlocker(otherBlockerName, mass, blockerRadius, otherPosition, zero);
    vector<Body*> bodies;
    bodies.push_back(&observer);
    bodies.push_back(&source);
    bodies.push_back(&blocker);
    if (scenario == "multiple" || scenario == "overlap" || scenario == "duplicate")
        bodies.push_back(&otherBlocker);
    System system(name, bodies);
    double expected = scenario == "total" ? 1.0 :
                      scenario == "annular" ? 0.25 :
                      scenario == "multiple" ? 0.125 :
                      scenario == "duplicate" ? 0.0625 :
                      scenario == "overlap" ? 1.0 / 12.0 + std::sqrt(3.0) / (32.0 * pi) :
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
    // getLuminosity is the total emitted power, not the observer-dependent flux.
    double expectedLuminosity = solradToAU * solradToAU / 8.0;
    bool ok = near(albedo == 0 ? "absorbed and thermally reradiated luminosity" :
                   "reflected luminosity", planet.getLuminosity(), expectedLuminosity,
                   expectedLuminosity * 1e-8);
    // At longitude 3pi/2 the planet is overhead, while the star is on the horizon.
    double phase = std::acos(-1.0) / 4.0;
    double phaseFunction = (std::sin(phase) + (std::acos(-1.0) - phase) * std::cos(phase)) / std::acos(-1.0);
    double observedLuminosity = albedo == 0 ? expectedLuminosity :
        (2.0 / 3.0) * solradToAU * solradToAU / 2.0 * phaseFunction;
    ok = near("planetary flux", surface->total(6, 2), fluxsol * observedLuminosity,
              fluxsol * observedLuminosity * 1e-5) && ok;
    delete surface;
    return ok;
}

static bool planetary_physics()
{
    string starName = "star", secondName = "second", planetName = "planet";
    string surfaceName = "surface", blockerName = "blocker", systemName = "system";
    double mass = 1.0, starRadius = 0.1, planetRadius = 1.0, surfaceRadius = 0.0;
    double luminosity = 1.0, secondLuminosity = 2.0, temperature = 5700.0;
    double albedo = 0.3, spin = 1.0, tilt = 0.0;
    int wavelengths = 10, sources = 5, latitudes = 4, longitudes = 8;
    Vector3D zero(0, 0, 0), starPosition(10, 0, 0), secondPosition(0, 20, 0);
    Star star(starName, mass, starRadius, starPosition, zero, luminosity, temperature, wavelengths);
    Star second(secondName, mass, starRadius, secondPosition, zero, secondLuminosity, temperature, wavelengths);
    Planet planet(planetName, mass, planetRadius, zero, zero, albedo);
    Vector3D surfacePosition(1, 0, 0);
    TestSurface *surface = new TestSurface(surfaceName, mass, surfaceRadius, surfacePosition, zero,
                                           sources, latitudes, longitudes, spin, tilt);
    vector<Body*> bodies{&star, &planet, surface};
    System system(systemName, bodies);
    system.setIllumination(true);
    double time = 0.0, dt = 0.0;
    const double r2 = solradToAU * solradToAU;
    const double incident = luminosity / 100.0;
    const double thermal = (1.0-albedo) * incident * r2 / 4.0;
    double expectedTemp = std::pow((1.0-albedo) * incident * lsol /
                                   (16.0*pi*stefan*AU*AU), 0.25);
    bool ok = true;
    Vector3D positions[] = {Vector3D(1, 0, 0), Vector3D(0, 1, 0), Vector3D(-1, 0, 0)};
    int longitudesForPlanet[] = {4, 6, 0};
    double phases[] = {1.0, 1.0 / std::acos(-1.0), 0.0};
    for (int p = 0; p < 3; ++p)
    {
        surface->setPosition(positions[p]);
        system.calc2DFlux(time, dt);
        double reflected = (2.0/3.0) * albedo * incident * r2 * phases[p];
        ok = near("phase-dependent planetary flux", surface->sourceFlux(1, longitudesForPlanet[p], 2),
                  fluxsol * (thermal + reflected), fluxsol * incident * r2 * 1e-7) && ok;
        ok = near("equilibrium temperature", planet.getEquilibriumTemperature(), expectedTemp, expectedTemp * 1e-10) && ok;
    }
    surface->setPosition(Vector3D(2, 0, 0));
    system.calc2DFlux(time, dt);
    double full = thermal + (2.0/3.0)*albedo*incident*r2;
    ok = near("observer distance scaling", surface->sourceFlux(1, 4, 2), fluxsol*full/4.0, fluxsol*full*1e-8) && ok;
    planet.setRadius(2.0);
    system.calc2DFlux(time, dt);
    ok = near("planet radius scaling", surface->sourceFlux(1, 4, 2), fluxsol*full, fluxsol*full*1e-8) && ok;
    planet.setRadius(planetRadius);
    star.setPosition(Vector3D(20, 0, 0));
    system.calc2DFlux(time, dt);
    ok = near("star distance scaling", surface->sourceFlux(1, 4, 2), fluxsol*full/16.0, fluxsol*full*1e-8) && ok;

    star.setPosition(starPosition);
    bodies.push_back(&second);
    system.setBodies(bodies);
    system.setBodyCount(bodies.size());
    surface->setPosition(Vector3D(1, 0, 0));
    system.calc2DFlux(time, dt);
    double secondIncident = secondLuminosity / 400.0;
    double multi = full + (1.0-albedo)*secondIncident*r2/4.0 +
                   (2.0/3.0)*albedo*secondIncident*r2/std::acos(-1.0);
    ok = near("multiple stars", surface->sourceFlux(1, 4, 2), fluxsol*multi, fluxsol*multi*1e-8) && ok;

    double blockerRadius = 1.0;
    Vector3D blockerPosition(5, 0, 0);
    Body blocker(blockerName, mass, blockerRadius, blockerPosition, zero);
    bodies.push_back(&blocker);
    system.setBodies(bodies);
    system.setBodyCount(bodies.size());
    system.calc2DFlux(time, dt);
    double secondOnly = (1.0-albedo)*secondIncident*r2/4.0 +
                        (2.0/3.0)*albedo*secondIncident*r2/std::acos(-1.0);
    ok = near("stellar eclipse at planet", surface->sourceFlux(1, 4, 2),
              fluxsol*secondOnly, fluxsol*multi*1e-8) && ok;
    blocker.setPosition(Vector3D(0.5, 0, 0));
    system.calc2DFlux(time, dt);
    ok = near("planet eclipsed at surface", surface->sourceFlux(1, 4, 2), 0.0, fluxsol*multi*1e-8) && ok;
    system.setIllumination(false);
    system.calc2DFlux(time, dt);
    ok = near("disabled planetary illumination", surface->total(4, 2),
              surface->sourceFlux(0, 4, 2) + surface->sourceFlux(3, 4, 2), fluxsol*multi*1e-8) && ok;
    delete surface;
    return ok;
}

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    string scenario(argv[1]);
    if (scenario == "total" || scenario == "annular" || scenario == "partial" ||
        scenario == "behind" || scenario == "multiple" || scenario == "overlap" || scenario == "duplicate")
        return eclipse(scenario) ? 0 : 1;
    if (scenario == "thermal") return thermal() ? 0 : 1;
    if (scenario == "planet-reflection") return planetary_illumination(1.0) ? 0 : 1;
    if (scenario == "planet-thermal") return planetary_illumination(0.0) ? 0 : 1;
    if (scenario == "planet-physics") return planetary_physics() ? 0 : 1;
    return 2;
}
