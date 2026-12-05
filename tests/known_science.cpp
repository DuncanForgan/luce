#include "Planet.h"
#include "PlanetSurface.h"
#include "Star.h"
#include "System.h"

#include <cmath>
#include <iostream>
#include <iomanip>
#include <string>

class TestSurface : public PlanetSurface {
public:
    TestSurface(string &name, double &mass, double &radius, Vector3D &position,
                Vector3D &velocity, int &sources, int &latitudes, int &longitudes,
                double &spin, double &tilt)
        : PlanetSurface(name, mass, radius, position, velocity, sources, latitudes,
                        longitudes, spin, tilt) {}
    double total(int longitude, int latitude) { return fluxtot[longitude][latitude]; }
    void frame(double inclination, double node) {
        frameInclination = inclination;
        frameAscendingNode = node;
    }
};

static bool near(const char *label, double actual, double expected, double tolerance)
{
    if (!std::isfinite(actual) || std::fabs(actual - expected) > tolerance) {
        std::cerr << std::setprecision(17) << label << ": expected " << expected << ", got " << actual << '\n';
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
        double separation = scenario == "multiple" ? angle / 2 : angle / 8;
        blockerPosition = Vector3D(5 * std::cos(separation), 5 * std::sin(separation), 0);
    }
    if (scenario == "behind") blockerPosition = Vector3D(-5, 0, 0);
    if (scenario == "behind-source") blockerPosition = Vector3D(15, 0, 0);
    if (scenario == "unobscured") blockerPosition = Vector3D(0, 5, 0);
    Body observer(observerName, mass, observerRadius, origin, zero);
    Body source(sourceName, mass, sourceRadius, sourcePosition, zero);
    Body blocker(blockerName, mass, blockerRadius, blockerPosition, zero);
    double separation = scenario == "multiple" ? angle / 2 : angle / 8;
    Vector3D otherPosition(5 * std::cos(separation), -5 * std::sin(separation), 0);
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
                      scenario == "overlap" ? 0.125 - 0.0625 * (2.0 / 3.0 - std::sqrt(3.0) / (2.0 * pi)) :
                      scenario == "duplicate" ? 0.0625 :
                      scenario == "partial" ? 2.0 / 3.0 - std::sqrt(3.0) / (2.0 * pi) : 0.0;
    // The overlap of equal apparent discs separated by one radius is
    // 2/3 - sqrt(3)/(2*pi); angular-disc approximation error is below 1e-6.
    return near("eclipsed fraction", system.checkForEclipses(0)[1], expected, 1e-6);
}

static double circleOverlap(double r, double s, double d)
{
    const double p = std::acos(-1.0);
    if (d >= r + s) return 0.0;
    if (d <= std::fabs(r - s)) return p * std::min(r, s) * std::min(r, s);
    return r * r * std::acos((d*d + r*r - s*s) / (2*d*r))
        + s * s * std::acos((d*d + s*s - r*r) / (2*d*s))
        - 0.5 * std::sqrt((-d+r+s)*(d+r-s)*(d-r+s)*(d+r+s));
}

static bool surface_eclipse()
{
    string surfaceName = "surface", sourceName = "source", blockerName = "blocker", name = "system";
    double mass = 1.0, radius = 1.0, blockerRadius = 0.25, luminosity = 1.0;
    double temperature = 5700.0, spin = 1.0, tilt = 0.0;
    int wavelengths = 10, sources = 3, latitudes = 4, longitudes = 8;
    Vector3D origin(0, 0, 0), sourcePosition(10, 0, 0), blockerPosition(5, 0, 0);
    TestSurface *surface = new TestSurface(surfaceName, mass, radius, origin, origin,
                                           sources, latitudes, longitudes, spin, tilt);
    Star source(sourceName, mass, radius, sourcePosition, origin, luminosity, temperature, wavelengths);
    Body blocker(blockerName, mass, blockerRadius, blockerPosition, origin);
    vector<Body*> bodies{surface, &source, &blocker};
    System system(name, bodies);
    double time = 0.0, dt = 0.0;
    system.calc2DFlux(time, dt);
    bool ok = true;
    double visibility[2];
    for (int j = 0; j < 2; ++j) {
        double longitude = j * 3.14159265285 / 4.0;
        double x = solradToAU * std::cos(longitude), y = solradToAU * std::sin(longitude);
        double ds = std::hypot(10 - x, y), db = std::hypot(5 - x, y);
        double a = std::asin(solradToAU / ds), b = std::asin(blockerRadius * solradToAU / db);
        double separation = std::fabs(std::atan2(-y, 10 - x) - std::atan2(-y, 5 - x));
        visibility[j] = 1.0 - circleOverlap(a, b, separation) / (std::acos(-1.0) * a * a);
        double incidence = ((10 - x) * std::cos(longitude) - y * std::sin(longitude)) / ds;
        double flux = fluxsol * incidence / (ds * ds) * visibility[j];
        ok = near("surface flux", surface->total(j, 2), flux, fluxsol * 1e-8) && ok;
    }
    if (std::fabs(visibility[0] - visibility[1]) < 0.01) {
        std::cerr << "surface visibility did not vary\n";
        ok = false;
    }
    double originalFlux[2] = {surface->total(0, 2), surface->total(1, 2)};
    surface->frame(0.0, pi / 2.0);
    system.calc2DFlux(time, dt);
    for (int j = 0; j < 2; ++j)
        ok = near("rotated surface eclipse", surface->total(j + 6, 2),
                  originalFlux[j], fluxsol * 1e-8) && ok;
    delete surface;
    return ok;
}

static bool angular_convergence()
{
    string observerName = "observer", sourceName = "source", blockerName = "blocker", name = "system";
    double mass = 1.0, zeroRadius = 0.0, sourceRadius = 1.0, blockerRadius = 1.0;
    Vector3D origin(0, 0, 0), sourcePosition(10, 0, 0), blockerPosition(5, 0, 0);
    Body observer(observerName, mass, zeroRadius, origin, origin);
    Body source(sourceName, mass, sourceRadius, sourcePosition, origin);
    Body blocker(blockerName, mass, blockerRadius, blockerPosition, origin);
    vector<Body*> bodies{&observer, &source, &blocker};
    System system(name, bodies);
    double previousError = 1.0;
    bool ok = true;
    for (double alpha : {0.2, 0.1, 0.05, 0.025}) {
        source.setRadius(10 * std::sin(alpha) / solradToAU);
        blocker.setRadius(5 * std::sin(alpha / 2) / solradToAU);
        double actual = system.checkForEclipses(0)[1];
        double exact = std::pow(std::sin(alpha / 2) / std::sin(alpha), 2);
        double error = std::fabs(actual - exact);
        ok = near("angular-disc annular fraction", actual, 0.25, 1e-12) && ok;
        if (error >= previousError * 0.26) {
            std::cerr << "angular-disc approximation did not converge: " << error << '\n';
            ok = false;
        }
        previousError = error;
    }
    return ok;
}

static double sampled_overlap(int resolution)
{
    int covered = 0;
    for (int i = 0; i < resolution; ++i) {
        double x = -1.0 + (i + 0.5) * 2.0 / resolution;
        for (int j = 0; j < resolution; ++j) {
            double y = -1.0 + (j + 0.5) * 2.0 / resolution;
            if (x*x + y*y < 1.0 &&
                ((x-0.65)*(x-0.65) + y*y < 0.49 ||
                 (x+0.65)*(x+0.65) + y*y < 0.49))
                ++covered;
        }
    }
    return 4.0 * covered / (resolution * resolution * std::acos(-1.0));
}

static bool clipped_overlap()
{
    string observerName = "observer", sourceName = "source", firstName = "first", secondName = "second", name = "system";
    double mass = 1.0, zeroRadius = 0.0, sourceRadius = 1.0;
    Vector3D origin(0, 0, 0), sourcePosition(10, 0, 0);
    double alpha = std::asin(solradToAU / 10.0), angle = 0.65 * alpha;
    double radius = 5 * std::sin(0.7 * alpha) / solradToAU;
    Vector3D firstPosition(5 * std::cos(angle), 5 * std::sin(angle), 0);
    Vector3D secondPosition(5 * std::cos(angle), -5 * std::sin(angle), 0);
    Body observer(observerName, mass, zeroRadius, origin, origin);
    Body source(sourceName, mass, sourceRadius, sourcePosition, origin);
    Body first(firstName, mass, radius, firstPosition, origin);
    Body second(secondName, mass, radius, secondPosition, origin);
    vector<Body*> bodies{&observer, &source, &first, &second};
    System system(name, bodies);
    double actual = system.checkForEclipses(0)[1];
    double coarse = sampled_overlap(100), fine = sampled_overlap(1600);
    bool ok = near("clipped overlap against sampling", actual, fine, 5e-5);
    if (std::fabs(fine - actual) >= std::fabs(coarse - actual)) {
        std::cerr << "sampled overlap did not converge\n";
        ok = false;
    }
    bodies[2] = &second;
    bodies[3] = &first;
    System reversed(name, bodies);
    return near("occluder order", reversed.checkForEclipses(0)[1], actual, 1e-12) && ok;
}

static bool internal_tangency()
{
    string observerName = "observer", sourceName = "source", blockerName = "blocker", name = "system";
    double mass = 1.0, zeroRadius = 0.0, alpha = 0.001, beta = 0.00008;
    double sourceRadius = 10 * std::sin(alpha) / solradToAU;
    double blockerRadius = 5 * std::sin(beta) / solradToAU;
    double separation = alpha - beta;
    Vector3D origin(0, 0, 0), sourcePosition(10, 0, 0);
    Vector3D blockerPosition(5 * std::cos(separation), 0, -5 * std::sin(separation));
    Body observer(observerName, mass, zeroRadius, origin, origin);
    Body source(sourceName, mass, sourceRadius, sourcePosition, origin);
    Body blocker(blockerName, mass, blockerRadius, blockerPosition, origin);
    vector<Body*> bodies{&observer, &source, &blocker};
    System system(name, bodies);
    return near("internally tangent occluder", system.checkForEclipses(0)[1], 0.0064, 1e-12);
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
        scenario == "behind" || scenario == "behind-source" || scenario == "unobscured" ||
        scenario == "multiple" || scenario == "overlap" || scenario == "duplicate")
        return eclipse(scenario) ? 0 : 1;
    if (scenario == "surface-eclipse") return surface_eclipse() ? 0 : 1;
    if (scenario == "angular-convergence") return angular_convergence() ? 0 : 1;
    if (scenario == "clipped-overlap") return clipped_overlap() ? 0 : 1;
    if (scenario == "internal-tangency") return internal_tangency() ? 0 : 1;
    if (scenario == "thermal") return thermal() ? 0 : 1;
    if (scenario == "planet-reflection") return planetary_illumination(1.0) ? 0 : 1;
    if (scenario == "planet-thermal") return planetary_illumination(0.0) ? 0 : 1;
    return 2;
}
