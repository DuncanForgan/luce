#include "System.h"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

static void close_to(const char *label, double actual, double expected, double tolerance = 1e-10)
{
    if (!std::isfinite(actual) || std::fabs(actual - expected) > tolerance) {
        std::cerr << label << ": expected " << expected << ", got " << actual << std::endl;
        std::exit(1);
    }
}

static void vector_close(const char *label, Vector3D actual, Vector3D expected)
{
    for (int i = 0; i < 3; ++i)
        close_to(label, actual.elements[i], expected.elements[i]);
}

static void elements(Body &body, double a, double e, double inc, double node, double peri, double anomaly)
{
    body.setSemiMajorAxis(a);
    body.setEccentricity(e);
    body.setInclination(inc);
    body.setLongitudeAscendingNode(node);
    body.setArgumentPeriapsis(peri);
    body.setTrueAnomaly(anomaly);
}

static void conversion()
{
    string name = "orbit";
    double mass = 0.2, radius = 1.0;
    Vector3D zero;
    Body body(name, mass, radius, zero, zero);
    double a = 2.3, e = 0.4, inc = 0.7, node = 1.1, peri = 0.6, anomaly = 2.0;
    double mu = 1.7, p = a * (1 - e * e);
    double r = p / (1 + e * std::cos(anomaly)), speed = std::sqrt(mu / p);
    double co = std::cos(node), so = std::sin(node), ci = std::cos(inc), si = std::sin(inc);
    double cw = std::cos(peri), sw = std::sin(peri);
    Vector3D P(co*cw-so*sw*ci, so*cw+co*sw*ci, sw*si);
    Vector3D Q(-co*sw-so*cw*ci, -so*sw+co*cw*ci, cw*si);
    Vector3D expectedPosition = P.scaleVector(r * std::cos(anomaly)).addVector(Q.scaleVector(r * std::sin(anomaly)));
    Vector3D expectedVelocity = P.scaleVector(-speed * std::sin(anomaly)).addVector(Q.scaleVector(speed * (e + std::cos(anomaly))));
    elements(body, a, e, inc, node, peri, anomaly);
    body.calcVectorFromOrbit(1.0, mu);
    vector_close("analytic position", body.getPosition(), expectedPosition);
    vector_close("analytic velocity", body.getVelocity(), expectedVelocity);
    body.calcOrbitFromVector(1.0, mu);
    close_to("semimajor axis", body.getSemiMajorAxis(), a);
    close_to("eccentricity", body.getEccentricity(), e);
    close_to("inclination", body.getInclination(), inc);
    close_to("ascending node", body.getLongitudeAscendingNode(), node);
    close_to("periapsis", body.getArgumentPeriapsis(), peri);
    close_to("true anomaly", body.getTrueAnomaly(), anomaly);
    body.calcVectorFromOrbit(1.0, mu);
    vector_close("round-trip position", body.getPosition(), expectedPosition);
    vector_close("round-trip velocity", body.getVelocity(), expectedVelocity);

    body.setMeanAnomaly(2.4);
    body.calcTrueAnomaly();
    close_to("Kepler equation", body.getEccentricAnomaly() - e * std::sin(body.getEccentricAnomaly()), 2.4, 1e-12);
}

static void binary()
{
    string firstName = "first", secondName = "second", name = "binary";
    double m1 = 3.0, m2 = 1.0, radius = 1.0;
    Vector3D zero;
    Body first(firstName, m1, radius, zero, zero), second(secondName, m2, radius, zero, zero);
    elements(first, 0.5, 0.2, 0.4, 0.8, 0.6 + std::acos(-1.0), 1.1);
    elements(second, 1.5, 0.2, 0.4, 0.8, 0.6, 1.1);
    vector<Body*> bodies{&first, &second};
    System system(name, bodies);
    system.setupOrbits(vector<int>{0, 0});
    vector_close("binary position COM", first.getPosition().scaleVector(m1).addVector(second.getPosition().scaleVector(m2)), zero);
    vector_close("binary velocity COM", first.getVelocity().scaleVector(m1).addVector(second.getVelocity().scaleVector(m2)), zero);
    FILE *output = tmpfile();
    if (!output) std::exit(1);
    double time = 0.0;
    system.outputNBodyData(output, time, vector<int>{0, 0});
    fclose(output);
    close_to("first barycentric output axis", first.getSemiMajorAxis(), 0.5);
    close_to("second barycentric output axis", second.getSemiMajorAxis(), 1.5);
    close_to("second barycentric output eccentricity", second.getEccentricity(), 0.2);
    second.calcOrbitFromVector(1.0, &first);
    close_to("binary relative semimajor axis", second.getSemiMajorAxis(), 2.0);
    close_to("binary relative eccentricity", second.getEccentricity(), 0.2);
    close_to("binary relative inclination", second.getInclination(), 0.4);
    close_to("binary relative node", second.getLongitudeAscendingNode(), 0.8);
    close_to("binary relative periapsis", second.getArgumentPeriapsis(), 0.6);
}

static void origin_root()
{
    string firstName = "first", secondName = "second", name = "origin";
    double firstMass = 2.0, secondMass = 1.0, radius = 1.0;
    Vector3D zero;
    Body first(firstName, firstMass, radius, zero, zero), second(secondName, secondMass, radius, zero, zero);
    elements(first, 2.0, 0.3, 0.5, 0.7, 0.9, 1.2);
    elements(second, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    first.calcVectorFromOrbit(1.0, secondMass);
    Vector3D expectedPosition = first.getPosition(), expectedVelocity = first.getVelocity();
    vector<Body*> bodies{&first, &second};
    System system(name, bodies);
    system.setupOrbits(vector<int>{-1, 0});
    vector_close("origin position", first.getPosition(), expectedPosition);
    vector_close("origin velocity", first.getVelocity(), expectedVelocity);
}

static void hierarchy(bool reordered)
{
    string starName = "star", planetName = "planet", moonName = "moon", siblingName = "sibling", name = "hierarchy";
    double starMass = 2.0, planetMass = 0.2, moonMass = 0.01, siblingMass = 0.03, radius = 1.0;
    Vector3D zero;
    Body star(starName, starMass, radius, zero, zero), planet(planetName, planetMass, radius, zero, zero);
    Body moon(moonName, moonMass, radius, zero, zero), sibling(siblingName, siblingMass, radius, zero, zero);
    elements(star, 0, 0, 0, 0, 0, 0);
    elements(planet, 2, 0.3, 0.5, 0.7, 0.9, 1.2);
    elements(moon, 0.2, 0.1, 0.3, 0.4, 0.6, 1.4);
    elements(sibling, 4, 0.2, 0.6, 0.1, 0.2, 0.8);
    planet.calcVectorFromOrbit(1.0, starMass + planetMass);
    moon.calcVectorFromOrbit(1.0, planetMass + moonMass);
    sibling.calcVectorFromOrbit(1.0, starMass + siblingMass);
    Vector3D pp = planet.getPosition(), pv = planet.getVelocity();
    Vector3D mp = moon.getPosition(), mv = moon.getVelocity();
    Vector3D sp = sibling.getPosition(), sv = sibling.getVelocity();
    vector<Body*> bodies = reordered ? vector<Body*>{&moon, &sibling, &planet, &star} :
                                      vector<Body*>{&star, &planet, &moon, &sibling};
    vector<int> centres = reordered ? vector<int>{3, 4, 4, 0} : vector<int>{0, 1, 2, 1};
    System system(name, bodies);
    system.setHostBodies(centres);
    system.setupOrbits(centres);
    vector_close("planet relative position", planet.getPosition().subtractVector(star.getPosition()), pp);
    vector_close("planet relative velocity", planet.getVelocity().subtractVector(star.getVelocity()), pv);
    vector_close("moon relative position", moon.getPosition().subtractVector(planet.getPosition()), mp);
    vector_close("moon relative velocity", moon.getVelocity().subtractVector(planet.getVelocity()), mv);
    vector_close("sibling relative position", sibling.getPosition().subtractVector(star.getPosition()), sp);
    vector_close("sibling relative velocity", sibling.getVelocity().subtractVector(star.getVelocity()), sv);
    Vector3D com, momentum;
    for (size_t i = 0; i < bodies.size(); ++i) {
        com = com.addVector(bodies[i]->getPosition().scaleVector(bodies[i]->getMass()));
        momentum = momentum.addVector(bodies[i]->getVelocity().scaleVector(bodies[i]->getMass()));
    }
    vector_close("hierarchy COM", com, zero);
    vector_close("hierarchy momentum", momentum, zero);
    FILE *output = tmpfile();
    if (!output) std::exit(1);
    double time = 0.0;
    system.outputNBodyData(output, time, centres);
    fclose(output);
    close_to("single root undefined axis", star.getSemiMajorAxis(), 0.0);
    close_to("single root undefined eccentricity", star.getEccentricity(), 0.0);
    close_to("output moon axis", moon.getSemiMajorAxis(), 0.2);
    moon.calcOrbitFromVector(1.0, &planet);
    close_to("moon relative semimajor axis", moon.getSemiMajorAxis(), 0.2);
}

static void mixed_roots()
{
    string firstName = "first", secondName = "second", thirdName = "third", name = "mixed";
    double m1 = 3.0, m2 = 1.0, m3 = 2.0, radius = 1.0;
    Vector3D zero;
    Body first(firstName, m1, radius, zero, zero), second(secondName, m2, radius, zero, zero);
    Body third(thirdName, m3, radius, zero, zero);
    elements(first, 0.5, 0.2, 0.4, 0.8, 0.6 + std::acos(-1.0), 1.1);
    elements(second, 1.5, 0.2, 0.4, 0.8, 0.6, 1.1);
    elements(third, 10.0, 0.1, 0.3, 0.2, 0.7, 0.9);
    vector<Body*> bodies{&first, &second, &third};
    vector<int> centres{0, 0, -1};
    System system(name, bodies);
    system.setupOrbits(centres);
    FILE *output = tmpfile();
    if (!output) std::exit(1);
    double time = 0.0;
    system.outputNBodyData(output, time, centres);
    fclose(output);
    close_to("mixed first axis", first.getSemiMajorAxis(), 0.5);
    close_to("mixed second axis", second.getSemiMajorAxis(), 1.5);
    close_to("mixed second eccentricity", second.getEccentricity(), 0.2);
}

static void invalid_hosts()
{
    string aName = "a", bName = "b", name = "invalid";
    double mass = 1.0, radius = 1.0;
    Vector3D zero;
    Body a(aName, mass, radius, zero, zero), b(bName, mass, radius, zero, zero);
    vector<Body*> bodies{&a, &b};
    System system(name, bodies);
    vector<vector<int> > invalid{{0}, {3, 0}, {1, 0}, {2, 1}};
    for (size_t i = 0; i < invalid.size(); ++i) {
        for (int operation = 0; operation < 2; ++operation) {
            bool rejected = false;
            try {
                if (operation == 0) system.setHostBodies(invalid[i]);
                else system.setupOrbits(invalid[i]);
            } catch (const std::invalid_argument &) {
                rejected = true;
            }
            if (!rejected) {
                std::cerr << "invalid OrbitCentre accepted" << std::endl;
                std::exit(1);
            }
        }
    }
}

int main()
{
    conversion();
    binary();
    hierarchy(false);
    hierarchy(true);
    origin_root();
    mixed_roots();
    invalid_hosts();
    return 0;
}
