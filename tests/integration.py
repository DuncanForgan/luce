import math
import os
import pathlib
import subprocess
import sys
import tempfile
import unittest


EXECUTABLE = pathlib.Path(sys.argv.pop(1)).resolve()
KNOWN_SCIENCE = pathlib.Path(sys.argv.pop(1)).resolve()
KNOWN_ISSUES = os.environ.get("LUCE_TEST_KNOWN_ISSUES") == "1"
known_issue = unittest.skipUnless(KNOWN_ISSUES, "known defect; set LUCE_TEST_KNOWN_ISSUES=1 to run")


class OutputTests(unittest.TestCase):
    def test_planetary_illumination_and_albedo_input(self):
        parameters = """\
ParType Positional
NBodyOutput orbit.csv
SnapshotTime 0.0000001
MaximumTime 0.0000001
NLambda 4
NLatitude 4
NLongitude 8
FullOutput T
PlanetaryIllumination {enabled}
SystemName sample
Number_Bodies 3
--
BodyName sun
BodyType Star
Mass 1
Radius 1
Position 0 0 0
Velocity 0 0 0
Luminosity 1
EffectiveTemperature 5700
--
BodyName planet
BodyType Planet
Mass 0.000001
Radius 0.1
Position 1 0 0
Velocity 0 1 0
Albedo {albedo}
--
BodyName surface
BodyType PlanetSurface
Mass 0.000000001
Radius 0.00001
Position 1 0.02 0
Velocity 0 1 0
RotationPeriod 1
Obliquity 0
"""
        with tempfile.TemporaryDirectory() as directory:
            path = pathlib.Path(directory)
            outputs = []
            for enabled in ("F", "T"):
                (path / "input.params").write_text(parameters.format(enabled=enabled, albedo=0.3))
                subprocess.run([str(EXECUTABLE), "input.params"], cwd=path,
                               check=True, stdout=subprocess.DEVNULL)
                lines = (path / "sample_surface_1.flux").read_text().splitlines()[1:]
                outputs.append([float(line.split()[2]) for line in lines])
            self.assertTrue(any(on > off + 0.01 for on, off in zip(outputs[1], outputs[0])))
            for albedo in ("-0.1", "1.1", "nan", "inf", "invalid"):
                (path / "input.params").write_text(parameters.format(enabled="T", albedo=albedo))
                result = subprocess.run([str(EXECUTABLE), "input.params"], cwd=path,
                                        capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Error in parameter Albedo", result.stdout)

    def test_invalid_orbit_centres_fail_before_output(self):
        parameters = """\
ParType Orbital
NBodyOutput orbit.csv
SnapshotTime 0.001
MaximumTime 0.001
NLambda 4
NLatitude 4
NLongitude 4
SystemName sample
Number_Bodies 2
--
BodyName first
BodyType Star
Mass 1
Radius 1
Luminosity 1
EffectiveTemperature 5700
OrbitCentre {first}
--
BodyName second
BodyType Star
Mass 1
Radius 1
Luminosity 1
EffectiveTemperature 5700
OrbitCentre {second}
"""
        with tempfile.TemporaryDirectory() as directory:
            path = pathlib.Path(directory)
            for first, second in ((3, 0), (1, 0), (2, 1)):
                (path / "input.params").write_text(parameters.format(first=first, second=second))
                result = subprocess.run([str(EXECUTABLE), "input.params"], cwd=path,
                                        capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Invalid orbital configuration:", result.stderr)
                self.assertFalse((path / "orbit.csv").exists())

    def test_partial_final_snapshot_and_non_square_surfaces(self):
        parameters = """\
ParType Positional
NBodyOutput orbit.csv
SnapshotTime 0.001
MaximumTime 0.0025
NLambda 4
NLatitude 4
NLongitude 8
FullOutput T
SystemName sample
Number_Bodies 4
--
BodyName sun
BodyType Star
Mass 1
Radius 1
Position 0 0 0
Velocity 0 0 0
Luminosity 1
EffectiveTemperature 5700
--
BodyName second
BodyType Star
Mass 0.1
Radius 0.1
Position 0 5 0
Velocity 0 0 0
Luminosity 0.1
EffectiveTemperature 4000
--
BodyName one
BodyType PlanetSurface
Mass 1e-6
Radius 0.01
Position 1 0 0
Velocity 0 1 0
RotationPeriod 1
Obliquity 0
--
BodyName two
BodyType PlanetSurface
Mass 1e-6
Radius 0.01
Position -2 0 0
Velocity 0 -0.7 0
RotationPeriod 2
Obliquity 10
"""
        with tempfile.TemporaryDirectory() as directory:
            path = pathlib.Path(directory)
            (path / "input.params").write_text(parameters)
            subprocess.run([str(EXECUTABLE), "input.params"], cwd=path,
                           check=True, stdout=subprocess.DEVNULL)
            rows = [line.split(",") for line in (path / "orbit.csv").read_text().splitlines()[1:]]
            self.assertEqual(len(rows), 12)
            for snapshot, expected in enumerate((0.001, 0.002, 0.0025)):
                for row in rows[snapshot * 4:(snapshot + 1) * 4]:
                    self.assertEqual(len(row), 17)
                    self.assertAlmostEqual(float(row[0]), expected, places=7)
                    self.assertTrue(all(math.isfinite(float(value)) for value in row[3:11]))
            self.assertEqual(int((path / "sample.info").read_text().splitlines()[0]), 3)
            for name in ("one", "two"):
                integrated = (path / ("sample_" + name + ".integrated")).read_text().splitlines()
                self.assertEqual(integrated[0].split(), ["4", "8"])
                self.assertEqual(len(integrated), 33)
                for number in range(1, 4):
                    filename = "sample_" + name + "_" + str(number).zfill(len(str(3))) + ".flux"
                    lines = (path / filename).read_text().splitlines()
                    self.assertEqual(lines[0].split()[1:], ["4", "8"])
                    self.assertEqual(len(lines), 33)
                    self.assertTrue(all(len(line.split()) == 4 for line in lines[1:]))
                for star in ("sun", "second"):
                    lines = (path / ("sample_" + name + "_" + star + ".location")).read_text().splitlines()
                    self.assertEqual(len(lines), 3)
                    self.assertTrue(all(len(line.split()) == 10 for line in lines))

    def test_flux_snapshot_filename_padding_at_power_of_ten_boundaries(self):
        parameters = """\
ParType Positional
NBodyOutput orbit.csv
SnapshotTime 0.001
NLambda 4
NLatitude 4
NLongitude 4
FullOutput T
SystemName sample
Number_Bodies 2
--
BodyName sun
BodyType Star
Mass 1
Radius 1
Position 0 0 0
Velocity 0 0 0
Luminosity 1
EffectiveTemperature 5700
--
BodyName one
BodyType PlanetSurface
Mass 1e-6
Radius 0.01
Position 1 0 0
Velocity 0 1 0
RotationPeriod 1
Obliquity 0
"""
        with tempfile.TemporaryDirectory() as directory:
            root = pathlib.Path(directory)
            for snapshots in (9, 10, 99, 100):
                run = root / str(snapshots)
                run.mkdir()
                run_parameters = parameters.replace(
                    "NLambda 4\n", "MaximumTime {:.3f}\nNLambda 4\n".format(snapshots / 1000.0)
                )
                (run / "input.params").write_text(run_parameters)
                subprocess.run([str(EXECUTABLE), "input.params"], cwd=run,
                               check=True, stdout=subprocess.DEVNULL)
                self.assertEqual(int((run / "sample.info").read_text().splitlines()[0]), snapshots)
                width = len(str(snapshots))
                for number in (1, snapshots):
                    filename = "sample_one_" + str(number).zfill(width) + ".flux"
                    self.assertTrue((run / filename).is_file(), filename)


class KnownScienceTests(unittest.TestCase):
    def run_scenario(self, scenario):
        with tempfile.TemporaryDirectory() as directory:
            subprocess.run([str(KNOWN_SCIENCE), scenario], cwd=directory, check=True)

    def test_total_eclipse(self):
        self.run_scenario("total")

    def test_annular_eclipse(self):
        self.run_scenario("annular")

    def test_partial_eclipse(self):
        self.run_scenario("partial")

    def test_multiple_disjoint_eclipses(self):
        self.run_scenario("multiple")

    def test_overlapping_eclipses(self):
        self.run_scenario("overlap")
        self.run_scenario("duplicate")

    def test_blocker_behind_observer(self):
        self.run_scenario("behind")

    def test_planet_thermal_luminosity_units(self):
        self.run_scenario("thermal")

    def test_planet_reflected_illumination(self):
        self.run_scenario("planet-reflection")

    def test_planet_thermal_illumination(self):
        self.run_scenario("planet-thermal")

    def test_planet_phase_scaling_and_occultations(self):
        self.run_scenario("planet-physics")


class KnownIntegrationTests(unittest.TestCase):
    @staticmethod
    def parameters(maximum, snapshot, restart=False):
        return f"""\
ParType Positional
NBodyOutput orbit.csv
SnapshotTime {snapshot:.17g}
MaximumTime {maximum:.17g}
NLambda 4
NLatitude 4
NLongitude 8
FullOutput T
SystemName sample
Restart {'T' if restart else 'F'}
Number_Bodies 3
--
BodyName sun
BodyType Star
Mass 1
Radius 1
Position 0 0 0
Velocity 0 0 0
Luminosity 1
EffectiveTemperature 5700
--
BodyName one
BodyType PlanetSurface
Mass 1e-6
Radius 0.01
Position 1 0 0.1
Velocity 0 1 0
RotationPeriod 1
Obliquity 0
--
BodyName two
BodyType PlanetSurface
Mass 1e-6
Radius 0.01
Position -2 0 -0.2
Velocity 0 -0.7 0
RotationPeriod 2
Obliquity 10
"""

    def run_model(self, directory, maximum, snapshot, restart=False):
        (directory / "input.params").write_text(self.parameters(maximum, snapshot, restart))
        subprocess.run([str(EXECUTABLE), "input.params"], cwd=directory,
                       check=True, stdout=subprocess.DEVNULL)

    @known_issue
    def test_restart_continues_time_state_and_accumulated_flux(self):
        # A split on a snapshot boundary keeps numerical quadrature intervals identical.
        with tempfile.TemporaryDirectory() as directory:
            root = pathlib.Path(directory)
            continuous, split = root / "continuous", root / "split"
            continuous.mkdir()
            split.mkdir()
            self.run_model(continuous, 0.0025, 0.001)
            self.run_model(split, 0.001, 0.001)
            self.run_model(split, 0.0025, 0.001, restart=True)
            def rows(path):
                return [line.split(",") for line in path.read_text().splitlines()[1:]]
            expected, actual = rows(continuous / "orbit.csv"), rows(split / "orbit.csv")
            self.assertEqual(len(actual), len(expected), "restart must retain and append snapshots")
            for reference, resumed in zip(expected, actual):
                self.assertEqual(reference[2].strip(), resumed[2].strip())
                for i in [0, 3, 4, 5, 6, 7, 8, 9, 10]:
                    self.assertAlmostEqual(float(reference[i]), float(resumed[i]), delta=2e-4)
            for surface in ("one", "two"):
                filename = "sample_" + surface + ".integrated"
                reference = (continuous / filename).read_text().splitlines()
                resumed = (split / filename).read_text().splitlines()
                self.assertEqual(reference[0], resumed[0])
                self.assertEqual(len(reference), len(resumed))
                for expected_line, actual_line in zip(reference[1:], resumed[1:]):
                    for expected_value, actual_value in zip(expected_line.split(), actual_line.split()):
                        self.assertAlmostEqual(float(expected_value), float(actual_value), delta=2e-3)

    @known_issue
    def test_flux_and_darkness_temporal_convergence(self):
        # One day, as the surface rotates once. Compare to a fine numerical
        # reference because the star's direction changes slightly during the orbit.
        rotation = 1.0 / 365.24
        with tempfile.TemporaryDirectory() as directory:
            root = pathlib.Path(directory)
            values = []
            for steps in (8, 32, 512):
                run = root / str(steps)
                run.mkdir()
                self.run_model(run, rotation, rotation / steps)
                lines = (run / "sample_one.integrated").read_text().splitlines()
                # Longitude pi, colatitude pi/2 faces the star at t=0.
                values.append(tuple(map(float, lines[1 + 4 * 4 + 2].split()[2:])))
            for field in (0, 1):
                coarse_error = abs(values[0][field] - values[2][field])
                fine_error = abs(values[1][field] - values[2][field])
                self.assertGreater(coarse_error, 0.0)
                self.assertLess(fine_error, coarse_error * 0.5)


if __name__ == "__main__":
    unittest.main()
