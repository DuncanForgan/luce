import math
import pathlib
import subprocess
import sys
import tempfile
import unittest


EXECUTABLE = pathlib.Path(sys.argv.pop(1)).resolve()


class OutputTests(unittest.TestCase):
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
                    lines = (path / ("sample_" + name + "_" + str(number) + ".flux")).read_text().splitlines()
                    self.assertEqual(lines[0].split()[1:], ["4", "8"])
                    self.assertEqual(len(lines), 33)
                    self.assertTrue(all(len(line.split()) == 4 for line in lines[1:]))
                for star in ("sun", "second"):
                    lines = (path / ("sample_" + name + "_" + star + ".location")).read_text().splitlines()
                    self.assertEqual(len(lines), 3)
                    self.assertTrue(all(len(line.split()) == 10 for line in lines))


if __name__ == "__main__":
    unittest.main()
