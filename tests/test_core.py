import tempfile
import unittest
from pathlib import Path
import numpy as np
from astro_rotation import RotationCurve, baryon_v2, fit_curve, nfw_v2, read_sparc
from astro_rotation.cli import main

class TestRotation(unittest.TestCase):
    def test_nfw_normalization(self):
        self.assertAlmostEqual(float(nfw_v2(3., 65., 3.)), 65**2)
        self.assertTrue(np.isfinite(nfw_v2(1e-10, 65., 3.)))

    def make_curve(self):
        r = np.geomspace(.2, 20, 40)
        gas = np.full_like(r, 10.)
        disk = np.full_like(r, 20.)
        zero = np.zeros_like(r)
        v = np.sqrt(gas**2 + .5*disk**2 + nfw_v2(r, 65., 3.))
        return RotationCurve("Synthetic", r, v, np.ones_like(r), gas, disk, zero)

    def test_recover_known_parameters(self):
        c = self.make_curve()
        result = fit_curve(c, "nfw")
        self.assertTrue(result["valid"])
        self.assertAlmostEqual(result["v_scale"], 65., places=4)
        self.assertAlmostEqual(result["r_scale"], 3., places=4)
        self.assertLess(result["chi2"], 1e-8)
        self.assertLess(result["aic_relative"], fit_curve(c)["aic_relative"])

    def test_signed_gas(self):
        c = RotationCurve("G", [1,2,3], [10,10,10], [1,1,1],
                          [-3,-3,-3], [4,4,4], [0,0,0])
        np.testing.assert_allclose(baryon_v2(c), [-1,-1,-1])
        self.assertFalse(fit_curve(c)["valid"])

    def test_invalid_uncertainty(self):
        with self.assertRaises(ValueError):
            RotationCurve("G", [1,2,3], [10,10,10], [1,0,1],
                          [1,1,1], [4,4,4], [0,0,0])

    def test_parse_and_cli(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "test.mrt"
            path.write_text("Header\n" + "\n".join(
                f"Mock 10 {r} {v} 2 {g} {di} {b} 0 0"
                for r,v,g,di,b in zip(self.make_curve().radius,
                    self.make_curve().observed, self.make_curve().gas,
                    self.make_curve().disk, self.make_curve().bulge)))
            self.assertIn("Mock", read_sparc(path))
            out = Path(d) / "results.csv"
            self.assertEqual(main([str(path), "--output", str(out)]), 0)
            self.assertEqual(len(out.read_text().splitlines()), 3)

    def test_empty_parse(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "empty.mrt"
            p.write_text("header only")
            with self.assertRaises(ValueError):
                read_sparc(p)

if __name__ == "__main__":
    unittest.main()
