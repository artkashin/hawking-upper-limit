"""Phase 24 local geometric control, NOT a solution of semiclassical field equations.

Run: python -m experiments.phase24_local_control
     python -m experiments.phase24_local_control --self-test
Only the Python standard library is needed.
"""
from fractions import Fraction as Q
import argparse
import json
import math
import unittest

# Coordinates are dimensionless and restricted to a small regular patch.
# Metric: ds^2 = -du dv + r(u,v)^2 dOmega^2 (prescribed, not solved).
# h(v) = -v^2, r = 20 - 2u - uv - v^3/3.
# r_v = h(v)-u, r_u = -2-v, r_uv = -1.
def radius(u, v):
    return 20 - 2*u - u*v - v**3/3

def derivatives(u, v):
    return -2-v, -v*v-u, -1

def sign(x):
    return (x > 0) - (x < 0)

def outgoing_sequence(delta):
    """For u=-delta with 0<delta<1, sample on both sides and between crossings."""
    if not 0 < delta < 1:
        raise ValueError("delta must be inside (0, 1)")
    u = -delta
    samples = (-Q(1), Q(0), Q(1))
    return [
        {"v": str(v), "r_positive": radius(u, v) > 0,
         "ingoing_sign": sign(derivatives(u, v)[0]),
         "outgoing_sign": sign(derivatives(u, v)[1])}
        for v in samples
    ]

def horizon(v):
    u = -v*v
    r = radius(u, v)
    ru, rv, ruv = derivatives(u, v)
    # Along r_v=0, dr_H/dv = r_u * du_H/dv.
    return r, rv, ru, ruv, ru*(-2*v)

def benchmark_arithmetic():
    """Arithmetic using reported quantities; not an independent PDE replication."""
    initial_masses = [10, 12, 14]
    reported_min_radii = [14.1195, 14.1178, 14.1173]
    D0, pc = -60, 0.87616
    critical_mass = pc*math.sqrt(-D0)
    return {
        "source": "https://arxiv.org/html/2612.39598v1",
        "critical_mass_from_eq_11": critical_mass,
        "critical_radius_from_eq_11": 2*critical_mass,
        "leading_min_radius_from_eq_54": 2*critical_mass+0.502,
        "reported_initial_masses": initial_masses,
        "reported_min_radii_table_7": reported_min_radii,
        "relative_radius_spread_percent": 100*(max(reported_min_radii)-min(reported_min_radii))/max(reported_min_radii),
        "stationary_luminosity_coefficient_eq_43": 1/(48*math.pi),
        "scope": "arithmetic from source parameters only"
    }

class LocalControlTests(unittest.TestCase):
    def test_exact_double_crossing(self):
        for d in (Q(1, 16), Q(1, 9), Q(1, 4), Q(9, 16)):
            rows = outgoing_sequence(d)
            self.assertEqual([x["outgoing_sign"] for x in rows], [-1, 1, -1])
            self.assertTrue(all(x["r_positive"] and x["ingoing_sign"] == -1 for x in rows))
        d = Q(1, 4)
        for v in (-Q(1, 2), Q(1, 2)):
            self.assertEqual(derivatives(-d, v)[1], 0)
    def test_horizon_turnaround(self):
        states = [horizon(v) for v in (-Q(1, 2), Q(0), Q(1, 2))]
        self.assertEqual([sign(s[-1]) for s in states], [-1, 0, 1])
        self.assertTrue(all(r > 0 and rv == 0 and ru < 0 and ruv < 0 for r,rv,ru,ruv,_ in states))
    def test_monotone_control(self):
        # If h(v)=v, r_v=v-u: one outward transition and no re-trapping.
        u = Q(0)
        self.assertEqual([sign(v-u) for v in (-1, 0, 1)], [-1, 0, 1])
    def test_no_bounce_for_rays_above_maximum(self):
        self.assertTrue(all(derivatives(Q(1, 10), v)[1] < 0 for v in (-1,0,1)))
    def test_source_arithmetic(self):
        b = benchmark_arithmetic()
        self.assertAlmostEqual(b["critical_mass_from_eq_11"], 6.787, places=2)
        self.assertLess(b["relative_radius_spread_percent"], 0.02)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        unittest.main(argv=["phase24_local_control"], verbosity=2)
    else:
        report = {"scope": "prescribed local geometry, not a physical Hawking state",
                  "ray_u_minus_one_quarter": outgoing_sequence(Q(1, 4)),
                  "benchmark_arithmetic": benchmark_arithmetic()}
        print(json.dumps(report, indent=2))
