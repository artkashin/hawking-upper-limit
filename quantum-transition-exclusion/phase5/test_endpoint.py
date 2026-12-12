from dataclasses import replace
from math import isclose
import unittest

import numpy as np

from .endpoint import ENTRANCE, PAIR, RADIATION, packet
from .experiments import comparison
from .shell import DustShell


class EndpointTests(unittest.TestCase):
    def setUp(self) -> None:
        self.full, self.direct, self.no_loss = comparison()
        self.zero = self.no_loss.radiation_free_zero()
        self.assertIsNotNone(self.zero)

    def test_closed_pair_sector_at_and_below_threshold(self) -> None:
        for energy in (0.65, 0.7):
            self.assertEqual(self.full.scattering(energy)[PAIR, ENTRANCE], 0j)
        absent = packet(self.full, 0.63, 0.695, 24)
        self.assertEqual(absent.probabilities[PAIR], 0)
        self.assertIsNone(absent.mean_pair_member_momentum)
        self.assertGreater(self.full.scattering(0.7001)[PAIR, ENTRANCE].imag, 0)

    def test_packet_straddles_threshold_without_leakage_below_it(self) -> None:
        result = packet(self.full, 0.696, 0.705, 32)
        self.assertGreater(result.probabilities[PAIR], 0)
        self.assertGreater(result.mean_pair_member_momentum, 0)
        self.assertAlmostEqual(result.incoming_energy, 0.7005)
        self.assertAlmostEqual(result.outgoing_energy, result.incoming_energy)
        self.assertAlmostEqual(result.probabilities.sum(), 1)

    def test_scattering_is_unitary_and_symmetric(self) -> None:
        for energy in (0.69, 0.70, 0.701, self.zero, self.full.precursor_mass, 0.924):
            s = self.full.scattering(energy)
            with self.subTest(energy=energy):
                self.assertLess(float(np.max(abs(s.conj().T @ s-np.eye(3)))), 2e-13)
                self.assertLess(float(np.max(abs(s-s.T))), 2e-13)
                self.assertAlmostEqual(sum(self.full.pair_paths(energy)), s[PAIR, ENTRANCE])

    def test_analytic_point_zero_and_finite_packet(self) -> None:
        self.assertLess(abs(self.no_loss.scattering(self.zero)[PAIR, ENTRANCE]), 1e-10)
        ordinary = packet(self.no_loss, self.zero-1e-5, self.zero+1e-5, 28)
        twice = packet(self.no_loss, self.zero-2e-5, self.zero+2e-5, 28)
        self.assertGreater(ordinary.probabilities[PAIR], 0)
        self.assertTrue(isclose(twice.probabilities[PAIR]/ordinary.probabilities[PAIR],
                                4, rel_tol=0.005))

    def test_independent_radiation_lifts_zero(self) -> None:
        k = self.full.couplings_at(self.zero)
        expected = 0.5*k[0, PAIR]*k[1, RADIATION]**2
        self.assertTrue(isclose(self.full.pair_numerator(self.zero).imag,
                                expected, rel_tol=1e-13))
        self.assertGreater(abs(self.full.scattering(self.zero)[PAIR, ENTRANCE])**2, 1e-4)

    def test_decoupled_precursor_does_not_make_scattering_singular(self) -> None:
        energy = self.direct.precursor_mass
        archived = self.direct.scattering(energy)
        self.assertGreater(abs(archived[PAIR, ENTRANCE])**2, 0)
        self.assertEqual(archived[RADIATION, ENTRANCE], 0)
        self.assertIsNone(self.direct.radiation_free_zero())

    def test_positive_energy_schur_complement(self) -> None:
        for model in (self.full, self.direct, self.no_loss):
            self.assertGreater(model.bottom_of_spectrum_certificate(), 0.90)

    def test_precursor_can_enhance_and_suppress_in_same_model(self) -> None:
        energy = self.full.precursor_mass
        self.assertGreater(abs(self.full.scattering(energy)[PAIR, ENTRANCE]),
                           abs(self.direct.scattering(energy)[PAIR, ENTRANCE]))
        self.assertLess(abs(self.full.scattering(self.zero)[PAIR, ENTRANCE]),
                        abs(self.direct.scattering(self.zero)[PAIR, ENTRANCE]))

    def test_shared_channel_mixes_even_with_zero_bare_coupling(self) -> None:
        zero_bare_mixing = replace(self.full, mixing=0)
        mediator = zero_bare_mixing.pair_paths(self.full.precursor_mass)[1]
        self.assertGreater(abs(mediator), 0.01)

    def test_time_delay_does_not_disappear_at_pair_dip(self) -> None:
        first = self.full.entrance_delay(self.zero, 2e-7)
        second = self.full.entrance_delay(self.zero, 1e-7)
        self.assertTrue(isclose(first, second, rel_tol=1e-5))
        self.assertGreater(abs(first), 1)


class DustShellTests(unittest.TestCase):
    def test_outward_motion_can_turn_before_infinity(self) -> None:
        shell = DustShell(0.918934222248, 0.1, 0.918934222248)
        self.assertGreater(shell.radial_speed_squared(3), 0)
        self.assertFalse(shell.can_reach_infinity)
        turning = shell.turning_radius()
        self.assertGreater(turning, 3)
        self.assertAlmostEqual(shell.radial_speed_squared(turning), 0)
        self.assertGreater(shell.proper_time_to_turn(3), 0)

    def test_marginal_equality_and_external_energy(self) -> None:
        mass = 0.75
        marginal = DustShell(1.0, 0.25, mass)
        escape = DustShell(1.1, 0.25, mass)
        self.assertTrue(marginal.can_reach_infinity)
        self.assertIsNone(marginal.turning_radius())
        self.assertGreater(escape.radial_speed_squared(1e8), 0)
        self.assertLess(marginal.radial_speed_squared(1e8), 1e-6)


if __name__ == "__main__":
    unittest.main()
