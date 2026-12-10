import unittest

import numpy as np
from scipy.integrate import quad

from models.collective_gravity import (
    BosonDimer, CorpuscularInputs, OutgoingLead, finite_count_couplings, fragmentation_channels,
    gaussian_coulomb_energy, isotropic_pair_mass_density, lead_current, massless_invariant_mass_squared,
    self_energy_diagnostic,
)


class CollectiveGravityTests(unittest.TestCase):
    def test_free_mass_angles_and_continuous_density(self):
        energies = np.array([3, 5, 4])
        momenta = np.array([[[0, 0, e], [e * np.sin(angle), 0, e * np.cos(angle)]]
                            for e, angle in zip(energies, (0, np.pi / 2, np.pi))])
        np.testing.assert_allclose(massless_invariant_mass_squared(momenta), [0, 50, 64])
        self.assertAlmostEqual(massless_invariant_mass_squared([[1, 0, 0], [0, 2, 0], [-1, 0, 0]]), 12)
        self.assertAlmostEqual(quad(lambda m: isotropic_pair_mass_density(m, 2), 0, 4)[0], 1)
        self.assertEqual(isotropic_pair_mass_density(5, 2), 0)

    def test_binding_diagnostics(self):
        self.assertGreater(gaussian_coulomb_energy(1, 4 / np.pi), 0)
        self.assertAlmostEqual(gaussian_coulomb_energy(1, 2.1), 2 * gaussian_coulomb_energy(2, 2.1))
        radii = [1, np.sqrt(3), 4]
        energies, derivative, curvature = self_energy_diagnostic(radii, 1, 1)
        self.assertGreater(energies[1], max(energies[0], energies[2]))
        self.assertAlmostEqual(derivative[1], 0)
        self.assertLess(curvature[1], 0)

    def test_corpuscular_scaling_is_conditional(self):
        inputs = CorpuscularInputs(radius_multiple=2, energy_fraction=0.5,
                                    frequency_coefficient=2, coupling_coefficient=3)
        mass = np.array([1., 10., 100.])
        wavelength, energy, occupation, coupling, product = inputs.scaling(mass)
        np.testing.assert_allclose(wavelength, 4 * mass)
        np.testing.assert_allclose(energy * occupation, 0.5 * mass)
        np.testing.assert_allclose(occupation / mass**2, 1)
        np.testing.assert_allclose(coupling * mass**2, 0.75)
        np.testing.assert_allclose(product, 0.75)
        with self.assertRaises(ValueError):
            inputs.scaling(0)

    def test_finite_dimer_gaps_and_large_count_trend(self):
        weak = BosonDimer(64, 0.25)
        self.assertAlmostEqual(weak.ground_properties()["gap"], weak.mean_field_gap(), delta=0.006)
        gaps = [BosonDimer(n, 1).ground_properties()["gap"] for n in (16, 64, 256)]
        self.assertGreater(gaps[0], gaps[1])
        self.assertGreater(gaps[1], gaps[2])
        self.assertGreater(gaps[2], 0)
        avoided = BosonDimer(24, 1.5).ground_properties()
        self.assertGreater(avoided["gap"], 0.02)
        self.assertAlmostEqual(avoided["imbalance"], 0, places=11)
        self.assertGreater(avoided["imbalance_squared"], 0.5)
        self.assertAlmostEqual(BosonDimer(24, 1.5, tilt=0.02).ground_properties()["imbalance"],
                               -BosonDimer(24, 1.5, tilt=-0.02).ground_properties()["imbalance"])

    def test_closed_depletion_unitary_and_reversible(self):
        dimer = BosonDimer(24, 1.2)
        states, energy = dimer.evolve([0, 1, 3, 8])
        diagonal, links = dimer.matrix()
        contributions = (abs(states)**2) @ diagonal + 2 * (
            states[:, :-1].conj() * states[:, 1:]).real @ links
        np.testing.assert_allclose(contributions, energy, atol=1e-10)
        np.testing.assert_allclose(np.sum(abs(states)**2, axis=1), 1, atol=1e-12)
        self.assertAlmostEqual(dimer.minus_occupation(states[0]), 0, places=11)
        self.assertGreater(max(dimer.minus_occupation(states)), 0.1)
        returned, _ = dimer.evolve(-8, states[-1])
        np.testing.assert_allclose(returned, states[0], atol=1e-13)

    def test_exact_lead_spectrum_normalization_and_bound_current(self):
        lead = OutgoingLead(0.4)
        [(eigenenergy, weight)] = lead.poles()
        self.assertLess(eigenenergy, lead.band[0])
        self.assertAlmostEqual(weight + lead.continuum_weight(), 1, places=10)
        profile = lead.stationary_profile(eigenenergy, weight, 30)
        self.assertAlmostEqual(np.linalg.norm(profile), 1, places=12)
        self.assertGreater(np.linalg.norm(profile[1:]), 0)
        np.testing.assert_array_equal(lead_current(profile[1:-1], profile[2:]), 0)
        np.testing.assert_allclose(lead.onsite * profile[2:-1] - profile[1:-2]
                                   - profile[3:], eigenenergy * profile[2:-1], atol=1e-12)
        self.assertAlmostEqual(lead.source_energy * profile[0] - lead.coupling * profile[1],
                               eigenenergy * profile[0], places=12)

    def test_outgoing_lead_convergence_and_flux(self):
        lead = OutgoingLead(3)
        self.assertEqual(lead.poles(), [])
        times = np.linspace(0, 25, 101)
        state, derivative = lead.finite_evolution(times, 80)
        larger, _ = lead.finite_evolution(times, 160)
        np.testing.assert_allclose(state[:, 0], lead.source_amplitude(times), atol=1e-10)
        np.testing.assert_allclose(state[:, 0], larger[:, 0], atol=1e-11)
        outgoing = np.sum(abs(state[:, 16:])**2, axis=1)
        self.assertGreater(outgoing[-1], 0.99)
        flux = 2 * np.sum((state[:, 16:].conj() * derivative[:, 16:]).real, axis=1)
        np.testing.assert_allclose(flux, lead_current(state[:, 15], state[:, 16]), atol=1e-12)

    def test_fragmentation_and_dynamical_countermodel(self):
        ledger = {1: 1.0, 2: 1.1, 3: 2.8, 4: 3.2}
        self.assertLess(ledger[4], 4 * ledger[1])
        closed, open_channel = fragmentation_channels(ledger, 4, 0.25)
        self.assertLess(closed[2], 0)
        self.assertGreater(open_channel[2], 0)
        decoupled = OutgoingLead(3, coupling=0)
        self.assertEqual(decoupled.poles(), [(3, 1)])
        self.assertEqual(decoupled.continuum_weight(), 0)
        self.assertAlmostEqual(abs(decoupled.source_amplitude(15)), 1)

    def test_large_count_agreement_does_not_determine_final_channel(self):
        counts = np.array([1, 2, 8, 128, 1024])
        a, b = finite_count_couplings(counts)
        np.testing.assert_allclose(b**2 - a**2, 0.25 / counts**2, rtol=1e-8)
        np.testing.assert_allclose(a**2, 0.25 * (1 - 1 / counts))
        self.assertEqual(OutgoingLead(3, coupling=a[0]).continuum_weight(), 0)
        self.assertAlmostEqual(OutgoingLead(3, coupling=b[0]).continuum_weight(), 1)


if __name__ == "__main__":
    unittest.main()
