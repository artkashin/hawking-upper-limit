"""Reproduce the geometry-to-precursor and Hawking yield comparisons."""

from dataclasses import replace
from math import exp, isclose, log, pi

import numpy as np
from scipy.integrate import quad

from experiments import check
from phase3.experiments import benchmark
from phase3.model import four_body_phase_space

from .curved_pulse import MetricPulse
from .greybody import scalar_transmission
from .hawking_bounds import (
    THERMAL,
    capture_angular_momentum,
    log_finite_emission_bound,
    log_instantaneous_finite_bound,
    log_polynomial_emission_bound,
    log_ray_emission,
)


MODEL_SCALE_OVER_PLANCK = 1e-3
COUPLING_FACTOR = 1e-3
EVAPORATION_COEFFICIENT = 1e-6
ANGULAR_COEFFICIENT = 27.0
LOG_TEN = log(10)


def pulse_parent():
    original = benchmark()
    return replace(original,
                   pair_coupling=original.pair_coupling * COUPLING_FACTOR,
                   visible_coupling=original.visible_coupling * COUPLING_FACTOR,
                   contact=original.contact * COUPLING_FACTOR)


def curvature_preparation() -> None:
    print("GEOMETRY  flat FLRW pulse with a_in=1, a_out=2, conformal scalar coupling")
    print("     pulse units E0=1e-3 E_Pl; decay couplings reduced by 1e-3 in E0 units")
    model = pulse_parent()
    widths = model.parent_widths()
    branching = widths.remnant_branching
    check(branching is not None and branching > 0, "formation followed by decay")
    print(f"     B_R={branching:.8f}; total parent width/E0={widths.total:.8e}")
    mean_contact = four_body_phase_space(model.parent_mass, model.remnant_mass).mean_energy()
    rest_energy = (
        widths.two_remnants * model.parent_mass/2
        + widths.two_remnants_and_light_pair * mean_contact
    ) / sum(widths[:2])
    print("     tau E0     log10(n_B/E0^3)  log10(n_R/E0^3)  sec/direct R"
          "       <E_R> direct, secondary/E0   K^1/4/E_Pl")
    for time in (0.25, 0.4, 1, 3, 10, 40):
        pulse = MetricPulse(1, 2, time)
        parents = pulse.produced_density(model.parent_mass)
        direct = pulse.produced_density(model.remnant_mass)
        secondary_ratio = 2*branching*exp(parents.log_number-direct.log_number)
        secondary_energy = parents.mean_energy / model.parent_mass * rest_energy
        curvature = max(pulse.curvature_scale(float(t*time)) for t in np.linspace(-12, 12, 601))
        check(pulse.produced_density(0).log_number == -float("inf"),
              "a massless conformal spectator has no production")
        proper_time_bound = 28*time*pulse.final_scale
        check(widths.total * proper_time_bound < 1e-5, "weak decays must be negligible during pulse")
        print(f"     {time:6.2f}     {parents.log_number/LOG_TEN:15.7f}  "
              f"{direct.log_number/LOG_TEN:15.7f}  {secondary_ratio:12.4e}     "
              f"{direct.mean_energy:9.6f}  {secondary_energy:9.6f}     "
              f"{curvature*MODEL_SCALE_OVER_PLANCK:11.4e}")
    rapid, slow = MetricPulse(1, 2, 0.4), MetricPulse(1, 2, 3)
    check(rapid.produced_density(model.parent_mass).log_number >
          rapid.produced_density(model.remnant_mass).log_number, "fast pulse production control")
    check(slow.produced_density(model.parent_mass).log_number <
          slow.produced_density(model.remnant_mass).log_number, "adiabatic mass suppression control")
    print("     secondary means 2 B_R n_B in the weak-coupling, late-decay limit")


def independent_controls() -> None:
    print("CHECKS  independent mode integration and negative controls")
    model = benchmark()
    for mass in (model.remnant_mass, model.parent_mass):
        for time, momentum in ((0.4, 0.0), (1.0, 0.6), (0.7, 1.2)):
            pulse = MetricPulse(1, 2, time)
            expected = exp(pulse.log_occupation(mass, momentum))
            observed = pulse.ode_occupation(mass, momentum)
            ratio = abs(observed.count / expected - 1)
            check(ratio < 2e-7 and abs(observed.wronskian_error) < 1e-8,
                  "ODE solution and conserved Wronskian")
            print(f"     mass={mass:.6f} tau={time:.2f} k={momentum:.1f}"
                  f"  occupancy={expected:.8e}  ODE relative error={ratio:.2e}")
    check(MetricPulse(1, 1, 1).produced_density(model.parent_mass).log_number == -float("inf"),
          "constant geometry must have no production")
    pulse = MetricPulse(1, 2, 1)
    measured = pulse.produced_density(model.parent_mass)
    refined = pulse.produced_density(model.parent_mass, tolerance=1e-12)
    check(isclose(measured.log_number, refined.log_number, abs_tol=1e-10),
          "number-density quadrature convergence")
    print("     constant scale and massless conformal controls are exactly zero")


def hawking_yields() -> None:
    print("HAWKING  cumulative number above cutoff M0, using A=1e-6")
    print("     columns are log10 counts per black hole in Planck units")
    print("     species   M0/m_Pl  finite l<=0 cap   finite l<=30 cap     ray estimate    conditional angular cap")
    model = benchmark()
    for name, mass in (("R", model.remnant_mass), ("B", model.parent_mass)):
        for mass_cut in (10, 30, 100):
            s = log_finite_emission_bound(mass_cut, mass, EVAPORATION_COEFFICIENT)
            finite = log_finite_emission_bound(mass_cut, mass, EVAPORATION_COEFFICIENT, 30)
            ray = log_ray_emission(mass_cut, mass, EVAPORATION_COEFFICIENT)
            angular = log_polynomial_emission_bound(
                mass_cut, mass, EVAPORATION_COEFFICIENT, ANGULAR_COEFFICIENT
            )
            check(ray <= angular, "ray estimate must obey the polynomial bound")
            check(isclose(finite-s, 2*log(31), abs_tol=1e-12), "angular count")
            print(f"     {name:7s}  {mass_cut:7.0f}  {s/LOG_TEN:16.5f}  "
                  f"{finite/LOG_TEN:18.5f}  {ray/LOG_TEN:15.5f}  {angular/LOG_TEN:21.5f}")
    # Reintegrate the finite-mode thermal allowance in a regime without underflow.
    species, lower, coefficient = 0.025, 10, EVAPORATION_COEFFICIENT
    actual, _ = quad(
        lambda m: exp(log_instantaneous_finite_bound(m, species, 0)) * m*m/coefficient,
        lower, float("inf"),
    )
    cap = exp(log_finite_emission_bound(lower, species, coefficient))
    check(0 < actual <= cap, "finite-mode envelope must bound the Bose integral")
    check(isclose(capture_angular_momentum(1), 4, rel_tol=1e-14), "marginal capture angular momentum")
    check(isclose(capture_angular_momentum(1e4)/1e4, 3*3**0.5, rel_tol=1e-8),
          "relativistic ray limit")
    coarse = log_ray_emission(10, model.parent_mass, coefficient, 16)
    refined = log_ray_emission(10, model.parent_mass, coefficient, 48)
    check(isclose(coarse, refined, abs_tol=1e-9), "ray quadrature refinement")
    s_equal = log_finite_emission_bound(10, model.parent_mass, coefficient) / LOG_TEN
    print(f"     B at M0=10 would need at least order 10^{(-s_equal):.2f} saturated"
          " angular weight to reach a finite-sector cap of one")
    analog_mass = model.parent_mass * MODEL_SCALE_OVER_PLANCK
    light_cap = log_finite_emission_bound(10, analog_mass, coefficient) / LOG_TEN
    print(f"     rescaling m_B by 1e-3 changes the s-wave cap at M0=10 to log10={light_cap:.5f}")


def wave_samples():
    model = benchmark()
    for name, species in (("R", model.remnant_mass), ("B", model.parent_mass)):
        mass = 10*species
        frequency = mass+1/THERMAL
        critical = mass*capture_angular_momentum(frequency/mass)
        last_mode = round(critical)+2
        modes = (0, round(critical)-1, round(critical), last_mode)
        yield name, mass, frequency, critical, tuple(
            (mode, scalar_transmission(mass, frequency, mode)) for mode in modes)


def wave_transmission_controls() -> None:
    print("WAVE SCATTERING  Schwarzschild M=10 m_Pl, omega=m+T_H")
    print("     species   lcrit(ray)   l      Gamma_l       change on refinement")
    for name, mass, frequency, critical, cases in wave_samples():
        for mode, current in cases:
            refined = scalar_transmission(
                mass, frequency, mode, far_radius=415, horizon_offset=1e-6,
                relative_tolerance=5e-10,
            )
            disagreement = abs(current.transmission/refined.transmission-1)
            check(disagreement < 1e-4, "matched transmission must converge")
            check(abs(refined.transmission + refined.reflected_fraction - 1) < 1e-6,
                  "horizon and matched exterior flux must balance")
            if refined.transmission > 1e-4:
                check(refined.flux_relative_error < 1e-6, "direct current conservation")
            print(f"     {name:7s}  {critical:10.5f}  {mode:2d}  "
                  f"{refined.transmission:12.6e}  {disagreement:12.3g}")
        rounded_mode, rounded_observed = cases[-2]
        check(rounded_mode+0.5 > critical and rounded_observed.transmission > 1e-3,
              "a wave may transmit outside the geometric capture cutoff")
    print("     the selected wave transmissions are a check on the ray comparison, not an all-mode sum")


def main() -> None:
    curvature_preparation()
    independent_controls()
    hawking_yields()
    wave_transmission_controls()
    print("All Phase 4 numerical checks passed.")


if __name__ == "__main__":
    main()
