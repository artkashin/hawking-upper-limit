"""Reproduce the Phase 3 rate, recoil, lifetime and gate comparisons."""

from dataclasses import replace
from math import isclose, log, pi, sqrt, tan

import numpy as np

from experiments import check
from phase2.units import PlanckUnits

from .model import (
    JOULES_PER_EV,
    REFERENCE_AGE,
    REFERENCE_SURVIVAL,
    ScalarEndpoint,
    distinct_massless_recoil_width,
    four_body_phase_space,
    identical_two_body_width,
    mixing_at_width_target,
    survival_probability,
    two_body_recoil,
    width_for_survival,
)


REMNANT_MASS = 0.35
PARENT_MASS_KG = 20e-9
PAIR_COUPLING = 0.16
VISIBLE_COUPLING = 0.12
CONTACT = 0.5


def benchmark() -> ScalarEndpoint:
    units = PlanckUnits()
    return ScalarEndpoint(
        PARENT_MASS_KG / units.mass, REMNANT_MASS, PAIR_COUPLING, VISIBLE_COUPLING, CONTACT
    )


def production_and_recoil(model: ScalarEndpoint) -> None:
    print("PRODUCTION  leading widths in E_Pl; physical four-momentum thresholds")
    print("     M/m_Pl     Gamma(RR)     Gamma(RR chi chi)     Gamma(chi chi)     B_R")
    for x in (0.65, 0.7, 0.7001, 0.71, 0.8, model.parent_mass, 1.1, 1.4):
        candidate = replace(model, parent_mass=x)
        widths = candidate.parent_widths()
        check((widths.two_remnants > 0) == (x > 2 * candidate.remnant_mass),
              "two-body channel support")
        check((widths.two_remnants_and_light_pair > 0) == (x > 2 * candidate.remnant_mass),
              "contact channel support")
        print(f"     {x:9.6f}  {widths.two_remnants:12.5e}  "
              f"{widths.two_remnants_and_light_pair:20.5e}  {widths.light_pair:16.5e}  "
              f"{widths.remnant_branching:8.6f}")
    baseline = model.parent_widths()
    zero_production = replace(model, pair_coupling=0, contact=0).parent_widths()
    check(zero_production.remnant_branching == 0 and baseline.remnant_branching > 0,
          "an open support requires a nonzero production matrix element")
    e, p = two_body_recoil(model.parent_mass, model.remnant_mass)
    four = four_body_phase_space(model.parent_mass, model.remnant_mass, 96)
    lower = model.remnant_mass
    upper = model.parent_mass / 2
    bins = np.linspace(lower, upper, 13)
    probabilities = four.energy_spectrum(bins)
    check(isclose(float(sum(probabilities)), 1, abs_tol=1e-12), "normalized recoil spectrum")
    check(np.all(probabilities >= 0), "probability bin weights must be nonnegative")
    print(f"     two-body R: E/E_Pl={e:.9f}  p/(m_Pl c)={p:.9f}  p/(m_R c)={p/model.remnant_mass:.9f}")
    print(f"     four-body mean individual R energy/E_Pl={four.mean_energy():.9f}")
    for lo, hi, probability in zip(bins[:-1], bins[1:], probabilities):
        print(f"       {lo:.7f} – {hi:.7f}: {probability:.9f}")
    print("     removing both production vertices gives B_R=0 above the threshold")


def phase_space_controls(model: ScalarEndpoint) -> None:
    print("PHASE SPACE  labelled invariant volume; numerical and analytic controls")
    expected = 1 / (24 * (4 * pi)**5)
    massless = four_body_phase_space(1.0, 0.0, 64).volume
    check(isclose(massless, expected, rel_tol=1e-10), "massless four-body benchmark")
    print(f"     massless Phi_4(1)={massless:.10e}; analytic={expected:.10e}")
    coarse, fine = (
        four_body_phase_space(model.parent_mass, model.remnant_mass, n).volume
        for n in (32, 96)
    )
    disagreement = abs(coarse / fine - 1)
    check(disagreement < 1e-7, "quadrature refinement")
    m = model.remnant_mass
    small = four_body_phase_space(2*m + 1e-4, m).volume
    smaller = four_body_phase_space(2*m + 1e-5, m).volume
    slope = log(small / smaller) / log(10)
    check(abs(slope - 4.5) < 0.01, "heavy pair plus two soft quanta threshold slope")
    print(f"     benchmark Phi_4={fine:.10e}; 32/96 relative difference={disagreement:.3g}")
    print(f"     near-threshold slope of Phi_4 vs excess energy={slope:.7f}")


def production_and_lifetime(model: ScalarEndpoint) -> None:
    print("SURVIVAL  same light-channel vertex; explicit parity-breaking mixing")
    units = PlanckUnits()
    hbar = units.hbar / JOULES_PER_EV
    e_pl = units.energy / JOULES_PER_EV
    target = width_for_survival(REFERENCE_SURVIVAL, REFERENCE_AGE, hbar)
    angle = mixing_at_width_target(target, model.remnant_mass, model.visible_coupling, e_pl)
    check(angle is not None, "reference width is in the mixing range")
    print(f"     width at 90% survival after 13.8 Gyr = {target:.9e} eV")
    print(f"     mixing magnitude at this boundary = {angle:.9e} radians")
    print(f"     corresponding off-diagonal mass squared = "
          f"{replace(model, mixing=angle).off_diagonal_mass_squared:.9e} E_Pl^2")
    pair_width = sum(model.parent_widths()[:2])
    bright_half = sqrt(32*pi*model.parent_mass*pair_width)
    print(f"     B_R >= 0.5 at theta=0 requires |y| <= {bright_half:.9f} E_Pl")
    print("     theta           Gamma_R[eV]      t_proper[s]    B_R at birth   expected R after age")
    for theta in (0.0, angle/10, angle, 10*angle, 1e-12, 0.01):
        case = replace(model, mixing=theta)
        widths = case.parent_widths()
        gamma_ev = case.remnant_width() * e_pl
        branching = widths.remnant_branching
        surviving = survival_probability(gamma_ev, REFERENCE_AGE, hbar)
        predicted_ratio = (case.parent_mass / case.remnant_mass) * tan(theta)**2
        check(isclose(case.mixed_light_pair_width_ratio(), predicted_ratio, rel_tol=1e-13),
              "inherited width ratio")
        time = hbar / gamma_ev if gamma_ev > 0 else float("inf")
        survivors = f"{2 * branching * surviving:.9g}" if surviving > 0 else "<1e-300"
        print(f"     {theta:12.5e}  {gamma_ev:14.6e}  {time:13.6e}  "
              f"{branching:12.8f}  {survivors:>18s}")
    at_edge = replace(model, mixing=angle).remnant_width() * e_pl
    check(isclose(survival_probability(at_edge, REFERENCE_AGE, hbar), 0.9, rel_tol=1e-13),
          "the reported mixing must meet the width target")
    check(identical_two_body_width(model.remnant_mass, 0, 0) == 0,
          "no inherited isolated width in the exact parity benchmark")


def competing_odd_state(model: ScalarEndpoint) -> None:
    print("PARITY CONTROL  adding a lighter odd state keeps the symmetry intact")
    width = distinct_massless_recoil_width(model.remnant_mass, 0.30, 0.02)
    check(width > 0, "odd daughter can carry away the remnant charge")
    check(distinct_massless_recoil_width(model.remnant_mass, 0.40, 0.02) == 0,
          "the otherwise coupled heavier daughter is inaccessible")
    print(f"     m_Q=0.30 m_Pl: Gamma(R -> Q chi)={width:.9e} E_Pl")
    print("     m_Q=0.40 m_Pl: the same channel is kinematically closed")


def gate_control(model: ScalarEndpoint) -> None:
    excess = model.parent_mass - 2 * model.remnant_mass
    cap = 0.1
    print("QTPEP  bright channel stays positive with either postulated clock")
    for duration in (1, 10):
        total_power = model.parent_mass / duration
        available_power = excess / duration
        print(f"     tau/t_Pl={duration:<2d}  whole energy P/P_Pl={total_power:.8f}  "
              f"pair excess P/P_Pl={available_power:.8f}  whole-event veto={total_power > cap}")
    check(model.parent_mass / 10 <= cap < model.parent_mass,
          "arbitrary clock assignments switch the verdict")
    print("     neither clock is a necessary duration in this EFT")


def main() -> None:
    model = benchmark()
    units = PlanckUnits()
    print("Phase 3 scalar endpoint controls; uncalibrated Wilson coefficients.")
    print(f"     M/m_Pl={model.parent_mass:.9f}; m_R/m_Pl={model.remnant_mass:.2f}; "
          f"m_R={model.remnant_mass*units.mass*1e9:.6f} micrograms.")
    production_and_recoil(model)
    phase_space_controls(model)
    production_and_lifetime(model)
    competing_odd_state(model)
    gate_control(model)
    print("All Phase 3 numerical checks passed.")


if __name__ == "__main__":
    main()
