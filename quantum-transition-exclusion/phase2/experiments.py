"""Reproduce the Phase 2 comparison models from the project directory."""

from __future__ import annotations

from cmath import exp as phase
from fractions import Fraction as F
from math import exp, isclose, log, pi, sin, sqrt

from experiments import Momentum, check, reachable

from .formation import Channel, scattering_matrix, unitarity_error
from .mass_models import (
    LadderState,
    coherent_transfer_fraction,
    coherent_transfer_window,
    evaporating_mass,
    full_release_powers,
    interval_crossings,
    log_width_suppressed,
)
from .spectral import Lead, continuum_weight, lower_pole, pole_with_open_channel
from .units import PlanckUnits, two_body_recoil


def scale_diagnostics(units: PlanckUnits) -> float:
    x20 = 20e-9 / units.mass
    print("SCALE  Schwarzschild reference diagnostics (extrapolated at small x)")
    print("     M/m_Pl   r_s/l_Pl    lambda_C/l_Pl    K(r_s)*l_Pl^4    kT/(Mc^2)")
    for x in (100, 10, 2, x20, 0.5, 0.2):
        radius, wavelength = 2 * x, 1 / x
        curvature = 3 / (4 * x**4)
        fraction = 1 / (8 * pi * x**2)
        check(isclose(radius * wavelength, 2), "reference scales must match")
        print(f"     {x:8.5f}   {radius:9.5f}   {wavelength:14.5f}   "
              f"{curvature:14.6g}   {fraction:11.6g}")
    check(x20 < 1 and 2*x20 > 1, "mass and Schwarzschild radius flags must differ")
    return x20


def spectra() -> None:
    print("SPECTRUM  continuum edge fixed at 2; doorway adjusted across the edge")
    lead = Lead(2.0, 0.6, 0.4)
    critical = lead.lower + lead.coupling**2 / lead.hopping
    check(lower_pole(critical, lead) is None, "band-edge state is not normalizable here")
    print(f"     critical bare level = {critical:.9f}; band-edge pole excluded")
    for e in (1.6, 2.2, 2.4):
        bound = lower_pole(e, lead)
        weight = continuum_weight(e, lead, 2048)
        weight_refined = continuum_weight(e, lead, 4096)
        pole_weight = bound.doorway_weight if bound else 0
        check(abs(weight - weight_refined) < 1e-10, "continuum quadrature must converge")
        check(isclose(weight + pole_weight, 1, abs_tol=1e-10),
              "doorway spectral measure must normalize")
        check((bound is not None) == (e < critical), "edge criterion inconsistent")
        pole_text = f"{bound.energy:.9f}" if bound else "none"
        print(f"     e={e:.1f}  bound={pole_text:>11s}  Z={pole_weight:.9f}  "
              f"continuum={weight:.9f}")
    bound = lower_pole(1.6, lead)
    check(bound is not None and 0 < bound.energy < lead.lower, "positive bound mode")
    print("     second continuum starting at zero; widths in model energy units")
    for strength in (0.008, 0.020, 0.080):
        radiation = Lead(0.0, 0.8, strength)
        pole = pole_with_open_channel(1.6, lead, radiation, bound)
        width = -2 * pole.imag
        perturbative = (
            2 * pi * bound.doorway_weight * strength**2
            * radiation.surface_density(bound.energy)
        )
        check(width > 0 and isclose(width, perturbative, rel_tol=0.01),
              "weak continuum must turn the positive pole into a resonance")
        print(f"     g={strength:.3f}  pole real={pole.real:.9f}  "
              f"width={width:.9g}  width(g^2)={perturbative:.9g}")
    gapless = lower_pole(0.1, Lead(0.0, 0.6, 0.4))
    check(gapless is not None and gapless.energy < 0,
          "a below-zero-edge pole cannot solve positive-mass stability")
    print(f"     bare e=0.1, only continuum edge 0: below-edge energy={gapless.energy:.9f}")


def production() -> None:
    print("FORMATION  one unitary on-shell model with competing open channels")
    channels = (
        Channel("in", 0.0, 0.12),
        Channel("remnant+X", 1.5, 0.4),
        Channel("no remnant", 0.0, 0.08),
    )
    for e in (1.3, 1.5, 1.55, 1.7, 2.1):
        matrix = scattering_matrix(e, 1.7, channels)
        uerror = unitarity_error(matrix)
        probability = abs(matrix.get(("remnant+X", "in"), 0))**2
        inverse = abs(matrix.get(("in", "remnant+X"), 0))**2
        check(uerror < 1e-12, "S must be unitary on its open channels")
        check(probability == inverse, "this symmetric model must obey reciprocity")
        check((probability > 0) == (e > 1.5), "support controls the production onset")
        print(f"     sqrt(s)={e:.2f}  Pr(remnant+X|in)={probability:.9f}  "
              f"inverse={inverse:.9f}  unitary error={uerror:.2e}")
    print("     R+X is a different incoming channel from a lone remnant.")


def exact_recoil() -> None:
    print("RECOIL  isolated parent rest frame; exact four-momentum (c=1)")
    for m in (F(4, 5), F(9, 10), F(99, 100), F(999, 1000)):
        daughter, photon = two_body_recoil(F(1), m)
        check(daughter + photon == Momentum(F(1)), "four-momentum must balance")
        check(daughter.mass_squared() == m**2 and photon.mass_squared() == 0,
              "final states must be on shell")
        check(0 < photon.energy < 1 - m, "nonzero recoil uses part of the mass defect")
        print(f"     daughter mass={str(m):>8s}  photon energy={str(photon.energy):>11s}")
    even_parent, odd_product, neutral_radiation = 0, 1, 0
    check((odd_product + neutral_radiation) % 2 != even_parent,
          "one odd remnant plus neutral radiation is not in the parent sector")
    check((2 * odd_product + neutral_radiation) % 2 == even_parent,
          "two odd remnants can match the even sector")
    print("     neutral Z2 sector: one odd product fails; a pair passes charge only")
    photon_a = Momentum(F(2, 5), F(2, 5))
    photon_b = Momentum(F(2, 5), F(-2, 5))
    check(photon_a + photon_b == Momentum(F(4, 5)),
          "balanced photons must match a massive parent")
    check(photon_a.mass_squared() == photon_b.mass_squared() == 0,
          "products of complete conversion are null")
    shared_clock = F(16, 25)
    check(photon_a.energy / shared_clock <= 1 < F(4, 5) / shared_clock,
          "per-product and total power must differ at cap one")
    fragment_a, fragment_b = Momentum(F(5), F(3)), Momentum(F(5), F(-3))
    check(fragment_a + fragment_b == Momentum(F(10)),
          "two positive-mass fragments must conserve four-momentum")
    check(fragment_a.mass_squared() == fragment_b.mass_squared() == 16,
          "fragment mass must be four")
    print("     complete conversion: balanced null pair passes B and fails C under common clock")
    print("     fragmentation: a mass-10 parent can yield two moving mass-4 fragments")


def resource_clocks(x20: float) -> None:
    print("CLOCKS  formation of R with m_R=0.8 m_Pl; C resource E_gamma/t")
    print("     M/m_Pl     E_gamma/E_Pl    crossing    fixed t_Pl   inverse gap")
    for x in (x20, 0.81, 0.801, 0.8001):
        m_r = 0.8
        energy = (x*x - m_r*m_r) / (2*x)
        crossing, fixed_time, inverse_gap = energy/(2*x), energy, energy**2
        check(0 < crossing < fixed_time and inverse_gap > 0, "positive resource")
        print(f"     {x:8.5f}     {energy:12.6g}   {crossing:9.6g}   "
              f"{fixed_time:11.6g}   {inverse_gap:11.6g}")
    energies = (1/10, 1/100, 1/1000)
    check(all(energy / energy**2 > 1 for energy in energies),
          "independently imposed shrinking times can reverse the soft control")
    print("     power falls on these three clocks near threshold; t proportional to E^2 reverses it")


def state_identity() -> None:
    print("IDENTITY  continuous direct integral; stable sector can dephase")
    lo, hi = 1.2, 1.6
    time = 2 * pi / (hi - lo)
    half_width = 0.5 * (hi - lo)
    overlap_squared = (sin(half_width * time) / (half_width * time))**2
    check(overlap_squared < 1e-28, "the wave packet must dephase at one bandwidth period")
    samples = 1024
    amplitudes = [phase(-1j * (lo + (i + 0.5)*(hi-lo)/samples)*time) / sqrt(samples)
                  for i in range(samples)]
    measured_norm = sum(abs(a)**2 for a in amplitudes)
    measured_overlap = abs(sum(amplitudes) / sqrt(samples))**2
    check(isclose(measured_norm, 1, abs_tol=1e-12), "interval norm preserved")
    check(abs(measured_overlap - overlap_squared) < 1e-25,
          "discretized phase evolution must reproduce the cancellation")
    print(f"     uniform mass wave packet on [1.2, 1.6]: |autocorrelation|^2={overlap_squared:.3g}")
    print(f"     discretized sector probability = {measured_norm:.12f}")
    inaccessible = {0: (), 1: (), 2: (1,)}
    leaking = {0: (), 1: (0,), 2: (1,)}
    check(reachable(inaccessible, 2) == {1, 2}, "formation path missing")
    check(reachable(inaccessible, 0) == {0}, "stable state need not be accessible")
    check(reachable(leaking, 2) == {0, 1, 2}, "one independent exit breaks stability")
    print("     formation edges and escape edges are independent in the graph controls")
    odd = (1, -1)  # Normalization cancels out when checking a null coupling.
    symmetric_channel, odd_channel = (1, 1), (1, -1)
    first = sum(a*b for a, b in zip(odd, symmetric_channel))
    second = sum(a*b for a, b in zip(odd, odd_channel))
    check(first == 0 and second != 0, "an independent channel destroys the dark state")
    print(f"     exact dark-state amplitude: symmetric channel {first}, odd channel {second}")


def transport_comparison() -> None:
    print("TRANSPORT  continuous extrapolation, discrete emissions, and stability controls")
    for t in (0.0, 0.5, 1.0, 2.0):
        mass = evaporating_mass(1.0, 1/6, t)
        check(isclose(mass**3, max(0, 1-t/2), abs_tol=1e-14), "mass-flow solution")
        print(f"     t={t:.1f}  continuous mass={mass:.9f}")
    for state in (LadderState(1.6, (1.2, 0.8)), LadderState(1.2, (0.8,)), LadderState(0.8, ())):
        radiative = state.radiative_channels()
        check(all(0 < e < state.mass for e in radiative), "line spectrum energy budget")
        energies = ", ".join(f"{e:.9f}" for e in radiative) or "none"
        print(f"     ladder mass={state.mass:.1f}  permitted same-type lines: {energies}")
    print("     one elementary species: no same-species mass loss; separate decay widths may be positive")
    for mass in (0.4, 0.8, 1.2):
        log_width = log_width_suppressed(mass, 4)
        width = exp(log_width)
        direct_allowed = 1 / mass <= 1
        soft_allowed = 0.01 / mass <= 1
        check(width > 0 and soft_allowed, "suppression and soft controls must remain open")
        print(f"     M={mass:.1f}  smooth Γ/Γ0={width:.9g}  "
              f"direct gate passes={direct_allowed}  1% energy gate passes={soft_allowed}")


def duration_and_threshold_controls() -> None:
    print("DURATION  same resonant elementary alternatives, coupling controls transfer")
    for g in (1, 0.1, 0.01):
        t10, t90, t100 = coherent_transfer_window(g)
        check(isclose(coherent_transfer_fraction(g, t10), 0.1) and
              isclose(coherent_transfer_fraction(g, t90), 0.9) and
              isclose(coherent_transfer_fraction(g, t100), 1.0), "transfer window")
        print(f"     g={g:.2g}  10–90% transfer={t90-t10:.9f}  full={t100:.9f}")
    print("THRESHOLDS  strictly above cap; equality passes")
    roots = interval_crossings(0.4)
    check(roots is not None and all(isclose(a, b) for a,b in zip(roots,(0.5,2))),
          "bounded window crossings")
    for mass in (0.25, 0.5, 1, 2, 3):
        powers = full_release_powers(mass)
        comparison = powers["competing times 1 + M²"] > 0.4 + 1e-14
        check(comparison == (0.5 < mass < 2), "bounded threshold orientation")
        print(f"     M={mass:.2f}  inverse={1/mass:.5f}  increasing={mass**2:.5f}  "
              f"bounded={powers['competing times 1 + M²']:.5f}  crossing=0.5")
    check(interval_crossings(0.5) is None, "tangency does not violate a strict cap")


def lifetime_and_abundance(units: PlanckUnits) -> None:
    age_s = 13.8e9 * 365.25 * 24 * 3600
    joules_per_ev = 1.602_176_634e-19
    width_efold = units.hbar / age_s / joules_per_ev
    width_survivor = -log(0.9) * width_efold
    check(isclose(exp(-width_survivor / width_efold), 0.9), "survival check failed")
    mass_gev = 20e-9 * units.c**2 / (joules_per_ev * 1e9)
    present_density_gev_cm3 = 0.120 * 1.0537e-5
    present_entropy_cm3 = 2891.2
    yield_r = present_density_gev_cm3 / (present_entropy_cm3 * mass_gev)
    check(3e-29 < yield_r < 5e-29, "reference cosmological yield conversion")
    print("COSMOLOGY  exponential lifetime illustration and reference yield")
    print(f"     13.8 Gyr one e-fold width = {width_efold:.8e} eV")
    print(f"     90% survival width = {width_survivor:.8e} eV")
    print(f"     20 micrograms = {mass_gev:.8e} GeV; required present Y_R = {yield_r:.8e}")


def main() -> None:
    units = PlanckUnits()
    x20 = scale_diagnostics(units)
    spectra()
    production()
    exact_recoil()
    resource_clocks(x20)
    state_identity()
    transport_comparison()
    duration_and_threshold_controls()
    lifetime_and_abundance(units)
    print("All Phase 2 mathematical and numerical controls passed.")


if __name__ == "__main__":
    main()
