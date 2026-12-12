"""Reproduce the Phase 5 finite-energy formation and GR shell controls."""

from dataclasses import replace
from math import isclose, pi

import numpy as np

from experiments import check
from phase3.experiments import benchmark

from .endpoint import ENTRANCE, PAIR, RADIATION, Endpoint, packet
from .shell import DustShell


def comparison() -> tuple[Endpoint, Endpoint, Endpoint]:
    prior = benchmark()
    widths = prior.parent_widths()
    full = Endpoint(
        precursor_mass=prior.parent_mass, remnant_mass=prior.remnant_mass,
        source_reference=0.924, entrance_width=0.006, direct_width=0.0006,
        precursor_pair_width=widths.two_remnants, precursor_radiation_width=widths.light_pair,
        mixing=0.002, cutoff=0.16,
    )
    direct = replace(full, precursor_pair_width=0, precursor_radiation_width=0, mixing=0)
    no_loss = replace(full, precursor_radiation_width=0)
    return full, direct, no_loss


def scattering_controls() -> None:
    print("ENERGY-CONSERVING SCATTERING  all energies in E_Pl")
    full, direct, no_loss = comparison()
    certificates = tuple(m.bottom_of_spectrum_certificate() for m in (full, direct, no_loss))
    check(min(certificates) > 0, "positive Hamiltonian in all three controls")
    print("     Schur certificates at E=0:", *(f"{v:.9f}" for v in certificates))
    print(f"     B reference={full.precursor_mass:.12f}; RR threshold={full.thresholds[PAIR]:.3f}")
    print(f"     matched B widths to RR, chi chi: {full.precursor_pair_width:.9e} "
          f"{full.precursor_radiation_width:.9e}")

    zero = no_loss.radiation_free_zero()
    check(zero is not None, "reference interference zero must lie in the open continuum")
    points = (0.69, 0.7, 0.7001, 0.85, 0.915, zero,
              full.precursor_mass, 0.921, 0.924, 0.94)
    error = 0.0
    print("     E                     full RR      direct RR      no B->chi chi RR")
    for energy in points:
        probabilities = []
        for model in (full, direct, no_loss):
            s = model.scattering(energy)
            error=max(error, float(np.max(abs(s.conj().T @ s-np.eye(3)))))
            pair_rate = abs(s[PAIR, ENTRANCE])**2
            check(isclose(abs(sum(model.pair_paths(energy)))**2, pair_rate, abs_tol=1e-13),
                  "sum of same-channel amplitudes")
            probabilities.append(pair_rate)
        print(f"     {energy:.12f}    {probabilities[0]:12.5e}   {probabilities[1]:12.5e}   "
              f"{probabilities[2]:18.5e}")
    check(error < 1e-12, "unitarity across selected energies")
    print(f"     largest tested unitarity error: {error:.3g}")

    couplings = full.couplings_at(zero)
    expected = 0.5*couplings[0, PAIR]*couplings[1, RADIATION]**2
    lifted = full.pair_numerator(zero)
    check(abs(no_loss.scattering(zero)[PAIR, ENTRANCE]) < 1e-10,
          "shared-channel cancellation with no independent loss")
    check(isclose(lifted.imag, expected, rel_tol=1e-13) and lifted.imag > 0,
          "independent loss leaves an uncancelled numerator")
    print(f"     analytic isolated zero in the no-loss control at {zero:.12f}")
    print(f"     with radiation restored, its imaginary numerator part becomes {lifted.imag:.9e}")
    print("     nonzero probabilities at nearby energies prevent a finite packet from vanishing")
    a_c, a_b = full.pair_paths(full.precursor_mass)
    print(f"     at B mass: C-path square={abs(a_c)**2:.8f}, B-path square={abs(a_b)**2:.8f}, "
          f"interference={2*(a_c*a_b.conjugate()).real:.8f}")
    without_bare_mixing = replace(full, mixing=0)
    intermediate = without_bare_mixing.pair_paths(full.precursor_mass)[1]
    check(abs(intermediate) > 0, "the shared channel still mixes the localized levels")
    print(f"     at zero bare mixing, the B-path square is still {abs(intermediate)**2:.8f}")


def packet_controls() -> None:
    full, direct, no_loss = comparison()
    lower_zero = no_loss.radiation_free_zero()
    at_b = full.precursor_mass
    rows = (
        ("below threshold", 0.64, 0.69),
        ("crosses threshold", 0.696, 0.705),
        ("around dip", lower_zero-2.5e-5, lower_zero+2.5e-5),
        ("around B mass", at_b-0.0005, at_b+0.0005),
        ("around C mass", 0.922, 0.925),
        ("spans both lines", 0.916, 0.925),
    )
    print("PACKETS  exact compact support and energy match per open channel")
    print("     packet                 support                P(RR), full/direct/no loss       mean individual p_R")
    for name, lower, upper in rows:
        values = [packet(model, lower, upper, 96) for model in (full, direct, no_loss)]
        p = values[0].probabilities[PAIR]
        for control, value in zip((full, direct, no_loss), values):
            check(isclose(float(np.sum(value.probabilities)), 1, abs_tol=1e-12),
                  "channel probabilities sum to one")
            check(isclose(value.outgoing_energy, value.incoming_energy, abs_tol=1e-12),
                  "total energy must agree before and after scattering")
            fine = packet(control, lower, upper, 160)
            check(abs(fine.probabilities[PAIR]-value.probabilities[PAIR]) < 2e-8,
                  "packet quadrature convergence")
        recoil = values[0].mean_pair_member_momentum
        recoil_text = f"{recoil:.8f}" if recoil is not None else "closed"
        print(f"     {name:19s}  [{lower:.8f}, {upper:.8f}]  "
              f"{p:10.4e}  {values[1].probabilities[PAIR]:10.4e}  "
              f"{values[2].probabilities[PAIR]:10.4e}   {recoil_text}")
    print("     conditional mean remnant multiplicity is 2 P(RR) per incoming packet")
    for cutoff in (0.10, 0.16, 0.24):
        varied = replace(full, cutoff=cutoff)
        value = packet(varied, at_b-0.0005, at_b+0.0005, 64).probabilities[PAIR]
        check(0.21 < value < 0.23, "limited form-factor sensitivity of this benchmark")
        print(f"     form-factor cutoff={cutoff:.2f} E_Pl gives P(RR)={value:.8f} in the B-mass packet")
    for energy in (lower_zero, at_b, 0.924):
        delay = full.entrance_delay(energy, 2e-7)
        fine_delay = full.entrance_delay(energy, 1e-7)
        check(isclose(delay, fine_delay, rel_tol=2e-5, abs_tol=1e-5), "delay derivative convergence")
        print(f"     entrance Wigner-Smith delay at E={energy:.9f}: {delay:.7f} t_Pl")


def shell_controls() -> None:
    full, _, _ = comparison()
    shell_mass = full.precursor_mass
    interior = 0.1
    print("GR SHELL  exterior launch at R=3 in Planck units, fixed residual mass 0.1")
    print("     M_total         E_shell         escape     turning R        proper time to turn")
    for total in (shell_mass, shell_mass+0.02, shell_mass+interior-0.01,
                  shell_mass+interior, shell_mass+interior+0.02):
        shell = DustShell(total, interior, shell_mass)
        check(shell.radial_speed_squared(3) > 0, "ordinary outward launch")
        if shell.can_reach_infinity:
            turn, duration = "unbounded", "not applicable"
        else:
            radius = shell.turning_radius()
            check(abs(shell.radial_speed_squared(radius)) < 1e-12, "turning equation")
            turn = f"{radius:.8f}"
            duration = f"{shell.proper_time_to_turn(3):.8f}"
        print(f"     {total:.10f}    {shell.conserved_shell_energy:.10f}    "
              f"{str(shell.can_reach_infinity):5s}      {turn:12s}   {duration}")
    near = DustShell(shell_mass+interior-1e-5, interior, shell_mass)
    epsilon = 1-(near.conserved_shell_energy/shell_mass)**2
    observed = near.proper_time_to_turn(3)*epsilon**1.5
    asymptotic = pi*(shell_mass+2*interior)/2
    check(isclose(observed, asymptotic, rel_tol=1e-4), "marginal proper-time divergence")
    print("     near marginal escape: travel time grows as (1-E_shell^2/m_shell^2)^(-3/2)")


def main() -> None:
    scattering_controls()
    packet_controls()
    shell_controls()
    print("All Phase 5 numerical checks passed.")


if __name__ == "__main__":
    main()
