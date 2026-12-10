"""Reproduce the Phase 1 experiments using only the Python standard library."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F
from math import cos, isclose, pi, sin, sqrt


@dataclass(frozen=True)
class Momentum:
    """Four-momentum in units with c = 1 and signature +---."""

    energy: F
    x: F = F(0)
    y: F = F(0)
    z: F = F(0)

    def __add__(self, other: Momentum) -> Momentum:
        return Momentum(
            self.energy + other.energy,
            self.x + other.x,
            self.y + other.y,
            self.z + other.z,
        )

    def mass_squared(self) -> F:
        return self.energy**2 - self.x**2 - self.y**2 - self.z**2


def check(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def radiation_budget(parent: Momentum, particles: tuple[Momentum, ...]) -> None:
    check(parent.mass_squared() > 0, "parent must have positive invariant mass")
    check(all(p.mass_squared() == 0 and p.energy > 0 for p in particles),
          "outgoing radiation must be future null")
    check(sum(particles, Momentum(F(0))) == parent, "four-momentum must balance")


def reachable(graph: dict[int, tuple[int, ...]], initial: int) -> set[int]:
    reached = {initial}
    pending = [initial]
    while pending:
        for daughter in graph[pending.pop()]:
            if daughter not in reached:
                reached.add(daughter)
                pending.append(daughter)
    return reached


def e01_direct_and_cascade() -> None:
    cap = F(3, 2)
    direct = {2: (0,), 0: ()}
    cascade = {2: (1,), 1: (0,), 0: ()}
    for graph, expected in ((direct, {2}), (cascade, {2, 1, 0})):
        # Each edge lasts one time unit. Energy is the source's loss on that edge.
        allowed = {i: tuple(f for f in daughters if i - f <= cap)
                   for i, daughters in graph.items()}
        check(reachable(allowed, 2) == expected, "wrong reachable level set")
    print("E01  levels 2 -> 0: excluded at cap 3/2; 2 -> 1 -> 0: reachable")


def e02_multiparticle() -> None:
    radiation_budget(Momentum(F(12)), (
        Momentum(F(6), F(6)), Momentum(F(6), F(-6)),
    ))
    radiation_budget(Momentum(F(12)), (
        Momentum(F(3), F(3)), Momentum(F(4), y=F(4)),
        Momentum(F(5), F(-3), F(-4)),
    ))
    cap = F(7)
    for energies in ((6, 6), (3, 4, 5)):
        check(max(energies) <= cap < sum(energies), "B and C must disagree")
    check(Momentum(F(12)).mass_squared() != Momentum(F(12), F(12)).mass_squared(),
          "a single null product cannot balance a timelike parent")
    print("E02  M=12: exact two- and three-null-product budgets; B passes, C fails")


def e03_coherent_dynamics() -> None:
    print("E03  fixed gap and final probability, variable interaction duration")
    for coupling in (0.25, 1.0, 4.0):
        time = pi / (2 * coupling)  # hbar = 1, resonant interaction picture
        probability = sin(coupling * time) ** 2
        check(isclose(probability, 1), "expected a full resonant transfer")
        print(f"     g={coupling:4.2f}  time={time:.6f}  power={1/time:.6f}")
    # Hermitian graph 2 <-> 1 <-> 0 with adjacent coupling g = 1.
    time = 0.1
    amplitude = (cos(sqrt(2) * time) - 1) / 2
    check(isclose(amplitude, -time**2 / 2, rel_tol=0.002),
          "the direct generator entry is zero, with a second-order net amplitude")
    print(f"     gated 3-level generator at t={time}: net amplitude={amplitude:.9f}")


def e04_representation() -> None:
    # v and w coincide in a degenerate two-dimensional internal subspace.
    # In a rotated basis the two contributions reweight at unchanged sum.
    original = (F(1), F(0))
    rotated = (F(3, 5)**2, F(4, 5)**2)
    check(sum(original) == sum(rotated) == 1, "full contraction changed")
    cap = F(3, 4)
    check(sum(x for x in original if x <= cap) == 0, "original cut")
    check(sum(x for x in rotated if x <= cap) == 1, "rotated cut")
    print("E04  same contraction: 1+0 = 9/25+16/25; termwise cut gives 0 versus 1")


def e05_resource_infimum() -> None:
    print("E05  soft histories, exact ratios with E=1/n")
    for n in (10, 100, 1000):
        energy = F(1, n)
        powers = tuple(energy / duration for duration in (F(1), energy, energy**2))
        check(powers == (F(1, n), F(1), F(n)), "incorrect soft scaling")
        print("     n={:<4d}  tau=1: {:>6s}  tau=E: {}  tau=E^2: {}"
              .format(n, *(str(power) for power in powers)))


def e06_planck() -> None:
    # SI. h and c are exact SI definitions. G is the CODATA 2022 central value.
    c, h, gravity = 299_792_458, 6.626_070_15e-34, 6.674_30e-11
    hbar = h / (2 * pi)
    mass_pl = sqrt(hbar * c / gravity)
    time_pl = sqrt(hbar * gravity / c**5)
    energy_pl = mass_pl * c**2
    power_pl = c**5 / gravity
    volume_pl = (c * time_pl)**3
    density_pl = power_pl / volume_pl
    mass_ug = 20e-9
    x20 = mass_ug / mass_pl
    print(f"E06  20 micrograms = {x20:.8f} m_Pl; E={mass_ug*c**2:.8e} J")
    print(f"     P_Pl={power_pl:.8e} W; Q_Pl={density_pl:.8e} J/(m^3 s)")
    print("     m/m_Pl   time model        A       B(common) C        D(ball)  D(diamond)")
    for x in (0.5, x20, 1.0, 2.0):
        horizon_ball = (4 * pi / 3) * (2 * x)**3
        times = {
            "crossing": 2 * x,
            "inverse release": 1 / x,
            "inverse thermal": 8 * pi * x,
            "fixed Planck": 1.0,
        }
        check(isclose(x / times["crossing"], 0.5), "crossing power depends on mass")
        check(isclose(x / times["inverse release"], x*x), "inverse-time scaling")
        for model, t in times.items():
            a = x / 2
            c_ratio = x / t
            diamond = pi * t**3 / 24
            if x == x20:
                check(c_ratio / horizon_ball < 1, "ball must pass at 20 micrograms")
                diamond_excluded = model in ("inverse release", "fixed Planck")
                check((c_ratio / diamond > 1) == diamond_excluded,
                      "wrong diamond decision at 20 micrograms")
            print(f"     {x:8.5f}  {model:15s}  {a:7.3g}  {a/t:9.3g} "
                  f"{c_ratio:7.3g}  {c_ratio/horizon_ball:8.3g}  {c_ratio/diamond:10.3g}")
    print("     E, P and Q ratios use independent reference caps of one Planck unit")
    print("     B per-particle inverse time at 20 micrograms = "
          f"{(x20/2)**2:.8f} P_Pl; C inverse release = {x20**2:.8f} P_Pl")


def e07_partial_mass_loss() -> None:
    print("E07  recoil: normalized parent mass 1 in an assumed subcritical sector")
    for n in (10, 100, 1000):
        daughter_mass = 1 - F(1, n)
        photon_energy = (1 - daughter_mass**2) / 2
        photon = Momentum(photon_energy, photon_energy)
        daughter = Momentum(1 - photon_energy, -photon_energy)
        check(photon + daughter == Momentum(F(1)), "four-momentum must balance")
        check(photon.mass_squared() == 0 and daughter.mass_squared() == daughter_mass**2,
              "final particles must be on shell")
        check(0 < photon_energy < 1 - daughter_mass, "recoil must reduce radiation energy")
        print(f"     m={daughter_mass!s:>8}  E_gamma={photon_energy!s:>11}")
    first, second = Momentum(F(5), F(3)), Momentum(F(5), F(-3))
    check(first + second == Momentum(F(10)), "fragmentation must balance")
    check(first.mass_squared() == second.mass_squared() == 16,
          "both fragments must have invariant mass four")
    print("     fragmentation: parent mass 10 -> two mass-4 fragments with recoil")


def e08_counterexample_controls() -> None:
    # Exact boost of a null momentum by beta = 3/5 along or against its direction.
    beta, gamma = F(3, 5), F(5, 4)
    check(gamma**2 * (1-beta**2) == 1, "parameters must specify a boost")
    energy_with, energy_against = gamma * (1-beta), gamma * (1+beta)
    cap = F(3, 2)
    check(energy_with <= cap < energy_against, "observer-energy cut must switch")
    check(F(2, 3) + F(2, 3) > 1, "combined independent events would be wrongly cut")
    check(F(1, 1) / 1 > F(1, 1) / 8, "one energy changes D by region choice")
    print(f"E08  same null momentum, observer energies {energy_with} and {energy_against}")
    print("     independent 2/3-rate events pass individually; aggregate fails at cap 1")
    print("     arbitrary choice of a volume eight times as large changes D eightfold")


def e09_conditional_stability() -> None:
    # The ungated model supplies all downward edges between integer levels.
    # The reported lifted model uses physical differences divided by four.
    cap = F(3, 4)
    states = range(5)
    ungated = {i: tuple(range(i)) for i in states}
    for mode in ("fixed duration", "duration = loss^2"):
        gated = {}
        for i, daughters in ungated.items():
            allowed = []
            for f in daughters:
                loss = F(i-f, 4)
                duration = 1 if mode == "fixed duration" else loss**2
                if loss / duration <= cap:
                    allowed.append(f)
            gated[i] = tuple(allowed)
        expected = set(states) if mode == "fixed duration" else {4}
        check(reachable(gated, 4) == expected, "unexpected stable sector")
        print(f"E09  {mode:18s}: reachable mass levels {sorted(expected)}")


def main() -> None:
    e01_direct_and_cascade()
    e02_multiparticle()
    e03_coherent_dynamics()
    e04_representation()
    e05_resource_infimum()
    e06_planck()
    e07_partial_mass_loss()
    e08_counterexample_controls()
    e09_conditional_stability()
    print("All nine experiment checks passed.")


if __name__ == "__main__":
    main()
