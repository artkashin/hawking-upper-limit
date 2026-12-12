"""Exterior timelike dust shell with vacuum Schwarzschild regions on both sides."""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite, sqrt

from scipy.integrate import quad


@dataclass(frozen=True)
class DustShell:
    """G=c=1, ordinary branches outside both Schwarzschild radii."""

    total_mass: float
    interior_mass: float
    shell_rest_mass: float

    def __post_init__(self) -> None:
        if not (all(isfinite(x) for x in
                    (self.total_mass, self.interior_mass, self.shell_rest_mass))
                and 0 <= self.interior_mass < self.total_mass and self.shell_rest_mass > 0):
            raise ValueError("positive shell and total masses with a smaller, nonnegative interior")

    @property
    def conserved_shell_energy(self) -> float:
        return self.total_mass-self.interior_mass

    @property
    def can_reach_infinity(self) -> bool:
        return self.conserved_shell_energy >= self.shell_rest_mass

    def turning_radius(self) -> float | None:
        if self.can_reach_infinity:
            return None
        energy_ratio = self.conserved_shell_energy/self.shell_rest_mass
        gap = (1-energy_ratio)*(1+energy_ratio)
        term = self.conserved_shell_energy+2*self.interior_mass
        radius = (term+sqrt(term*term+gap*self.shell_rest_mass**2))/(2*gap)
        if radius <= 2*self.total_mass or radius <= self.shell_rest_mass/(2*energy_ratio):
            raise ValueError("the turning point is outside the chosen ordinary exterior branch")
        return radius

    def radial_speed_squared(self, radius: float) -> float:
        energy_ratio = self.conserved_shell_energy/self.shell_rest_mass
        mass_term = self.shell_rest_mass/(2*radius) if radius > 0 else 0
        if radius <= 2*self.total_mass or energy_ratio <= mass_term:
            raise ValueError("use an ordinary-branch exterior radius")
        return (energy_ratio+mass_term)**2 - (1-2*self.interior_mass/radius)

    def proper_time_to_turn(self, launch_radius: float) -> float:
        turning = self.turning_radius()
        speed_squared = self.radial_speed_squared(launch_radius)
        if turning is None or launch_radius >= turning or speed_squared <= 0:
            raise ValueError("launch radius must lie on an outgoing trajectory with a finite turn")
        energy_ratio = self.conserved_shell_energy/self.shell_rest_mass
        epsilon = (1-energy_ratio)*(1+energy_ratio)
        # Factor radial speed squared using its exact positive root. The change
        # r=turning-(turning-launch)*u^2 removes the square-root endpoint.
        negative_root = -self.shell_rest_mass**2/(4*epsilon*turning)
        span = turning-launch_radius

        def integrand(u: float) -> float:
            radius = turning-span*u*u
            return 2*sqrt(span)*radius/sqrt(epsilon*(radius-negative_root))

        duration, _ = quad(integrand, 0, 1, epsabs=2e-10, epsrel=2e-10)
        return duration
