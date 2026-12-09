"""Energy-balance closures, with explicit state law E(kappa) as extra input."""

import numpy as np
from scipy.integrate import solve_ivp

COEFFICIENT = 1/(48*np.pi)


def evolve(name, initial, end, samples=401, coupling=1.0):
    """Solve E'(kappa) kappa' = -C (kappa^2 + 2 kappa').

    State includes log p', p, and accumulated signed radiated energy.
    E is a reduced model energy and not a derived 4D Bondi mass.
    """
    if name == "linear":
        energy = lambda kappa: coupling*kappa
        gradient = lambda kappa: coupling
    elif name == "inverse":
        energy = lambda kappa: coupling/kappa
        gradient = lambda kappa: -coupling/kappa**2
    elif name == "flat_zero_flux":
        energy = lambda kappa: 1.
        gradient = lambda kappa: 0.
    else:
        raise ValueError(f"Unknown closure: {name}")

    def equations(_, state):
        kappa, log_slope, _, _ = state
        rate = -COEFFICIENT*kappa**2/(gradient(kappa)+2*COEFFICIENT)
        # Equivalent expression avoids subtracting nearly equal terms.
        flux = -gradient(kappa)*rate
        return rate, -kappa, np.exp(log_slope), flux

    def near_pole(_, state):
        return abs(gradient(state[0])+2*COEFFICIENT)/(2*COEFFICIENT)-.02

    near_pole.terminal = True
    near_pole.direction = -1
    solution = solve_ivp(
        equations, (0, end), [initial, 0, 0, 0], rtol=2e-10, atol=1e-12,
        max_step=end/100, events=near_pole if name == "inverse" else None,
        dense_output=True,
    )
    if not solution.success:
        raise RuntimeError(solution.message)
    u = np.linspace(0, solution.t[-1], samples)
    kappa, log_slope, p, radiated = solution.sol(u)
    rate, _, _, flux = equations(u, (kappa, log_slope, p, radiated))
    state_energy = np.broadcast_to(energy(kappa), u.shape)
    residual = state_energy + radiated - energy(initial)
    return u, kappa, rate, log_slope, p, flux, state_energy, radiated, residual
