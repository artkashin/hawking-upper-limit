"""Independent dimensional checks using symbolic SI base units."""
import sympy as sp

KG, M, S, K = sp.symbols("kg m s K", positive=True)
G = M**3/(KG*S**2)
C = M/S
HBAR = KG*M**2/S
KB = KG*M**2/(S**2*K)
RS = G*KG/C**2
KAPPA = C**3/(G*KG)
EXPRESSIONS = {
    "radius": (RS, M),
    "kappa": (KAPPA, 1/S),
    "peeling_time": (1/KAPPA, S),
    "temperature": (HBAR*KAPPA/KB, K),
    "curvature": (RS**(-4), M**(-4)),
    "lifetime": (G**2*KG**3/(HBAR*C**4), S),
    "planck_mass": (sp.sqrt(HBAR*C/G), KG),
    "compactness": (G*(KG*C**2)/(M*C**4), 1),
    "action_exponent": (HBAR/HBAR, 1),
    "creation_energy": (HBAR*C**3/(G*KG), KG*C**2),
    "planck_energy": (sp.sqrt(HBAR*C**5/G), KG*C**2),
    "rest_energy_times_peeling_time": (KG*C**2/KAPPA, HBAR),
    "evaporation_power": (HBAR*C**6/(G**2*KG**2), KG*M**2/S**3),
}
