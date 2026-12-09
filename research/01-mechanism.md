# Reconstruction and the soft photon channel

## Which frequencies mix?

In the collapse calculation [R1,R2], specify an affine advanced time v on past null infinity and an asymptotically normalized retarded time u on future null infinity. Quantize a free field by the conserved wave inner product. Define positive-frequency in modes as exp(-i Omega v), and out modes as exp(-i omega u), with positive Omega and omega. In a complete basis, include modes that do not reach future null infinity. Restriction to one outside channel need not be a unitary transformation on that channel alone.

For a normalized out packet g, write its continued mode as a sum of in modes and their conjugates. The expectation of its out-number operator in the in-vacuum is the squared norm of its negative-frequency coefficients, N_g = integral |beta(g,Omega)|² dOmega. Hence beta nonzero on nonzero measure is necessary and sufficient for nonzero particle number in this setup. It is not a necessary-and-sufficient criterion for arbitrary initial states, stimulated emission, or an interacting endpoint. A horizon by itself does not select the in-state or determine which in and out modes mix.

In the late geometric-optics regime, the escaping ray that passes closest to the last escaping ray obeys v = p(u) approximately v_H - A exp(-kappa u). This relation follows from logarithmic delay of outgoing rays near the forming Schwarzschild horizon, with smooth matching through the collapse. Inverting it and setting y = v_H - v gives the traced-back mode proportional to theta(y)(y/A)^(i omega/kappa). Its Fourier integrals with the two signs are of the form

    integral_0^infty dy y^(i omega/kappa) exp[-(epsilon +/- i Omega)y]
      = Gamma(1+i omega/kappa) (epsilon +/- i Omega)^(-1-i omega/kappa).

There are additional common normalization factors, and stationary modes are delta normalized. In the epsilon -> 0+ limit the ratio of squared negative/positive coefficients is exp(-2 pi omega/kappa). Canonical bosonic normalization then gives the Planck factor n = [exp(2 pi omega/kappa)-1]^(-1). Propagation through the exterior potential multiplies the number spectrum by a transmission factor per channel. Exact exponential peeling is sufficient for the thermal ratio in this setting; approximate peeling over a long enough interval plus adiabaticity |kappa_dot|/kappa² << 1 can give a locally quasi-thermal spectrum [R4]. Nonzero beta can arise without an exponential map and need not be thermal.

This mechanism is a statement about global wave propagation, the choice of initial state and unequal time correlations. It supplies neither a localized creation event nor a literal virtual-pair splitting process. A freely falling detector, a stationary observer near the horizon and an observer at infinity use different clocks and can have different responses. Particle labels can be observer dependent while an actual detector's response specified by its trajectory and field state is a physical prediction. In the ideal collapse problem the asymptotic outgoing flux is fixed once the state and asymptotic frame have been specified.

## Why arbitrarily soft photons are possible in the controlled model

For the transmitted Schwarzschild photon spectrum, schematically

    dN/(du d omega) = (1/2 pi) sum_j Gamma_j(omega) n(omega).

Here j collects polarizations and angular channels. For positive omega with z = omega r_s/c << 1, the leading dipole transmission is proportional to z^4 with positive coefficient [R3]. The Planck factor behaves as kappa/(2 pi omega) = 1/(4 pi z). The number spectrum therefore vanishes asymptotically as omega³ and the spectral power as omega⁴. Every sufficiently soft interval of nonzero width lying above zero still has positive expected counts in the stationary regime. The thermal scale is a characteristic energy, and no positive spectral threshold is generated. This statement concerns packet support; a short final episode cannot resolve arbitrarily narrow bins as separate frequencies.

In unmodified tracing, the local phase derivative in the chosen incoming affine frame has magnitude Omega_ray = omega / p'(u) = (omega/(kappa A)) exp(kappa u). At any fixed positive omega, late enough packets have very large characteristic precursor frequencies. A softer packet center crosses a chosen cap later by Delta u = log(omega_old/omega_new)/kappa. A finite packet spans a range of precursor frequencies, and the geometric-optics center is not a complete scattering calculation. A cutoff removing high out-energy photons is a different intervention from a cutoff modifying incoming states or propagation. A free-fall or asymptotic affine frequency cap needs a preferred frame or explicit transformation rule; observer frequencies have no universal maximum under Lorentz boosts with conventional dispersion. The large precursor issue already exists for macroscopic black holes with late rays.

There is no general localization of this mixing to the microscopic interior. In the exact ray description it is a relation between asymptotic data. There are exterior/horizonless geometries capable of a transient Hawking-like flux if they sustain sufficient peeling [R4]. This permits an outside-origin explanation in certain models, not a derivation of an exterior channel after a real Planckian transition. Results with modified dispersion or covariant cutoffs are conditional [R6-R9]. Ho and Kawai's incoming UV truncation can greatly suppress late packets in a different prescription [R10]. The models are neither interchangeable nor consistent evidence for an all-channel threshold.

## Multi-particle channels

In the free theory the full transformation is Gaussian. When all beta into the accessible out sector vanish and the initial state there is vacuum in the relevant mapping, that sector has no vacuum-produced out particles, including multiparticle counts. Independent soft final states cannot evade such an exact result within the model. The same analysis cannot remove nonlinear or geometry-transition amplitudes in an interacting endpoint theory.

Conservation alone permits e.g. two back-to-back photons balancing a parent's rest energy, or multiple opposite-momentum pairs at smaller individual energies. Total angular momentum and other charges must also match; neutral multiphoton J=0 sectors exist. For a single photon plus a daughter the recoil relation is E_gamma = (M_i²-M_f²)c²/(2M_i); a single photon as the sole final particle cannot carry the initial timelike four-momentum. These are allowed or forbidden kinematics, not calculations of production. Typical independent emission, correlated multiparticle emission and full conversion into an outgoing shell require different dynamical inputs.
