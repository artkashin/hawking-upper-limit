# Phase 24 · Can vacuum reaction switch off radiation?

**Answer within three specified equations.** A right-only perfect mirror has a basin with vanishing late flux and nonzero limiting acceleration. The mirror runs away toward light speed. Its dressed invariant energy scale goes to zero. A symmetric perfect mirror has an unstable acceleration mode. A passive, high-frequency transparent mirror relaxes to inertial motion after a pulse. None selects an upper edge of a protected interval of rest masses. All use a fixed mechanical mass, so none can predict the final mass of an evaporating object.

[Experiment](../experiments/mirror_shutdown.py) · [Model](../models/mirror_shutdown.py) · [Tests](../tests/test_mirror_shutdown.py) · [External escape and waves](68-external-escape.md)

![Comparison of four distinct calculations](../results/phase24/shutdown.png)

The panels use different models. In particular the lower right is a 4D exterior scattering calculation with no mirror. All mirror calculations use a classical trajectory and mean quantum stress in flat 1+1 dimensions, with light speed and reduced Planck constant set to one. A quiet late interval, zero energy integrated over all time, and zero probability for every loss channel are distinct tests.

## 1. One field on the right, no incoming power

We use the specific symmetric anomaly prescription of [Kumar, Reyes and Wintergerst, Eqs. 8–23](https://arxiv.org/pdf/2310.03483). The paper explicitly notes the force assignment is nonunique. For central charge one set K=1/(12π), q=K/m. Write u=t−x, v=t+x, w=du/dτ=exp(−η), dv/dτ=1/w. Dots denote proper time derivatives. With acceleration a=η̇ we have

    w − q ẇ = A,       ȧ = a/q + a²,
    F_R = −K ȧ/w²,    dE_R/dτ = F_R w.

The Schwarzian in [Phase 2](04-nonstationary-derivation.md) gives this right flux since p'(u)=1/w². Using dτ in place of du in the energy integral would give a different energy. Initial rest fixes w(0)=1. Only a(0) remains to be prepared, including its sign. No trajectory or mass gate is supplied. The independent analytic solution with b=−qa(0), A=1−b and s=τ/q is

    w = A + b exp(s),         qa = −b exp(s)/w,
    F_R = K A b exp(s)/(q² w⁴).

For 0<b<1 the flux is positive at every finite future time and decays as exp(−3s). The solution approaches a=−1/q with linear eigenvalue −1/q. At late time v approaches a finite limit and v_H−v ~ q²/u. Thus the n=1 tail proposed in Phase 2 arises dynamically here. A perturbation remaining in this basin returns to the limiting acceleration. The full trajectory has no stationary timelike limit. Even a small change of the initial acceleration can shift the horizon. For b=0 inertial motion is exact but unstable. For b<0, w reaches zero at s=log((1−b)/(−b)). For b>1 the initial dressed energy below is negative. At b=1 a constant acceleration gives exact zero flux and a degenerate dressed momentum.

### Energy and accessibility

The two integrated light-cone equations give the following momentum including the acceleration term, in the chosen prescription. This bookkeeping is not a microscopic positive-energy completion.

    P⁻ = m(w−q ẇ) = m A,     P⁺ = m(1/w + q d(1/w)/dτ) = m A/w²
    E_d = (P⁻+P⁺)/2,          E_d + E_R(0,τ) = m A
    P⁻ P⁺ = m² A²/w²,         E_R(0,∞) = m A/2   (0<b<1).

The bare energy m cosh η grows without bound. The acceleration term cancels the growth. The dressed invariant mass mA/w tends to zero and the remaining momentum becomes null. An exactly inertial preparation with zero acceleration never starts moving by itself. A no-runaway condition discards the accelerated branch. Neither the formal solution nor its finite radiated energy establishes a localized finite-mass remnant.

[52 integrations](../results/phase24/vacuum.csv) vary m from 0.001 to 1000 and b from 0.01 to 0.99 over 12q. The ODE for a, the clocks and the radiated energy was integrated with DOP853 and checked against the analytic solution. [26 more](../results/phase24/fixed.csv) keep a(0) at −0.01 or −0.005 over 24q. The tabulated time to reach |qa|=0.999 is q log[999(1−b)/b]. Changing m at fixed a(0) can cross m=K|a(0)|, the sign boundary of the prepared dressed momentum. Its location scales with preparation. Scaling time by q removes the mass from the phase portrait.

## 2. Symmetric perfect reflector

With independent identical vacuum fields on both sides, the parity reversed force cancels the term quadratic in a. The proper force law is m a=2K ȧ, consistent with [Ford and Vilenkin](https://doi.org/10.1103/PhysRevD.25.2569). Any nonzero seed grows by exp(τ/(2q)). The [analytic control](../results/phase24/symmetric.csv) gives a factor 403.43 at 12q. A future boundedness condition sets the seed exactly to zero. It does not provide an attractive accelerated vacuum. Ideal reflection at arbitrarily high frequency is problematic.

## 3. Transparent reflector with memory

We implement the free mirror in [Jaekel and Reynaud, Eqs. 3, 7, 10–12](https://arxiv.org/pdf/quant-ph/0101080), linear response in small motion, ignoring individual recoil. The reflection amplitude is −1/(1−iω/Ω). For Laplace s, y=s/Ω and μ=Ω/(2π), the force per acceleration is

    H(s)=2μ[1/2+1/y−(1+y) log(1+y)/y²]
        = ∫ dm(x) s/(s+λ),    dm=2μ(1−x)dx,  λ=Ω/x,   0<x<1.

This identity follows by integrating the rational kernel. It reproduces 2Ks at low s. We evolve memory variables z from zero. The force fixes the acceleration at each step.

    (m−μ)a = f − ∫ z dm,    ż=λ(a−z),    v̇=a.

Here v is velocity. With V=v−z/λ we obtain V̇=z and the exact identities

    P = (m−μ)v + ∫ V dm,                   Ṗ=f
    E = [(m−μ)v² + ∫ V² dm]/2,             Ė=fv−D,   D=∫ z²/λ dm ≥ 0.

D is a dissipation functional of this realization. It does not give the instantaneous local quantum flux on either side. Its integral between relaxed states is the mechanical work missing from kinetic energy. With f=0 and m>μ, L=∫ z²/λ dm satisfies

    L̇=−2(∫ z dm)²/(m−μ)−2∫ z² dm ≤ −2ΩL.

For regular finite initial data the memory relaxes, and after the smooth pulse the velocity approaches P/m. The resulting family of inertial states is stable to another pulse. There is no horizon here.

The function H increases from 0 to μ along positive real s. For Re s≥0 its real part is less than μ at every finite s. Therefore m>μ excludes growing poles, whereas 0<m<μ gives a positive real pole in a formal continuation. At equality the high-frequency inertia degenerates. The [33-point scan](../results/phase24/poles.csv) moves Ω through 0.25, 1 and 4. This boundary tracks the transparency frequency. Restoring units gives μ=ℏΩ/(2πc²). Neglected recoil requires 3ℏΩ/(mc²) ≪ 1. At m=μ that ratio is 6π. The extrapolated boundary is outside the derivation and corresponds to instability on the light side, not a shutdown threshold.

[Pulse runs](../results/phase24/pulse.csv) use Ω=1, m=300, 1000, 3000, f=2m Δv sin²(πt/T)/T for 0<t<T=4/Ω, Δv=0.001, and zero drive thereafter through 20/Ω. The impulse scales with mass. At m=300, the released acceleration falls in magnitude from 2.99e−8 to 5.57e−17. Integrated dissipation is 1.709e−8, including 1.891e−10 after release. Gauss–Legendre orders 16, 32, 64 and Radau integration give the [residuals](../results/phase24/checks.json). The analytic inequality establishes the limit independently of a small number at the last sample.

## Scope

No calculation quantizes the mirror, determines probabilities for its microscopic decays or evolves the four-dimensional gravitational source. The photon, graviton and fragment channels of the black-hole problem need an independent exterior matching calculation. A useful next test would derive the one-sided response of a finite-bandwidth, recoiling boundary while keeping its energy bounded below.
