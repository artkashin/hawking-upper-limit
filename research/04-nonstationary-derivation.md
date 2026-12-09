# Nonstationary ray tracing and exact conformal flux

## 1. Assumptions and clocks

Use a single massless conformal scalar (central charge one) in 1+1 dimensions, in the incoming affine vacuum. On the outgoing side of a perfectly reflecting mirror, or in a conformal reduction with the same ray propagation and state, incoming advanced time v=p(u) labels the ray reaching future null infinity at affine retarded time u. Require p'>0 on the domain. Time in both frames is normalized independently; definitions are geometric once those frames and the state are fixed. No angular potential, greybody factors, or dilaton-dependent scalar coupling is included. This is not a four-dimensional prescription.

The quantity kappa=-(log p')' is the **peeling rate**, with units inverse time, and epsilon=|kappa'|/kappa² is dimensionless. Epsilon is undefined when kappa=0 and is useful only as a local criterion in an approximately exponential regime. It can become large even where absolute flux is small. A quasi-stationary Schwarzschild exterior can motivate a connection between peeling and the infinity-normalized Killing surface gravity, via the near-horizon logarithmic delay. Energy balance for arbitrary p(u) does not establish that connection. A stationary horizon can retain nonzero peeling in a collapse state, even after the metric has settled [R4,P1,P3].

## 2. Derive the exact flux

The outgoing derivative two-point function in the pulled-back in-vacuum is

    -hbar/(4 pi) * p'(u) p'(w) / [p(u)-p(w)-i0]^2.

Subtract the outgoing affine vacuum using a symmetric split w=u0-s/2, u=u0+s/2. For a smooth increasing map,

    p'(u0+s/2)p'(u0-s/2) / [p(u0+s/2)-p(u0-s/2)]²
      = 1/s² + {p,u0}/6 + O(s²),
    {p,u} = p'''/p' - (3/2)(p''/p')².

This expansion follows from Delta p=p's+p'''s³/24+O(s⁵) and the numerator p'²+(p'p'''-p''²)s²/4+O(s⁴). Taking the coincident limit gives

    F(u) = -hbar/(24 pi) {p,u}
         = hbar/(48 pi) [kappa² + 2 kappa'].

We used p'''/p'=kappa²-kappa'. Independent chiral fields multiply the coefficient by their total central charge. The sign of F is a renormalized local energy relative to the out vacuum; negative intervals are allowed. The units are hbar/time², i.e. power. Constant positive kappa gives the chiral thermal flux hbar*kappa²/(48 pi) and reproduces the constant-temperature result. For increasing kappa both contributions are nonnegative. For decreasing kappa, an epsilon above 1/2 gives negative instantaneous flux, not a measure of a negative particle count [P1,P2].

## 3. What kinds of zero are possible?

- **Instantaneous zero.** A cancellation occurs when kappa'=-kappa²/2. It may occur at a single time during a transition and does not determine the nonlocal spectrum.
- **Zero on an interval.** On a connected interval exact cancellation integrates to either kappa=0 or kappa=2/(u+b), with pole outside the interval. Integrating p' gives an affine map or p=A-B/(u+b) with B>0. These are Möbius maps, consistent with {p,u}=0. More strongly, the derivative two-point function for two points inside such an interval equals the outgoing vacuum's. The assertion is local to that interval; cross correlations and the complete trajectory can still differ. Positive-frequency out packets have temporal tails and a late-centered packet can overlap earlier production [P5].
- **Zero for the entire evolution.** For smooth, global maps with affine tails, finite flux energy, and complete right-moving out basis, integration yields E_out=hbar/(48 pi) integral kappa² du since endpoint kappa values vanish. Quantizing in the out basis gives E_out=integral hbar*omega*domega*dOmega |beta|². Both identities concern the same normal-ordered chiral Hamiltonian. For nontrivial kappa the full-history spectrum cannot be identically zero. Conversely an affine map has exactly beta=0. Global Möbius maps beyond the affine case can introduce poles, a restricted range or additional asymptotic sectors, and require a new completeness and state analysis. This argument makes no claim of continuous late particle production after an affine tail begins.

## 4. Numerical spectrum and independent checks

Use continuum normalization in u and v. Up to boundary prescription and convention for an overall sign, the moving-mirror coefficient is

    beta(omega,Omega) = [1/(4 pi sqrt(omega Omega))]
        integral du exp[-i(omega u+Omega p(u))] [Omega p'(u)-omega].

Integrating the total phase derivative with the affine tails regulated first gives beta=-sqrt(omega/Omega)/(2 pi) integral du exp(-i phi). Integration by parts yields the form used here,

    beta = -i sqrt(omega Omega)/(2 pi)
             integral du p''(u) exp(-i phi)/(omega+Omega p')².

Both frequencies are positive and p'>0, so no real stationary phase denominator occurs. The formula vanishes identically for p''=0. The compact-acceleration profiles need no numerical integration across the inertial tails. The differential number is integral |beta|² dOmega with finite numerical bounds checked by refinement. No instantaneous Planck spectrum enters.

For an independent analytic benchmark use p=a u+(b-a) log(1+exp(s u))/s. With y=exp(su), the integral of exp(-i phi) is the continued Euler beta integral B(-i A,i B)/s where A=(omega+a Omega)/s and B=(omega+b Omega)/s. This checks normalization and complex phase weight for multiple frequencies; it is distinct from the numerical acceleration integral. The affine case checks an exact zero.

For soft out frequencies let Omega=omega*t, with a=p'(-infinity), b=p'(+infinity). At fixed t, the phase tends to one over the compact acceleration region. Integrating p''/(1+t p')² in u reduces to [p'/(1+t p')] from a to b. Integrating the resulting weight in t gives

    lim_(omega->0+) omega*dN/domega
      = [ log(a/b) coth(log(a/b)/2) - 2 ]/(4 pi²).

With positive finite slopes dominated convergence here follows from a positive lower bound on p', integrable p'', and the integrable large-t bound proportional to t^-3. The coefficient is positive for a != b. For a=b it is zero, while finite-frequency production remains possible. A 1/omega number tail gives finite energy in the infrared and may give an infinite number of soft quanta. In that case the energy relation can be defined as a limit of regulated bands; it does not require finite total particle number. This chiral scalar result does not replace the four-dimensional soft photon result.
