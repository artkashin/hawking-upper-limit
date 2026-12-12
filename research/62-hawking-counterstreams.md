# Phase 22 · Can Hawking radiation supply its own counterstream?

**Verdict.** Curvature can send a large part of a wave back. The quantum source relevant to radial focusing has the opposite sign from positive infall near a regular Schwarzschild future horizon with stationary positive luminosity. Two published approximations for the electromagnetic Unruh stress extend this negative sign to outgoing radial rays throughout the exterior. A separate exact shell solution and a smooth accretion calculation show when real positive infall *would* capture a later ray. None of these calculations produces repeated formation of black holes or an exact stable mass interval.

This tests the missing step B of [Phase 21](60-self-gravitating-hawking-rays.md). We allow emission. We ask whether energy that initially moves outward can return, focus later outgoing light, and prevent any loss to infinity. The three tests below have different initial data. Their energies must never be added. Units are $G=c=\hbar=1$, signature $(-+++)$, $R$ is areal radius. [Sources and scope](63-counterstream-references.md).

![Test wave, two field species in the Unruh state, angular dependence and a separate positive accretion experiment](../results/phase22/counterstream.png)

## 1. What has to turn around?

For a spherical outgoing null congruence with affine parameter $\lambda$, $k=dx/d\lambda$ and $\theta_+=2R'/R$, shear and twist vanish. With the Einstein equation the focusing equation reduces to

$$
R''=-4\pi R\,T_{ab}k^ak^b,\qquad
R'(\lambda)=R'_0-4\pi\int_{\lambda_0}^{\lambda}R\,T_{kk}\,d\lambda .
$$

An initially expanding generator must spend its entire positive derivative before turning. A future trapped round sphere also needs the ingoing expansion negative. This is a necessary local test in the stated geometry. A disconnected new trapped region, an event horizon, and repeated release require additional global information. A nonradial wave can reverse its radial velocity outside an ordinary black hole without making either expansion of a round sphere change sign.

Positive dust parallel to $k$ gives zero in this contraction. Opposite positive null dust of local density $d$ gives $4d$ for locally unit temporal component. Quantum expectation values have no such positivity requirement. Shear can focus a nonspherical bundle even if its projected stress is negative.

## 2. Physical return channel in four dimensions

**Classical fixed-background experiment.** Let $q=r_*/(2M)=1+y+\log y$, $y=R/(2M)-1$, $T=t/(2M)$ and $x=2M\omega$. For either Maxwell polarization and $\ell\ge1$,

$$
(\partial_T^2-\partial_q^2+V_\ell)\psi=0,\qquad
V_\ell=\ell(\ell+1)y/(1+y)^3 .
$$

The barrier peaks at $R=3M$. In geometric optics the radial equation for angular momentum $J$ and Killing energy $E$ has potential $J^2(1-2M/R)/R^2$. Rays launched outward below the peak with allowed initial velocity and $|J|/E>3\sqrt3 M$ turn back. The radial ray has no such turning point. At finite wavelength the real wave potential gives equal transmission probabilities from either end by the conserved Wronskian. There is no inner reflecting boundary in this scattering problem.

Launch a right-moving test packet with $\psi(0,q)=\exp[-(q+75)^2/(4\sigma^2)+i x_0(q+75)]$, $\partial_T\psi=-\partial_q\psi$ and $\sigma=7$. The center deep in the left asymptotic region sets up clean scattering data. This choice says nothing about a local Hawking production radius. Measure the signed current $-\mathrm{Re}(\partial_T\psi^*\partial_q\psi)$ on $q=-20,40$ and the inward characteristic current $|\partial_T\psi+\partial_q\psi|^2/4$ at the inner tube. Normalize by the initial wave energy. The currents here are for a classical master field.

| $\ell$ | $x_0$ | Return | Net outer | Independent spectral transmission |
|---:|---:|---:|---:|---:|
| 1 | 0.2 | 0.985192 | 0.014809 | 0.014812 |
| 1 | 0.4 | 0.757868 | 0.242132 | 0.242163 |
| 1 | 0.6 | 0.188245 | 0.811754 | 0.811955 |
| 2 | 0.4 | 0.999738 | 0.000265 | 0.000265 |

The independent column averages the [Phase 4](09-phase4-results.md) transmission probability at $|x|$ against $x^2\exp[-2\sigma^2(x-x_0)^2]$, including negative frequencies, over $[-2,2]$. At the central dipole frequency 0.4 alone the transmission is only 0.12994. Packet bandwidth matters. The leapfrog calculation uses $\Delta T=h/2$, $|q|\le330$ and $0\le T\le210$. The two main pulses clear the tubes before any significant boundary echo. Gaussian tails, finite tubes and finite integration time limit the accuracy. With $h=0.2,0.1,0.05$ the dipole transmission at center 0.4 is 0.241678, 0.242041, 0.242132. Extending the box to 410 at 0.1 changes it by less than $10^{-10}$. Other rows use 0.1. The sampled discrete half-step energy drifts by less than $5\times10^{-13}$. Detector integrals have larger discretization errors.

**Why there is no 76% Hawking return fraction here.** Formally normalize each outgoing horizon-end scattering channel to unit incident current, thermal weight and two helicities. Before transmission the power coefficient per multipole would be

$$
M^2 L^{\rm ref}_\ell=\frac{2\ell+1}{4\pi}\int_0^\infty \frac{x\,dx}{e^{4\pi x}-1}
=\frac{2\ell+1}{384\pi}.
$$

With multipoles through $l_{\max}$ the sum grows as $l_{\max}(l_{\max}+2)/(384\pi)$. From 1 to 9 it grows 33-fold. Including transmission instead gives $M^2 L_\infty=3.2962\times10^{-5}$ through 1 and $3.36395\times10^{-5}$ through 9. Subtracting these two prescriptions would give an unbounded “return power” as more multipoles are admitted. This is a failure of that proposed local source. The horizon-end normalization at each fixed multipole is not a measurement at one finite tube. A renormalized expectation value already includes scattering and vacuum polarization.

## 3. Sign of the quantum source

### A local result independent of the fit

Use $F=1-2M/R$, $u=t-r_*$, $v=t+r_*$. Assume a stationary spherical conserved stress on fixed Schwarzschild, regular on the future horizon in ingoing coordinates, with positive outward Killing luminosity $L$. The Killing current and the coordinate transformation imply

$$
T_{uu}-T_{vv}=-T^R{}_t=\frac{L}{4\pi R^2},\qquad
T_{uu}=\frac{F^2}{4}T_{RR}^{(v,R)}=O(F^2).
$$

Thus $T_{vv}$ in double-null coordinates approaches $-L/[4\pi(2M)^2]$ at fixed $v$. An outgoing affine radial ray with $dR/d\lambda=1$ has $du/d\lambda=0$, $dv/d\lambda=2/F$, so $T_{kk}=4T_{vv}/F^2<0$ sufficiently near the horizon. This sign follows even without a particle decomposition. The large boost of this normalized ray near the horizon does not indicate a singular freely falling stress. No incoming heat bath or additional pulse is present. In genuinely time-dependent collapse there need not be a conserved stationary luminosity at every radius. This argument alone gives no sign at intermediate radii.

### A conditional extension through the exterior

Use the fitted renormalized stress-energy tensor (RSET) in the Unruh state from sources C3–C6. In a static orthonormal frame factor out $S=\beta z^2/[(1-z)M^4]$, $z=2M/R$, $\beta=1/(368640\pi^2)$. The contravariant time-radial block divided by $S$ has diagonal $\rho,P$ and off-diagonal $f$, and each transverse pressure is $p$. Lowering the time index changes the mixed sign. In these scaled variables

$$
p=(1-z)\sum_{j=3}^7 k_j z^{j-2},\quad
-\rho+P+2p=\xi z^4(1-z),\quad
-z(1-z)P'+z(\rho-P)/2-2(1-z)p=0 .
$$

The prime here means $d/dz$. Integrate the last equation after substituting the trace, with outward flux at infinity and future regularity. Equivalently verify the following polynomial by substitution, $P(0)=f$ and $\rho+P+2f=O((1-z)^2)$ at $z=1$. The first-order equation and the flux relation fix the constants.

$$
\begin{aligned}
 f&=\xi/20+k_3/4-k_5/24-k_6/20-k_7/20,\qquad L=16\pi\beta f/M^2,\\
 Q&=\rho+P-2f\\
 &=k_3 z(z-2)+k_5 z^3(4-3z)/6+(\xi-k_6)z^4(4z-5)/5+k_7z^5(6-5z)/5 .
\end{aligned}
$$

The $k_4$ contribution cancels radially. We recompute $f$ from the rounded coefficients to preserve conservation and regularity exactly, e.g. $14609/6000$ versus the separately quoted 2.4346. In the revised photon fit $M^2 L=3.36385\times10^{-5}$. Agreement with the transmitted spectrum checks normalization. The fit itself uses luminosity information, so this agreement cannot establish its local accuracy.

For a null direction with locally normalized temporal component and outward cosine $0\le s\le1$,

$$
T_{kk}/S=s^2Q+(1-s^2)(\rho+p)-2fs(1-s).
$$

To certify the signs consider $-Q/z$ on $[0,1]$ and $-(\rho+p)$ at $z=(2+t)/3$ for $0\le t\le1$. For a polynomial with power coefficients $a_j$ the Bernstein coefficients of degree $n$ are $b_i=\sum_{j\le i}a_j\binom{i}{j}/\binom{n}{j}$. The basis is nonnegative and sums to one. The [exact rational certificates](../results/phase22/checks.json) at degrees 5 and 6 are positive for both Maxwell fits and the revised scalar fit. The Visser scalar radial certificate starts with two zeros and the other coefficients are positive, sufficient for every finite exterior radius.

**Kernel result for the revised Maxwell polynomial.** $Q\le-9z$ for $0\le z\le1$ and $\rho+p\le-2$ for $2/3\le z\le1$. Thus every outward direction has scaled projection at most $-2$ between the horizon and photon sphere. At the horizon only the scaled polynomial limit is meant. At $R=30M$ the tangential value is positive, about 0.973. Neither the cone nor the sign can be extended indiscriminately. These margins apply exactly to the rounded fit. There is no uniform error enclosure for the true quantum stress, particularly for the leading far-field power. The two fits share underlying numerical work.

For a radial ray with unit affine radial derivative on the reference metric, $T_{kk}=SQ/F$. Inserting this in the first-order optical integral gives

$$
I(R_0)=\frac{16\pi\beta}{M^2}\int_0^{2M/R_0}\frac{Q(z)}{z(1-z)^2}\,dz .
$$

At $R_0=3M$, $M=100$ the Maxwell fits give $I=-2.74\times10^{-7}$ and $-3.06\times10^{-7}$ (revised and earlier). The change in $R'$ is $-I$. This is a frozen-background perturbative diagnostic along a test ray. The integral is inappropriate arbitrarily close to the horizon or where backreaction is large. An extra inward positive radial luminosity would have to exceed $-Q/(4f)$ times $L$ just to reverse the *local* sign, about 3.91 at $3M$ in the revised fit. This comparison holds at fixed stress and geometry. A local sign change would still leave the integrated focusing test to pass.

## 4. Positive controls in dynamical geometry

### Transparent crossing shells

Suppose an earlier pulse has already lost $e>0$ to infinity and returns energy $i>0$. Let $M=m+i+e$. The mass between the shells before crossing is $m$, including a later outgoing shell of energy $o$ with $0<o\le m$. The inner and outer Schwarzschild masses are $m-o$ and $m+i$. Write the mass between the shells after crossing as $m-o+i+\Delta$. With $g=R-2m>0$ the four-region Dray–'t Hooft–Redmount junction relation gives

$$
(g+2o)(g-2i)=g(g+2o-2i-2\Delta),\qquad
\Delta=2oi/g,\qquad
o_{\rm jump}=o(1-2i/g).
$$

On the black-hole orientation the outgoing derivative in the exterior flips sign for $g<2i$, with equality marginal. A negative oriented mass jump inside does not mean negative local shell energy or negative radiation at infinity. For $M=10,m=8,i=e=o=1$ the crossings at $R=17,18,19$ illustrate all three cases. Capture at 17 coexists with an earlier loss of 1. Every such capture needs $R<2(m+i)<2M$. Returning energy was counted once. This crossing solution does not explain how an isolated earlier source produced those data below its original Schwarzschild radius, released the captured energy or repeated the process.

### Continuous positive return

In a separate experiment prescribe spherical ingoing Vaidya dust. Take only the *shape* of the returning dipole current at the inner tube during $72\le T\le170$ (99.9744% of the recorded return). At fixed tube, increments in advanced time equal increments in Schwarzschild time. Rescale to $\tau=(v-v_0)/(2m)$, set cumulative normalized incoming weight $W$ from zero to one, and choose a total returning mass $jm$ independently. There is no outgoing mass loss in this test, only an outgoing probe. Maxwell angular stresses and the quantum state are absent. A narrow-band wave at these frequencies is not a controlled radial dust approximation.

With $m(v)=m[1+jW(\tau)]$, the outgoing null equation $dR/dv=(1-2m(v)/R)/2$ gives

$$
y=R/(2m)-1,\qquad \frac{dy}{d\tau}=\frac{y-jW}{2(1+y)}.
$$

The marginal surface is $y=jW$. Assume no further infall after $b$. The final stationary event horizon at $y(b)=j$ determines the critical ray $y_*$ backwards. By uniqueness other rays cannot cross it. In this continuation rays initially below it and outside the initial marginal sphere are already inside the global event horizon. Local expansion can change sign later.

**Bounds on the initial gap.** Put $a=1/[2(1+y_*)]$. The difference $D=y_*-jW$ obeys $D'=aD-jW'$, $D(b)=0$. Integrating backwards gives $D\ge0$, so $y_*$ increases to $j$ and $0\le y_*\le j$. Thus

$$
j\int_0^b e^{-\tau/2}\,dW
\ \le\ y_*(0)=j\int_0^b\exp\left[-\int_0^\tau a(s)\,ds\right]\,dW(\tau)
\ \le\ j\int_0^b e^{-\tau/[2(1+j)]}\,dW .
$$

At fixed profile the lower expression gives the linear term in $j$. A delay $d$ suppresses that term by $e^{-d/2}$. These bounds follow from the ODE and monotone infall, without assigning a mass threshold. They are analytical results outside Lean.

| Return $j$ | Delay | Critical initial $y$ | Linear term |
|---:|---:|---:|---:|
| 0.0001 | 0 | 9.37694e−8 | 9.37691e−8 |
| 0.01 | 0 | 9.37984e−6 | 9.37691e−6 |
| 0.01 | 4 | 1.26943e−6 | 1.26903e−6 |
| 0.1 | 0 | 9.40662e−5 | 9.37691e−5 |

The 1% zero-delay upper bound is $9.62330\times10^{-6}$. The integrator evolves $y/j$ by DOP853 with relative tolerance $2\times10^{-10}$, absolute tolerance $2\times10^{-12}$ and step at most 0.2. The bounds use six-point Gauss quadrature per cubic interpolation interval. Decimating the profile by four changes the threshold by less than $2\times10^{-13}$ in absolute gap. Starting at 90% of the threshold a forward ray reaches the marginal surface at $\tau=10.9790$. At 110% it escapes. Moving the launch and window start from 68 to 76 changes the threshold from $1.98\times10^{-6}$ to $3.65\times10^{-5}$ even with equal total return. The early tail is physically consequential. The dimensionless gap is an areal-radius ratio, not a proper distance. This control demonstrates horizon growth under infall. It provides no second disconnected black hole.

## 5. Decision and falsification

| Requirement from Phases 20–21 | Evidence in this phase |
|---|---|
| A. Observable repeated trapping | No repeating geometry. A reflected wave and a growing horizon are different observables. |
| B. Positive focusing from the original state | Wave return exists. Positive infall can capture. The regular stationary outward-luminous horizon has the wrong sign locally and the fitted electromagnetic stress has the wrong radial sign throughout the exterior. |
| C. Zero inclusive leakage | The fixed-background photon channel transports positive energy to infinity. A later captured ray cannot undo earlier loss. One open channel suffices in this model. |
| D. Stable, reactivatable family | No isolation of a full sector or mechanism for restarting a cycle. Partial loss, including summable losses, is compatible with many different endpoints. |
| E. Critical mass | With fixed dimensionless input the scattering equation and the return bounds contain no absolute mass. Scaling the first-order optical integral as $1/M^2$ cannot reverse its sign. |

**Physical scope.** The calculations concern a slowly evolving large black hole modeled locally by a stationary Unruh state, plus explicitly different classical controls. They do not address a conditional stress after detecting a particular quantum, rare fluctuations, strong nonspherical collapse, or Planckian evaporation. The massless channels are sufficient to test a proposed universal argument based solely on power and reflection. They do not give the total stress of all fields. Neither a gas of on-shell Hawking partners nor rapid mutual scattering of all emitted quanta is an established source of positive infall (C9). A two-dimensional conformal model misses the angular barrier (C10).

**Next discriminating calculation.** Use time-dependent collapse data with no incoming bath. Reconstruct the conserved renormalized null stress along the same outgoing congruence as the geometry evolves, and bound its errors before extrapolating. Measure the signed optical integral up to any first zero of expansion, the other expansion there, and net Bondi loss after all returns. If the proposed mechanism concerns rare individual histories, also specify a smeared stress correlation function and a controlled metric response. A negative mean alone cannot exclude a positive fluctuation. A single trapped event would still leave the inclusive leakage and recurrence tests open.

[Experiment](../experiments/counterstream.py) · [Models](../models/counterstream.py) · [Independent tests](../tests/test_counterstream.py) · [Lean](../formal/SubcriticalDM/Counterstream.lean) · [Verification](../results/phase22/verification.txt)
