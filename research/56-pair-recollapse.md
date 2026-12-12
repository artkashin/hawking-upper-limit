# Phase 19 · Does converting field energy into pairs trigger recollapse?

[Issue 2](https://github.com/artkashin/hawking-upper-limit/issues/2) permits internal transitions. The test is whether escape to infinity vanishes over arbitrarily many cycles. This first part separates production with backreaction from classical gravitational focusing. [Part II](57-open-recurrence.md) includes an infinite exterior and tests for permanent localization. [Primary sources](58-pair-production-references.md).

## Controlled discharge with backreaction [B1–B2]

Use massless one-flavor QED in 1+1 flat spacetime. The bosonized gauge-invariant current and Maxwell equations, in one sign convention, give
$$
\mu=e/\sqrt{\pi},\quad E=D(x)-\mu\phi,\quad j=\mu\dot\phi,\qquad
(\partial_t^2-\partial_x^2+\mu^2)\phi=\mu D.
$$
Here $D'$ is the prescribed external charge density. An initial preparation sets $D$ with zero field displacement of the boson and zero velocity. The external charges are immobile thereafter. The induced current changes $E$ at every step. This is a linear exact backreaction problem because of bosonization. We use the corrected coupling in the authors' revised text.

Start from the source-free massive boson vacuum, retaining its fluctuations. The classical drive displaces a Gaussian state without changing the covariance. Subtract the same source-free zero-point energy, equivalently normal order the quadratic fluctuations with respect to that vacuum. The state-dependent expectation values obey

$$
u=\tfrac12[E^2+\dot\phi^2+(\partial_x\phi)^2],\qquad
S=-\dot\phi\,\partial_x\phi,\qquad \partial_t u+\partial_x S=0.
$$

Indeed the electric energy changes at $-jE$ while the matter part gains $jE$ plus spatial transport. The preparation work is counted at $t=0$. No subtraction of the final screened configuration is made. This prescription belongs to the free boson with linear source. Four-dimensional interacting fields require their own renormalized stress tensor.

**Homogeneous benchmark per unit length.** $E=E_0\cos\mu t$. For massless chiral modes the kinetic momentum shift $s=e\int_0^t E\,dt'$ sweeps an interval of occupied crossings of length $|s|$. Relative to the instantaneous kinetic sea the pair density is $|s|/(2\pi)$, the signed current $es/\pi$ and the matter energy $2\int_0^{|s|}p\,dp/(2\pi)=s^2/(2\pi)$. Thus $\dot E=-j$ and the total stays $E_0^2/2$. For $\mu=E_0=1$, the quarter-period density is $1/(2\sqrt\pi)$, with complete field depletion. At half-period the field reverses and the crossing count returns to zero. This is a spectral-flow diagnostic. It does not count escaping free fermions in the interacting Schwinger model. Its physical excitations are massive collective modes. The homogeneous solution has no spatial escape gradient and infinite energy on the line.

**Finite-energy test.** Replace the parallel plates of [B1] with a smooth capacitor $D=\exp[-x^2/(2\sigma^2)]$, $\sigma=2$, $\mu=1$. Then
$$
\phi_k=\frac{\mu D_k}{\Omega_k^2}(1-\cos\Omega_k t),\quad
\Omega_k^2=k^2+\mu^2,\quad
E(t,0)=\sqrt{\frac2\pi}\sigma\int_0^\infty
e^{-k^2\sigma^2/2}\frac{k^2+\mu^2\cos\Omega_k t}{\Omega_k^2}\,dk.
$$
The oscillatory part decays locally by stationary phase as $t^{-1/2}$. The remainder is static screening tied to the external source. Periodic FFT solutions use the same initial data up to exponentially small tails. An independent improper integral removes the periodic images.

| Length, spacing | Max center error through $t=60$ | $U_{|x|<6}(60)/U_{|x|<6}(0)$ | Absolute integrated balance error |
|---|---:|---:|---:|
| 40, 0.125 | 0.08369 | 0.37435 | 5.72e−5 |
| 160, 0.25 | <2e−14 | 0.31057 | 4.89e−5 |
| 160, 0.125 | <2e−14 | 0.31059 | 1.22e−5 |
| 160, 0.0625 | <2e−14 | 0.31059 | 3.06e−6 |
| 240, 0.125 | <2e−14 | 0.31059 | 1.22e−5 |

Full energy stays within $2\times10^{-14}$ of $\sqrt\pi$. The minimum sampled electric fraction is 0.00145. The local balance compares the trapezoidal interior energy change with Simpson integration of $S(6)-S(-6)$ at step 0.05. Halving spatial spacing reduces the residual about fourfold. The small box agrees before $t=25$, then repeated images contaminate it. Energy conservation in a closed box alone would miss this failure.

## Finite budget and actual return

Use $c=G=1$ below. Fix a rest frame, include all components once and impose $P^\mu_{\rm initial}=\sum P^\mu_{\rm final}$. In an illustrative ledger with a stationary residual object $D_m$, leftover field energy $F$, positive binding magnitude $B$ and $n$ equal opposed pairs,

$$
M=D_m+F+2n\sqrt{m^2+p^2}-B,\qquad
2nm\le M-D_m-F+B.
$$

Opposite momenta cancel. With nonzero net outgoing momentum $\mathbf k$ replace the daughter's energy by $\sqrt{D_m^2+|\mathbf k|^2}$ and include corresponding field momentum. Binding is a mass defect fixed by the solution, never a free extra energy source. In asymptotically separated free channels set $B=0$. A local split of gravitational energy has no invariant universal meaning. At $M=10,D_m=3,F=1,B=0.2,m=1$ the first three multiplicities fit and the fourth fails. At fixed enclosed energy and areal radius, $2M/R$ is unchanged. Pair production could change pressure, radial momentum and subsequent concentration. It cannot multiply the gravitational source by counting the original field again.

### Null matter and dust [B3]

Define $1-2m_{\rm MS}/R=\nabla_aR\nabla^a R$. In advanced Vaidya coordinates the future radial derivatives of $R$ can be chosen as $((1-C)/2,-1)$ where $C=2m_{\rm MS}/R$. In retarded coordinates they are $(1,-(1-C)/2)$. Multiply each by $2/R$ for the expansions. For positive-energy null matter $dm/dv\ge0$ for infall and $dm/du\le0$ for outflow. At $C>1$ the first chart describes future trapping, the second past trapping. The latter is not a trajectory escaping a future trapped region. An event horizon depends on the global future.

Take equal total mass 1 on thin spherical null shells at $R=4$ with flat interiors. The ingoing shell can cross $R=2$ while an otherwise isolated outgoing one expands with decreasing exterior compactness. In the static exterior radial null geodesics obey $\dot R^2=E_\infty^2$. No external mirror appears. For nonradial null rays the additional barrier $L_z^2(1-2M/R)/R^2$ peaks at $3M$. An outward ray below the peak can turn if the impact parameter exceeds $3\sqrt3 M$ and it starts in the inner allowed region. Radial and sufficiently small impact parameters still escape outside $2M$. For waves the transmission question is a greybody problem.

**Genuine recollapse control.** The dust junction equation on the ordinary branch is
$$
\sqrt{1+\dot R^2}-\sqrt{1-2M/R+\dot R^2}=\mu_s/R,\qquad
M=\mu_s\sqrt{1+\dot R^2}-\mu_s^2/(2R).
$$
Here $\mu_s$ is shell proper mass. An initially expanding bound shell with $M<\mu_s$, allowed outside the horizon on this branch, turns at $R_t=\mu_s^2/[2(\mu_s-M)]$. The acceleration from the first integral is negative there by continuation. At $M=1,R=3,\mu_s=1.15$ the outward speed in proper time is 0.35526 and $R_t=4.40833$. With $\mu_s=0.9$ the speed is 0.76838 and there is no turn. A sufficiently cold bound particle shell can return. The production process that prepares it is an additional input. Classical continued collapse supplies no bounce.

### Exact dynamical scalar stress test [B4]

For the Roberts solution in the normalization $R_{ab}=2\partial_a\varphi\partial_b\varphi$, take $v>0$, $p>0$, $u<\min(0,(1-p)v)$,
$$
ds^2=-du\,dv+r^2d\Omega^2,\quad 4r^2=[(1-p)v-u][(1+p)v-u],\quad
\varphi=\tfrac12\ln\frac{(1-p)v-u}{(1+p)v-u}.
$$
Differentiation gives
$$
m=-p^2uv/(8r),\quad \theta_v=[(1-p^2)v-u]/(2r^2),\quad
\theta_u=(u-v)/(2r^2),\qquad 1-2m/r=-r^2\theta_u\theta_v.
$$
The regular trapped strip $(1-p^2)v<u<(1-p)v$ exists exactly for $p>1$. On its marginal boundary $m=p\sqrt{p^2-1}\,v/4$. At $p=1$ the would-be boundary is singular. For $p<1$ mass tends to zero as $u\to0^-$ at fixed $v$ and a flat continuation is possible. Tests compare both signs at $p=1.2$ and a subcritical example. This self-similar region has no finite isolated total mass without appropriate matching. The exponent at fixed $v$ is not the generic numerical Choptuik exponent. The threshold is in initial data and the equations rescale with $u,v$. It cannot select an absolute upper stable mass.

## Causal semiclassical bookkeeping [G1–G5, B5]

In a specified collapse in-state (regular short-distance Hadamard behavior, no incoming particles at past null infinity, late Unruh limit), the required equation has the schematic form
$$
G_{ab}+\Lambda g_{ab}+\sum_i c_i H^{(i)}_{ab}
=8\pi G(T^{\rm classical}_{ab}+\langle T_{ab}\rangle^{\rm ren}_{\rm in}).
$$
Use a closed-time-path expectation and covariant point splitting with local Hadamard subtraction, conserved counterterms and fixed renormalization conditions. The $H^{(i)}$ are local curvature variations. Retarded response and stress fluctuations must be controlled. An in-out vacuum exponent supplies no such tensor. In a quasistationary spherical exterior the outward luminosity is $-\lim_{r\to\infty}4\pi r^2\langle T^r{}_t\rangle$ at fixed retarded time for massless flux. Positive escaping flux lowers Bondi mass. Massive escape must also be assessed at timelike infinity. At finite radius subtract returning flux once. In collapse the negative Killing-energy flux at the horizon is not a second freely collectible positive-energy particle outside. Adding a local pair count to the Hawking flux without a common stress calculation risks double counting.

These are controlled limits and a specification of the missing calculation. No coupled 4D quantum discharge and collapse solution is claimed. A consistent test needs one state, a production stress tensor and its induced metric with resolved outgoing and ingoing data. The classical examples determine which *prepared* products could return. They do not prove that Hawking emission prepares such data.
