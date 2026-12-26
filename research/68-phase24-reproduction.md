# Phase 24 · Four-dimensional backreaction, partial replication and failure report

[Issue 5](https://github.com/artkashin/hawking-upper-limit/issues/5) · [Kickoff](67-4d-backreaction-kickoff.md) · [Run record](../results/phase24/README.md) · [Code](../experiments/phase24) · [Numerical checks](../results/phase24/checks.json)

**Decision.** The frozen spin-two threshold, shell normalization and early nonlinear collapse pass independent checks. The late minimum and luminosity at the first zero remain unreplicated. A finite extraction of the charge fails to establish the required accuracy, and the long characteristic integrations encounter severe coordinate amplification. No stable interval follows. An early generator that temporarily becomes trapped and then expands has the opposite sign ordering to a ray re-trapped at the proposed minimum.

## Evidence and scope

I used the [v1 manuscript](https://arxiv.org/html/2612.39598v1) and [source archive](https://arxiv.org/src/2612.39598v1), including the numerical details in V and Appendix A. The archive has TeX, bibliography/style, metadata and figure PDFs. No evolution code, field arrays or data link was found there. Public GitHub repository searches for `2612.39598` and `Lowe Thorlacius evaporation` returned zero matches. The Zenodo records query returned HTTP 403. This search cannot establish that no other distribution exists. No author contact was made.

The [earlier calculation](https://arxiv.org/html/2605.00780) used a single Riegert scalar and chose positive b by hand. Its expanding horizon and spacelike singular behavior are motivation. The new state, spin-two pole, two fields, flux calibration and asymptotic charge matter to the comparison. One cannot import its late evolution as initial data.

The [reference inputs](../experiments/phase24/inputs.csv) transcribe V and Tables 1, 2 and 7. These columns are targets except for M and the rounded shell profile used in the production runs. The separate shooting calculation ignores that profile amplitude.

| M | Source U₀ | Source L at U₀ | Direct E zero | max abs(E−m) | fitted T minimum | fitted r minimum |
|---|---:|---:|---:|---:|---:|---:|
|10|46322.05|0.006286|46334.16|0.077|35540|14.1195|
|12|82552.75|0.006295|82563.54|0.068|71658|14.1178|
|14|133287.58|0.006317|133296.98|0.060|122285|14.1173|

**Digitization only.** Inverting tick positions on the three vector paths in horizon.pdf gives minimum plotted vertices 14.12077, 14.11722, 14.10496. The last differs by 0.01234 from the fitted value. The authors fit quadratics over ±1000 in w around 39200, 79150 and 135100, smoothing oscillations. Path simplification, sparse sampling and this fit are distinct effects. The log-scale flux.pdf path for M=14 ends at 0.00631699 at m=0. The other masses are plotted as samples short of the endpoint. No field or luminosity was fitted to these paths.

## Derivation and independent implementation

Use the signature and curvature convention of Eq. 1. Its non-Einstein terms are
\[
 (c-2b/3)R_4^2/(192\pi^2)-bK[\Phi]-K[\chi]
 +\Phi[a C^2+b(E_4-2\Box_4R_4/3)]/(8\pi)+f\chi C^2.
\]
Here K is half the squared wave operator plus the contraction of
\(R_4g^{ab}/3-R^{ab}\) with the gradient pair. Integration by parts gives
\(b\Delta_4\Phi=[a C^2+b(E_4-2\Box_4R_4/3)]/(8\pi)\),
\(\Delta_4\chi=f C^2\), with
\(\Delta_4=\Box^2+2\nabla_a[(R^{ab}-Rg^{ab}/3)\nabla_b]\).
The Einstein trace is \(-2\pi R_4=a C^2+b E_4-c\Box R_4\).
Eliminating χ with specified homogeneous data adds the conformally invariant
\(f^2 C^2\Delta_4^{-1} C^2/2\) in the bulk. It changes radiation without fixing further invariant corrections.

Use w=M(v−1), h=ρ−log(M)/2, X=(r,h,Φ−Φ₀,χ−χ₀). Write p,z for these last two entries locally. In the product metric after factoring out r² define
\[
 g=r^2e^{-2h},\quad Bx=-4g x_{uw},\quad
 [x,y]=-2g(x_u y_w+x_w y_u),\quad
 S=B\log r=Br/r-[r,r]/r^2,\quad
 \eta=2-2(Bh-S),\quad A=1-\eta/6.
\]
The product Weyl square is η²/3, its Euler density is 4(η−2) and the original scalar curvature is (η−6Br/r)/r². Integrating out angles, discarding the constant Euler term and integrating by parts as in IV A gives the following density I before multiplication by the measure, with D=D₀+ap+8πfz, λ=(b,1), ψ=(p,z), κ=(c−2b/3)/(12π).
\[
 I=r^2\eta+6[r,r]-16\pi\sum_i\lambda_i((B\psi_i)^2/2+A[\psi_i,\psi_i])
 +\kappa(\eta-6Br/r)^2+2D\eta^2/3
 +2b[(4p-2Bp/3)(\eta-2)+4(Bp)S+8A[p,\log r]].
\]
This specifies every coefficient of the PDE. For L=I/g up to a constant, two integrations by parts on the mixed variation yield four equations
\[
 0=L_{X^i}-D_u L_{X^i_u}-D_w L_{X^i_w}+D_uD_w L_{X^i_{uw}}.
\]
Total derivatives advance derivative indices by one. The coefficient of \(X^j_{uuww}\) is \(L_{X^i_{uw}X^j_{uw}}\). [generate.py](../experiments/phase24/generate.py) emits that matrix and the negated remainder with the highest derivatives set to zero. The [solver](../experiments/phase24/evolve.cpp) solves by pivoted elimination at all nine Gauss nodes. All fields interact at each stage. The generated equations contain no prescribed mass history.

**Constraints.** Vary the inverse radial metric before fixing null gauge. Put Y=∂I/∂η holding contractions and boxes fixed. For σ=log r treat Bσ as a separate slot until after variation. Set Kᵢ=∂I/∂BXᵢ for Xᵢ=(r,p,z,σ). Then for t=u or w in the smooth vacuum region
\[
 0=-Y_{tt}+2(h_t-\sigma_t)Y_t+6r_t^2
 -16\pi A(bp_t^2+z_t^2)+16bA p_t\sigma_t
 -\sum_i (K_i)_t(X_i)_t.
\]
The curvature variation supplies the covariant Hessian, and integrating the variation of each box once gives the last term. In particular with J=κ(η−6Br/r) the four slots are
\((-12J/r,-16\pi b Bp-4b(\eta-2)/3+8bS,-16\pi Bz,8bBp)\).
These two constraints are independent diagnostics of the gauge-fixed evolution.

On w=0 set r=Q−u/2, r_w=1/2, h=p=z=0, their w derivatives zero and mixed derivatives zero. The Weyl impulse is in η_w, whose jump is 6M/ℓ² with ℓ²=−4D₀. A direct Schwarzschild junction would jump η itself and insert a double layer. On u=0 use constant scalar modes and zero transverse scalar derivatives, h=0 and R₄=0. With Z²=2Qw/ℓ², the prescribed Weyl mass is W=M(1−Z²K₂(Z)/2+pₛZ⁴ exp(−Z)). The ww constraint and two curvature definitions reduce to
\[
 H r''=2\ell^2 W'',\quad H=r^2+2\ell^2 W/r,\quad
 P'=-W/(2r^2),\quad (h_u)'=(W/r-1/4-Pr')/r^2
\]
for w>0, P=r_u. At the corner the W' jump cancels the dust impulse, leaving r' continuous. These transport equations supply the third derivatives on the initial edge. [shell.py](../experiments/phase24/shell.py) separately integrates r'−2ℓ²W'/H in Z, removing the logarithmic second derivative from the shooting problem. It zeros (mMS−M)/r at Z=50.

## Independent numerical checks

| M | shot 10⁵pₛ | asymptotic r' | chosen u | first w crossing | last halving shift | r there |
|---|---:|---:|---:|---:|---:|---:|
|10|−3.1251132|0.4528555423|408|76.204703|0.001020|11.75916|
|12|−2.2141112|0.4527117491|478|67.629981|0.009494|18.87006|
|14|−1.6472476|0.4526238707|550|84.662360|0.021351|25.17783|

The shell clock agrees within 5×10⁻⁷ and 10⁵pₛ within 6×10⁻⁵ of V A. The selected early rays are new diagnostics. Their radii need not exceed the later fitted minimum on another portion of the marginal tube. Use steps 2, 1, 0.5 and additionally 0.25 for M=10, grading the first four w units by a fourth power. Cubic root interpolation and direct sign brackets are both recorded. Successive shifts decrease by factors about 15.6–15.9, consistent with fourth order here. These are differences between meshes, without a rigorous error bound. At step 0.5 the largest sampled normalized ww residual is 5.14×10⁻⁵ and uu is 4.69×10⁻⁴. The latter does not improve with refinement on the fixed Δu=2 output grid. Each residual divides the absolute sum by the sum of absolute contributions. The check uses spline derivatives inside the rectangular block u_ray−24 through u_ray−2 and 10≤w≤100, trimming four samples on each side. It says nothing about the unresolved singular interior.

![Early collapse and finite extraction](../results/phase24/diagnostics.png)

### Stability and sensitivity

At constant scalar background a shift changes the finite Weyl-squared coupling D₀/(8π). At fixed D₀ the complementary shift is topological in the bulk. The flat trace mass squared is 2π/c. For transverse traceless modes the operator is □(1+4D₀□), with inverse 1/x−1/(x−μ²), μ²=−1/(4D₀). Thus D₀<0 removes a flat tachyon but retains the opposite residue. At D=0 the fourth-order system degenerates. The second pole occurs where the higher derivative term competes with the Einstein term. Retaining it nonperturbatively extrapolates the truncation. Small curvature alone does not bound omitted derivative or invariant terms, particularly at an impulsive front.

For the frozen Ricci-flat sector ΔL(ΔL+μ²)h=0, [modes.py](../experiments/phase24/modes.py) shoots the monopole master equation of [Brito, Cardoso & Pani, Eq. 30](https://arxiv.org/pdf/1304.6725). In horizon units p=μrH, imaginary frequency iγ, initialize (field, tortoise derivative)=(1,γ) at 1+ε. Match the decaying logarithmic derivative −√(p²+γ²) at the outer endpoint. For (ε,R)=(10⁻⁵,15),(10⁻⁷,25),(10⁻⁹,35) the static roots are 0.87613341, 0.87616013, 0.87616040. This agrees with 0.87616 within 5×10⁻⁷ on the last grid. At p=0.8 the growing root γ=0.02244089 confirms growth **below** threshold. Five positive-sign shooting residuals for p=0.95 and γ from 0 to 0.2 are a limited scan. The sourced coupled state on Schwarzschild is not constant.

With D₀=−60, Mcrit=p_c√(−D₀)≈6.78671. The Appendix A leading correction +0.502 gives r≈14.0754 by substitution only. Changing Φ₀ to −180 or −300 at χ₀=0 moves the threshold to 5.87746 or 7.58777. The scale is tunable. The stationary coefficient
\(A_H=4\pi[2f^2+(a+b)^2/(32\pi^2 b)]\)
gives L=A_H/m² with A_H=1/(48π), so L at m=10,12,14 is 6.63146, 4.60518, 3.38340 times 10⁻⁵. Setting f=0 reverses the sign. This is a fixed-background normalization check.

One-at-a-time nonlinear probes at step 1 use a=.27 (holding Φ₀ fixed), b=−.09, c=12, f=0, the two state shifts, pₛ=0 and Q/M=25 with pₛ=0. The baseline u=408 crossing at 76.22192 moves to 76.20552, 76.22195 and 76.34949 under the b,c,f changes respectively. The c shift is smaller than the discretization shift. At the larger Q the ray label is shifted by 80 to preserve shell radius. These runs keep the rounded baseline pₛ unless specified, without retuning the far charge. A missing crossing in a truncated or failed run is inconclusive. The scan does not establish robustness of the nonlinear minimum or sample arbitrary incoming excitations.

## Ray classification

For radial u constant, dλ/dw=exp(2h) up to a constant by the null geodesic equation. The expansions in separately affine gauges are 2 exp(−2h) times r_w/r and r_u/r. The areal mass is r/2 on a marginal sphere. In a regular patch assume r>0, r_u<0 and r_uw<0. At r_w=0 differentiation yields h_H′=−r_ww/r_uw for u=h_H(w), and r_H′=r_u h_H′. Thus the contraction is timelike and the expansion spacelike. By integrating r_uw across u, r_w has the sign of h_H(w)−u. A strict local maximum of h_H allows two flanking points below a common level u lying below its peak. Along this ray the sampled signs are −,+,−. Continuity supplies at least two zeros, with uniqueness on strictly monotone flanks. A fitted minimum alone cannot certify these hypotheses.

[Lean](../formal/Phase24.lean) checks the order argument from strict decrease across rays, marginality, future sign, level inequalities and an intermediate-value hypothesis. It leaves calculus and field regularity external. The three other declarations treat a monotone curve, a ray above a parabolic maximum, and two continuations of identical data with opposite later signs. [Axiom output](../results/phase24/lean.txt) records no axioms for doubleCross, only propext and/or Quot.sound for the examples. No physical premise was added as a global axiom.

In the nonlinear data the three early rays go + to −. In M=10 adaptive runs ending at w=1800, 15 sampled rows at nominal step 1 and 27 at step 2 show +,−,+. Counts depend on mesh placement. On fine row 2823 the two adjacent-sample brackets are [960,961] and [1017,1018]. Both r_u and r_uw are negative at the left ends. It reaches r=164.165 at the outer edge. The highest sampled crossing radii are 19.93550 and 19.93343 (source early maximum about 19.94). This agreement concerns a transient. The two grids do not select identical generators. These signs have no interval error certification. Stored positive r, finite h and affine integrals check coordinate regularity only where sampled.

The release is local. No verified −,+,− late sequence, repeated cycle, future-complete generator, escape to null infinity, global event horizon, or permanently localized quantum follows. The proposed late turn would give re-trapping *if* the geometric assumptions hold there. A wave packet can scatter and has no unique identification with one of these rays.

## Energy ledger and reproducibility blocker

Define F=−4 exp(−2h) r_u r_w, mMS=r(1−F)/2 and dU/du=lim exp(2h)/(2r_w). With ψᵢ=zᵢ+sᵢ/r+…, pᵢ=dzᵢ/dU, j=−8bpΦ/3 and Λ=8π(b,1), IV gives F∞=1−j′. Thus mMS=rj′/2+B+… can diverge. The charge and luminosity in that prescription are
\[
 E=B-j/2-jj'/4+\sum\Lambda_i(p_i's_i-5p_i s_i')/3,\qquad
 L=3(j')^2/4+\sum\Lambda_i(p_i^2+2p_i's_i').
\]
Moving the finite boundary term C=αΣΛᵢpᵢsᵢ′ into E changes L by −C′. Compare E+C with m=M−∫(L−C′)dU, assuming zero initial correction. The mixed term and negative b prevent a positivity inference. A minimum of rH fixes neither this charge nor an invariant spectral gap.

**Failed finite extraction.** I interpolated three independent M=10 outer endpoints to common u, extrapolated the time conversion, F and scalar fields in 1/r, differentiated with splines and integrated by trapezoids. This uses approximate asymptotics instead of the paper's separate compactified evolution. The early charge test does not converge to the accuracy needed even for the small transient signal.

| endpoints in w | max abs(E−m), step 1 | refined step 0.5 | refined L at u=395 |
|---|---:|---:|---:|
|500,1000|0.0003172|0.0003859|−0.0000052775|
|1000,2000|0.0005477|0.0006158|−0.0000051604|
|all three|0.0007337|0.0008012|−0.0000050855|

The refined quadratic estimate at U≈566.65 is m=10.000479, E=10.001280. Their discrepancy exceeds the inferred net energy change. The F∞ relation misses by up to 6.87×10⁻⁶. α=−1,0,1 moves the flux estimate from −7.15 to −5.09 to −3.02 times 10⁻⁶. This early sign cannot be interpreted as a reliable prediction of the paper's late flux. Integrating a prescribed Hawking law would not test this balance.

**Failure of long evolution.** The following diagnostics localize the problem to this implementation. They provide no evidence against existence of the authors' solution.

1. With nominal Δw=10, the unrefined front gives mMS=111.22 at w=40000. Steps 5 and 2 give 12.5753 and 9.97680. I terminated the two latter unrefined attempts after finding the biased initial data. Resolving the front through w=100 with step 0.25 gives 9.999977 across all four outer spacings ([front.csv](../results/phase24/front.csv)). Step 10 still fails the fixed-point iteration at u=0, w=100, after 30 iterations. Steps 5 and 2 reached w=40000 in the early exterior. Interpolating each terminal mMS at u=395 gives 9.88231 and 9.88120. Their difference 0.00111 is larger than the inferred change in integrated charge. These masses contain the radius-dependent term. Reaching large w there does not follow the evaporating horizon.
2. On the step-1 adaptive grid ending at w=2000 the last increment 2.82×10⁻¹⁴ cannot advance u≈406.503 in binary64. Scaling the update test also reaches this limit at w=1800. Allowing separate increments extends the calculation to w=3000 at step 2, reaching |r_u|≈1.62×10³⁰ and Δu≈3.70×10⁻³¹ inside the hole. Step 4 fails a stage near w=2996. No late crossing can be identified by rounded u. The mode requiring these small increments is distinct from the static threshold test.
3. At w=3000 the closest stored terminal sample to r_w=0 at step 2 already has h≈33.97. Continuing this growth linearly would put exp(4h) outside binary64 before w=16000. This is a conditioning estimate, not an observed singularity or a proof that growth persists. The [gauge test](../results/phase24/gauge.csv) demonstrates the actual range failure separately. On a fixed off-shell jet replace u by u/s and h by h+H with s=exp(2H). Each u derivative gains a factor s, so the four outputs divided by s² should be unchanged. Relative errors stay below 1.4×10⁻¹⁴ through H=175 but the solver returns nonfinite results at H=180 and 200. This is a coordinate limitation of the unscaled implementation. A production run needs a rescaled or re-gauged evolution with independent constraint monitoring there, and an outer boundary implementation validated against the charge. The paper describes cell rescaling and a compactified outer grid, without supplying the implementation in the archive.

There is consequently no independent tolerance on the three late minima, U₀, L(U₀), charge zeros or late-time stability. The reported luminosity stays positive at its first integrated zero. A direct junction to constant fields fails because the two scalar fields vary along the matching characteristic. The finite-duration examples require extra matter violating the null energy condition. Continued evolution without that source gives negative remaining energy in the default prescription, with late sign sensitive to surface terms. The proposed null thunderbolt requires continued scaling and the additional limiting condition on the characteristic in VII. A finite search for similarity modes under restricted boundary conditions cannot exclude other modes.

## Implications

[Phase 21](60-self-gravitating-hawking-rays.md) excluded the required return under a particular RST constraint. [Phase 22](62-hawking-counterstreams.md) distinguished real infall from stationary outgoing radiation with negative near-horizon ingoing stress. [Phase 23](64-stochastic-trapping.md) and its [escape control](65-noise-and-escape.md) distinguish covariance, sample paths and open scattering channels. None fixes the nonlinear source here. The present transient tests one spherical mean geometry. A decreasing area, a vanishing net flux, or a finite period of trapping does not determine inclusive transition probabilities.

The [Phase 14 obstruction](38-continuous-sector-assessment.md) requires explicit common channels, analyticity and positive weights. Continuous spectral support by itself provides no compact localized states. Neither the frozen monopole nor this spherical calculation tests all nonspherical perturbations, gapless radiation, tunneling or other mass-decreasing channels. An exact stable sector would require exclusion of every admissible transition at every mass in it. The evidence supports no such conclusion.
