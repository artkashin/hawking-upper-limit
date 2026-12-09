# Experiment methods and results

Run from the root as described in README. Output tables store dimensionless variables or SI units in their headers. Thirteen automated tests cover analytic identities, packet quadrature, branch roots, scaling, dimensional analysis, and negative controls. The generated dimension report covers ten expressions.

| Output | Method | Interpretation |
|---|---|---|
| 01_scales.csv | Schwarzschild scaling over 0.1 to 10,000 Planck masses. | At mu=0.5, r_s=ell_P, tau_H=2 t_P, K_H ell_P⁴=12. Temperature is formally T_P/(4 pi). This is a scale comparison, not a physical threshold. |
| 02_bogoliubov.csv | Exponential-map regulated Mellin transform; unit test computes the ratio independently using complex Gamma. | Ratio is positive for finite positive omega/kappa. Log representation preserves strongly suppressed cases. |
| 03_precursors.csv | Trace log incoming precursor frequency vs u; also evaluate p'=(epsilon+exp(-kappa u))/(1+exp(-kappa u)) for 0<epsilon<1. | Every fixed positive omega crosses an imposed finite maximum at late times if exponential peeling persists. The smooth positive slope approaches epsilon for the toy horizonless map, leaving an intermediate near-exponential window and ending exponential tracing without a permanent horizon. |
| 04_soft_photons.csv and 04_shell_weight.csv | Low-frequency number proxy z^4 n(4 pi z). Energy-constrained formal spherical emission weight for f=E/(Mc²) in (0,1), log weight = -4 pi mu² f(2-f). | Positive support arbitrarily near zero frequency; cubic falloff for photons. Imposing the kinematic shell domain does not shut off its interior. Weight lacks prefactors and a horizonless final-state calculation. |
| 05_bounded_roots.csv | Solve w=F(p)-bp with F(p)=tanh(p), 0<b<1. Its positive branch maximum occurs at p*=arcosh(1/sqrt(b)); below that maximum there are two positive roots and one negative root on this signed branch. | Bounded comoving frequency leaves low-frequency branches; the high-frequency edge of this branch is a kinematic restriction only. A negative comoving-frequency branch is not evidence by itself of particle production. |
| 05_dispersion_residue.csv | For v=-1+kappa x, invert x(p)=[w+p-F(p)]/(kappa p). Evaluate the contour residue for F=p, tanh(p), and p sqrt(1+p²) with UV-normalized variables. | The local eikonal has logarithmic term (w/kappa) log p regardless of the analytic dispersion corrections at zero. This preserves the local analytic-continuation ingredient of Hawking mixing; regular state, extended near-linear region, propagating branches, and global matching determine actual amplitudes [R7-R9]. |
| 06_shell_expansions.csv and 06_mass_loss_proxy.csv | Compare EF null expansions at equal C and evolve the quasi-static mass law. | Compactness does not distinguish future trapping and anti-trapping alone. The evaporation proxy contains no dynamically generated zero; it is followed only on its positive branch and its late values are formal. |
| 07_rate_gates.csv and 07_precursor_packet_gate.csv | Compare multipliers 1, exp(-q²), and step(q<1). For a narrow rectangular out band, approximate beta packet weight in log incoming frequency by a normalized sinc² profile. Its cumulative below the cap is F(x)=1/2+[Si(2x)-sin²(x)/x]/pi, x=bandwidth/(2 kappa) log(Omega_cap/Omega_center). | At the cap crossing the packet retains half its modeled norm; at x=-40 it still has positive weight. A changing cap or broad band would change this shape. It illustrates the role of packet tails and is not a reproduction of Ho–Kawai's EFT. The exact all-frequency zero for q>=1 comes solely from the assumed hard multiplier. |

The PNG summarizes the ray traced precursor, soft tail, null-expansion signs, and standard/soft/hard gates. Its log-weight plot floors values at -25 for readability; the CSV distinguishes finite logs and negative infinity. Only analytic support or an explicit rule establishes exact zeros.

| Category | Models in this repository |
|---|---|
| Unmodified Hawking | Stationary exponential map plus photon soft greybody proxy |
| Modified radiation | Horizonless finite peeling profile; dispersive local kinematics identify candidate channels, with actual nonthermal spectra in published scattering calculations |
| Suppressed radiation | Smooth multiplier, greybody soft tail, and narrow packet after precursor-cap crossing |
| Strict prohibition | Model-imposed hard gate and individual excluded kinematic branches only. No derived mechanism-wide prohibition |
