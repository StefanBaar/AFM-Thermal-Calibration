# Conventional Sader calibration and parameter sensitivity

## 1. Physical principle

The conventional rectangular-beam Sader method (1999) uses the viscous drag on the first flexural mode of a cantilever in a surrounding fluid to infer its static flexural spring constant. Unlike thermal-amplitude calibration, it does not need absolute detector displacement gain or a contact-derived InvOLS. Unlike GCI, it does not need a probe-specific empirical reference coefficient. A passive thermal spectrum or an independently measured mechanical frequency response can provide the resonance parameters. This application uses the same first-mode SHO fit for all three methods.

For a slender, thin rectangular beam, the complex distributed hydrodynamic load is proportional to $\pi\rho b^2\omega^2\Gamma(\omega)/4$ per unit length, with $\Gamma=\Gamma_r+i\Gamma_i$. The real component accounts for fluid inertia and the imaginary component for viscous dissipation. Approximating the modal response near resonance by a weakly damped oscillator gives the modal damping $c_1\simeq M_e(\pi/4)\rho L b^2\omega_R\Gamma_i$, with the effective-mass factor $M_e\simeq0.243$ for the static stiffness convention of the fundamental flexural mode. Using $k\simeq Qc_1\omega_R$ yields the published calibration formula:

$$k_S=0.1906\rho Lb^2 Q\omega_R^2\Gamma_i(\mathrm{Re}),\qquad \omega_R=2\pi f_R,$$

$$\mathrm{Re}=\frac{\rho\omega_R b^2}{4\eta}.$$

This derivation is a near-resonance weak-damping approximation, not a general identity for an arbitrary fluid-loaded oscillator. Here we substitute the fitted SHO parameter $f_0$ for $f_R$, following the SHO-based procedure used by Sumbul et al. (2020). This is the fluid-loaded oscillator frequency parameter, not the vacuum resonance and not the raw PSD maximum. For low Q the interpretation is model-dependent. See the original 1999 article for the static stiffness convention and [Sader 1998, section III.D](https://doi.org/10.1063/1.368002) for the small-dissipation approximation.

| Symbol | Meaning | Input / internal unit |
|---|---|---|
| $L$ | Free cantilever length, clamp to free end | µm / m |
| $b$ | Beam width (not thickness) | µm / m |
| $\rho$ | Fluid mass density | kg/m³ |
| $\eta$ | Dynamic viscosity (not kinematic viscosity) | mPa·s / Pa·s |
| $f_R\simeq f_0$ | First flexural resonance parameter from SHO fit | Hz |
| $Q$ | Fitted quality factor | dimensionless |
| $\omega_R$ | Angular resonance frequency | rad/s |
| Re | Oscillatory Reynolds number | dimensionless |
| $\Gamma_r,\Gamma_i$ | Fluid inertia/dissipation components | dimensionless |
| $k_S$ | Conventional Sader static stiffness estimate | N/m |

Neither thickness, beam density nor Young's modulus enters this equation directly. Geometry must nevertheless satisfy the thin, slender rectangular approximation. Measure dimensions using a calibrated image rather than adjusting them to reproduce nominal k. Use actual fluid properties at the measurement temperature; the water preset is not a measured property of PBS. Air preset assumes about 1 atm at 25 °C. No fluid temperature correction is performed automatically.

## 2. Hydrodynamic function choices

**Sader 1998 rectangular (default).** Equations (18), (20)–(22) of the original article define the circular cross-section solution and a complex rational correction for a thin rectangular cross section:

$$z=\sqrt{i\mathrm{Re}},\quad \Gamma_{\mathrm{circ}}=1+\frac{4iK_1(-iz)}{zK_0(-iz)},\quad \Gamma_{\mathrm{rect}}=\Omega(\tau)\Gamma_{\mathrm{circ}},\quad \tau=\log_{10}\mathrm{Re}.$$

$K_0$ and $K_1$ are modified Bessel functions of the second kind. $\Omega=\Omega_r+i\Omega_i$ uses the rational polynomial coefficients in Eqs. 21a and 21b, implemented explicitly in `sader.py`. SciPy's exponentially scaled Bessel functions avoid unnecessary underflow; their common scaling cancels in the ratio. The source reports its rectangular-function interpolation accuracy within 0.1% for $10^{-6}\le\mathrm{Re}\le10^4$ relative to its numerical hydrodynamic solution. That is not a stiffness accuracy claim for a real finite beam.

**Maali 2005 approximation.** For the same thin rectangular cross-section model, the dissipative term can be approximated by

$$\Gamma_i\simeq3.8018(2\mathrm{Re})^{-1/2}+2.7364(2\mathrm{Re})^{-1}.$$

This follows from the viscous penetration length $\delta=\sqrt{2\eta/(\rho\omega_R)}$, so $\delta/b=1/\sqrt{2\mathrm{Re}}$. The app flags extrapolation outside Re = 1–1000 as a conservative working interval for this approximation. The two choices are not separate physical calibration methods. Both use the conventional Sader stiffness equation, differing only in calculation of $\Gamma_i$.

Changing geometry, fluid, or hydrodynamic function changes the stiffness calculation but does **not** change the green SHO curve, f₀ or Q. A full frequency-dependent hydrodynamic spectral fit (Sader–Bellon) is not implemented.

## 3. Parameter sensitivity and uncertainty

Let $g=d\ln\Gamma_i/d\ln\mathrm{Re}$ at the current inputs. Since $\mathrm{Re}\propto\rho f_0 b^2/\eta$, logarithmic differentiation gives

$$d\ln k_S=d\ln L+d\ln Q+(2+g)d\ln f_0+(2+2g)d\ln b+(1+g)d\ln\rho-g\,d\ln\eta.$$

Consequently width does not have a simple squared sensitivity: changing width also changes the hydrodynamic function. At AC40 liquid Re ≈13.3, the rectangular model gives $g\approx-0.550$. The local relative sensitivities are about 1.45 for f₀, 1 for Q and L, 0.90 for width, 0.45 for density, and 0.55 for viscosity. The sign indicates the direction of a change. Compare thermal $d\ln k_{th}=d\ln C+d\ln T-2d\ln s-d\ln I$ and GCI $d\ln k_{GCI}=d\ln A+d\ln Q+1.3d\ln f_0$.

The sensitivity panel uses exact recalculation for ±p% changes in each parameter (all others held fixed), a selected input sweep and a width/Q joint heatmap. All plots are conditional on the current measured fit and do not alter it. The existing FFT/window button re-fits the PSD and reports the selected methods; this is a separate assessment of fit-setting dependence. Changing f₀ alone in the sensitivity plot is not equivalent to fixing f₀ in the actual fit, since the latter refits Q and area.

![Sensitivity around the AC40 fit](figures/calibration-parameter-sensitivity.png)

*Example: recording 095449 with background 101149, all other inputs held fixed. Equal ±10% scenarios are illustrative, not measured uncertainties. The length and width presets are nominal.*

For a formal uncertainty budget with relative input covariance matrix $\Sigma$ (covariance of logarithmic parameters), the first-order conditional variance is $u^2(\ln k)\simeq \mathbf e^T\Sigma\mathbf e$, where $\mathbf e$ contains the logarithmic derivatives above. Estimate geometry uncertainty from calibrated imaging, fluid properties from composition/temperature, and joint f₀/Q/area uncertainty from repeated records or a fit resampling analysis. Include coefficient uncertainty for GCI. Model bias, optical transfer function and surface-induced damping need separate assessment. Independent parameter sweeps do not provide confidence intervals and should not be interpreted as probabilities.

## 4. AFM6 results and recommended validation

Reanalysis of recording `095449` (10 December 2026) with laser-off `101149` (4 December 2026), raw timestamped DIFF/SUM, 16,384-point Welch PSD, 8–90 kHz fit, Welch likelihood, measured plus white background, 5 dB spike exclusion, automatic frequency. The fit is identical to the previous calibration pipeline. At $f_0=29.5304$ kHz, $Q=1.80117$, $L=38$ µm, $b=16$ µm and water proxy 997.05 kg/m³ / 0.89 mPa·s:

| Method | k (N/m) |
|---|---:|
| Thermal (250 nm/unit, 298 K, C=0.8174, full fitted area) | 0.26856 |
| GCI (AC40 SHO liquid coefficient 87.7 nN·s^1.3/m) | 0.10231 |
| Conventional Sader, rectangular | 0.09602 |
| Conventional Sader, Maali | 0.09628 |

Re = 13.3032, rectangular Γᵢ = 0.83764. The close two hydrodynamic values test numerical approximation choice, not absolute calibration accuracy. Sader/GCI share f₀ and Q, and GCI coefficients were derived from Sader-based references. Their agreement is encouraging, but not independent proof. AC40 has L/b ≈2.38 and low Q ≈1.8: weak-damping and slender-beam assumptions are questionable. The application flags Q < 5 and L/b < 5 as practical diagnostics, not sharp validity boundaries. Sumbul et al. tested 25 AC40s; their liquid conventional-Sader/SHO values had mean 0.107 ± 0.041 N/m (SD) vs air reference mean 0.089 ± 0.017 N/m. These are population statistics, not the uncertainty of this particular cantilever.

Recommended validation: measure the same AC40 in air with sufficiently resolved linewidth, independently measure L and b, repeat in liquid well away from the surface, document temperature/composition, and compare fit-window/FFT sweeps and repeat measurements. For AC160 (nominal preset 160 × 40 µm), absolute amplitude is difficult to resolve; a reliable f₀ and Q remain essential. If no resonance is reliably resolved, no Sader method can recover a trustworthy k. The nominal stiffness is only a comparison value. No AC160 GCI coefficient is supplied; enter an independently validated one if available.

## References

1. Sader, J. E., Chon, J. W. M. & Mulvaney, P. (1999). Calibration of rectangular atomic force microscope cantilevers. *Rev. Sci. Instrum.* 70, 3967–3969. https://doi.org/10.1063/1.1150021
2. Sader, J. E. (1998). Frequency response of cantilever beams immersed in viscous fluids with applications to the atomic force microscope. *J. Appl. Phys.* 84, 64–76. https://doi.org/10.1063/1.368002 — [author-hosted full text, Eqs. 18, 20–22, section III.D](https://ampc.ms.unimelb.edu.au/afm/ref_files/Sader_JAP_1998.pdf).
3. Maali, A. et al. (2005). Hydrodynamics of oscillating atomic force microscopy cantilevers in viscous fluids. *J. Appl. Phys.* 97, 074907. https://doi.org/10.1063/1.1873060
4. Sumbul, F. et al. (2020). One-Step Calibration of AFM in Liquid. *Front. Phys.* 8, 301. https://doi.org/10.3389/fphy.2020.00301 — AC40 comparison, Tables 1–3.
5. Sader, J. E. et al. (2012). Spring constant calibration of atomic force microscope cantilevers of arbitrary shape. *Rev. Sci. Instrum.* 83, 103705. https://doi.org/10.1063/1.4757398
6. [Sader group calibration resources](https://ampc.ms.unimelb.edu.au/afm/reference1.html).
