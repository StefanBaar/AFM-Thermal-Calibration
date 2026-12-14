# AFM cantilever spring-constant calibration (AFM6)

A local Python/Streamlit application and LabVIEW FPGA acquisition program for measuring the fundamental thermal resonance of AFM cantilevers. The application extracts the spring constant by **thermal amplitude** (equipartition), **modified Sader–GCI** (reference coefficient), and **conventional Sader** (dimension-based hydrodynamic calculation). All three methods use the same passive thermal-noise recording; no active oscillation is required.

**Experimental status:** AC40 and AC160 have been tested on AFM6. The AC40 resonance is resolved in liquid, but its thermal-amplitude stiffness is substantially higher than its GCI estimate. The initial AC160 recording is limited by noise and stored-signal resolution; a reliable calibration has not yet been obtained. These are preliminary instrument results, not traceable reference calibrations.

![Measured AC40 spectrum in the web application](docs/figures/web-app-spectrum.png)

*Actual application screenshot from 11 December 2026 (earlier interface revision). Upper panel: measured PSD, scaled dark background, total background and model. Lower panel: background-subtracted PSD, first-mode SHO and shaded integration band. The current interface additionally distinguishes the natural frequency and spectral maximum, identifies narrow interference lines and includes interactive theory panels. The screenshot is retained as an experimental example, not a rendering of the latest UI.*

## 1. Installation and operation

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

On Windows activate with `.venv\Scripts\activate`. Open <http://localhost:8501>. Raw experimental data are not distributed in this repository.

### Sidebar controls

| Control | Purpose |
|---|---|
| Cantilever — laser ON | Upload the time-domain cantilever recording. |
| Detector — laser OFF (optional) | Upload a separate raw detector recording with the laser off. |
| Method | Thermal amplitude, Sader–GCI, conventional Sader, Thermal + GCI or All three. |
| Medium / GCI coefficient | Select the corresponding AC40 reference or a validated custom coefficient. |
| Conventional Sader | AC40 / AC160 / custom geometry, L and b, density and dynamic viscosity, full rectangular or Maali hydrodynamic function. |
| Signal convention / InvOLS | Select the same signal definition used for static sensitivity calibration. InvOLS is needed for thermal stiffness only. |
| Fit lower / upper | Restrict optimization to the first resonance and nearby background. |
| Thermal area / integration limits | Full fitted resonance, measured finite-band area, or measured area with fitted tails. |
| Natural frequency | Automatic fit or manual fixed f₀; the slider refits Q, area and background. |
| Welch FFT samples | Spectral resolution versus averaging; Hann window and 50% overlap are fixed. |
| Background / fitting objective | Optional white and 1/f terms; Welch likelihood, linear or logarithmic PSD fit. |
| Spike threshold / exclusion | Detect narrow lines and optionally remove their bins from fitting. |
| Display / Advanced | Plot range, scale, residuals, temperature, optical correction and fallback sample rate. |

Unzip data archives before uploading. The input is a headerless **time-domain CSV**, not an already calculated PSD. Extensionless files are accepted. Use the four-channel raw format for new measurements. For legacy two-column files, verify the signal convention and sampling frequency before analysis; see Section 5.

### Main window

The result strip gives the selected stiffness estimate(s), f₀, fₘₐₓ and Q. The measured and background-subtracted spectra share frequency coordinates. Blue is measured data, orange is the scaled dark spectrum, grey is the total fitted background, and green is the thermal model (plus background in the upper panel). The green shading indicates the finite integration region; in full-fit mode the reported thermal stiffness includes the entire analytic SHO area, not just the shaded region. Sader-only and GCI-only modes show the fitting band instead. Green dashed and purple dash-dot markers identify f₀ and fₘₐₓ, respectively. The optional residual plot exposes model mismatch. Very high spikes can be clipped by the detail-view axis; the full-height option exposes them.

The spike table compares peaks in laser-ON and laser-OFF spectra. The equation reference and independent theory sliders below the spectra illustrate the SHO shape, peak shift, integration fraction, InvOLS, detector gain and Welch segmentation. These illustrative sliders do **not** change the actual fit. The parameter sensitivity panel compares exact one-at-a-time perturbations, shows an input sweep and a width/Q heatmap; window/FFT sensitivity re-fits the data on request. Export spectrum CSV, spike CSV and calibration JSON using the sidebar. See [User guide](docs/USER_GUIDE.md) for additional details.

## 2. Signal processing and spectral model

### 2.1 Raw detector and sampling

The current acquisition stores `DIFF,SUM,absolute ticks,relative ticks`. Default normalized deflection is

$$D(t)=\frac{2V_{\mathrm{DIFF}}(t)}{V_{\mathrm{SUM}}(t)}.$$

The sum and difference voltages are denoted by $V_{\mathrm{SUM}}$ and $V_{\mathrm{DIFF}}$. The ratio is dimensionless; InvOLS is then in nm per normalized signal unit (often informally labelled nm/V). Raw DIFF and other ratio conventions are also supported. Do not apply an InvOLS from another signal convention.

With the 40 MHz FPGA clock, successive unsigned 32-bit tick differences are computed modulo $2^{32}$:

$$f_s=\frac{40\times10^6}{\overline{\Delta n}},\qquad \Delta t=1/f_s.$$

For 42 ticks the actual sample rate is 952,380.952 Hz, with a Nyquist frequency of 476,190.476 Hz. Python rejects nonuniform timestamps. For two-column legacy files the fallback rate must be verified independently. Timing of the acquisition loop is not direct proof of ADC aperture timing, analog bandwidth or anti-alias filtering.

### 2.2 Welch power spectral density

Welch's method [1] divides the signal into $M$ overlapping segments of $N$ samples, removes each segment mean and applies a Hann window $w_n$. The one-sided PSD is

$$P_D(f_j)=\frac{c_j}{M f_s\sum_n w_n^2}\sum_{m=1}^{M}\left|\sum_{n=0}^{N-1}w_n(D_{m,n}-\bar D_m)e^{-2\pi i jn/N}\right|^2.$$

Here $c_j=2$ for interior positive frequencies and 1 for DC and Nyquist (when present); $f_j=jf_s/N$. PSD units are signal²/Hz; integrating over frequency returns variance in signal². The grid spacing is $\Delta f=f_s/N$. For 524,288 samples and 16,384-point segments with 50% overlap, $\Delta f=58.13$ Hz and $M=63$ (not 63 fully independent averages). Increasing $N$ improves frequency resolution but decreases averaging. Integrated thermal power should be reasonably stable when a resonance is resolved; large changes indicate sensitivity to model, background, interference or resolution.

### 2.3 Background and interference

For a laser-off file, SUM approaches zero. The code uses raw dark DIFF instead of dividing by dark SUM. It estimates the normalized electronic contribution using the laser-ON mean SUM, $g=2/\overline{V}_{\mathrm{SUM,on}}$ for the default convention (or $g=1$ for raw DIFF):

$$B(f)=g^2P_{\mathrm{off}}(f)+B_0+B_1 f_{\mathrm{ref}}/f,\qquad P_{\mathrm{clean}}=P_D-B.$$

$B_0$ is an optional constant PSD floor and $B_1$ an optional inverse-frequency contribution referenced to the median fitted frequency $f_{\mathrm{ref}}$; the implementation floors the frequency in this term at the first nonzero bin. Without a dark file the measured term is absent and a white floor is fitted. This is an approximation: dark DIFF does not capture illumination-dependent noise, ratio-induced SUM noise or all correlations between channels. Background recordings should use the same electronics, gain and acquisition settings and be taken close in time.

Narrow interference lines are detected relative to a 4 kHz local median, with a default 5 dB threshold, a narrow half-prominence width and a three-bin matching tolerance. Matches suggest a common source; unmatched peaks are not proof that the laser causes them. Exclusion leaves the measured PSD unchanged. For direct integration only, excluded bins are replaced by the fitted thermal continuum. Negative background-subtracted bins are not clipped; clipping would bias the area upward.

### 2.4 Simple harmonic oscillator (SHO)

The implemented model follows the damped harmonic oscillator description used in thermal AFM calibration [2,3,6]. For a mode coordinate $x$ with effective mass $m$, viscous damping coefficient $\gamma$ and modal stiffness $k_1$:

$$m\ddot x+\gamma\dot x+k_1x=F_{\mathrm{th}}(t),\qquad f_0=\frac{1}{2\pi}\sqrt{\frac{k_1}{m}},\qquad Q=\frac{2\pi m f_0}{\gamma}.$$

The equilibrium thermal force is represented as white in the constant-damping approximation. The oscillator response produces the following **area-normalized, one-sided** PSD in detector signal units:

$$H(f)=\frac{2I}{\pi f_0 Q}\frac{1}{[1-(f/f_0)^2]^2+[f/(f_0Q)]^2},\qquad \int_0^\infty H(f)\,df=I.$$

| Symbol | Definition / unit |
|---|---|
| $f$, $f_0$ | Frequency and undamped natural frequency (Hz) |
| $Q$ | Quality factor (dimensionless) |
| $I$ | Total fitted first-mode signal variance (signal²) |
| $H$ | Thermal component (signal²/Hz) |
| $B$ | Background PSD (signal²/Hz) |
| $P_{\mathrm{model}}$ | Total fit, $H+B$ |

The code jointly fits $I$, $f_0$, $Q$ and any free background terms. Manual f₀ mode fixes the frequency while optimizing the remaining parameters. The default Welch likelihood objective approximates averaged periodogram statistics [1,6]:

$$\min\sum_{j\in F}\left[\log P_{\mathrm{model},j}+\frac{P_{D,j}}{P_{\mathrm{model},j}}\right].$$

$F$ denotes selected, non-excluded positive-frequency bins. Linear PSD least squares emphasizes the largest absolute deviations; log PSD least squares emphasizes relative deviations. The likelihood assumes constant effective averages across bins and is approximate because overlapping/windowed bins are correlated. Comparing objectives and residuals is a diagnostic, not a guarantee of an unbiased model.

### 2.5 Natural frequency versus PSD maximum

Minimizing the SHO denominator (equivalently setting $dH/df=0$) yields

$$f_{\max}=f_0\sqrt{1-\frac{1}{2Q^2}}\quad (Q>1/\sqrt{2}).$$

For $Q\le1/\sqrt{2}$, the thermal PSD has its maximum at DC. For high Q, fₘₐₓ approaches f₀. In liquid the difference is appreciable: the measured AC40 example in Section 5 has f₀ = 29.530 kHz, Q = 1.801 and fₘₐₓ = 27.160 kHz. GCI uses f₀, not the largest observed PSD bin. The formula is exact only for the SHO model, not for arbitrary frequency-dependent hydrodynamic response.

## 3. Spring-constant calibration

### 3.1 Thermal amplitude (equipartition)

At thermal equilibrium, $k_1\langle x^2\rangle=k_BT$ for the first-mode coordinate. A static contact-derived optical sensitivity does not directly give the true dynamic mode displacement, so the implementation uses a combined optical/mode correction [2,3]:

$$\sigma_z=s\sqrt{I_{\mathrm{used}}},\qquad k_{\mathrm{th}}=\frac{C k_BT}{s^2 I_{\mathrm{used}}}.$$

Here $s$ is InvOLS (metres per signal unit), $C$ the combined correction (default 0.8174, approximate ideal rectangular near-tip optical lever geometry), $k_B=1.380649\times10^{-23}$ J/K and $T$ the absolute temperature. The correction is not universally valid; laser spot position/size, geometry, tip height and tilt can matter. $\sigma_z$ is the RMS deflection inferred using the static optical sensitivity, before correction; 1 pm = 0.001 nm. Enter the measured InvOLS for the selected signal definition.

Three integration choices are provided:

- Full fitted resonance: $I_{\mathrm{used}}=I$, including theoretical tails outside the fit window.
- Measured finite band: $I_{\mathrm{used}}=\int_{f_l}^{f_u}P_{\mathrm{clean}}^*(f)df$, where $*$ denotes optional interference-bin replacement; numerical integration uses the trapezoidal rule on the sampled grid.
- Measured plus fitted tails: add $I-\int_{f_l}^{f_u}H(f)df$ (nonnegative in code) to the measured band area.

A narrow integration band omits thermal power and can overestimate k. The fit window governs parameter estimation; the integration window governs finite-band estimates. The full-fit estimate is sensitive to fitting limits through fitted parameters, not through direct truncation. Constant gain error, incorrect InvOLS and background error change the amplitude-derived result: $k\propto s^{-2}$.

### 3.2 Modified Sader–GCI

The conventional Sader approach uses hydrodynamic drag on a cantilever of known geometry, with fluid density, viscosity, resonance frequency and Q [4]. The **reference-coefficient GCI variant** instead uses:

$$k_{\mathrm{GCI}}=A_{\mathrm{GCI}} Q f_0^{1.3}.$$

$A_{\mathrm{GCI}}$ has units N·s¹·³/m when f₀ is in Hz. The sidebar displays it in **nN·s¹·³/m**, so the value is multiplied by $10^{-9}$ internally. A is an empirical reference coefficient, **not a spring constant** or a fitted peak area. It depends on probe geometry, fluid and PSD model. Sumbul et al. [6] report AC40 coefficients of 0.634 (air) and 87.7 (liquid, SHO) in these displayed units, based on their reference population. These are useful for corresponding experimental conditions, not universal constants. No AC160 coefficient has been validated for this setup; use a validated custom coefficient only when available. Never use the AC40 coefficient for AC160.

GCI does not require InvOLS or integrated thermal variance. A frequency-independent detector gain leaves the ideal shape, and thus GCI k, unchanged. Frequency-dependent gain, unresolved resonance, noise or an inappropriate coefficient can still bias it. All three methods share the same fitted spectrum. GCI and conventional Sader are independent of absolute amplitude calibration, but the estimates are not statistically independent.

If GCI k is independently trustworthy, an effective optical sensitivity can be inferred:

$$s_{\mathrm{GCI}}=\sqrt{\frac{Ck_BT}{k_{\mathrm{GCI}}I}}.$$

This should be compared with, not automatically substituted for, contact-calibrated InvOLS.

### 3.3 Conventional Sader (dimension-based)

$$k_S=0.1906\rho Lb^2 Q(2\pi f_0)^2\Gamma_i(\mathrm{Re}),\qquad \mathrm{Re}=\frac{\rho(2\pi f_0)b^2}{4\eta}.$$

$L$ and $b$ are free length and width (m), $\rho$ is fluid density (kg/m³), $\eta$ is dynamic viscosity (Pa·s), $f_0$ is the fluid-loaded SHO frequency parameter (Hz), $Q$ is quality factor and $\Gamma_i$ is the dissipative hydrodynamic function. The original calibration assumes weak damping and a thin slender rectangular beam [4,10]. The app defaults to the Sader (1998) rectangular complex hydrodynamic function (Bessel functions and rational correction, Eqs. 18,20–22 [10]); the Maali approximation [11] is selectable for comparison:

$$\Gamma_{i,\mathrm{Maali}}=3.8018/\sqrt{2\mathrm{Re}}+2.7364/(2\mathrm{Re}).$$

Use the sidebar geometry preset as a starting point (AC40: 38 × 16 µm; AC160: 160 × 40 µm), and enter actual measured dimensions if possible. Water and air presets are approximate values at 25 °C; select Custom for measured PBS properties. No InvOLS or coefficient A is required. Changing geometry or fluid parameters does not re-fit the SHO. Both hydrodynamic functions are used in the stiffness equation only, not a full hydrodynamic PSD model. Low Q, short/wide geometry and extrapolated Re are flagged. See [detailed Sader method and derivation](docs/SADER.md).

### 3.4 Required parameters and shared analysis inputs

| Input | Thermal amplitude | Sader–GCI | Conventional Sader |
|---|---|---|---|
| Time series, sampling rate, FFT/fit window and background settings | Shared | Shared | Shared |
| Fitted natural frequency $f_0$ (Hz) | Fit | Yes | Yes |
| Fitted quality factor $Q$ | Fit | Yes | Yes |
| First-mode variance $I$ (signal²), integration choice | Yes | No | No |
| InvOLS $s$ (nm/signal unit) | Yes | No | No |
| Temperature $T$ (K) | Yes | No (unless inferred InvOLS) | Indirectly via fluid properties |
| Optical/mode correction $C$ | Yes | No (unless inferred InvOLS) | No |
| Validated reference coefficient $A$ (nN·s¹·³/m) | No | Yes | No |
| Free length $L$ (µm), width $b$ (µm) | Geometry may affect C | Implicit in A | Yes |
| Fluid density $\rho$ (kg/m³), dynamic viscosity $\eta$ (mPa·s) | No | Implicit in A | Yes |
| Hydrodynamic function | No | Implicit in A | Yes |
| Thickness or Young's modulus | Not direct | No | Not direct |
| Manufacturer nominal k | Comparison only | Comparison only | Comparison only |

The common spectrum must resolve the first flexural resonance, and no method is independent of the quality of that fit. Only the thermal amplitude result requires calibrated absolute signal amplitude.

## 4. Model limitations and uncertainty

The SHO assumes constant damping and effective mass. In liquid, hydrodynamic loading varies with frequency; a more complete model uses frequency-dependent added mass and viscous drag (Sader–Bellon [5]). Sumbul et al. [6] also compare a Pirzer–Hugel low-Q model; its parameters and GCI coefficient differ from those of the SHO. Neither alternative spectral model is implemented in this version. A systematic residual, particularly below the AC40 resonance, is visible in the screenshot and should not be interpreted as random noise. Changing fitting objective or excluding spikes cannot necessarily remove model bias.

Repeatability and accuracy differ. For small independent errors, approximate relative variance propagation gives

$$\left(\frac{u(k_{\mathrm{th}})}{k_{\mathrm{th}}}\right)^2\approx \left(\frac{u(C)}{C}\right)^2+\left(\frac{u(T)}{T}\right)^2+4\left(\frac{u(s)}{s}\right)^2+\left(\frac{u(I)}{I}\right)^2.$$

For GCI the log-linear sensitivity is $d\ln k=d\ln A+d\ln Q+1.3\,d\ln f_0$; covariance of fitted f₀ and Q should be included in uncertainty estimation. Neither expression covers uncharacterized systematic errors. A 10% InvOLS uncertainty produces about 20% stiffness uncertainty to first order. The app's sensitivity sweeps are diagnostics, not a calibrated confidence interval. A successful numerical fit is not proof of physical validity. See the traceability study [7] for independent comparisons of AFM calibration methods.

### Parameter sensitivity

Define $g=d\ln\Gamma_i/d\ln\mathrm{Re}$. The conventional Sader logarithmic response is

$$d\ln k_S=d\ln L+d\ln Q+(2+g)d\ln f_0+(2+2g)d\ln b+(1+g)d\ln\rho-g\,d\ln\eta.$$

At the current AC40 liquid fit, a ±10% frequency variation changes conventional Sader stiffness by approximately −14.1%/+14.8%; ±10% Q or length gives ±10%, width approximately −9.0%/+9.0%, density −4.6%/+4.4% and viscosity −5.6%/+5.4%. For GCI, ±10% in f₀ gives −12.8%/+13.2% and Q or A varies linearly. For thermal amplitude, −10%/+10% InvOLS gives +23.5%/−17.4% in k. These are exact one-at-a-time scenarios, not confidence intervals or known parameter uncertainties.

![One-at-a-time parameter sensitivity for all three methods](docs/figures/calibration-parameter-sensitivity.png)

The interactive panel below the spectra includes an adjustable perturbation range, individual parameter curve, numerical logarithmic derivatives, and joint width/Q heatmap. These do not modify the calibration. Use the sidebar window/FFT sensitivity button to evaluate changes in fitted f₀ and Q themselves. Actual parameter errors can be correlated; model bias and detector transfer function remain separate sources of uncertainty. Do not tune inputs to match nominal k. See [uncertainty details](docs/SADER.md).

## 5. Experimental results on AFM6

### AC40 — resolved liquid resonance, unresolved amplitude discrepancy

Manufacturer nominal stiffness: 0.09 N/m [8]. Example reanalysis of recording `095449` (10 December 2026, liquid) and detector-only file `101149` (4 December; not contemporaneous), using the current code:

| Parameter | Value |
|---|---:|
| Samples / actual sample rate | 524,288 / 952,380.952 Hz |
| Signal / InvOLS | 2 DIFF / SUM / 250 nm per unit |
| Temperature / correction | 298 K / 0.8174 (assumed) |
| Welch samples / fit band | 16,384 / 8–90 kHz |
| Fit | Welch likelihood, measured + white background, 5 dB spike exclusion |
| Natural frequency / PSD maximum | 29.530 / 27.160 kHz |
| Q | 1.801 |
| Fitted area | 2.004 × 10⁻⁷ signal² |
| RMS (static InvOLS convention) | 111.90 pm |
| Thermal k (full SHO) | 0.26856 N/m |
| Modified Sader–GCI k | 0.10231 N/m |
| Conventional Sader (38 × 16 µm, water at 25 °C, rectangular) | 0.09602 N/m |
| Conventional Sader (same inputs, Maali) | 0.09628 N/m |

The GCI and conventional Sader values are close to nominal; they share f₀ and Q and their agreement is not independent validation. AC40 is short/wide and strongly damped, outside the ideal weak-damping slender-beam assumptions. The thermal amplitude result is about three times nominal and 2.63 times GCI. This does **not** establish which is absolutely correct. At nominal stiffness and the assumed correction, the expected RMS in the static-sensitivity convention is approximately 193 pm. Candidate causes include optical correction, dynamic detector transfer function, background, surface proximity and model mismatch; nominal stiffness is not a measurement of an individual cantilever. An independent air calibration and contemporaneous dark measurement are needed.

### AC160 — initial thermal signal not resolved reliably

Manufacturer nominal stiffness and air frequency for the AC160TS class are approximately 26 N/m and 300 kHz [9]. At 298 K, the uncorrected equipartition displacement scale is $\sqrt{k_BT/k}\approx12.6$ pm, compared with about 214 pm for nominal AC40. Thus AC160 has about 17 times smaller RMS displacement (about 289 times smaller displacement variance), before optical/dynamic corrections. Actual detector signal-to-noise also depends on InvOLS, bandwidth and damping.

![AC160 measured legacy PSD and stored-signal quantization](docs/figures/ac160-legacy-diagnostic.png)

*Reanalysis of 2 December 2026 laser-ON `100457` (1,048,576 samples), assuming 1 MHz for the frequency axis only because the legacy file has no timestamps. The expected air-mode search region is illustrative, not proof of medium or actual resonance frequency.*

| Directly measured property | AC160 legacy recording |
|---|---:|
| Laser-ON SUM mean | 2.2574 V |
| Laser-ON stored deflection RMS | 0.001334 signal units |
| Distinct stored deflection levels | 15 |
| Stored deflection step | 0.0009765625 (= 2⁻¹⁰) |
| Laser-OFF SUM mean (`100552`) | −0.007004 V |
| Resolved first-mode resonance | Not established |

The old acquisition stored normalized deflection, not the current raw DIFF channel. Its dark recording has near-zero SUM, so the stored laser-off normalized signal cannot be used as a valid raw detector PSD; it must not be directly subtracted or normalized a second time. The laser-ON PSD is essentially broadband in the illustrative 200–400 kHz search band with no convincing isolated resonance. If the static InvOLS were 500 nm per stored unit (illustrative, not independently validated here), the observed broadband RMS would be 667 pm and a single stored step 488 pm, compared with only ~11.4 pm expected RMS using C=0.8174. Noise dithering can allow sub-step statistical detection, so the step alone is not a hard detection limit.

**Conclusion:** the tested legacy acquisition has inadequate demonstrated sensitivity for AC160 thermal calibration. The data support a noise/resolution limitation of the entire measurement chain, not proof that the photodetector alone is too noisy. The initial recordings also lack verified sample timing. Repeat using timestamped raw DIFF/SUM, appropriate analog gain/bandwidth, a contemporaneous raw dark record, and confirmed laser alignment; verify an unaliased resonance before using either stiffness method. A valid AC160 result has not been established by this experiment, and the newer raw acquisition chain has not been ruled out for AC160.

## 6. LabVIEW acquisition (AFM6)

Original [project](labview/SpringConstantAFM6.lvproj), [Host.vi](labview/Host.vi), [FPGA.vi](labview/FPGA.vi), compiled bitfile and HTML documentation are included. The target is NI PXIe-7858R with a 40 MHz clock. Full instructions: [LabVIEW acquisition walkthrough](docs/LABVIEW.md).

### Host VI

![Host front panel](labview/html/HOST/Hostp.jpg)

![Host block diagram](labview/html/HOST/Hostd.jpg)

The host initializes the FPGA and DMA FIFO, reads interleaved blocks, separates the channels, previews waveforms/PSD/histograms and saves the current block on SAVE. `Power of 2` specifies FIFO elements (four elements per sample), not samples per channel. Normal stop disables transfer and closes the FPGA reference after cleanup. The preview uses the requested loop interval, whereas Python derives the actual rate from saved ticks.

### FPGA VI — block diagram

![FPGA block diagram](labview/html/FPGA/FPGAd.jpg)

The sensor loop reads raw DIFF and SUM, records absolute and relative ticks and writes four elements to the DMA FIFO: SUM, DIFF, absolute ticks, relative ticks. The host rearranges these to **DIFF, SUM, absolute ticks, relative ticks** for CSV export. A separate stage-output loop actively writes analog stage outputs. **This is not a read-only acquisition program:** verify safe stage commands, tip retraction, target mapping and reset behavior before running; do not run simultaneously with the normal AFM control program. The source and supplied bitfile are unchanged. The original HTML exports remain available under `labview/html/`.

## 7. Repository and validation

- `app.py`: sidebar controls, plots, analysis orchestration and exports.
- `simple.py`, `thermal.py`: CSV parsing, timestamps, Welch spectra, background, SHO fit and equipartition.
- `gci.py`: published reference-coefficient calculation and inferred InvOLS.
- `sader.py`: conventional dimension-based calibration, rectangular and Maali hydrodynamic functions.
- `sensitivity.py`: interactive parameter perturbation plots and derivatives.
- `spikes.py`, `reporting.py`: interference detection and export.
- `equations.py`, `theory.py`: equations and interactive explanatory figures.
- `labview/`: acquisition project, VIs, bitfile and original HTML exports.
- `docs/`: user and LabVIEW guides, figures.

Run the numerical tests from the repository root:

```bash
for test in test_*.py; do python "$test" || exit 1; done
```

The numerical tests and AC40/AC160 reanalysis are reproducible with the original recordings and settings above. The screenshot comes from a real earlier application session. The new conventional Sader implementation and sensitivity calculations have numerical tests. The previous PSD/thermal/GCI algorithms and original LabVIEW code are unchanged; the current browser interface and LabVIEW hardware have not been newly exercised.

## References

1. Welch, P. D. (1967). The use of fast Fourier transform for the estimation of power spectra: A method based on time averaging over short, modified periodograms. *IEEE Trans. Audio Electroacoustics* 15, 70–73. [DOI](https://doi.org/10.1109/TAU.1967.1161901).
2. Hutter, J. L. & Bechhoefer, J. (1993). Calibration of atomic-force microscope tips. *Rev. Sci. Instrum.* 64, 1868–1873. [DOI](https://doi.org/10.1063/1.1143970); [erratum](https://doi.org/10.1063/1.1144449).
3. Butt, H.-J. & Jaschke, M. (1995). Calculation of thermal noise in atomic force microscopy. *Nanotechnology* 6, 1–7. [DOI](https://doi.org/10.1088/0957-4484/6/1/001).
4. Sader, J. E., Chon, J. W. M. & Mulvaney, P. (1999). Calibration of rectangular atomic force microscope cantilevers. *Rev. Sci. Instrum.* 70, 3967–3969. [DOI](https://doi.org/10.1063/1.1150021); [Sader group calibration theory](https://ampc.ms.unimelb.edu.au/afm/theory.html).
5. Bellon, L. (2008). Thermal noise of microcantilevers in viscous fluids. *J. Appl. Phys.* 104, 104906. [Open manuscript](https://arxiv.org/abs/0811.3429).
6. Sumbul, F., Hassanpour, N., Rodriguez-Ramos, J. & Rico, F. (2020). One-Step Calibration of AFM in Liquid. *Front. Phys.* 8, 301. [DOI / full text](https://doi.org/10.3389/fphy.2020.00301), especially Tables 1–3 and the PSD/calibration equations. [Global Calibration Initiative](https://sadermethod.org/).
7. Atomic force microscope cantilever flexural stiffness calibration: Toward a standard traceable method. [Open full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC4550330/).
8. Olympus, BL-AC40TS-C2. [Manufacturer specification](https://support.olympus.co.jp/en/support/dl/insg/probe/manual/bl-ac40ts-c2_manu_v2_0_e.pdf).
9. Olympus, OMCL-AC160TS-C3. [Manufacturer specification](https://support.olympus.co.jp/en/support/dl/insg/probe/manual/omcl-ac160ts-c3_manu_v1_1_e.pdf); [product series specifications](https://www.topview-photonics.com/merchandise/merchandise_detail/data/topview-optical/en/industries_quality_control/general_purpose_silicon_cantilever/).

10. Sader, J. E. (1998). Frequency response of cantilever beams immersed in viscous fluids with applications to the atomic force microscope. *J. Appl. Phys.* 84, 64–76. [DOI](https://doi.org/10.1063/1.368002); [full text](https://ampc.ms.unimelb.edu.au/afm/ref_files/Sader_JAP_1998.pdf).
11. Maali, A. et al. (2005). Hydrodynamics of oscillating atomic force microscopy cantilevers in viscous fluids. *J. Appl. Phys.* 97, 074907. [DOI](https://doi.org/10.1063/1.1873060).
