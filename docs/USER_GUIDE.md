# Step-by-step calibration

## 1. Acquisition

Retract the cantilever safely, disable active modulation and feedback, and record its free thermal motion. A separate laser-off recording is useful for the electronic background. No active excitation is required. Avoid nearby surfaces that change damping. Use the same electronics settings for both recordings.

## 2. Inputs (sidebar)

- Cantilever: raw DIFF,SUM[,absolute ticks,relative ticks], comma-separated, no header.
- Detector: same format, laser off; optional. Never normalize a laser-off recording by its near-zero SUM.
- Method: Thermal amplitude, Sader–GCI, conventional Sader, Thermal + GCI, or All three. All share the same fundamental SHO fit. No second mode is fitted.
- Medium: sets initial AC40 fit limits (liquid 8–90 kHz, air 50–160 kHz) and filters GCI presets. Adjust to the actual resonance. For other cantilevers use their appropriate frequency windows.
- Signal convention: match the force-curve calibration for thermal amplitude or inferred InvOLS; the GCI calculation itself is insensitive to constant signal gain, but a change in noise or frequency-dependent gain can alter the fitted shape.
- InvOLS: measured value, default 250 nm/unit. Hidden when thermal amplitude is not selected.
- GCI A: choose the appropriate published preset or enter your own validated coefficient in nN·s^1.3/m. Source: Sumbul et al. (2020), https://doi.org/10.3389/fphy.2020.00301. Not the conventional Sader formula. For conventional Sader choose the AC40/AC160/custom geometry, free length and width, fluid density and dynamic viscosity, and the hydrodynamic function. Use measured values rather than tuning them to match reference k. The empirical coefficient is only valid for comparable geometry, medium, hydrodynamic conditions and SHO fitting convention.
- Reference k: comparison only, never a fit constraint. Set to zero to hide it.
- Fit lower/upper: isolate the fundamental resonance. Dotted vertical lines show the limits; dashed green line marks fitted natural frequency (not necessarily the PSD maximum).
- Thermal area: full fitted resonance, measured finite-window area, or measured plus fitted tails. Only thermal calibration uses this selection. Integration limits can be linked or independent; the shaded green band is the finite integration range. Full fitted resonance extrapolates from zero to infinity.
- Welch FFT samples: frequency resolution = fs/N. Hann and 50% overlap are fixed. Smaller N gives more averaging; longer N resolves narrow peaks. A high-Q air resonance may need a much longer FFT. A warning appears when the estimated linewidth spans fewer than five bins.
- Background: a measured laser-off PSD is scaled by the normalization factor based on mean laser-on SUM; optionally fit an additional constant floor. Without a detector file the fit uses a constant floor. This is not a measurement of optical noise.
- Display range: detail uses robust y limits; sharp outliers may be clipped. Full spectrum shows all amplitudes. Linear detail uses the same y scale on both panels. The log option changes only the measured overview; signed subtracted PSD is always linear. Both panels use signal²/Hz, independent of InvOLS.
- Advanced: temperature, approximate optical correction, fallback sample rate, and inferred InvOLS toggle. The fallback applies only to old recordings without timestamps. The 40 MHz timestamp clock determines measured sampling rates; nonuniform sampling is rejected.

## 3. Results

Thermal: `k = C*kB*T/(InvOLS_m**2 * area)`. C defaults to 0.8174, approximate for a rectangular cantilever with near-tip optical detection. The area excludes the modelled background.

GCI: `k = A_SI*Q*f0_Hz**1.3`. Uses the fitted natural frequency, not PSD maximum, and Q from the same SHO model. No InvOLS, integration window or correction factor enters this calculation. The fitted f0 and Q can nevertheless depend on the fit window, background and FFT resolution. In liquid, model-specific coefficients are essential. The study reported AC40 liquid SHO GCI/air Sader ratios of 1.05 ± 0.22 (mean ± SD, 25 cantilevers); that is not a confidence interval for an individual measurement, and the same population supplied the reference coefficient.

Inferred InvOLS: `1e9*sqrt(C*kB*T/(k_GCI*area_full))` in nm/unit. This is the sensitivity that reconciles the thermal area with GCI; not independent evidence of the true contact sensitivity. It assumes calibrated detector response and an appropriate optical correction.

If a fit fails or reaches a parameter bound, results are suppressed. A resolved broad resonance and stable k are not proof of absolute accuracy. The model does not correct for aliasing, frequency-dependent amplifier response or full hydrodynamic loading; measured and fitted background may not represent all optical noise. Do not force agreement with nominal stiffness.

## 4. Sensitivity and export

Press the sidebar sensitivity button to refit across FFT sizes and frequency windows, plotting the selected method(s), including conventional Sader. Thermal sensitivity uses full fitted peak area for a consistent comparison. These sweeps are diagnostics, not confidence intervals. Export the spectrum CSV (signed residuals, masks and fitted curves) and calibration JSON (method, coefficient, fit, acquisition and thermal settings). The GUI caches file parsing, PSD and fitting separately. Changing InvOLS or A does not recalculate the PSD or fit.


## v7 diagnostics

The default Welch likelihood minimizes the sum of log(model PSD) + measured PSD/model PSD over retained fit bins. This is a Gamma-periodogram likelihood up to a common factor; overlapping windows and neighboring bins are not fully independent. Use the legacy log or linear objective for sensitivity comparisons.

Spectral lines are marked and classified using independent native-grid detection in the cantilever and detector recordings. Only narrow peaks above the adjustable local threshold are flagged. A detected match is a frequency coincidence, not proof of causality. Excluding lines leaves the original PSD intact; for finite-window integration the flagged bins are filled with the fitted continuum. The optional residual ratio plot makes remaining deviations visible. Use the equation panel for the exact expressions and symbol definitions.

## Natural frequency (v8)

Choose Automatic fit or Manual (fixed f₀) in the sidebar. In manual mode, adjust the slider to constrain the natural frequency and refit all remaining free parameters. Reset returns to the automatic solution at the slider resolution. The green dashed line shows f₀, and the purple dash-dot line shows the fitted resonance PSD maximum. For low Q these frequencies differ; the GCI equation uses f₀, not the maximum PSD bin. Compare the residual RMS against automatic mode before interpreting a constrained result.

### Natural frequency and spectral maximum

The frequency explanation directly below the PSD plots evaluates the SHO relation
`f_max = f0 * sqrt(1 - 1/(2*Q**2))` using the current fit. The fitted natural
frequency `f0` is the GCI input; `f_max` is the maximum of the thermal SHO
component, not the largest raw PSD bin or the maximum including background.
The purple marker shows `f_max`, and the green marker shows `f0`. At
`Q <= 1/sqrt(2)` there is no nonzero-frequency PSD maximum. Manual mode fixes
`f0` and refits Q, so the displayed peak and shift update automatically.
This relationship is exact for the SHO model; frequency-dependent damping
in liquid can cause deviations from that model.


## Interactive theory and acquisition source (v10)

The independent plots below the main PSD and equations illustrate damping and the f_max/f0 relation, finite-window integration, InvOLS/gain dependence, and Welch FFT length/overlap. The illustration sliders never change the fitted spectrum or reported stiffness. For the actual acquisition program, see [AFM6 LabVIEW walkthrough](LABVIEW.md).

## Conventional Sader and parameter sensitivity

See [Conventional Sader calibration](SADER.md) for the complete model, equations, physical limitations, fluid properties and validation strategy. With All three selected, the parameter sensitivity panel compares exact relative perturbations independently for each method. Choose an input for a curve and inspect the width/Q heatmap. These controls never alter actual calibration values. The exported JSON records geometry, density, viscosity, hydrodynamic function, Re, Γᵢ and model warnings. If the selected GCI coefficient is unavailable or belongs to a different known geometry preset, GCI is omitted while other selected methods remain available.
