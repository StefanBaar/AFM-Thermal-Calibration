"""Compact equation reference for the actual calibration implementation."""

import math


def show_frequency_relation(st, res):
    """Always-visible explanation of the two frequency markers below the PSD."""
    f0 = res['f0_Hz'] / 1000
    q = res['Q']
    st.markdown('**Natural frequency vs. PSD maximum**')
    st.caption('f₀ (green dashed): undamped natural frequency of the fitted SHO. '
               'fₘₐₓ (purple dash-dot): maximum of the fitted thermal PSD H(f), '
               'not the largest measured bin or the maximum of H(f) + background. '
               'Q: quality factor (smaller Q means stronger damping).')
    st.latex(r'\frac{dH}{df}=0\quad\Longrightarrow\quad f_{\max}=f_0\sqrt{1-\frac{1}{2Q^2}}\qquad(Q>1/\sqrt{2})')
    if q > 1 / math.sqrt(2):
        peak = res['peak_Hz'] / 1000
        shift = 100 * (1 - peak / f0)
        st.latex(rf'f_{{\max}}={f0:.3f}\sqrt{{1-\frac{{1}}{{2({q:.4f})^2}}}}\simeq {peak:.3f}\;\mathrm{{kHz}}')
        st.caption(f'Current fit: f₀ − fₘₐₓ = {f0-peak:.3f} kHz ({shift:.2f}% of f₀). '
                   'The frequencies approach each other for large Q.')
    else:
        st.caption('Q ≤ 1/√2: the fitted SHO has no nonzero-frequency PSD maximum (maximum at DC).')
    st.caption('Automatic mode fits f₀ and Q together; manual mode fixes f₀ and refits Q. '
               'GCI uses f₀, not fₘₐₓ; conventional Sader also uses fitted f₀ as its weak-damping resonance approximation. This relation is exact for the SHO model, '
               'not necessarily for a real liquid spectrum with frequency-dependent damping.')


def show_equations(st, mode, weighting, thermal_on, gci_on, method, res, area, chosen, inv, temp, corr, a_nano, reject, colored, measured, extra, n, info):
    with st.expander('Equations and symbols', expanded=True):
        left,right=st.columns(2)
        with left:
            st.markdown('**Signal and PSD**')
            definitions={'2 DIFF / SUM':r'D=2V_{\rm DIFF}/V_{\rm SUM}', 'DIFF / SUM':r'D=V_{\rm DIFF}/V_{\rm SUM}', 'Raw DIFF':r'D=V_{\rm DIFF}', '2 DIFF / mean SUM':r'D=2V_{\rm DIFF}/\overline{V}_{\rm SUM}', 'DIFF / mean SUM':r'D=V_{\rm DIFF}/\overline{V}_{\rm SUM}'}
            st.latex(definitions[mode]+r',\qquad \Delta f=f_s/N')
            st.latex(r'P_D(f_j)=\frac{c_j}{M f_s\sum_n w_n^2}\sum_{m=1}^{M}|\mathrm{FFT}[w_n(D_{m,n}-\bar D_m)]_j|^2')
            st.caption('D: selected signal; V_DIFF, V_SUM: detector channels; f_s: sample rate; N: FFT samples; M: Welch segments; w: Hann weights; c_j: 2 for interior positive frequencies, 1 for DC/Nyquist. PSD units: signal²/Hz.')
            st.caption(f"f_s = {info['fs']:,.3f} Hz · N = {min(n,info['samples']):,} · M = {info['segments']} · Δf = {info['df']:.3f} Hz")
            st.markdown('**Background and fit**')
            base=r'g^2 P_{\rm off}(f)' if measured else '0'
            if extra or not measured: base+=r'+B_0'
            if colored and (extra or not measured): base+=r'+B_1 f_{\rm ref}/f'
            st.latex(r'B(f)='+base+r',\quad P_{\rm clean}=P_D-B')
            if measured:
                st.latex(r'g='+('1' if mode=='Raw DIFF' else ('2' if mode.startswith('2 ') else '1')+r'/\overline{V}_{\rm SUM,on}'))
            st.latex(r'H(f)=\frac{2I/(\pi f_0Q)}{[1-(f/f_0)^2]^2+[f/(f_0Q)]^2}')
            st.latex(r'P_{\rm model}=B+H,\qquad I=\int_0^\infty H(f)\,df')
            st.caption('B: background; P_off: raw laser-off PSD; g: approximate conversion gain; B₀: white floor; B₁: optional inverse-frequency amplitude; f_ref: median fitted frequency; H: SHO PSD; I: total first-mode signal variance; f₀: natural frequency (Hz); Q: quality factor.')
            objectives={'Welch likelihood':r'\min\sum_{j\in F}[\log P_{\rm model,j}+P_{D,j}/P_{\rm model,j}]','Log PSD':r'\min\sum_{j\in F}[\log P_{\rm model,j}-\log P_{D,j}]^2','Linear PSD':r'\min\sum_{j\in F}[P_{\rm model,j}-P_{D,j}]^2'}
            st.latex(objectives[weighting]); st.caption('F: selected fitting bins'+(' excluding detected narrow lines.' if reject else '.'))
        with right:
            if thermal_on:
                st.markdown('**Thermal amplitude method**')
                st.latex(r'I_{\rm band}=\int_{f_l}^{f_u}P_{\rm clean}^{*}(f)\,df')
                st.latex(r'I_{\rm tails}=I-\int_{f_l}^{f_u}H(f)\,df')
                st.latex(r'I_{\rm used}='+{'Full fitted resonance':'I','Measured finite-window area':r'I_{\rm band}','Measured area + fitted tails':r'I_{\rm band}+I_{\rm tails}'}[method])
                st.latex(r'\sigma_z=s\sqrt{I_{\rm used}},\qquad k_{\rm th}=\frac{C k_B T}{s^2 I_{\rm used}}')
                st.caption('f_l, f_u: integration bounds; P_clean*: '+('clean PSD with flagged bins replaced by fitted H' if reject else 'clean PSD')+'; s: InvOLS in metres per signal unit; σ_z: RMS thermal deflection; C: optical lever/mode correction; k_B = 1.380649 × 10⁻²³ J/K; T: absolute temperature.')
                st.caption(f's = {inv:g} nm/unit · T = {temp:g} K · C = {corr:g} · I_used = {chosen:.4g} signal²')
            if gci_on:
                st.markdown('**Modified Sader–GCI (SHO)**')
                st.latex(r'k_{\rm GCI}=A_{\rm GCI}Qf_0^{1.3}')
                st.latex(r's_{\rm GCI}=\sqrt{\frac{Ck_BT}{k_{\rm GCI} I}}')
                st.caption(f'A_GCI: reference coefficient = {a_nano:g} × 10⁻⁹ N·s¹·³/m; f₀ in Hz; k_GCI in N/m; s_GCI: inferred InvOLS in m/unit (conditional on thermal model and correction).')
                st.markdown('[GCI reference: Sumbul et al. (2020)](https://doi.org/10.3389/fphy.2020.00301)')
