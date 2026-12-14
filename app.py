import hashlib
import json
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st
from scipy.integrate import trapezoid
from simple import parse, calculate, analyze
from thermal import calibration
from gci import PRESETS, stiffness, inferred_invols
from spikes import compare as compare_spikes
from equations import show_equations, show_frequency_relation
from theory import show_theory
import sader
from sensitivity import scenarios, show_sensitivity

st.set_page_config(page_title='AFM calibration', layout='wide')
st.title('AFM calibration')

@st.cache_resource(max_entries=4, show_spinner=False)
def load(key, _blob):
    return parse(_blob)

@st.cache_data(max_entries=32, show_spinner=False)
def psd(key, _a, fs, n, mode, dark):
    return calculate(_a, fs, n, mode, dark)

@st.cache_data(max_entries=64, show_spinner=False)
def fit(key, _s, _b, lo, hi, mode, extra, weighting, excluded, colored, fixed_f0=None):
    return analyze(_s, _b, lo, hi, mode, extra, weighting, excluded, colored, fixed_f0)

@st.cache_data(max_entries=32, show_spinner=False)
def spike_scan(key, _s, _b, threshold):
    return compare_spikes(_s, _b, threshold)

with st.sidebar:
    st.header('Input data')
    u = st.file_uploader('Cantilever — laser ON', key='signal')
    v = st.file_uploader('Detector — laser OFF (optional)', key='background')
    st.header('Calibration')
    selected = st.radio('Method', ['Thermal amplitude', 'Sader–GCI', 'Conventional Sader', 'Thermal + GCI', 'All three'], index=4)
    thermal_on = selected in ('Thermal amplitude','Thermal + GCI','All three')
    gci_on = selected in ('Sader–GCI','Thermal + GCI','All three')
    sader_on = selected in ('Conventional Sader','All three')
    medium = st.radio('Medium', ['Liquid', 'Air'], horizontal=True)
    mode = st.selectbox('Signal convention', ['2 DIFF / SUM', 'DIFF / SUM', 'Raw DIFF', '2 DIFF / mean SUM', 'DIFF / mean SUM'])
    inv = st.number_input('InvOLS (nm/V or nm/unit)', min_value=.001, value=250.) if thermal_on else None
    a_nano = None
    preset = None
    if gci_on:
        presets = [p for p in PRESETS if ('liquid' if medium == 'Liquid' else 'air') in p]
        preset = st.selectbox('Cantilever / GCI coefficient', presets + ['Custom A'], key=f'preset_{medium}')
        if preset == 'Custom A':
            a_nano = st.number_input('A (nN·s^1.3/m)', min_value=0., value=0., format='%.6f', help='Enter a validated coefficient for this cantilever, medium and SHO model.')
        else:
            a_nano = PRESETS[preset]
            st.caption(f'A = {a_nano:g} nN·s^1.3/m · [source](https://doi.org/10.3389/fphy.2020.00301)')
    geometry = None
    probe = None
    if sader_on:
        st.subheader('Conventional Sader')
        probe = st.selectbox('Geometry preset', ['AC40','AC160','Custom rectangular'])
        L0,b0 = sader.GEOMETRY.get(probe,(38.,16.))
        L = st.number_input('Free length L (µm)', min_value=.01,value=L0,key='length_'+probe)
        width = st.number_input('Width b (µm)',min_value=.01,value=b0,key='width_'+probe)
        fluid = st.selectbox('Fluid properties', (['Water (25 °C)','Custom'] if medium=='Liquid' else ['Air (25 °C, 1 atm)','Custom']),key='fluid_'+medium)
        rho0,eta0 = sader.FLUIDS['Water (25 °C)' if medium=='Liquid' else 'Air (25 °C, 1 atm)']
        rho = st.number_input('Density ρ (kg/m³)',min_value=.000001,value=rho0,format='%.6f',key='rho_'+medium+'_'+fluid,disabled=fluid!='Custom')
        eta = st.number_input('Viscosity η (mPa·s)',min_value=.000001,value=eta0,format='%.6f',key='eta_'+medium+'_'+fluid,disabled=fluid!='Custom')
        hydromodel = st.selectbox('Hydrodynamic function',sader.MODELS)
        geometry = (L,width,rho,eta,hydromodel)
        st.caption('Nominal geometry is editable. For PBS select Custom; water is only a proxy.')
        if gci_on and preset and preset!='Custom A' and not preset.startswith(probe+' '): st.warning('GCI and geometry presets refer to different cantilevers. Select matching inputs before comparing.')
    nominal = st.number_input('Reference k (N/m; optional)', min_value=0., value=26. if probe=='AC160' else .09, format='%.4f',key='nominal_'+str(probe))
    st.header('Frequency windows (kHz)')
    default_lo, default_hi = ((50.,250.) if medium=='Liquid' else (180.,420.)) if probe=='AC160' else ((8.,90.) if medium=='Liquid' else (50.,160.))
    lo = st.number_input('Fit lower', min_value=.001, value=default_lo, key=f'lo_{medium}_{probe}')
    hi = st.number_input('Fit upper', min_value=.002, value=default_hi, key=f'hi_{medium}_{probe}')
    il, ih = lo, hi
    method = 'Full fitted resonance'
    if thermal_on:
        follow = st.checkbox('Integration window = fit window', value=True)
        if not follow:
            il = st.number_input('Integration lower', min_value=.001, value=default_lo, key=f'il_{medium}_{probe}')
            ih = st.number_input('Integration upper', min_value=.002, value=default_hi, key=f'ih_{medium}_{probe}')
        method = st.radio('Thermal area', ['Full fitted resonance', 'Measured finite-window area', 'Measured area + fitted tails'])
    frequency_mode = st.radio('Natural frequency f₀', ['Automatic fit', 'Manual (fixed f₀)'], help='Manual locks f₀; Q, area and background are refitted. f₀ is not the PSD maximum.')
    frequency_slot = st.empty()
    st.header('Spectrum')
    n = st.selectbox('Welch FFT samples', [1024,2048,4096,8192,16384,32768,65536,131072], index=4, help='Frequency resolution = sample rate / FFT samples. Hann window and 50% overlap are fixed.')
    extra = st.checkbox('Fit extra white noise floor', value=True) if v is not None else True
    weighting = st.selectbox('Fit objective', ['Welch likelihood', 'Linear PSD', 'Log PSD'], help='Welch likelihood accounts for the PSD variance scaling with its mean. Linear emphasizes large PSD values; log reproduces v6.')
    reject = st.checkbox('Exclude narrow spikes from fit', value=True)
    threshold = st.slider('Spike threshold (dB above local PSD)', 4., 12., 5., .5)
    view = st.radio('Display range', ['Resonance detail', 'Full spectrum'])
    axis = st.radio('Overview PSD scale', ['Linear', 'Log'])
    with st.expander('Advanced'):
        colored = st.checkbox('Fit extra 1/f background', value=False, disabled=not extra) and extra
        all_heights = st.checkbox('Show full spike heights', value=False)
        residual_plot = st.checkbox('Show fit residuals', value=False)
        infer = st.checkbox('Show GCI-inferred InvOLS', value=True) if gci_on else False
        temp = st.number_input('Temperature (K)', min_value=1., value=298.) if thermal_on or infer else 298.
        corr = st.number_input('Optical lever correction', min_value=.001, value=.8174, format='%.5f') if thermal_on or infer else .8174
        fs = st.number_input('Fallback sample rate (Hz)', min_value=1., value=952380.952381)
    sweep = st.button('Check window / FFT sensitivity')

if gci_on and sader_on and probe in sader.GEOMETRY and preset and preset != 'Custom A' and not preset.startswith(probe+' '):
    a_nano = None
if u is None:
    st.info('Drop a cantilever recording in the sidebar.')
    st.stop()
if gci_on and not a_nano:
    st.warning('GCI not calculated: select a matching probe coefficient or enter a validated custom A. Other selected methods remain available.')
    gci_on = False
    if not thermal_on and not sader_on: st.stop()
try:
    def uploaded(obj):
        blob = obj.getvalue()
        key = obj.file_id if hasattr(obj, 'file_id') else hashlib.sha256(blob).hexdigest()
        return key, load(key, blob)
    sk, sa = uploaded(u)
    bk, ba = uploaded(v) if v is not None else (None, None)
    if bk is not None and sk == bk:
        raise ValueError('Select distinct cantilever and detector recordings.')
    def spectra(nn):
        return psd(sk, sa, fs, nn, mode, False), (psd(bk, ba, fs, nn, mode, True) if ba is not None else None)
    def detect(ss, bb, nn):
        return spike_scan((sk,bk,fs,nn,mode), ss, bb, threshold)
    def fitted(ss, bb, nn, lower, upper, fixed_khz=None):
        ex = tuple((z['lo_Hz'],z['hi_Hz']) for z in detect(ss,bb,nn)) if reject else ()
        return fit((sk,bk,fs,nn,mode,extra), ss, bb, lower*1000, upper*1000, mode, extra, weighting, ex, colored, None if fixed_khz is None else fixed_khz*1000)
    s, b = spectra(n)
    if b is not None and abs(b[2]['sum_mean']) > .05:
        raise ValueError('Detector background SUM is not near zero. Select a laser-OFF recording.')
    spikes = detect(s,b,n)
    automatic = fitted(s,b,n,lo,hi)
    auto_res = automatic['fit']['results'][0]
    auto_khz = auto_res['f0_Hz']/1000
    # Include fit settings in the widget identity so a new recording or fit
    # automatically initializes the slider to its own unconstrained solution.
    context=(sk,bk,fs,n,mode,lo,hi,extra,weighting,reject,threshold,colored)
    slider_key='f0_'+hashlib.sha256(repr(context).encode()).hexdigest()[:20]
    fixed_khz=None
    with frequency_slot.container():
        st.caption(f"Automatic f₀: {auto_khz:.3f} kHz · peak: {auto_res['peak_Hz']/1000:.3f} kHz")
        if frequency_mode == 'Manual (fixed f₀)':
            step=.01 if hi-lo>.05 else .0001
            low=float(round((np.floor(lo/step+1e-9)+1)*step,6))
            high=float(round((np.ceil(hi/step-1e-9)-1)*step,6))
            if high<=low: raise ValueError('Fit window too narrow for frequency slider.')
            def reset_frequency():
                st.session_state[slider_key]=float(np.clip(round(auto_khz/step)*step,low,high))
            if slider_key not in st.session_state: reset_frequency()
            fixed_khz=st.slider('Fixed f₀ (kHz)',min_value=low,max_value=high,step=float(step),format='%.4f' if step<.01 else '%.2f',key=slider_key)
            st.button('Reset f₀ to automatic',on_click=reset_frequency)
    r = automatic if fixed_khz is None else fitted(s,b,n,lo,hi,fixed_khz)
    f = r['f']
    limit = min(s[0][-1], b[0][-1] if b is not None else s[0][-1])/1000
    mask = (f>=il*1000)&(f<=ih*1000)&np.isfinite(r['clean'])
    if thermal_on and (il>=ih or mask.sum()<2 or ih>limit):
        raise ValueError('Invalid integration window.')
except Exception as e:
    st.error(str(e)); st.stop()

res = r['fit']['results'][0]
model = r['fit']['modes'][0]
area = res['area']
line_mask = np.zeros_like(f,dtype=bool)
for z in spikes:
    line_mask |= (f>=z['lo_Hz']) & (f<=z['hi_Hz'])
# Keep the displayed PSD intact; use fitted thermal continuum only in flagged bins
# for direct integration when interference exclusion is enabled.
integration_psd = np.where(line_mask,model,r['clean']) if reject else r['clean']
direct = trapezoid(integration_psd[mask], f[mask])
bandmodel = trapezoid(model[mask], f[mask])
tails = max(0, area-bandmodel)
def kval(a):
    return calibration(a,inv,temp,corr)['k_N_m'] if thermal_on and a>0 else np.nan
chosen = {'Full fitted resonance':area, 'Measured finite-window area':direct, 'Measured area + fitted tails':direct+tails}[method]
kt = kval(chosen)
kg = stiffness(res['f0_Hz'],res['Q'],a_nano) if gci_on else np.nan
ks, re, gi = (np.nan,np.nan,np.nan)
if sader_on:
    try:
        ks,re,gi = map(float,sader.calculate(res['f0_Hz'],res['Q'],*geometry))
    except ValueError as e:
        st.error(str(e))
valid = r['fit']['success'] and not r['fit']['at_bound'] and res['Q']>1/np.sqrt(2)
metrics = []
if thermal_on: metrics.append(('Thermal k (N/m)', f'{kt:.4f}' if np.isfinite(kt) else '—'))
if gci_on: metrics.append(('Sader–GCI k (N/m)', f'{kg:.4f}'))
if sader_on: metrics.append(('Conventional Sader k (N/m)', f'{ks:.4f}' if np.isfinite(ks) else '—'))
metrics += [('f₀ (kHz)',f"{res['f0_Hz']/1000:.2f}"),('fₘₐₓ (kHz)',f"{res['peak_Hz']/1000:.2f}"),('Q',f"{res['Q']:.2f}")]
for col,(label,value) in zip(st.columns(len(metrics)),metrics): col.metric(label,value if valid else '—')
if fixed_khz is not None:
    st.caption(f"Manual f₀ constraint · Q, area and background refitted. Fit residual RMS: {r['fit']['rms_residual']:.4g} (automatic: {automatic['fit']['rms_residual']:.4g}).")
if sader_on and np.isfinite(ks):
    st.caption(f'Conventional Sader: Re = {re:.3g} · Γᵢ = {gi:.4g} · L/b = {geometry[0]/geometry[1]:.2f}')
    for warning in sader.warnings(res['f0_Hz'],res['Q'],*geometry): st.warning(warning)
if not valid: st.warning('Unreliable fit: adjust the fit limits to isolate the fundamental resonance.')
if gci_on and valid and infer:
    implied = inferred_invols(area,kg,temp,corr)
    st.caption(f'GCI-inferred InvOLS: {implied:.1f} nm/V or nm/unit (conditional on full fitted area and optical correction).')
if valid:
    compare = []
    if thermal_on and gci_on and np.isfinite(kt): compare.append(f'Thermal / GCI = {kt/kg:.2f}×')
    if sader_on and gci_on and np.isfinite(ks): compare.append(f'Sader / GCI = {ks/kg:.2f}×')
    if nominal: compare.append(f'Reference k = {nominal:g} N/m')
    if compare: st.caption(' · '.join(compare))
if res['f0_Hz']/res['Q']/s[2]['df'] < 5:
    st.warning('Resonance linewidth spans fewer than five FFT bins. Increase Welch FFT samples to resolve Q.')
if not s[2]['measured'] or (b is not None and not b[2]['measured']): st.warning('Fallback sample rate used for a file without timestamps.')
if b is None: st.caption('No detector file: fitted constant background only.')
if gci_on and preset and preset.startswith('AC10') and limit < (1000 if medium=='Air' else 500): st.warning('AC10 resonance is typically at or above this acquisition bandwidth. Check aliasing; do not use an aliased peak.')

# Stable PSD units regardless of calibration method or entered InvOLS.
x=f/1000
unit='V²/Hz' if mode=='Raw DIFF' else 'normalized signal²/Hz'
colors={'signal':'#2563eb','detector':'#d97706','bg':'#64748b','fit':'#059669'}
fig=make_subplots(rows=2,cols=1,shared_xaxes=True,vertical_spacing=.10,subplot_titles=('Measured PSD and background','Background-subtracted PSD'))
traces=[(r['p'],'Cantilever',colors['signal'],1,'solid'),(r['fit']['background'],'Total background',colors['bg'],1,'dash'),(r['fit']['total'],'Total fit',colors['fit'],1,'solid'),(r['clean'],'Subtracted PSD',colors['signal'],2,'solid'),(model,'First resonance fit',colors['fit'],2,'solid')]
if r['measured'] is not None: traces.insert(1,(r['measured'],'Detector (scaled)',colors['detector'],1,'dot'))
for y,label,color,row,dash in traces:
    yy=np.where(y>0,y,np.nan) if row==1 and axis=='Log' else y
    fig.add_scatter(x=x,y=yy,name=label,line=dict(color=color,width=1.3,dash=dash),row=row,col=1)
if thermal_on:
    shade=model if method=='Full fitted resonance' else integration_psd
    fig.add_scatter(x=x[mask],y=shade[mask],fill='tozeroy',fillcolor='rgba(5,150,105,.22)',line=dict(width=0),name='Area in integration window',row=2,col=1)
for row in (1,2):
    if thermal_on: fig.add_vrect(x0=il,x1=ih,fillcolor='#059669',opacity=.07,line_width=0,row=row,col=1)
    else: fig.add_vrect(x0=lo,x1=hi,fillcolor='#64748b',opacity=.07,line_width=0,row=row,col=1)
    for xx in (lo,hi): fig.add_vline(x=xx,line_dash='dot',line_color='#64748b',row=row,col=1)
    fig.add_vline(x=res['f0_Hz']/1000,line_dash='dash',line_color=colors['fit'],row=row,col=1)
    if res['Q']>1/np.sqrt(2):
        fig.add_vline(x=res['peak_Hz']/1000,line_dash='dashdot',line_color='#a855f7',row=row,col=1)
    if fixed_khz is not None:
        fig.add_vline(x=auto_khz,line_dash='dot',line_color='#94a3b8',row=row,col=1)
# Legend keys for frequency markers, without duplicating traces in both panels.
for label,color,dash in [('Natural f₀',colors['fit'],'dash'),('PSD maximum fₘₐₓ','#a855f7','dashdot')]+([('Automatic f₀','#94a3b8','dot')] if fixed_khz is not None else []):
    fig.add_scatter(x=[None],y=[None],mode='lines',line=dict(color=color,dash=dash),name=label,row=1,col=1)
fig.add_hline(y=0,line_dash='dot',row=2,col=1)
xmin=0 if view=='Full spectrum' else max(0,min(lo,il)*.5)
xmax=limit if view=='Full spectrum' else min(limit,max(hi,ih)*1.12)
visible=(x>=xmin)&(x<=xmax)
# In linear detail view use a common y range for direct comparison; signed residuals retained.
if view=='Resonance detail':
    vals=np.concatenate([y[visible] for y in (r['p'],r['clean'],r['fit']['total'])]); vals=vals[np.isfinite(vals)]
    lower=min(0,float(np.percentile(vals,1))*1.2); upper=max(1e-30,float(np.percentile(vals,99.5))*1.3,float(np.nanmax(r['fit']['total'][visible]))*1.05)
    if all_heights: lower=min(lower,float(vals.min())*1.05); upper=max(upper,float(vals.max())*1.05)
    fig.update_yaxes(range=[lower,upper],row=2,col=1)
    if axis=='Linear': fig.update_yaxes(range=[lower,upper],row=1,col=1)
    else:
        pos=r['p'][visible]; pos=pos[np.isfinite(pos)&(pos>0)]
        if len(pos): fig.update_yaxes(range=[np.log10(np.percentile(pos,2)*.5),np.log10(max(np.percentile(pos,99.5)*2,upper))],row=1,col=1)
# Mark classified peaks and their excluded frequency bands in both panels.
spike_colors={'Both':'#e11d48','Laser ON only detected':'#a855f7','Detector only detected':'#d97706','Not checked':'#94a3b8'}
for status,color in spike_colors.items():
    subset=[z for z in spikes if z['status']==status and xmin<=z['f_Hz']/1000<=xmax]
    if not subset: continue
    for row in (1,2):
        for z in subset:
            xx=z['f_Hz']/1000
            if reject: fig.add_vrect(x0=z['lo_Hz']/1000,x1=z['hi_Hz']/1000,fillcolor=color,opacity=.10,line_width=0,row=row,col=1)
            fig.add_vline(x=xx,line_width=.8,line_dash='dot',line_color=color,opacity=.7,row=row,col=1)
        if row==1:
            yy=[np.interp(z['f_Hz'],f,r['p']) if z['on_Hz'] is not None else np.interp(z['f_Hz'],f,r['measured']) for z in subset]
            if view=='Resonance detail' and axis=='Linear': yy=np.minimum(yy,upper*.97)
            fig.add_scatter(x=[z['f_Hz']/1000 for z in subset],y=yy,mode='markers',marker=dict(color=color,size=7,symbol='triangle-down'),name=status,customdata=[[z['on_dB'],z['off_dB']] for z in subset],hovertemplate='%{x:.3f} kHz<br>ON excess: %{customdata[0]:.1f} dB<br>OFF excess: %{customdata[1]:.1f} dB<extra></extra>',row=1,col=1)
fig.update_yaxes(type=axis.lower(),title_text=f'PSD ({unit})',row=1,col=1)
fig.update_yaxes(type='linear',title_text=f'PSD ({unit})',row=2,col=1)
fig.update_xaxes(range=[xmin,xmax]); fig.update_xaxes(title_text='Frequency (kHz)',row=2,col=1)
fig.update_layout(height=750,legend=dict(orientation='h',y=-.13),margin=dict(l=85,r=20,t=55,b=100),hovermode='x unified')
st.plotly_chart(fig,use_container_width=True)
show_frequency_relation(st, res)
if thermal_on:
    st.caption(f'Green = integration window ({100*bandmodel/area:.1f}% of fitted power); dotted = fit limits. Full-fit area includes tails.')
else:
    st.caption('Shaded = fit window. Sader methods do not integrate the peak.')

if reject and thermal_on and method!='Full fitted resonance':
    st.caption('Flagged interference bins in measured integration are replaced by fitted thermal PSD; original data remain unchanged.')
if view=='Resonance detail' and not all_heights:
    st.caption('Extreme spikes may be clipped in detail view; enable full spike heights in Advanced.')
if residual_plot:
    rr=go.Figure(); ratio=r['p']/r['fit']['total']
    rr.add_scatter(x=x,y=ratio,name='Measured / model',line=dict(color=colors['signal'],width=1))
    rr.add_hline(y=1,line_dash='dash'); rr.update_xaxes(range=[xmin,xmax],title='Frequency (kHz)'); rr.update_yaxes(title='PSD ratio',range=[0,3]); rr.update_layout(height=240,margin=dict(l=85,r=20,t=15,b=40)); st.plotly_chart(rr,use_container_width=True)
with st.expander('Spectral spikes', expanded=True):
    shown=[z for z in spikes if xmin<=z['f_Hz']/1000<=xmax]
    if shown:
        table=pd.DataFrame([{'Frequency (kHz)':z['f_Hz']/1000,'Laser ON (kHz)':None if z['on_Hz'] is None else z['on_Hz']/1000,'Detector (kHz)':None if z['off_Hz'] is None else z['off_Hz']/1000,'ON excess (dB)':z['on_dB'],'OFF excess (dB)':z['off_dB'],'Classification':z['status']} for z in shown])
        st.dataframe(table.round(3),hide_index=True,use_container_width=True)
    else: st.caption('No narrow lines detected at this threshold in the displayed range.')
    st.caption('Detection uses local PSD excess and narrow width; a frequency match is not proof of a common source. Non-detection is not proof of absence. Matching tolerance: three FFT bins of the coarser grid or combined half-width, whichever is larger.')
    if b is None: st.caption('Upload a detector-only recording to compare peaks.')
show_equations(st, mode, weighting, thermal_on, gci_on, method, res, area, chosen, inv, temp, corr, a_nano, reject, colored, b is not None, extra, n, s[2])
if sader_on:
    with st.expander('Conventional Sader equations and symbols',expanded=True):
        st.latex(r'k_S=0.1906\rho Lb^2 Q(2\pi f_0)^2\Gamma_i(\mathrm{Re}),\qquad \mathrm{Re}=\rho(2\pi f_0)b^2/(4\eta)')
        st.caption('L: free length (m); b: width (m); ρ: density (kg/m³); η: dynamic viscosity (Pa·s); Q: fitted quality factor; f₀: fitted SHO frequency (Hz), used as the weak-damping resonance approximation; Γᵢ: dissipative hydrodynamic function.')
        st.latex(r'\Gamma_{\rm rect}=\Omega(\mathrm{Re})\left[1+\frac{4iK_1(-i\sqrt{i\mathrm{Re}})}{\sqrt{i\mathrm{Re}}K_0(-i\sqrt{i\mathrm{Re}})}\right]')
        st.latex(r'\Gamma_{i,\rm Maali}=3.8018/\sqrt{2\mathrm{Re}}+2.7364/(2\mathrm{Re})')
        st.caption('K₀, K₁: modified Bessel functions; Ω: rectangular correction (Sader 1998, Eqs. 21–22). Selected model: '+geometry[-1]+'. This changes the calibration equation, not the SHO fit.')
        st.markdown('[Sader 1999](https://doi.org/10.1063/1.1150021) · [Sader 1998](https://doi.org/10.1063/1.368002) · [Maali 2005](https://doi.org/10.1063/1.1873060)')
if valid:
    @st.fragment
    def parameter_sensitivity_panel():
        show_sensitivity(st,scenarios(res['f0_Hz'],res['Q'],chosen if thermal_on else None,inv,temp,corr,a_nano if gci_on else None,geometry if sader_on and np.isfinite(ks) else None))
    parameter_sensitivity_panel()
show_theory(st, res, inv, kt, kg, s[2], n, il, ih)

if sweep:
    def results(rr):
        rr0=rr['fit']['results'][0]
        if not rr['fit']['success'] or rr['fit']['at_bound'] or rr0['Q']<=1/np.sqrt(2): return None
        vals={}
        if thermal_on: vals['Thermal (full fit)']=kval(rr0['area'])
        if gci_on: vals['Sader–GCI']=stiffness(rr0['f0_Hz'],rr0['Q'],a_nano)
        if sader_on: vals['Conventional Sader']=float(sader.calculate(rr0['f0_Hz'],rr0['Q'],*geometry)[0])
        return vals
    def draw(rows, label, logarithmic=False):
        if not rows: return
        sf=go.Figure()
        for key in rows[0][1]: sf.add_scatter(x=[z[0] for z in rows],y=[z[1][key] for z in rows],name=key,mode='lines+markers')
        sf.update_layout(xaxis_title=label,yaxis_title='k (N/m)',height=300,legend=dict(orientation='h'))
        if logarithmic: sf.update_xaxes(type='log')
        st.plotly_chart(sf,use_container_width=True)
    rows=[]
    for nn in (2048,4096,8192,16384,32768,65536):
        try:
            ss,bb=spectra(nn); z=results(fitted(ss,bb,nn,lo,hi,fixed_khz))
            if z is not None: rows.append((nn,z))
        except ValueError: continue
    draw(rows,'FFT samples',True)
    rows=[]
    for fac in (.5,.75,1,1.25,1.5):
        center=res['f0_Hz']/1000; l=max(.001,center+(lo-center)*fac); h=min(limit,center+(hi-center)*fac)
        try:
            z=results(fitted(s,b,n,l,h,fixed_khz))
            if z is not None: rows.append((f'{l:.1f}–{h:.1f}',z))
        except ValueError: continue
    draw(rows,'Fit window (kHz)')

with st.sidebar:
    st.caption(f"fs = {s[2]['fs']/1000:.3f} kHz · Δf = {s[2]['df']:.2f} Hz")
    export=pd.DataFrame(dict(f_Hz=f,cantilever_PSD=r['p'],background_PSD=r['fit']['background'],subtracted_PSD=r['clean'],resonance_PSD=model,interference_bin=line_mask,integration_PSD=integration_psd,integration_bin=mask if thermal_on else False,fit_bin=r['fit']['mask']))
    if r['measured'] is not None: export['detector_scaled_PSD']=r['measured']
    st.download_button('Export spectrum CSV',export.to_csv(index=False),'spectrum.csv')
    st.download_button('Export spectral spikes CSV',pd.DataFrame(spikes,columns=['f_Hz','on_Hz','off_Hz','on_dB','off_dB','status','lo_Hz','hi_Hz']).to_csv(index=False),'spikes.csv')
    summary=dict(active_methods=[m for m,on in [('thermal',thermal_on),('gci',gci_on),('conventional_sader',sader_on)] if on],frequency_mode=frequency_mode,automatic_f0_Hz=auto_res['f0_Hz'],fixed_f0_Hz=None if fixed_khz is None else fixed_khz*1000,peak_Hz=res['peak_Hz'],fit_residual_rms=r['fit']['rms_residual'],automatic_fit_residual_rms=automatic['fit']['rms_residual'],fit_objective=weighting,exclude_spikes=reject,spike_threshold_dB=threshold,colored_background=colored,method=selected,medium=medium,signal=mode,fit_valid=bool(valid),f0_Hz=res['f0_Hz'],Q=res['Q'],fs_Hz=s[2]['fs'],welch_samples=n,fit_window_kHz=[lo,hi],background=('measured' if b is not None else 'fitted white'),thermal_k_N_m=float(kt) if valid and np.isfinite(kt) else None,gci_k_N_m=float(kg) if valid and np.isfinite(kg) else None)
    if thermal_on: summary.update(invols_nm=inv,temperature_K=temp,correction=corr,integration_window_kHz=[il,ih],thermal_area_method=method)
    if gci_on: summary.update(gci_preset=preset,A_nN_s1p3_per_m=a_nano,gci_inferred_invols_nm=inferred_invols(area,kg,temp,corr) if valid and infer else None)
    if gci_on and infer: summary.update(temperature_K=temp,correction=corr)
    if sader_on: summary.update(sader_k_N_m=ks if valid and np.isfinite(ks) else None,sader_geometry_preset=probe,sader_length_um=L,sader_width_um=width,sader_density_kg_m3=rho,sader_viscosity_mPa_s=eta,sader_hydrodynamic_function=hydromodel,sader_Re=re if np.isfinite(re) else None,sader_gamma_i=gi if np.isfinite(gi) else None,sader_warnings=sader.warnings(res['f0_Hz'],res['Q'],*geometry) if np.isfinite(ks) else ['Nonphysical result'])
    st.download_button('Export calibration JSON',json.dumps(summary,indent=2),'calibration.json')
