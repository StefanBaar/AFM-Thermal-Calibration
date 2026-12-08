import io, zipfile, pathlib, json, hashlib
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from thermal import read_csv, spectrum, fit_psd, calibration, common_mean, peak_candidates
from reporting import png_zip, html_report, pdf_report
from scipy.integrate import trapezoid

st.set_page_config(page_title='AFM thermal calibration', layout='wide')
st.title('AFM thermal calibration')
st.caption('Raw DIFF / SUM · FPGA timestamps · one-sided PSD · spring constant | v3.0')
with st.expander('Quick start / step-by-step guide'):
    st.markdown((pathlib.Path(__file__).parent / 'docs' / 'USER_GUIDE.md').read_text(encoding='utf-8'))

@st.cache_data(show_spinner=False, max_entries=32)
def calculate(blob, member, fs, clock, n, overlap, window, mode, gain, dark):
    if member:
        with zipfile.ZipFile(io.BytesIO(blob)) as z, z.open(member) as file:
            a = read_csv(file)
    else:
        a = read_csv(io.BytesIO(blob))
    return spectrum(a, fs, clock, n, overlap, window, mode, gain, dark)

with st.sidebar:
    st.header('Data & acquisition')
    uploads = st.file_uploader('CSV / extensionless recording / ZIP', accept_multiple_files=True)
    local = st.text_input('Or local file / directory path', '', help='Path on the computer running Streamlit; useful for large files.')
    fs = st.number_input('Fallback sample rate (Hz)', min_value=1., value=952380.952381, format='%.6f', help='Used only for two-column recordings; old AC40 recordings may be near 207 kHz.')
    clock = st.number_input('FPGA clock (Hz)', min_value=1., value=40000000.)
    n = st.selectbox('Welch segment samples', [1024, 2048, 4096, 8192, 16384, 32768, 65536, 131072], index=5)
    overlap = st.slider('Overlap (%)', 0, 90, 50) / 100
    window = st.selectbox('Window', ['hann', 'blackman', 'boxcar'])
    st.header('Calibration')
    mode = st.selectbox('Signal convention', ['2 DIFF / SUM', 'DIFF / SUM', 'Raw DIFF', '2 DIFF / mean SUM', 'DIFF / mean SUM'])
    gain = st.number_input('Additional signal gain', min_value=.000001, value=1., format='%.6f')
    invols = st.number_input('InvOLS (nm/V or nm/unit)', min_value=.001, value=150.)
    temp = st.number_input('Temperature (K)', min_value=1., value=298.)
    correction = st.number_input('First-mode correction C', min_value=.0001, value=.8174, format='%.5f', help='Approximate for rectangular beam with static InvOLS and near-tip optical detection; use validated geometry-specific factor.')
    nominal = st.number_input('Nominal k (N/m; comparison only)', min_value=0., value=.09, format='%.4f')
    inv_unc = st.number_input('InvOLS uncertainty (%)', min_value=0., value=5.)

sources = {}
def add_blob(name, blob):
    if zipfile.is_zipfile(io.BytesIO(blob)):
        with zipfile.ZipFile(io.BytesIO(blob)) as z:
            for m in z.infolist():
                base = pathlib.PurePosixPath(m.filename).name
                if not m.is_dir() and not base.startswith('.') and '__MACOSX' not in m.filename and pathlib.PurePosixPath(base).suffix.lower() in ('', '.csv', '.txt', '.dat'):
                    sources[f'{name} / {m.filename}'] = (blob, m.filename)
    else:
        sources[name] = (blob, None)
for u in (uploads or []):
    add_blob(u.name, u.getvalue())
if local:
    path = pathlib.Path(local).expanduser()
    try:
        if path.is_file():
            add_blob(str(path), path.read_bytes())
        elif path.is_dir():
            for p in sorted(path.iterdir()):
                if p.is_file() and not p.name.startswith('.') and p.suffix.lower() in ('', '.csv', '.txt', '.dat', '.zip'):
                    add_blob(str(p), p.read_bytes())
        else:
            st.error('Local path not found.')
    except Exception as e:
        st.error(str(e))
if not sources:
    st.info('Select a recording or archive in the sidebar. Both your older two-column and new four-column CSV formats are supported.')
    st.stop()
with st.sidebar:
    selected = st.multiselect('Thermal recordings', list(sources), default=[next(iter(sources))])
    bg_names = st.multiselect('Background recordings (raw DIFF)', list(sources), help='Laser-off or rigid-chip background. Measured PSD is scaled to match signal convention using mean SUM of thermal file.')
    bg_type = st.radio('Background type', ['Laser off / raw DIFF', 'Rigid chip / same signal convention']) if bg_names else 'Laser off / raw DIFF'
if not selected:
    st.stop()
if set(selected) & set(bg_names):
    st.error('Choose distinct thermal and background recordings.')
    st.stop()
def get(name, dark=False):
    b, m = sources[name]
    return calculate(b, m, fs, clock, n, overlap, window, mode, gain, dark)
try:
    with st.spinner('Reading recordings and calculating spectra…'):
        data = {name: get(name) for name in selected}
        backgrounds = [get(name, bg_type.startswith('Laser off')) for name in bg_names]
except Exception as e:
    st.error(str(e))
    st.stop()
info = pd.DataFrame([dict(file=name, **v[4]) for name, v in data.items()])
st.subheader('Acquisition diagnostics')
st.dataframe(info, hide_index=True)
if any(not v[4]['uniform'] for v in backgrounds):
    st.error('Background recordings have nonuniform timestamps. Exclude them before calibration.')
    st.stop()
if not info.uniform.all():
    st.error('Nonuniform timestamps detected. Standard Welch PSD is not valid for these recordings. Exclude them before calibration.')
    st.stop()
if not info.measured.all():
    st.warning('Some files have no timestamps. Their frequency axes use the fallback rate; check it for each acquisition session.')
if info.tick_mismatch.fillna(0).gt(0).any():
    st.warning('Absolute tick intervals differ from reported loop ticks. Possible skipped loop iterations; inspect timing.')
if bg_type.startswith('Laser off') and bg_names:
    st.caption('Laser-off reference captures electronics only, not laser-on optical noise. Scale is approximate for time-dependent normalization.')
nyq = min(v[0][-1] for v in data.values()) / 1000
st.subheader('Select a resonance and fitting range')
preview_name=st.selectbox('Preview recording', list(data))
fprev, pprev, _, _, _=data[preview_name]
pre=go.Figure()
keep=fprev>0
pre.add_scatter(x=fprev[keep]/1000,y=pprev[keep],mode='lines+markers',marker=dict(size=2),name='Measured PSD')
pre.update_layout(height=430,dragmode='select',xaxis_title='Frequency (kHz)',yaxis=dict(title='Signal PSD (unit²/Hz)',type='log'))
st.caption('Use the box-select tool and drag across the resonance, including enough background on both sides. Then apply the range. Numeric limits below remain editable.')
event=st.plotly_chart(pre,use_container_width=True,key='range_preview_'+preview_name,on_select='rerun',selection_mode=('box',))
points=event.selection.points
xs=[float(pt['x']) for pt in points if 'x' in pt]
select_lo,select_hi=(min(xs),max(xs)) if len(xs)>1 else (0.,0.)
a,b,c=st.columns(3)
which=a.selectbox('Apply selection to',['Mode 1','Mode 2','Exclude interference'])
if b.button('Apply selected frequency range',disabled=select_hi<=select_lo):
    if which=='Exclude interference':
        old=st.session_state.get('exclude_text','')
        st.session_state['exclude_text']=(old+', ' if old else '')+f'{select_lo:.6g}:{select_hi:.6g}'
    else:
        tag='1' if which=='Mode 1' else '2'
        st.session_state['lo'+tag]=select_lo; st.session_state['hi'+tag]=select_hi
        st.session_state['f0'+tag]=float(fprev[(fprev/1000>=select_lo)&(fprev/1000<=select_hi)][np.argmax(pprev[(fprev/1000>=select_lo)&(fprev/1000<=select_hi)])]/1000)
        if not select_lo<st.session_state['f0'+tag]<select_hi: st.session_state['f0'+tag]=(select_lo+select_hi)/2
        if tag=='2': st.session_state['two_modes']=True
c.caption(f'Selected: {select_lo:.3f}–{select_hi:.3f} kHz' if select_hi>select_lo else 'No range selected')
with st.expander('Peak picking — candidate frequencies',expanded=True):
    a,b,c=st.columns(3)
    smooth=a.number_input('Smoothing FWHM (kHz)',min_value=.001,value=1.,format='%.3f')
    prom=b.number_input('Minimum prominence (dB)',min_value=.1,value=3.)
    peak_min=c.number_input('Minimum search frequency (kHz)',min_value=.001,value=1.)
    if st.button('Detect peaks',key='detect_peaks'):
        st.session_state['peak_request']=(preview_name,smooth,prom,peak_min)
    request=st.session_state.get('peak_request')
    if request==(preview_name,smooth,prom,peak_min):
        peaks=peak_candidates(fprev,pprev,smooth,prom,peak_min,nyq)[:25]
        if peaks:
            st.dataframe(pd.DataFrame(peaks),hide_index=True)
            chosen=st.selectbox('Choose candidate',list(range(len(peaks))),format_func=lambda i:f"{peaks[i]['peak_kHz']:.3f} kHz | prominence {peaks[i]['prominence_dB']:.2f} dB")
            target=st.radio('Use peak as initial guess for',['Mode 1','Mode 2'],horizontal=True)
            if st.button('Use selected peak'):
                tag='1' if target=='Mode 1' else '2'
                st.session_state['f0'+tag]=peaks[chosen]['peak_kHz']
                if tag=='2': st.session_state['two_modes']=True
            st.caption('Candidates can be electrical interference. The observed peak is not necessarily the undamped f₀; verify the guess and fit bounds.')
        else: st.info('No peaks found; reduce prominence or change smoothing.')
    else: st.caption('Click Detect peaks to update candidates for this recording and settings.')
st.subheader('Fit settings (kHz)')
for key,val in {'lo1':min(8.,nyq*.1),'hi1':min(90.,nyq*.9),'f01':min(31.,nyq*.4),'lo2':180.,'hi2':300.,'f02':235.,'two_modes':False,'exclude_text':''}.items():
    if key not in st.session_state: st.session_state[key]=val
c1,c2,c3,c4=st.columns(4)
lo=c1.number_input('Mode 1 lower',min_value=.001,key='lo1',format='%.6f')
hi=c2.number_input('Mode 1 upper',min_value=.001,key='hi1',format='%.6f')
f0=c3.number_input('Mode 1 f₀ guess',min_value=.001,key='f01',format='%.6f')
q=c4.number_input('Mode 1 Q guess',min_value=.11,value=1.8)
ranges=[(lo*1000,hi*1000)]; guesses=[(f0*1000,q)]
if st.checkbox('Fit second mode simultaneously',key='two_modes'):
    a,b,c,d=st.columns(4)
    lo2=a.number_input('Mode 2 lower',min_value=.001,key='lo2',format='%.6f'); hi2=b.number_input('Mode 2 upper',min_value=.001,key='hi2',format='%.6f'); f02=c.number_input('Mode 2 f₀ guess',min_value=.001,key='f02',format='%.6f'); q2=d.number_input('Mode 2 Q guess',min_value=.11,value=3.)
    if lo2<=hi: st.error('Mode bands must not overlap.'); st.stop()
    ranges.append((lo2*1000,hi2*1000)); guesses.append((f02*1000,q2))
if any(not (0<l<g[0]<h<=nyq*1000+1e-7) for (l,h),g in zip(ranges,guesses)):
    st.error('Each fitting range must contain its f₀ guess and remain below the common Nyquist frequency. Adjust the numbers above.'); st.stop()
choices = ['White', 'White + 1/f'] + (['Measured + white', 'Measured only'] if backgrounds else [])
col1, col2, col3 = st.columns(3)
bg = col1.selectbox('Background model', choices)
weight = col2.selectbox('Fit residual weighting', ['Log PSD', 'Relative PSD', 'Linear PSD'])
bg_mult = col3.number_input('Measured background PSD multiplier', min_value=0., value=1.)
exclude_text = st.text_input('Exclude interference bands (kHz), e.g. 61.0:61.3, 67.1:67.4', key='exclude_text')
try:
    excluded = [tuple(float(x) * 1000 for x in part.split(':')) for part in exclude_text.split(',') if part.strip()]
    if any(len(r) != 2 or r[0] >= r[1] for r in excluded):
        raise ValueError('Use lower:upper pairs.')
except Exception as e:
    st.error(f'Invalid exclusion bands: {e}')
    st.stop()
logx = st.checkbox('Logarithmic frequency axis', value=True)
show_subtracted_full = st.checkbox('Show subtracted spectrum on full frequency range', value=True)

rows = []
fits = {}
ref = {}
units = (invols * 1e-9) ** 2 * 1e24
for name, (f, p, ps, pdiff, i) in data.items():
    mb = None
    if backgrounds:
        arr = []
        for fb, pb, _, _, ib in backgrounds:
            factor = 1.
            if bg_type.startswith('Laser off') and mode != 'Raw DIFF':
                factor = ((2 if mode.startswith('2 ') else 1) / i['sum_mean']) ** 2
            arr.append(np.interp(f, fb, pb, left=np.nan, right=np.nan) * factor)
        mb = np.mean(arr, axis=0) * bg_mult
        ref[name] = mb
    try:
        result = fit_psd(f, p, ranges, guesses, excluded, bg, mb if bg.startswith('Measured') else None, weight)
        fits[name] = result
        r = result['results'][0]
        row = dict(file=name, fs_Hz=i['fs'], **r, **calibration(r['area'], invols, temp, correction),
                   fit_success=result['success'], at_bound=result['at_bound'], fit_rms=result['rms_residual'])
        if len(result['results']) > 1:
            r2 = result['results'][1]
            row.update(mode2_f0_Hz=r2['f0_Hz'], mode2_Q=r2['Q'], mode2_area_ratio=r2['area'] / r['area'])
        mask = (f >= ranges[0][0]) & (f <= ranges[0][1])
        other_modes = np.sum(result['modes'][1:], axis=0) if len(result['modes']) > 1 else 0.
        clean = p - result['background'] - other_modes
        use = mask & result['mask']
        clean = np.where(use, clean, result['modes'][0])
        area = trapezoid(clean[mask], f[mask])
        row['band_area'] = area
        row['band_k_N_m'] = calibration(area, invols, temp, correction)['k_N_m'] if area > 0 else np.nan
        rows.append(row)
    except Exception as e:
        st.error(f'{name}: {e}')
if not rows:
    st.stop()
table = pd.DataFrame(rows)
good = table.fit_success & ~table.at_bound
st.subheader('Spring constant estimates')
plots={}
quality_notes=['SHO approximation; geometry, InvOLS and detector response require independent validation.','Repeatability is not absolute uncertainty. Nominal k is comparison only.']
if not info.measured.all(): quality_notes.append('One or more sampling rates were assumed rather than measured.')
if bg_type.startswith('Laser off') and bg_names: quality_notes.append('Laser-off background does not capture all laser-on optical noise.')
if not good.all(): quality_notes.append('At least one fit failed or hit bounds.')
if len(fits)!=len(selected): quality_notes.append('One or more selected files failed fitting and are omitted from results.')
if (table.peak_background_ratio<.3).any(): quality_notes.append('At least one peak is weak relative to background.')
a, b, c, d = st.columns(4)
a.metric('Mean corrected k (N/m)', f"{table.k_N_m.mean():.5g}")
b.metric('Between-file SD', f"{table.k_N_m.std():.3g}" if len(table) > 1 else '—')
c.metric('Mean f₀ (kHz)', f"{table.f0_Hz.mean() / 1000:.3f}")
d.metric('Mean Q', f"{table.Q.mean():.3f}")
if not good.all():
    st.warning('Some fits failed convergence or hit parameter bounds. Do not accept those k values without reviewing the spectrum.')
if (table.peak_background_ratio < .3).any():
    st.warning('At least one fitted peak is weak relative to background; calibration may be poorly constrained.')
st.caption('Mean includes all displayed fits; SD is repeatability, not absolute uncertainty. band_k uses finite-band area only and can overestimate k; model-area k extrapolates full SHO area.')
st.dataframe(table, hide_index=True)

# Per-file k plot
kfig = go.Figure()
kfig.add_scatter(x=table['file'], y=table['k_N_m'], mode='markers+lines', name='Corrected k')
kfig.add_scatter(x=table['file'], y=table['apparent_k_N_m'], mode='markers+lines', name='Uncorrected k')
kfig.add_hline(y=table.k_N_m.mean(), line_dash='dash', annotation_text='Mean corrected k')
if nominal > 0:
    kfig.add_hline(y=nominal, line_dash='dot', annotation_text='Nominal k')
kfig.update_layout(height=340, xaxis_title='Recording', yaxis_title='k (N/m)')
st.plotly_chart(kfig, use_container_width=True)
plots['01_k_by_recording']=('Spring constant by recording',kfig)

# Average on a common grid, limited to the shared Nyquist bandwidth.
valid=list(fits)
def avg(getter): return common_mean([(data[nm][0],getter(nm)) for nm in valid])
fcommon,mean_signal=avg(lambda nm:data[nm][1])
_,mean_bg=avg(lambda nm:fits[nm]['background'])
_,mean_total=avg(lambda nm:fits[nm]['total'])
_,mean_mode1=avg(lambda nm:fits[nm]['modes'][0])
mean_subtracted=mean_signal-mean_bg
avgfig=go.Figure()
for y,label,dash in [(mean_signal,'Mean measured PSD',None),(mean_bg,'Mean fitted background','dash'),(mean_total,'Mean total fit','dot'),(mean_mode1,'Mean mode 1 fit','dashdot'),(mean_subtracted,'Mean measured − background (positive bins)','longdash')]:
    vals=np.where((fcommon>0)&(y>0),y*units,np.nan)
    avgfig.add_scatter(x=fcommon/1000,y=vals,name=label,mode='lines',line=dict(dash=dash) if dash else None,connectgaps=False)
if ref:
    _,y=avg(lambda nm:ref[nm])
    avgfig.add_scatter(x=fcommon/1000,y=np.where((fcommon>0)&(y>0),y*units,np.nan),name='Mean measured background',mode='lines')
for l,h in ranges: avgfig.add_vrect(x0=l/1000,x1=h/1000,fillcolor='gray',opacity=.08,line_width=0)
for l,h in excluded: avgfig.add_vrect(x0=l/1000,x1=h/1000,fillcolor='red',opacity=.12,line_width=0)
avgfig.update_layout(xaxis=dict(title='Frequency (kHz)',type='log' if logx else 'linear'),yaxis=dict(title='Displacement-equivalent PSD (pm²/Hz)',type='log'),height=500,legend=dict(orientation='h'))
st.subheader('Average spectrum across fitted files')
st.plotly_chart(avgfig,use_container_width=True)
plots['02_average_spectrum']=('Average spectrum',avgfig)

name = st.selectbox('Inspect spectrum', list(fits))
f, p, ps, pdiff, i = data[name]
r = fits[name]

def add_trace(fig, xarr, yarr, label, dash=None):
    keep=xarr>0
    y=np.where(np.isfinite(yarr)&(yarr>0),yarr*units,np.nan)
    fig.add_scatter(x=xarr[keep]/1000,y=y[keep],name=label,mode='lines',line=dict(dash=dash) if dash else None,connectgaps=False)

spec_tab, raw_tab, sub_tab = st.tabs(['Fit + background', 'Raw channels', 'Subtracted spectrum'])
with spec_tab:
    fig = go.Figure()
    add_trace(fig, f, p, 'Measured PSD')
    add_trace(fig, f, r['total'], 'Total fit')
    add_trace(fig, f, r['background'], 'Fitted background', 'dash')
    for j, mp in enumerate(r['modes']):
        add_trace(fig, f, mp, f'Mode {j + 1}', 'dot')
    if name in ref:
        add_trace(fig, f, ref[name], 'Measured background', 'dash')
    for l, h in ranges:
        fig.add_vrect(x0=l / 1000, x1=h / 1000, fillcolor='gray', opacity=.08, line_width=0)
    for l, h in excluded:
        fig.add_vrect(x0=l / 1000, x1=h / 1000, fillcolor='red', opacity=.12, line_width=0)
    fig.update_layout(xaxis=dict(title='Frequency (kHz)', type='log' if logx else 'linear'), yaxis=dict(title='Displacement-equivalent PSD (pm²/Hz)', type='log'), height=570, legend=dict(orientation='h'))
    st.plotly_chart(fig, use_container_width=True)
    plots['03_fit_background']=('Selected recording: fit and background',fig)

with raw_tab:
    fig2 = go.Figure()
    for label, yy in [('Raw DIFF', pdiff), ('Raw SUM', ps)]:
        fig2.add_scatter(x=f[1:] / 1000, y=yy[1:], name=label, mode='lines')
    fig2.update_layout(xaxis=dict(title='Frequency (kHz)', type='log' if logx else 'linear'), yaxis=dict(title='Raw PSD (V²/Hz)', type='log'), height=380)
    st.plotly_chart(fig2, use_container_width=True)
    plots['04_raw_channels']=('Selected recording: raw detector channels',fig2)

with sub_tab:
    others = np.sum(r['modes'][1:], axis=0) if len(r['modes']) > 1 else 0.
    subtracted = p - r['background']
    mode1_only = p - r['background'] - others
    signed=st.checkbox('Show signed residuals (linear PSD axis)',value=True)
    mask=(f>0) if show_subtracted_full else ((f>=ranges[0][0])&(f<=ranges[-1][1]))
    fig3=go.Figure()
    for y,label,dash in [(p,'Measured PSD',None),(r['background'],'Fitted background','dash'),(subtracted,'Measured − background',None),(mode1_only,'Mode 1 target',None),(r['modes'][0],'Mode 1 fit','dot')]:
        yy=y*units if signed else np.where(y>0,y*units,np.nan)
        fig3.add_scatter(x=f[mask]/1000,y=yy[mask],name=label,mode='lines',line=dict(dash=dash) if dash else None,connectgaps=False)
    if name in ref:
        yy=ref[name]*units
        fig3.add_scatter(x=f[mask]/1000,y=yy[mask],name='Measured reference background',mode='lines',line=dict(dash='dashdot'))
    if signed: fig3.add_hline(y=0,line_dash='dash')
    for l,h in ranges: fig3.add_vrect(x0=l/1000,x1=h/1000,fillcolor='gray',opacity=.08,line_width=0)
    for l,h in excluded: fig3.add_vrect(x0=l/1000,x1=h/1000,fillcolor='red',opacity=.12,line_width=0)
    fig3.update_layout(xaxis=dict(title='Frequency (kHz)',type='log' if logx else 'linear'),yaxis=dict(title='Displacement-equivalent PSD (pm²/Hz)',type='linear' if signed else 'log'),height=500,legend=dict(orientation='h'))
    st.plotly_chart(fig3,use_container_width=True)
    st.caption('Negative bins are real subtraction residuals, not zeroed. On log display they are hidden, not changed.')
    plots['05_subtracted_spectrum']=('Selected recording: background-subtracted spectrum',fig3)

st.subheader('Sensitivity to InvOLS')
s = np.linspace(invols * .5, invols * 2, 150)
k = table.k_N_m.mean() * (invols / s) ** 2
fig4 = go.Figure(go.Scatter(x=s, y=k, mode='lines', name='k vs InvOLS'))
fig4.add_vline(x=invols, line_dash='dash')
if nominal > 0:
    fig4.add_hline(y=nominal, line_dash='dot', annotation_text='Nominal k (not used in fit)')
fig4.update_layout(xaxis_title='InvOLS (nm/V or nm/unit)', yaxis_title='Corrected k (N/m)', height=320)
st.plotly_chart(fig4, use_container_width=True)
plots['06_invols_sensitivity']=('Sensitivity to InvOLS',fig4)
st.caption(f'InvOLS uncertainty alone gives approximately ±{2 * inv_unc:.1f}% relative k uncertainty (small-error approximation). Correction, background and model bias are additional.')

settings = dict(mode=mode, gain=gain, invols_nm=invols, T_K=temp, C=correction, fallback_fs=fs, clock=clock,
                nperseg=n, overlap=overlap, window=window, ranges_Hz=ranges, guesses=guesses,
                excluded_Hz=excluded, background=bg, background_type=bg_type, background_multiplier=bg_mult,
                weighting=weight, background_files=bg_names, thermal_files=selected)
exp = pd.DataFrame(dict(f_Hz=f, signal_PSD=p, raw_DIFF_PSD=pdiff, raw_SUM_PSD=ps,
                        background_PSD=r['background'], total_fit_PSD=r['total'],
                        mode1_PSD=r['modes'][0], subtracted_PSD=p-r['background'],
                        mode1_target_PSD=p-r['background']-(np.sum(r['modes'][1:],axis=0) if len(r['modes'])>1 else 0.),
                        fit_bin=r['mask']))
if len(r['modes']) > 1:
    exp['mode2_PSD'] = r['modes'][1]
if name in ref:
    exp['measured_background_PSD']=ref[name]
    exp['measured_minus_reference_PSD']=p-ref[name]
settings.update(source_sha256={nm:hashlib.sha256(sources[nm][0]).hexdigest() for nm in selected+bg_names},inspected_recording=name,app_version='3.0',sampling_diagnostics=info.to_dict(orient='records'),nominal_k=nominal,invOLS_uncertainty_percent=inv_unc,log_frequency=logx,signed_residuals=signed,full_subtracted=show_subtracted_full)
a, b, c = st.columns(3)
a.download_button('Download k results CSV', table.to_csv(index=False), 'thermal_results.csv')
b.download_button('Download selected spectrum CSV', exp.to_csv(index=False), 'thermal_spectrum.csv')
c.download_button('Download fit settings JSON', json.dumps(settings, indent=2), 'thermal_settings.json')
st.caption('SHO approximation: fluid-dependent damping, detector transfer function, aliasing, laser position and geometry-specific calibration are not automatically corrected. Second-mode area is reported without converting it into static k.')

st.subheader('Export figures and report')
st.caption('Exports contain the six current analysis figures, including the selected recording, results, settings and quality notes. HTML is standalone and interactive; PDF and PNG are static.')
# Generate lazily to keep routine fitting responsive. Recompute on each export request.
if st.button('Prepare PNG, HTML and PDF downloads'):
    with st.spinner('Rendering report and figures…'):
        try:
            st.session_state['report_exports']=(png_zip(plots),html_report(plots,table,settings,quality_notes),pdf_report(plots,table,settings,quality_notes))
            st.session_state['report_key']=json.dumps(settings,sort_keys=True,default=str)
        except Exception as e: st.error(f'Export failed: {e}'); st.session_state.pop('report_exports',None)
if st.session_state.get('report_key')==json.dumps(settings,sort_keys=True,default=str) and 'report_exports' in st.session_state:
    a,b,c=st.columns(3); z,h,pdf=st.session_state['report_exports']
    a.download_button('Download all figures (PNG ZIP)',z,'thermal_figures.zip','application/zip')
    b.download_button('Download HTML report',h,'thermal_report.html','text/html')
    c.download_button('Download PDF report',pdf,'thermal_report.pdf','application/pdf')
