import hashlib
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st
from simple import parse,calculate,analyze
from thermal import calibration
st.set_page_config(page_title='AFM thermal calibration',layout='wide')
st.title('AFM thermal calibration')
st.caption('One cantilever · one detector background · one fundamental resonance')
@st.cache_data(max_entries=4,show_spinner=False)
def load(key,_blob): return parse(_blob)
@st.cache_data(max_entries=32,show_spinner=False)
def psd(key,_a,fs,n,mode,dark): return calculate(_a,fs,n,mode,dark)
@st.cache_data(max_entries=64,show_spinner=False)
def fit(key,_s,_b,lo,hi,mode,extra): return analyze(_s,_b,lo,hi,mode,extra)
a,b=st.columns(2)
u=a.file_uploader('1. Cantilever recording (laser ON)',key='signal')
v=b.file_uploader('2. Detector-only recording (laser OFF)',key='background')
st.caption('Drop the original CSV or extensionless recording into each box. No path or additional file selection required.')
a,b,c=st.columns(3)
inv=a.number_input('InvOLS (nm/V)',min_value=.001,value=250.)
lo=b.number_input('Fit from (kHz)',min_value=.001,value=8.)
hi=c.number_input('Fit to (kHz)',min_value=.002,value=90.)
with st.expander('Advanced settings',expanded=False):
    n=st.selectbox('Welch segment samples',[1024,2048,4096,8192,16384,32768,65536,131072],index=3,help='FFT length; larger means finer frequency resolution but fewer averages.')
    st.caption('Hann window and 50% overlap fixed. Use the stability check below to compare segment sizes.')
    mode=st.selectbox('Signal used for InvOLS',['2 DIFF / SUM','DIFF / SUM','Raw DIFF','2 DIFF / mean SUM','DIFF / mean SUM'])
    extra=st.checkbox('Fit additional constant optical noise floor',value=True,help='Laser-off data measure electronic noise, not laser-on optical noise.')
    temp=st.number_input('Temperature (K)',min_value=1.,value=298.)
    corr=st.number_input('Optical lever correction',min_value=.001,value=.8174,format='%.5f')
    fs=st.number_input('Sampling rate for older files without timestamps (Hz)',min_value=1.,value=952380.952381)
if not u or not v: st.info('Drop both recordings above to begin.'); st.stop()
try:
    keys=[]; arrays=[]
    for obj in (u,v):
        blob=obj.getvalue(); key=hashlib.sha256(blob).hexdigest(); keys.append(key)
        with st.spinner('Loading '+obj.name): arrays.append(load(key,blob))
    if keys[0]==keys[1]: raise ValueError('Select two different recordings.')
    s=psd(keys[0],arrays[0],fs,n,mode,False); b=psd(keys[1],arrays[1],fs,n,mode,True)
    if abs(b[2]['sum_mean'])>.05: st.warning('Detector-only SUM is not near zero. Verify that this is a laser-off recording.')
    if not s[2]['measured'] or not b[2]['measured']: st.warning('A file has no timestamps. Verify the fallback sample rate.')
    key=(tuple(keys),fs,n,mode,extra)
    r=fit(key,s,b,lo*1000,hi*1000,mode,extra)
except Exception as e: st.error(str(e)); st.stop()
res=r['fit']['results'][0]; k=calibration(res['area'],inv,temp,corr)['k_N_m']
a,bcol,c=st.columns(3); a.metric('Spring constant k',f'{k:.4f} N/m'); bcol.metric('Natural frequency',f"{res['f0_Hz']/1000:.2f} kHz"); c.metric('Quality factor Q',f"{res['Q']:.3g}")
if not r['fit']['success'] or r['fit']['at_bound']: st.warning('Fit did not converge cleanly; change the fitting range before trusting k.')
if res['peak_background_ratio']<.3: st.warning('Weak resonance relative to background; k may be unreliable.')
f=r['f']/1000; units=(inv*1000)**2
fig=make_subplots(rows=2,cols=1,shared_xaxes=True,subplot_titles=('Measured spectrum and background','Background-subtracted spectrum and fitted resonance'),vertical_spacing=.11)
for y,label,row in [(r['p'],'Cantilever',1),(r['measured'],'Detector only (scaled)',1),(r['fit']['background'],'Total background',1),(r['fit']['total'],'Total fit',1),(r['clean'],'Measured − background',2),(r['fit']['modes'][0],'Fundamental fit',2)]:
    fig.add_scatter(x=f,y=y*units,name=label,mode='lines',row=row,col=1)
fig.add_hline(y=0,row=2,col=1,line_dash='dot'); fig.add_vrect(x0=lo,x1=hi,fillcolor='gray',opacity=.13,line_width=0,row='all',col=1)
fig.update_yaxes(type='log',title_text='pm²/Hz',row=1,col=1); fig.update_yaxes(title_text='pm²/Hz (signed)',row=2,col=1); fig.update_xaxes(title_text='Frequency (kHz)',row=2,col=1); fig.update_layout(height=650,legend=dict(orientation='h')); st.plotly_chart(fig,use_container_width=True)
st.caption('Shaded region = fit window. k uses the full fitted first-resonance area, not just the shaded region. Negative subtraction values are retained.')
with st.expander('Check reliability / Welch and window sensitivity'):
    st.write(f"Sampling: {s[2]['fs']/1000:.3f} kHz · FFT resolution: {s[2]['df']:.2f} Hz · {s[2]['segments']} segments. Model power inside window: {100*r['fraction']:.1f}%.")
    if r['band_area']>0: st.write(f"Direct finite-window k: {calibration(r['band_area'],inv,temp,corr)['k_N_m']:.4f} N/m (does not account for missing tails).")
    if st.button('Compare Welch sizes and fitting windows'):
        rows=[]
        for nn in (2048,4096,8192,16384,32768,65536):
            try:
                ss=psd(keys[0],arrays[0],fs,nn,mode,False); bb=psd(keys[1],arrays[1],fs,nn,mode,True); rr=fit((tuple(keys),fs,nn,mode,extra),ss,bb,lo*1000,hi*1000,mode,extra); rows.append(dict(samples=nn,k=calibration(rr['fit']['results'][0]['area'],inv,temp,corr)['k_N_m'],valid=rr['fit']['success'] and not rr['fit']['at_bound']))
            except ValueError: continue
        if rows: st.line_chart(pd.DataFrame(rows).set_index('samples')['k']); st.dataframe(rows)
        rows=[]
        for factor in (.5,.75,1,1.25,1.5):
            center=res['f0_Hz']/1000; l=max(.001,center+(lo-center)*factor); h=min(s[0][-1]/1000,b[0][-1]/1000,center+(hi-center)*factor)
            try:
                rr=fit(key,s,b,l*1000,h*1000,mode,extra); rows.append(dict(window=f'{l:.1f}–{h:.1f}',k=calibration(rr['fit']['results'][0]['area'],inv,temp,corr)['k_N_m'],valid=rr['fit']['success'] and not rr['fit']['at_bound']))
            except ValueError: continue
        if rows: st.line_chart(pd.DataFrame(rows).set_index('window')['k']); st.dataframe(rows)
    st.caption('Repeatability does not establish absolute accuracy. InvOLS, optical lever correction and fluid damping remain systematic uncertainties.')
export=pd.DataFrame(dict(f_Hz=r['f'],cantilever_PSD=r['p'],detector_scaled_PSD=r['measured'],background_PSD=r['fit']['background'],subtracted_PSD=r['clean'],resonance_PSD=r['fit']['modes'][0]))
st.download_button('Download spectrum CSV',export.to_csv(index=False),'spectrum.csv')
