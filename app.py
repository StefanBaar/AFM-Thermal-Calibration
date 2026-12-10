import hashlib
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st
from simple import parse,calculate,analyze
from thermal import calibration
from scipy.integrate import trapezoid
st.set_page_config(page_title='AFM thermal calibration',layout='wide')
st.title('AFM thermal calibration')
@st.cache_resource(max_entries=4,show_spinner=False)
def load(key,_blob): return parse(_blob)
@st.cache_data(max_entries=32,show_spinner=False)
def psd(key,_a,fs,n,mode,dark): return calculate(_a,fs,n,mode,dark)
@st.cache_data(max_entries=64,show_spinner=False)
def fit(key,_s,_b,lo,hi,mode,extra): return analyze(_s,_b,lo,hi,mode,extra)
with st.sidebar:
    st.header('Input data')
    u=st.file_uploader('Cantilever — laser ON',key='signal')
    v=st.file_uploader('Detector — laser OFF',key='background')
    st.header('Calibration')
    inv=st.number_input('InvOLS (nm/V or nm/unit)',min_value=.001,value=250.)
    mode=st.selectbox('InvOLS signal',['2 DIFF / SUM','DIFF / SUM','Raw DIFF','2 DIFF / mean SUM','DIFF / mean SUM'])
    nominal=st.number_input('Reference k (N/m)',min_value=0.,value=.09,format='%.4f')
    st.header('Frequency windows (kHz)')
    lo=st.number_input('Fit lower',min_value=.001,value=8.)
    hi=st.number_input('Fit upper',min_value=.002,value=90.)
    follow=st.checkbox('Integration window = fit window',value=True)
    il=lo if follow else st.number_input('Integration lower',min_value=.001,value=8.)
    ih=hi if follow else st.number_input('Integration upper',min_value=.002,value=90.)
    method=st.radio('k calculation',['Full fitted resonance','Measured finite-window area','Measured area + fitted tails'])
    st.header('Spectrum')
    n=st.selectbox('Welch FFT samples',[1024,2048,4096,8192,16384,32768,65536,131072],index=3,help='Frequency resolution = sample rate / FFT samples. Hann and 50% overlap are fixed.')
    extra=st.checkbox('Fit extra white noise floor',value=True)
    view=st.radio('Display range',['Resonance detail','Full spectrum'])
    axis=st.radio('Overview PSD scale',['Linear','Log'])
    with st.expander('Advanced'):
        temp=st.number_input('Temperature (K)',min_value=1.,value=298.)
        corr=st.number_input('Optical lever correction',min_value=.001,value=.8174,format='%.5f')
        fs=st.number_input('Fallback sample rate (Hz)',min_value=1.,value=952380.952381)
    sweep=st.button('Check window / FFT sensitivity')
if not u or not v: st.info('Select both recordings in the sidebar.'); st.stop()
try:
    keys=[]; arrays=[]
    for obj in (u,v):
        # UploadedFile ID is stable across reruns; avoid hashing tens of MB repeatedly.
        blob=obj.getvalue(); key=obj.file_id if hasattr(obj,'file_id') else hashlib.sha256(blob).hexdigest(); keys.append(key); arrays.append(load(key,blob))
    s=psd(keys[0],arrays[0],fs,n,mode,False); b=psd(keys[1],arrays[1],fs,n,mode,True)
    key=(tuple(keys),fs,n,mode,extra)
    r=fit(key,s,b,lo*1000,hi*1000,mode,extra)
    f=r['f']; mask=(f>=il*1000)&(f<=ih*1000)&np.isfinite(r['clean'])
    if il>=ih or mask.sum()<2 or ih*1000>min(s[0][-1],b[0][-1]): raise ValueError('Invalid integration window.')
except Exception as e: st.error(str(e)); st.stop()
res=r['fit']['results'][0]; model=r['fit']['modes'][0]; area=res['area']; direct=trapezoid(r['clean'][mask],f[mask]); bandmodel=trapezoid(model[mask],f[mask]); tails=max(0,area-bandmodel)
def kval(a): return calibration(a,inv,temp,corr)['k_N_m'] if a>0 else np.nan
chosen={'Full fitted resonance':area,'Measured finite-window area':direct,'Measured area + fitted tails':direct+tails}[method]
k=kval(chosen)
a,bcol,c,d=st.columns(4); a.metric('k (N/m)',f'{k:.4f}'); bcol.metric('f₀ (kHz)',f"{res['f0_Hz']/1000:.2f}"); c.metric('Q',f"{res['Q']:.2f}"); d.metric('Thermal power in window',f'{100*bandmodel/area:.1f}%')
if not r['fit']['success'] or r['fit']['at_bound'] or res['Q']<=.707: st.warning('Fit unreliable: no resolved resonance or fit at parameter bound.')
if abs(b[2]['sum_mean'])>.05: st.warning('Background SUM is not near zero.')
if not s[2]['measured'] or not b[2]['measured']: st.warning('Fallback sample rate used for a file without timestamps.')
if nominal and np.isfinite(k) and k>1.5*nominal: st.warning(f'k is {k/nominal:.2f}× reference; absolute calibration not verified.')
x=f/1000; units=(inv*1000)**2
colors={'signal':'#2563eb','detector':'#d97706','bg':'#64748b','fit':'#059669'}
fig=make_subplots(rows=2,cols=1,shared_xaxes=True,vertical_spacing=.10,subplot_titles=('Measured PSD and background','Background-subtracted PSD / integration'))
for y,label,color,row,dash in [(r['p'],'Cantilever',colors['signal'],1,'solid'),(r['measured'],'Detector (scaled)',colors['detector'],1,'dot'),(r['fit']['background'],'Total background',colors['bg'],1,'dash'),(r['fit']['total'],'Total fit',colors['fit'],1,'solid'),(r['clean'],'Subtracted PSD',colors['signal'],2,'solid'),(model,'First resonance fit',colors['fit'],2,'solid')]:
    yy=y*units; yy=np.where(yy>0,yy,np.nan) if row==1 and axis=='Log' else yy
    fig.add_scatter(x=x,y=yy,name=label,line=dict(color=color,width=1.3,dash=dash),row=row,col=1)
shade=model if method=='Full fitted resonance' else r['clean']; fig.add_scatter(x=x[mask],y=shade[mask]*units,fill='tozeroy',fillcolor='rgba(5,150,105,.22)',line=dict(width=0),name='Area inside integration window',row=2,col=1)
for row in (1,2):
    fig.add_vrect(x0=il,x1=ih,fillcolor='#059669',opacity=.07,line_width=0,row=row,col=1)
    for xx in (lo,hi): fig.add_vline(x=xx,line_dash='dot',line_color='#64748b',row=row,col=1)
fig.add_hline(y=0,line_dash='dot',row=2,col=1)
limit=min(s[0][-1],b[0][-1])/1000
xmax=limit if view=='Full spectrum' else min(limit,max(hi,ih)*1.12)
visible=(x<=xmax)&(x>=max(.001,min(lo,il)*.5))
# Robust detail scaling excludes large DC/drift; both panels use identical physical units.
for row,y in [(1,r['p']),(2,r['clean'])]:
    vals=y[visible]*units; vals=vals[np.isfinite(vals)]
    if row==1 and axis=='Log':
        pos=vals[vals>0]; yr=[np.log10(np.percentile(pos,2)*.5),np.log10(np.percentile(pos,99.5)*2)] if len(pos) else None
        fig.update_yaxes(type='log',range=yr if view=='Resonance detail' else None,row=row,col=1)
    else:
        yr=[min(0,float(np.percentile(vals,1))*1.2),max(1e-30,float(np.percentile(vals,99.5))*1.3)] if len(vals) else None
        fig.update_yaxes(type='linear',range=yr if view=='Resonance detail' else None,row=row,col=1)
    fig.update_yaxes(title_text='PSD (pm²/Hz)',row=row,col=1)
fig.update_xaxes(range=[0 if view=='Full spectrum' else max(0,min(lo,il)*.5),xmax]); fig.update_xaxes(title_text='Frequency (kHz)',row=2,col=1)
fig.update_layout(height=760,legend=dict(orientation='h',y=-.13),margin=dict(l=70,r=20,t=55,b=100),hovermode='x unified')
st.plotly_chart(fig,use_container_width=True)
st.caption('Green = integration window; dotted vertical lines = fit limits. Full-fit k includes tails outside the shaded band. Detail axes use robust limits; Full spectrum shows all amplitudes.')
a,bcol,c=st.columns(3); a.metric('Full fit k',f'{kval(area):.4f}'); bcol.metric('Window-only k',f'{kval(direct):.4f}'); c.metric('Window + tails k',f'{kval(direct+tails):.4f}')
if sweep:
    rows=[]
    for nn in (2048,4096,8192,16384,32768,65536):
        try:
            ss=psd(keys[0],arrays[0],fs,nn,mode,False); bb=psd(keys[1],arrays[1],fs,nn,mode,True); rr=fit((tuple(keys),fs,nn,mode,extra),ss,bb,lo*1000,hi*1000,mode,extra); rows.append({'FFT samples':nn,'Full fit k':kval(rr['fit']['results'][0]['area'])})
        except ValueError: continue
    if rows: st.plotly_chart(go.Figure(go.Scatter(x=[z['FFT samples'] for z in rows],y=[z['Full fit k'] for z in rows],mode='lines+markers')).update_layout(xaxis_type='log',xaxis_title='FFT samples',yaxis_title='k (N/m)',height=280),use_container_width=True)
    rows=[]
    for fac in (.5,.75,1,1.25,1.5):
        center=res['f0_Hz']/1000; l=max(.001,center+(lo-center)*fac); h=min(limit,center+(hi-center)*fac)
        try:
            rr=fit(key,s,b,l*1000,h*1000,mode,extra); rows.append((f'{l:.1f}–{h:.1f}',kval(rr['fit']['results'][0]['area'])))
        except ValueError: continue
    if rows: st.plotly_chart(go.Figure(go.Scatter(x=[z[0] for z in rows],y=[z[1] for z in rows],mode='lines+markers')).update_layout(xaxis_title='Fit window (kHz)',yaxis_title='k (N/m)',height=280),use_container_width=True)
with st.sidebar:
    st.caption(f"fs = {s[2]['fs']/1000:.3f} kHz · Δf = {s[2]['df']:.2f} Hz")
    export=pd.DataFrame(dict(f_Hz=f,cantilever_PSD=r['p'],detector_scaled_PSD=r['measured'],background_PSD=r['fit']['background'],subtracted_PSD=r['clean'],resonance_PSD=model,integration_bin=mask,fit_bin=r['fit']['mask']))
    st.download_button('Export spectrum CSV',export.to_csv(index=False),'spectrum.csv')
