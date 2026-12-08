"""Smoke tests for figure/report exports and spectrum utilities."""
import io
import zipfile
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from thermal import common_mean, peak_candidates, sho
from reporting import png_zip, html_report, pdf_report

f1=np.linspace(0,100,101); f2=np.linspace(0,80,41)
f,p=common_mean([(f1,2*f1),(f2,4*f2)])
assert f[-1]==80 and np.allclose(p,3*f)
f=np.linspace(0,100000,10001)
p=sho(f,31000,5,5e-7)+1e-13
assert any(abs(r['peak_kHz']-31)<1 for r in peak_candidates(f,p))
fig=go.Figure(go.Scatter(x=[1,2,3],y=[3,4,2],name='PSD',mode='lines'))
fig.update_layout(xaxis_title='Frequency (kHz)',yaxis_title='PSD',yaxis_type='log')
fig.add_vrect(x0=1,x1=2,fillcolor='gray',opacity=.1)
fig.add_hline(y=3,line_dash='dash')
plots={'01':('Spectrum',fig)}
table=pd.DataFrame([dict(file='test',k_N_m=.1,apparent_k_N_m=.12,f0_Hz=31000,Q=1.8)])
settings={'InvOLS':150}; notes=['Test output']
with zipfile.ZipFile(io.BytesIO(png_zip(plots))) as z:
    assert z.read('01.png').startswith(b'\x89PNG')
assert b'Plotly.newPlot' in html_report(plots,table,settings,notes)
assert pdf_report(plots,table,settings,notes).startswith(b'%PDF')
print('Spectrum utility and report export tests passed.')
