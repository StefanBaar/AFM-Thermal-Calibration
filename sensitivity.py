"""Conditional, one-at-a-time parameter sensitivity; not confidence intervals."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from thermal import KB
from gci import stiffness
from sader import calculate


def scenarios(f,q,area=None,inv=None,T=298.,C=.8174,A=None,geometry=None):
    """Return independent per-method input dictionaries and calculation functions."""
    out={}
    if area is not None and inv is not None and area>0:
        out['Thermal']=(dict(InvOLS=inv,Area=area,T=T,C=C),thermal_stiffness)
    if A is not None:
        out['GCI']=(dict(f0=f,Q=q,A=A),lambda p:stiffness(p['f0'],p['Q'],p['A']))
    if geometry is not None:
        L,b,rho,eta,model=geometry
        out['Conventional Sader']=(dict(f0=f,Q=q,L=L,b=b,rho=rho,eta=eta),lambda p:float(calculate(p['f0'],p['Q'],p['L'],p['b'],p['rho'],p['eta'],model)[0]))
    return out


def thermal_stiffness(p):
    return p['C']*KB*p['T']/((p['InvOLS']*1e-9)**2*p['Area'])


def effects(params,fn,delta):
    base=fn(params); rows=[]
    for key,val in params.items():
        low=fn(dict(params,**{key:val*(1-delta)})); high=fn(dict(params,**{key:val*(1+delta)}))
        h=1e-4
        e=(np.log(fn(dict(params,**{key:val*np.exp(h)})))-np.log(fn(dict(params,**{key:val*np.exp(-h)}))))/(2*h)
        rows.append(dict(parameter=key,baseline=val,minus=100*(low/base-1),plus=100*(high/base-1),elasticity=e))
    return rows


def tornado(models,delta):
    fig=make_subplots(rows=1,cols=len(models),subplot_titles=list(models),horizontal_spacing=.10)
    for col,(name,(p,fn)) in enumerate(models.items(),1):
        rows=sorted(effects(p,fn,delta),key=lambda z:max(abs(z['minus']),abs(z['plus'])))
        for key,label,color in [('minus',f'Input −{delta:.0%}','#2563eb'),('plus',f'Input +{delta:.0%}','#d97706')]:
            fig.add_bar(x=[r[key] for r in rows],y=[r['parameter'] for r in rows],orientation='h',name=label,marker_color=color,showlegend=col==1,hovertemplate='%{y}: %{x:+.2f}%<extra></extra>',row=1,col=col)
        fig.update_xaxes(title_text='Change in k (%)',row=1,col=col)
    fig.update_xaxes(matches='x',zeroline=True)
    fig.update_layout(barmode='group',height=330,legend=dict(orientation='h',y=-.24),margin=dict(l=70,r=20,t=45,b=80))
    return fig


def show_sensitivity(st,models):
    if not models: return
    with st.expander('Parameter sensitivity — independent of calibration',expanded=True):
        st.caption('Vary one input at a time about the current solution; all other inputs fixed. Not a fit or a confidence interval.')
        delta=st.slider('Relative input change (%)',1,30,10,key='sens_delta')/100
        st.plotly_chart(tornado(models,delta),use_container_width=True)
        method=st.selectbox('Explore parameter',list(models),key='sens_method')
        p,fn=models[method]; param=st.selectbox('Input',list(p),key='sens_parameter_'+method)
        ratio=st.slider('Input / current value',.5,1.5,1.,.01,key='sens_ratio_'+method+'_'+param)
        x=np.linspace(.5,1.5,101); y=[fn(dict(p,**{param:p[param]*v})) for v in x]; base=fn(p); k=fn(dict(p,**{param:p[param]*ratio}))
        fig=go.Figure(go.Scatter(x=x,y=y,mode='lines',name=param)); fig.add_vline(x=1,line_dash='dot'); fig.add_scatter(x=[ratio],y=[k],mode='markers',name='Selected input'); fig.update_layout(height=260,xaxis_title=f'{param} / current {param}',yaxis_title='k (N/m)',margin=dict(l=70,r=15,t=10,b=45))
        st.plotly_chart(fig,use_container_width=True)
        st.caption(f'{param}: {p[param]*ratio:.5g} (baseline {p[param]:.5g}) · k = {k:.5g} N/m ({(k/base-1)*100:+.1f}%).')
        with st.expander('Numerical sensitivity / local derivatives'):
            rows=[{'Method':m,**z} for m,(p0,fn0) in models.items() for z in effects(p0,fn0,delta)]
            st.dataframe(pd.DataFrame(rows).round(5),hide_index=True,use_container_width=True)
            st.caption('Elasticity = d ln(k)/d ln(input). Correlated fit parameters, systematic model bias and uncertainty in detector response are not captured here.')
        if 'Conventional Sader' in models:
            p,fn=models['Conventional Sader']; xs=np.linspace(.7,1.3,61); ys=np.linspace(.7,1.3,61)
            z=np.outer(ys,np.array([fn(dict(p,b=p['b']*a)) for a in xs])); fig=go.Figure(go.Heatmap(x=xs*p['b'],y=ys*p['Q'],z=z,colorbar=dict(title='k (N/m)'),colorscale='Viridis')); fig.add_scatter(x=[p['b']],y=[p['Q']],mode='markers',marker=dict(color='white',symbol='x',size=11),name='Current',showlegend=False); fig.update_layout(height=320,xaxis_title='Width b (µm)',yaxis_title='Q',margin=dict(l=55,r=20,t=15,b=45)); st.plotly_chart(fig,use_container_width=True)
            st.caption('Joint width/Q scenario (±30%); white cross = current inputs. This is not a probability distribution.')
