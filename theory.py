"""Interactive SHO illustrations. Controls never change the measured calibration."""
import math
import numpy as np
from scipy.integrate import quad
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from thermal import sho

GREEN='#059669'; PURPLE='#a855f7'; BLUE='#2563eb'; GRAY='#64748b'

def peak_ratio(q):
    """PSD maximum / natural frequency; DC maximum for very low Q."""
    q=np.asarray(q,dtype=float)
    return np.sqrt(np.maximum(0.,1.-1./(2*q*q)))


def area_fraction(lo, hi, f0, q):
    """Fraction of one-sided SHO variance in [lo,hi]; dimensionless integral."""
    if not 0 <= lo < hi or f0<=0 or q<=0:
        raise ValueError('Require 0 <= lo < hi and positive f0, Q.')
    return quad(lambda r: 2/(np.pi*q)/((1-r*r)**2+(r/q)**2),lo/f0,hi/f0,
                points=[1.] if lo<f0<hi else None,epsabs=1e-10)[0]


def layout(fig, x, y, height=310):
    fig.update_layout(height=height,margin=dict(l=65,r=20,t=30,b=48),legend=dict(orientation='h',y=1.12),hovermode='x unified')
    fig.update_xaxes(title_text=x); fig.update_yaxes(title_text=y)
    return fig


def _chart(st, fig, key):
    st.plotly_chart(fig,use_container_width=True,key=key)


def show_theory(st,res,inv,kt,kg,info,welch_n,il,ih):
    """Controls and plots are independent of the fit, including slider reruns."""
    f0=float(res['f0_Hz'])/1000; q=float(res['Q'])
    # Session keys change when the fitted values change, initializing from the new fit.
    key=f'{f0:.6g}_{q:.6g}_{inv}_{info["fs"]:.6g}_{info["samples"]}'
    @st.fragment
    def damping():
        with st.expander('SHO shape and damping · Q, f₀ and fₘₐₓ',expanded=True):
            a,b=st.columns(2)
            with a:
                fq=st.slider('Illustration f₀ (kHz)',.01,max(100.,float(math.ceil(f0*2))),float(max(.01,round(f0,2))),.01,key='theory_f0_'+key)
            with b:
                # Log scale offers useful low-Q resolution and access to narrow air resonances.
                lq=st.slider('log₁₀(Q)',-0.5,max(2.,math.ceil(math.log10(max(q,1))*10)/10),float(np.clip(math.log10(q),-.5,math.ceil(max(2.,math.log10(max(q,1)))*10)/10)),.01,key='theory_q_'+key)
            qq=10**lq; peak=float(fq*peak_ratio(qq))
            a,b,c=st.columns(3); a.metric('Q',f'{qq:.3f}'); b.metric('fₘₐₓ (kHz)',f'{peak:.3f}'); c.metric('Shift from f₀',f'{100*(1-peak/fq):.2f}%')
            fx=np.unique(np.r_[np.linspace(0,2.7*fq,1600),np.linspace(max(0,fq*(1-5/qq)),fq*(1+5/qq),1200),fq,peak]); fx=fx[fx<=2.7*fq]
            # f in kHz -> H per kHz, with total variance unity for each curve.
            yy=sho(fx,fq,qq,1.); yyref=sho(fx,fq,15.,1.)
            scale=st.radio('Shape scaling',['Equal integrated variance','Normalize each peak to 1'],horizontal=True,key='theory_shape_'+key)
            if scale.startswith('Normalize'):
                yy/=sho(np.array([peak]),fq,qq,1.)[0]; yyref/=sho(np.array([fq*peak_ratio(15)]),fq,15.,1.)[0]
            fig=go.Figure(); fig.add_scatter(x=fx,y=yy,name=f'Q = {qq:.3g}',line=dict(color=GREEN)); fig.add_scatter(x=fx,y=yyref,name='Q = 15 (reference)',line=dict(color=BLUE,dash='dash'))
            fig.add_vline(x=fq,line_color=GREEN,line_dash='dash'); fig.add_vline(x=peak,line_color=PURPLE,line_dash='dashdot')
            _chart(st,layout(fig,'Frequency (kHz)','PSD (1/kHz)' if scale.startswith('Equal') else 'Relative PSD'),'theory_shape_plot')
            st.latex(r'f_{\max}=f_0\sqrt{1-\frac{1}{2Q^2}},\quad \frac{H(0)}{H(f_{\max})}=\frac{1}{Q^2}-\frac{1}{4Q^4}\quad(Q>1/\sqrt{2})')
            qs=np.geomspace(.35,max(100,qq*1.2),500); ratio=go.Figure(); ratio.add_scatter(x=qs,y=peak_ratio(qs),name='fₘₐₓ / f₀',line=dict(color=GREEN)); ratio.add_scatter(x=[qq],y=[float(peak_ratio(qq))],mode='markers',name='Selected Q',marker=dict(color=PURPLE,size=10)); ratio.add_vline(x=1/math.sqrt(2),line_dash='dot',line_color=GRAY); ratio.update_xaxes(type='log'); ratio.update_yaxes(range=[0,1.03]); _chart(st,layout(ratio,'Q (log scale)','fₘₐₓ / f₀',240),'theory_ratio_plot')
            st.caption('At fixed stiffness and temperature, damping redistributes thermal power but does not change its total variance. At Q ≤ 1/√2 the SHO maximum is at DC. The peak-height relation applies only above that threshold. These are theoretical SHO curves; they do not alter the measured fit.')
    @st.fragment
    def integration():
        with st.expander('Integration window and missing thermal power',expanded=True):
            end=max(3*f0,float(ih),1.); step=.1 if end>=2 else .001; end=math.ceil(end/step)*step
            lower=float(max(0,min(end-step,round(il/step)*step))); upper=float(min(end,max(lower+step,round(ih/step)*step)))
            lo,hi=st.slider('Illustration integration limits (kHz)',0.,float(end),(lower,upper),float(step),key='theory_int_'+key)
            fx=np.unique(np.r_[np.linspace(0,end,1400),np.linspace(max(0,f0*(1-6/q)),min(end,f0*(1+6/q)),1200),lo,hi]); fx=fx[(fx>=0)&(fx<=end)]
            y=sho(fx,f0,q,1.); mask=(fx>=lo)&(fx<=hi); fraction=area_fraction(lo,hi,f0,q) if hi>lo else 0.
            fig=go.Figure(); fig.add_scatter(x=fx,y=y,name='Full fitted SHO (unit area)',line=dict(color=GREEN)); fig.add_scatter(x=fx[mask],y=y[mask],fill='tozeroy',name='Selected area',line=dict(width=0),fillcolor='rgba(5,150,105,.25)'); fig.add_vline(x=lo,line_dash='dot'); fig.add_vline(x=hi,line_dash='dot'); _chart(st,layout(fig,'Frequency (kHz)','PSD (1/kHz)'),'theory_integration_plot')
            a,b=st.columns(2); a.metric('Captured variance',f'{100*fraction:.2f}%'); b.metric('Finite / full-area k',f'{1/fraction:.3f}×' if fraction>0 else '—')
            st.latex(r'R=\frac{\int_{f_l}^{f_u}H(f)\,df}{\int_0^\infty H(f)\,df},\qquad k_{\rm band}/k_{\rm full}=1/R')
            st.caption('Model-only illustration: no background, spikes or refitting. The full SHO integral is independent of the chosen finite integration bounds; GCI has no area integral.')
    @st.fragment
    def sensitivity():
        with st.expander('InvOLS and detector gain sensitivity',expanded=False):
            base=float(inv or 250.); a,b=st.columns(2)
            with a: s=st.slider('Illustration InvOLS / reference InvOLS',.25,2.,1.,.01,key='theory_invols_'+key)
            with b: g=st.slider('Relative detector amplitude gain',.25,2.,1.,.01,key='theory_gain_'+key)
            x=np.linspace(.25,2,300); fig=make_subplots(rows=1,cols=2,subplot_titles=('InvOLS','Frequency-independent gain'))
            for col,val in [(1,s),(2,g)]:
                fig.add_scatter(x=x,y=1/x**2,name='Thermal k / reference',line=dict(color=GREEN),showlegend=col==1,row=1,col=col); fig.add_scatter(x=x,y=np.ones_like(x),name='GCI k / reference',line=dict(color=PURPLE,dash='dash'),showlegend=col==1,row=1,col=col); fig.add_scatter(x=[val],y=[1/val**2],mode='markers',marker=dict(color=GREEN,size=9),showlegend=False,row=1,col=col)
            fig.update_yaxes(title='Relative k',type='log'); fig.update_xaxes(title='Relative scale'); fig.update_layout(height=320,margin=dict(l=65,r=20,t=65,b=50),legend=dict(orientation='h',y=1.18)); _chart(st,fig,'theory_sensitivity_plot')
            st.caption(f'Illustration InvOLS = {base*s:.2f} nm/unit (reference {base:g}); thermal k ratios: InvOLS alone {1/s**2:.3f}×, gain alone {1/g**2:.3f}×.')
            if np.isfinite(kt):
                a,b=st.columns(2); a.metric('k from InvOLS change (N/m)',f'{kt/s**2:.4g}'); b.metric('k from gain change (N/m)',f'{kt/g**2:.4g}')
            if np.isfinite(kg): st.caption(f'GCI remains {kg:.4g} N/m if f₀ and Q remain unchanged.')
            st.latex(r'k_{\rm th}\propto s^{-2},\qquad I\propto g^2,\qquad k_{\rm th}\propto g^{-2}\quad(s\ {\rm fixed})')
            st.caption('Gain changes cancel if InvOLS is recalibrated consistently. GCI is insensitive to a constant signal gain only if the fitted shape is unchanged; a frequency-dependent detector response may affect both methods.')
    @st.fragment
    def welch_demo():
        with st.expander('Welch FFT length and overlap',expanded=False):
            samples=int(info['samples']); fs=float(info['fs']); choices=[n for n in (256,512,1024,2048,4096,8192,16384,32768,65536,131072,262144) if n<=samples]
            n=st.select_slider('Illustration FFT samples',options=choices,value=min(choices,key=lambda x:abs(x-welch_n)),key='theory_welch_n_'+key)
            overlap=st.slider('Illustration overlap (%)',0,75,50,5,key='theory_welch_overlap_'+key); no=int(n*overlap/100); hop=n-no; m=1+(samples-n)//hop
            a,b,c=st.columns(3); a.metric('Δf (Hz)',f'{fs/n:.2f}'); b.metric('Welch segments',f'{m:,}'); c.metric('Segment length (ms)',f'{1000*n/fs:.3f}')
            fig=go.Figure(); idx=np.unique(np.linspace(0,n-1,min(500,n)).astype(int)); t=idx/fs*1000; w=.5-.5*np.cos(2*np.pi*idx/n)
            for j in range(min(6,m)): fig.add_scatter(x=t+j*hop/fs*1000,y=w,name=f'Segment {j+1}',fill='tozeroy',opacity=.65)
            _chart(st,layout(fig,'Time (ms)','Hann weight',250),'theory_welch_plot')
            st.latex(r'\Delta f=f_s/N,\qquad M=1+\left\lfloor\frac{N_{\rm total}-N}{N-N_{\rm overlap}}\right\rfloor')
            st.caption('Shorter FFTs give coarser frequency bins and more averages. Overlapping segments are not independent. The real calibration uses fixed 50% overlap; these controls only illustrate the trade-off.')
    st.subheader('Interactive model explanations')
    st.caption('Independent illustrations initialized from the current fit. Sliders below do not modify calibration settings or the measured spectra.')
    damping(); integration(); sensitivity(); welch_demo()
