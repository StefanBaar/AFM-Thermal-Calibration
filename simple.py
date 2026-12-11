import io
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.ndimage import median_filter
from thermal import spectrum, fit_psd, calibration

def parse(blob):
    a=pd.read_csv(io.BytesIO(blob),header=None,dtype=np.float64,engine='c',float_precision='round_trip').to_numpy()
    if a.shape[1] not in (2,4) or len(a)<256 or not np.isfinite(a).all():
        raise ValueError('Expected headerless DIFF,SUM[,absolute ticks,relative ticks] CSV with at least 256 rows.')
    return a

def calculate(a,fs,n,mode,dark=False):
    f,p,ps,pd,i=spectrum(a,fs,40e6,n,.5,'hann',mode,dark=dark,raw_channels=False)
    if not i['uniform']: raise ValueError('Nonuniform timestamps: ordinary Welch PSD is not valid.')
    return f,p,i

def analyze(signal,background,lo,hi,mode,extra=True,weighting='Log PSD',excluded=(),colored=False,fixed_f0=None):
    f,p,i=signal
    measured=None
    if background is not None:
        fb,pb,ib=background
        scale=1 if mode=='Raw DIFF' else ((2 if mode.startswith('2 ') else 1)/i['sum_mean'])**2
        measured=np.interp(f,fb,pb,left=np.nan,right=np.nan)*scale
    else:
        fb=f
    fixed=np.zeros_like(p) if measured is None else measured
    mask=(f>=lo)&(f<=hi)&np.isfinite(fixed)
    if mask.sum()<20 or hi>min(f[-1],fb[-1]): raise ValueError('Fit range must contain at least 20 bins and lie within both spectra.')
    x=f[mask]; y=(p-fixed)[mask]
    smooth=median_filter(y,size=min(31,max(3,(len(y)//20)*2+1)))
    guess=float(x[np.argmax(smooth)]); guess=np.clip(guess,lo+(hi-lo)*.02,hi-(hi-lo)*.02)
    bg_model=('White' if measured is None else ('Measured + white' if extra else 'Measured only'))
    if colored and (extra or measured is None): bg_model='White + 1/f' if measured is None else 'Measured + white + 1/f'
    r=fit_psd(f,p,[(lo,hi)],[(guess,2.)],background=bg_model,measured_bg=measured,weighting=weighting,excluded=excluded,fixed_f0=fixed_f0)
    clean=p-r['background']; area=trapezoid(clean[mask],f[mask]); fraction=trapezoid(r['modes'][0][mask],f[mask])/r['results'][0]['area']
    return dict(f=f,p=p,measured=measured,clean=clean,fit=r,band_area=area,fraction=fraction)
