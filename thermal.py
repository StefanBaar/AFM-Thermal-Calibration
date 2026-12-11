"""One-sided thermal PSD estimation for AFM6 recordings."""
import numpy as np
from scipy.signal import welch
from scipy.optimize import least_squares
from scipy.integrate import trapezoid

KB = 1.380649e-23


def read_csv(file):
    a = np.loadtxt(file, delimiter=',', ndmin=2)
    if a.shape[1] not in (2, 4) or len(a) < 256 or not np.isfinite(a).all():
        raise ValueError('Expected finite, headerless DIFF,SUM[,absolute ticks,relative ticks] CSV with >=256 rows.')
    return a


def spectrum(a, fallback_fs, clock, nperseg, overlap, window, mode, gain=1., dark=False, raw_channels=True):
    d, s = a[:,0], a[:,1]
    info = dict(samples=len(a), sum_mean=float(s.mean()), diff_rms=float(d.std()), tick_min=None, tick_max=None, tick_mismatch=None, jitter_ns=None, measured=False, uniform=True)
    fs = fallback_fs
    if a.shape[1] == 4:
        t = a[:,2]; rel = a[:,3]
        if np.any(t != np.floor(t)) or np.any(t<0) or np.any(t>=2**32):
            raise ValueError('Absolute ticks must be exact U32 integers.')
        dt = np.diff(t.astype(np.int64)) % 2**32
        if np.any(dt == 0): raise ValueError('Repeated timestamps; cannot estimate sampling frequency.')
        fs = clock / np.mean(dt)
        info.update(measured=True, uniform=bool(np.all(dt==dt[0])), tick_min=int(dt.min()), tick_max=int(dt.max()), tick_mismatch=int(np.count_nonzero(dt != rel[1:])), jitter_ns=float(dt.std()/clock*1e9))
    info.update(fs=float(fs), duration=float(len(a)/fs))
    if dark or mode == 'Raw DIFF': x = d
    elif mode == 'DIFF / mean SUM' or mode == '2 DIFF / mean SUM':
        if abs(s.mean()) < .05: raise ValueError('SUM too close to zero; select raw DIFF for laser-off measurements.')
        x = d/s.mean() * (2 if mode.startswith('2 ') else 1)
    else:
        if np.min(np.abs(s)) < .05 or np.any(np.sign(s)!=np.sign(s.mean())):
            raise ValueError('SUM approaches/crosses zero; normalization invalid.')
        x = d/s * (2 if mode.startswith('2 ') else 1)
    x = x*gain
    n = min(nperseg,len(x)); kw=dict(fs=fs,nperseg=n,noverlap=int(n*overlap),window=window,detrend='constant',scaling='density',return_onesided=True)
    f,p=welch(x,**kw)
    if raw_channels:
        _, ps=welch(s,**kw); _,pd=welch(d,**kw)
    else:
        ps=pd=None
    info.update(signal_rms=float(x.std()), df=float(f[1]-f[0]), segments=1+(len(x)-n)//(n-int(n*overlap)))
    return f,p,ps,pd,info


def sho(f, f0, q, area):
    # One-sided PSD, analytic integral over 0..infinity = area.
    r=f/f0
    return (2*area/(np.pi*f0*q))/((1-r*r)**2+(r/q)**2)


def fit_psd(f, p, ranges, guesses, excluded=(), background='White', measured_bg=None, weighting='Log PSD', gain_bg=1., fixed_f0=None):
    """Simultaneous area-normalized SHO fit; one range per mode, plus common floor."""
    mask=np.zeros(len(f),dtype=bool)
    for lo,hi in ranges: mask |= (f>=lo)&(f<=hi)
    for lo,hi in excluded: mask &= ~((f>=lo)&(f<=hi))
    mask &= (f>0)&np.isfinite(p)&(p>0)
    if measured_bg is not None: mask &= np.isfinite(measured_bg)
    x,y=f[mask],p[mask]
    if len(x)<20: raise ValueError('Too few bins in selected fit range.')
    scale=float(np.median(y)); y=y/scale
    fixed = np.zeros_like(f) if measured_bg is None else np.asarray(measured_bg)*gain_bg/scale
    if np.any(fixed[mask]<0): raise ValueError('Background PSD must be nonnegative.')
    params=[]; lower=[]; upper=[]
    for (lo,hi),(f0,q) in zip(ranges,guesses):
        if not 0<lo<f0<hi<=f[-1] or q<=0: raise ValueError('Require 0 < lower bound < f0 guess < upper bound <= Nyquist; Q > 0.')
        m=(x>=lo)&(x<=hi); xm=x[m]; ym=y[m]
        if len(xm)<10: raise ValueError('Each fit band needs at least 10 bins.')
        area=max(trapezoid(np.maximum(ym-np.percentile(ym,15),0),xm),1e-20)
        params += [f0,q,area]; lower += [lo,.1,1e-24]; upper += [hi,1e5,max(area*1e8,1e8)]
    if background in ('White','Measured + white'):
        params += [max(np.percentile(y-fixed[mask],15),1e-6)]; lower += [1e-12]; upper += [max(y.max()*1e3,1e3)]
    if background in ('White + 1/f','Measured + white + 1/f'):
        params += [max(np.percentile(y,10),1e-6), max(np.percentile(y,10)*.1,1e-6)]; lower += [1e-12,1e-12]; upper += [1e8,1e8]
    fref=float(np.median(x))
    def evaluate(fv, z, b):
        modes=[sho(fv,*z[3*i:3*i+3]) for i in range(len(ranges))]
        base=b.copy(); n=3*len(ranges)
        if background in ('White','Measured + white'): base += z[n]
        elif background in ('White + 1/f','Measured + white + 1/f'): base += z[n]+z[n+1]*fref/np.maximum(fv,f[1])
        return modes,base
    # Remove locked frequencies from the optimizer, rather than merely changing
    # the initial guess or using almost-equal bounds.
    free=np.ones(len(params),dtype=bool)
    if fixed_f0 is not None:
        if len(ranges)!=1 or not np.isfinite(fixed_f0) or not ranges[0][0]<fixed_f0<ranges[0][1]:
            raise ValueError('Fixed f0 must lie strictly inside the single-mode fit window.')
        params[0]=float(fixed_f0); free[0]=False
    template=np.asarray(params,dtype=float)
    def unpack(logz):
        z=template.copy(); z[free]=np.exp(logz); return z
    def residual(logz):
        modes,base=evaluate(x,unpack(logz),fixed[mask]); pred=np.maximum(base+np.sum(modes,axis=0),1e-100)
        if weighting=='Welch likelihood':
            # Gamma likelihood for averaged periodogram (constant effective averages).
            # Signed square-root deviance, stable near the optimum.
            t=np.log(y)-np.log(pred)
            dev=np.maximum(np.expm1(t)-t,0.)
            return np.sign(t)*np.sqrt(2*dev)
        if weighting=='Log PSD': return np.log(pred)-np.log(y)
        if weighting=='Relative PSD': return (pred-y)/y
        return pred-y
    res=least_squares(residual,np.log(template[free]),bounds=(np.log(np.asarray(lower)[free]),np.log(np.asarray(upper)[free])),max_nfev=1000)
    z=unpack(res.x); modes,base=evaluate(f,z,fixed); modes=np.asarray(modes)*scale; base=base*scale
    results=[]
    for i in range(len(ranges)):
        f0,q,area=z[3*i:3*i+3]; area*=scale
        peak=f0*np.sqrt(max(0,1-1/(2*q*q)))
        results.append(dict(f0_Hz=float(f0), Q=float(q), peak_Hz=float(peak), area=float(area), peak_background_ratio=float(sho(peak,f0,q,area)/max(np.interp(peak,f,base),1e-100))))
    return dict(f0_fixed=fixed_f0 is not None, modes=modes, background=base, total=base+modes.sum(axis=0), results=results, mask=mask, success=bool(res.success), at_bound=bool(np.any(res.active_mask)), rms_residual=float(np.sqrt(np.mean(res.fun**2))))


def calibration(area, invols_nm, temp, correction):
    variance=area*(invols_nm*1e-9)**2
    return dict(k_N_m=correction*KB*temp/variance, apparent_k_N_m=KB*temp/variance, rms_pm=np.sqrt(variance)*1e12)


def common_mean(spectra):
    """Average (frequency, PSD) pairs over shared bandwidth; no extrapolation."""
    if not spectra: raise ValueError('No spectra to average.')
    df=max(float(f[1]-f[0]) for f,p in spectra)
    hi=min(float(f[-1]) for f,p in spectra)
    f=np.arange(int(np.floor(hi/df))+1)*df
    vals=np.array([np.interp(f,fx,p,left=np.nan,right=np.nan) for fx,p in spectra])
    return f,np.mean(vals,axis=0)


def peak_candidates(f,p,smooth_khz=1.,prominence_db=3.,min_khz=1.,max_khz=None):
    """Identify candidates on smoothed log PSD, never automatically assign a mode."""
    from scipy.ndimage import gaussian_filter1d
    from scipy.signal import find_peaks, peak_widths
    df=f[1]-f[0]
    y=10*np.log10(np.maximum(p,np.finfo(float).tiny))
    yy=gaussian_filter1d(y,max(.5,smooth_khz*1000/df/2.355))
    ids,props=find_peaks(yy,prominence=prominence_db)
    widths=peak_widths(yy,ids,rel_height=.5)[0]*df/1000 if len(ids) else []
    out=[dict(peak_kHz=float(f[j]/1000),prominence_dB=float(prom),width_kHz=float(w)) for j,prom,w in zip(ids,props['prominences'],widths) if f[j]/1000>=min_khz and (max_khz is None or f[j]/1000<=max_khz)]
    return sorted(out,key=lambda r:r['prominence_dB'],reverse=True)
