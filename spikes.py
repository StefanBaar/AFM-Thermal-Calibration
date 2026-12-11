"""Narrow spectral-line detection, with independent native-grid background matching."""
import numpy as np
from scipy.ndimage import median_filter
from scipy.signal import find_peaks, peak_widths


def lines(f, p, threshold_db=6., max_width_hz=1000.):
    df=float(f[1]-f[0]); p=np.asarray(p)
    size=max(7, int(np.ceil(4000/df))//2*2+1)
    base=median_filter(p, size=size, mode='nearest')
    ratio=p/np.maximum(base, np.finfo(float).tiny)
    db=10*np.log10(np.maximum(ratio, np.finfo(float).tiny))
    ids,_=find_peaks(db,height=threshold_db,prominence=threshold_db)
    if not len(ids): return []
    # Half prominence in excess linear power relative to local continuum.
    widths,_,left,right=peak_widths(ratio,ids,rel_height=.5)
    result=[]
    for j,w,l,h in zip(ids,widths,left,right):
        if f[j]<max(1000,3*df) or w*df>max(max_width_hz,3*df): continue
        # Pad the half-height interval by two FFT bins to remove Hann leakage.
        lo=max(0.,(l-2)*df+f[0]); hi=min(f[-1],(h+2)*df+f[0])
        result.append(dict(f_Hz=float(f[j]),excess_dB=float(db[j]),width_Hz=float(w*df),lo_Hz=float(lo),hi_Hz=float(hi)))
    return result


def compare(signal, background, threshold_db=6., max_width_hz=1000.):
    f,p,_=signal; on=lines(f,p,threshold_db,max_width_hz)
    off=[] if background is None else lines(background[0],background[1],threshold_db,max_width_hz)
    tol=3*max(f[1]-f[0],background[0][1]-background[0][0] if background is not None else 0.)
    rows=[]; used=set()
    for a in on:
        candidates=[(abs(a['f_Hz']-b['f_Hz']),i,b) for i,b in enumerate(off) if i not in used and abs(a['f_Hz']-b['f_Hz'])<=max(tol,(a['width_Hz']+b['width_Hz'])/2)]
        if candidates:
            _,i,b=min(candidates,key=lambda t:t[0]); used.add(i); status='Both'; lo=min(a['lo_Hz'],b['lo_Hz']); hi=max(a['hi_Hz'],b['hi_Hz'])
        else:
            b=None; lo=a['lo_Hz']; hi=a['hi_Hz']; status='Not checked' if background is None or a['f_Hz']>background[0][-1] else 'Laser ON only detected'
        rows.append(dict(f_Hz=a['f_Hz'],on_Hz=a['f_Hz'],off_Hz=None if b is None else b['f_Hz'],on_dB=a['excess_dB'],off_dB=None if b is None else b['excess_dB'],status=status,lo_Hz=lo,hi_Hz=hi))
    for i,b in enumerate(off):
        if i not in used:
            rows.append(dict(f_Hz=b['f_Hz'],on_Hz=None,off_Hz=b['f_Hz'],on_dB=None,off_dB=b['excess_dB'],status='Detector only detected' if b['f_Hz']<=f[-1] else 'Not checked',lo_Hz=b['lo_Hz'],hi_Hz=b['hi_Hz']))
    return sorted(rows,key=lambda a:a['f_Hz'])
