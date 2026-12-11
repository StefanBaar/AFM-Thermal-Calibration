import math
from equations import show_frequency_relation
from thermal import sho
import numpy as np

class Recorder:
    def __init__(self): self.lines=[]
    def markdown(self,s): self.lines.append(s)
    def latex(self,s): self.lines.append(s)
    def caption(self,s): self.lines.append(s)

for q in (.5, 1/math.sqrt(2), 1.8, 20):
    f0=29530.
    peak=f0*math.sqrt(max(0,1-1/(2*q*q)))
    st=Recorder(); show_frequency_relation(st,dict(f0_Hz=f0,Q=q,peak_Hz=peak))
    content='\n'.join(st.lines)
    assert 'GCI uses f₀' in content
    if q>1/math.sqrt(2):
        assert f'{peak/1000:.3f}' in content
        assert f'{100*(1-peak/f0):.2f}%' in content
        grid=np.linspace(0,2*f0,100001)
        assert abs(grid[np.argmax(sho(grid,f0,q,1))]-peak)<=grid[1]
    else:
        assert 'no nonzero-frequency PSD maximum' in content
print('Frequency explanation and analytical maximum tests passed.')
