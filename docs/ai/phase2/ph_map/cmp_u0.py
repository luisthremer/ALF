import sys; sys.path.insert(0,'/Users/luis/Documents/_WORK/Projects/QCF/chi_U0_exact')
from read_alf import read_localtau
import numpy as np
import sys
pre=sys.argv[1] if len(sys.argv)>1 else ''
for L in (4,8):
    a=read_localtau('u0/'+pre+f'orig_L{L}/SpinZ_localtau'); b=read_localtau('u0/'+pre+f'map_L{L}/SpinZ_localtau')
    ma,mb=a[0][1],b[0][1]
    print(L, ma.shape, 'max|orig|',abs(ma).max(),'max|diff|',abs(ma-mb).max(), 'stag sum orig, map', (np.array([(-1)**int(round(x+y)) for x,y in a[0][0]])[:,None]*ma).sum(0).real[:3])
    for f in ['Ener','Kin','Pot','Part']:
        def v(d): return float(open(f'u0/{d}_L{L}/{f}_scal').read().split()[0]) if False else open(f'u0/{d}_L{L}/{f}_scal').read().split()[:2]
        print('  ',f, v('orig'), v('map'))
