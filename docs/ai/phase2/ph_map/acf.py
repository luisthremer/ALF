import sys, numpy as np
exec(open('ana.py').read().split('ch = loc()')[0].replace("run = sys.argv[1]","run=sys.argv[1]").replace("nskip = int(sys.argv[2]) if len(sys.argv) > 2 else 0","nskip=int(sys.argv[2])"))
c=loc()[nskip:,0]; x=c-c.mean(); n=len(x); v=x.var()
rho=[1.0]+[ (x[:-k]*x[k:]).mean()/v for k in range(1,n//10)]
tau=0.5
for k in range(1,len(rho)):
    if k>=6*tau: break
    tau+=rho[k]
print(sys.argv[1], 'N=',n,'mean %.4f'%c.mean(),'std/sweep %.3f'%c.std(),'tau_int %.1f'%tau,'err %.4f'%(c.std()*np.sqrt(2*tau/n)))
