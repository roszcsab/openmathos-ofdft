#!/usr/bin/env python3
import math,numpy as np
from scipy.optimize import differential_evolution
E=np.array([.1,.25,.5,.75,1.,1.25,1.5,2.,2.5,3.]);A0=4/3
KF=(3*math.pi**2)**(1/3);SCALE=1/(KF*.35)**2
X=np.array([2. if q==1 else 1/(.5+(1-q*q)/(4*q)*math.log(abs((1+q)/(1-q)))) for q in E])
def unpack(x):
 a=np.sort(np.exp(x[:2]));c0=x[2]
 # c1+c2=1-c0 and c1*a1+c2*a2=A0
 c1=(A0-(1-c0)*a[1])/(a[0]-a[1]);c2=1-c0-c1
 return c0,a,np.array([c1,c2])
def resp(e,c0,a,c):
 flat=np.asarray(e).ravel();ee=flat[:,None]
 return 3*flat**2+c0+np.sum(c[None,:]/(1+a[None,:]*ee*ee)**2,axis=1)
def ny(c0,a,c):return [float(c0+np.sum(c/(1+n*a*SCALE)**2)) for n in [1,3]]
def met(x):
 c0,a,c=unpack(x);r=resp(E,c0,a,c);rel=(r-X)/X
 return math.sqrt(np.mean(rel**2)),float(max(abs(rel[:5]))),r,c0,a,c
def obj(x):
 if abs(math.exp(x[0])-math.exp(x[1]))<1e-8:return 1e6
 rms,mx,r,c0,a,c=met(x);ns=ny(c0,a,c)
 pen=sum(max(0,.055-n)**2*1e5 for n in ns)+np.sum(np.maximum(0,.01-r)**2)*1e5
 pen+=max(0,mx-.30)**2*100+max(0,max(abs(c))-30)**2
 if not np.all(np.isfinite(r)) or not np.all(np.isfinite(c)):return 1e20
 return rms+pen
if __name__=='__main__':
 best=None
 for seed in range(5):
  res=differential_evolution(obj,[(-5,3),(-5,3),(0,3)],popsize=35,maxiter=1600,tol=1e-9,polish=True,seed=800+seed)
  print(seed,res.fun,res.x)
  if best is None or res.fun<best.fun:best=res
 rms,mx,r,c0,a,c=met(best.x)
 print('BEST',best.fun,'c0',c0,'a',a,'c',c,'ny',ny(c0,a,c),'rms,max',rms,mx)
 print('r',r);print('rel',(r-X)/X)
