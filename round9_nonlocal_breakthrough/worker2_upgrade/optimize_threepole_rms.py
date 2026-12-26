#!/usr/bin/env python3
import math,numpy as np
from scipy.optimize import differential_evolution
E=np.array([.1,.25,.5,.75,1.,1.25,1.5,2.,2.5,3.]);A0=4/3
KF=(3*math.pi**2)**(1/3);SCALE=1/(KF*.35)**2
X=np.array([2. if q==1 else 1/(.5+(1-q*q)/(4*q)*math.log(abs((1+q)/(1-q)))) for q in E])
def unpack(x):
 a=np.sort(np.exp(x[:3]));c1=x[3]
 den=a[1]-a[2]
 if abs(den)<1e-10:return a,np.array([1e5]*3)
 c2=(A0-a[2]-c1*(a[0]-a[2]))/den
 c3=1-c1-c2
 return a,np.array([c1,c2,c3])
def resp(e,a,c):
 flat=np.asarray(e).ravel();ee=flat[:,None]
 return 3*flat**2+np.sum(c[None,:]/(1+a[None,:]*ee*ee)**2,axis=1)
def ny(a,c):return [float(np.sum(c/(1+n*a*SCALE)**2)) for n in [1,3]]
def met(x):
 a,c=unpack(x);r=resp(E,a,c);rel=(r-X)/X
 return math.sqrt(np.mean(rel**2)),float(max(abs(rel[:5]))),r,a,c
def obj(x):
 rms,mx,r,a,c=met(x);ns=ny(a,c)
 pen=sum(max(0,.055-n)**2*1e5 for n in ns)+np.sum(np.maximum(0,.01-r)**2)*1e5
 pen+=max(0,.065-min(ns))**2*1e5
 pen+=max(0,max(abs(c))-100)**2
 if not np.all(np.isfinite(r)) or not np.all(np.isfinite(c)):return 1e20
 return rms+pen
if __name__=='__main__':
 best=None
 for seed in range(4):
  res=differential_evolution(obj,[(-5,3)]*3+[(-30,30)],popsize=40,maxiter=2000,tol=1e-9,polish=True,seed=500+seed)
  print(seed,res.fun,res.x)
  if best is None or res.fun<best.fun:best=res
 rms,mx,r,a,c=met(best.x)
 print('BEST',best.fun,best.x,'a',a,'c',c,'GEA4',3*np.sum(c*a*a),'ny',ny(a,c),'rms,max',rms,mx)
 print('r',r);print('rel',(r-X)/X)
