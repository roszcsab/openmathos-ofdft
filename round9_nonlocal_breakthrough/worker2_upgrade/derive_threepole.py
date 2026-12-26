#!/usr/bin/env python3
"""Analytic three-pole design from exact Lindhard laws only."""
import math,numpy as np
from scipy.optimize import differential_evolution, minimize
C0=float(__import__('os').environ.get('C0','0.2'))
E=np.array([.1,.25,.5,.75,1.,1.25,1.5,2.,2.5,3.]); A0=4/3
KF=(3*math.pi**2)**(1/3); SCALE=1/(KF*.35)**2
X=np.array([2. if q==1 else 1/(.5+(1-q*q)/(4*q)*math.log(abs((1+q)/(1-q)))) for q in E])

def unpack(x):
 a=np.sort(np.exp(x))
 M=np.array([np.ones(3),a,1/(1+a)**2])
 b=np.array([1.-C0,A0,-1.-C0]) # vW supplies 3 and the local residue C0 at eta=1
 try: c=np.linalg.solve(M,b)
 except np.linalg.LinAlgError: return a,np.array([1e6]*3)
 return a,c

def response(e,a,c):
 flat=np.asarray(e,dtype=float).ravel(); ee=flat[:,None]
 return 3*flat**2+C0+np.sum(c[None,:]/(1+a[None,:]*ee*ee)**2,axis=1)
def nyquist(a,c):
 return [float(C0+np.sum(c/(1+n*a*SCALE)**2)) for n in [1,3]]
def metrics(x):
 a,c=unpack(x);r=response(E,a,c);rel=(r-X)/X
 return math.sqrt(np.mean(rel**2)),float(max(abs(rel[:5]))),r,a,c

def obj(x):
 rms,mx,r,a,c=metrics(x)
 ns=nyquist(a,c)
 pen=sum(max(0,.055-n)**2*2e4 for n in ns)
 pen+=np.sum(np.maximum(0,.02-r)**2)*2e4
 pen+=max(0,mx-.20)**2*200
 pen+=max(0,max(abs(c))-100)**2*.01
 # Keep the residue solve away from a numerically singular coalescence.
 sep=min(abs(a[1]-a[0])/max(a[1],1e-12),abs(a[2]-a[1])/max(a[2],1e-12))
 pen+=max(0,.01-sep)**2*100
 if not np.all(np.isfinite(r)) or not np.all(np.isfinite(c)):return 1e20
 return rms+pen
if __name__=='__main__':
 best=None
 for seed in range(5):
  res=differential_evolution(obj,[(-6,3)]*3,popsize=35,maxiter=1800,tol=2e-10,polish=True,seed=100+seed)
  print('seed',seed,'fun',res.fun,'x',res.x)
  if best is None or res.fun<best.fun:best=res
 rms,mx,r,a,c=metrics(best.x)
 print('\nBEST',best.fun,best.x)
 print('C0=',C0);print('a=',[float(v) for v in a]);print('c=',[float(v) for v in c])
 print('UEG',sum(c),'GEA2',a@c,'GEA4',3*np.sum(c*a*a),'exact',8/45)
 print('rms,max<=1',rms,mx,'nyquist',nyquist(a,c))
 print('response=',r);print('exact=',X);print('rel=',(r-X)/X)
