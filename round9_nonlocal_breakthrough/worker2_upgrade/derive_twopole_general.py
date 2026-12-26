#!/usr/bin/env python3
import math,numpy as np
from scipy.optimize import differential_evolution
E=np.array([.1,.25,.5,.75,1.,1.25,1.5,2.,2.5,3.]); A=4/3
KF=(3*math.pi**2)**(1/3); scale=1/(KF*.35)**2

def exact(x):
 return np.array([2. if q==1 else 1/(.5+(1-q*q)/(4*q)*math.log(abs((1+q)/(1-q)))) for q in x])
X=exact(E)
def unpack(x):
 a1=math.exp(x[0]);c1=x[1];c2=1-c1
 a2=(A-c1*a1)/c2 if abs(c2)>1e-12 else -1
 return a1,a2,c1,c2
def resp(e,p):
 a1,a2,c1,c2=p
 return 3*e*e+c1/(1+a1*e*e)**2+c2/(1+a2*e*e)**2
def ny(p):
 a1,a2,c1,c2=p
 return [c1/(1+n*a1*scale)**2+c2/(1+n*a2*scale)**2 for n in [1,3]]
def obj(x,verbose=False):
 p=unpack(x);a1,a2,c1,c2=p
 if a2<=0 or min(abs(a1-a2),abs(c2))<1e-8:return 1e4+abs(a2)+1/(abs(c2)+1e-12)
 r=resp(E,p); rel=(r-X)/X; rms=math.sqrt(np.mean(rel**2));mx=max(abs(rel[:5]))
 ns=ny(p)
 penalty=sum(max(0,.05-n)**2*1e5 for n in ns)
 penalty+=sum(max(0,.01-v)**2*1e5 for v in r)
 penalty+=max(0,mx-.25)**2*100
 # Discourage singular near-cancellation representations.
 penalty+=max(0,max(abs(c1),abs(c2))-50)**2*1e-3
 return rms+penalty
if __name__=='__main__':
 for seed in range(4):
  res=differential_evolution(obj,[(-8,4),(-50,50)],popsize=40,maxiter=1500,tol=1e-10,polish=True,seed=seed)
  p=unpack(res.x);r=resp(E,p)
  print('\n',seed,res.fun,res.x,p,'ny',ny(p),'rms',math.sqrt(np.mean(((r-X)/X)**2)),'max',max(abs((r-X)[:5]/X[:5])))
  print('r',r);print('rel',(r-X)/X)
