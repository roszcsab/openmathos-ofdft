#!/usr/bin/env python3
"""Zero-fit two-pole Lindhard design; no benchmark data are used."""
import math
import numpy as np
from scipy.optimize import differential_evolution, minimize

ETAS=np.array([.1,.25,.5,.75,1.,1.25,1.5,2.,2.5,3.])
A0=4/3
KF=(3*math.pi**2)**(1/3)
H=.35

def exact(e):
    e=np.asarray(e,dtype=float)
    out=np.empty_like(e)
    for i,x in enumerate(e):
        if x==1: out[i]=2.
        else:
            F=.5+(1-x*x)/(4*x)*math.log(abs((1+x)/(1-x)))
            out[i]=1/F
    return out
EX=exact(ETAS)

def unpack(x):
    # a1=A0+exp(x0), a2=a1+exp(x1), c1>1, c2<0
    a1=A0+math.exp(x[0]); a2=a1+math.exp(x[1])
    c1=(a2-A0)/(a2-a1); c2=1-c1
    return a1,a2,c1,c2

def response(e,p):
    a1,a2,c1,c2=p
    return 3*np.asarray(e)**2+c1/(1+a1*np.asarray(e)**2)**2+c2/(1+a2*np.asarray(e)**2)**2

def nyquist(p):
    a1,a2,c1,c2=p
    scale=1/(KF*H)**2
    vals=[]
    for axis in (1,3):
        vals.append(c1/(1+axis*a1*scale)**2+c2/(1+axis*a2*scale)**2)
    return vals

def metrics(x):
    p=unpack(x)
    r=response(ETAS,p)
    rel=np.abs(r-EX)/EX
    return math.sqrt(np.mean(rel**2)),float(np.max(rel[ETAS<=1])),r,p

def objective(x):
    rms,mx,r,p=metrics(x)
    ns=nyquist(p)
    penalty=sum(max(0,.06-n)**2*1e4 for n in ns)
    # Enforce stability throughout the scan, plus a mild smooth max-error goal.
    penalty+=np.sum(np.maximum(0,.02-r)**2)*1e4
    penalty+=max(0,mx-.20)**2*100
    return rms+penalty

if __name__=='__main__':
    res=differential_evolution(objective,[(-8,3),(-8,3)],tol=1e-11,popsize=30,maxiter=1200,polish=True,seed=20260309,workers=1)
    print(res.success,res.fun,res.x,res.message)
    rms,mx,r,p=metrics(res.x)
    print('a1,a2,c1,c2',p)
    print('GEA4 S2',p[2]*p[0]**2+p[3]*p[1]**2,'exact',8/135)
    print('rms,maxeta',rms,mx,'nyquist axial,corner',nyquist(p))
    print('response',r)
    print('exact   ',EX)
    print('rel     ',(r-EX)/EX)
