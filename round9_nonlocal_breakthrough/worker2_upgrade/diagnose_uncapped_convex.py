#!/usr/bin/env python3
"""Train-only frozen-density ellipticity diagnostic; no SCF and no blind access."""
import importlib.util,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT));sys.path.insert(0,str(ROOT/'verifier'))
from lpp_common import TRAIN_EQ_SYSTEMS,load_lpp_npz
from operators import grid3d_grad,grid3d_helmholtz_solve
spec=importlib.util.spec_from_file_location('cand',ROOT/'round9_nonlocal_breakthrough/worker2_upgrade/withdrawn/w2_capped_convex.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
for name,rel in TRAIN_EQ_SYSTEMS:
 d=load_lpp_npz(rel);rho=np.maximum(d['rho'],0);grid=d['grid'];active=rho>0;safe=np.where(active,rho,1.)
 gp=grid3d_grad(np.sqrt(rho),grid);g2=sum(g*g for g in gp);rho53=safe**(5/3)
 S=np.where(active,g2/(m.C_F*rho53),0);F,dF=m._enhancement(S)
 logden=np.log1p(m.GAMMA*(S/m.BRIDGE_S0)**2);keep=np.exp(-logden);b=1-keep
 db=2*m.GAMMA*S*keep*keep/m.BRIDGE_S0**2
 kf2=m.C_F*safe**(2/3)
 u1=grid3d_helmholtz_solve(rho,1/(m.A1*kf2),grid,tol=1e-11,maxiter=3000)
 u2=grid3d_helmholtz_solve(rho,1/(m.A2*kf2),grid,tol=1e-11,maxiter=3000)
 z=np.where(active,(2*np.maximum(u1,0)**(5/3)-np.maximum(u2,0)**(5/3))/rho53,0)
 phi,phip=m._phi(z)
 phi=np.where(z>=1,z,phi)
 G=b*dF+db*(F-phi);coef=.5+.3*G
 core=coef[active]
 print(name,'Cpsi min',core.min(),'negative_fraction',np.mean(core<0),'S range',S[active].min(),S[active].max(),'z range',z[active].min(),z[active].max(),'at min: S,F,dF,phi,b,db',*(float(x) for x in [S[active][np.argmin(core)],F[active][np.argmin(core)],dF[active][np.argmin(core)],phi[active][np.argmin(core)],b[active][np.argmin(core)],db[active][np.argmin(core)]]))
