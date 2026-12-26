#!/usr/bin/env python3
"""Train-only static curvature-gapped sech diagnostics; no blind data."""
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from verifier.operators import grid3d_grad, grid3d_helmholtz_solve, grid3d_integrate
from verifier.schema import TF_C3
CS2 = (3.0*np.pi**2)**(2.0/3.0)
CF = CS2
A = 1.207147963684261
GAMMA = 3.0*np.pi**2
for rel in ["train/Al_fcc_eq.npz", "train/Al_bcc.npz", "train/Si_diamond_eq.npz", "train/Al4_cluster_box.npz"]:
    with np.load(ROOT/"reference_data_lpp"/rel, allow_pickle=False) as d:
        rho=np.maximum(np.asarray(d["rho"],dtype=float),0.0); tref=float(d["T_s"])
        lengths=tuple(float(v) for v in np.diag(d["cell_bohr"]))
        grid={"shape":rho.shape,"spacing":tuple(L/n for L,n in zip(lengths,rho.shape)),
              "cell":lengths,"periodic":bool(d["periodic"]),"volume_element":float(d["dV"])}
    safe=np.where(rho>0.0,rho,1.0)
    psi=np.sqrt(rho); gp=grid3d_grad(psi,grid); g2=sum(g*g for g in gp)
    tvw=grid3d_integrate(0.5*g2,grid); t=TF_C3*rho**(5.0/3.0)
    p=np.where(rho>0.0,g2/(CS2*safe**(5.0/3.0)),0.0)
    gl=grid3d_grad(np.log(safe),grid); G2=sum(g*g for g in gl)
    kF2=CF*safe**(2.0/3.0); S=G2/(4.0*kF2)
    ellg=np.where(rho>0.0,1.0/(4.0*kF2+G2),0.0)
    z=grid3d_helmholtz_solve(rho,ellg,grid)
    zp=(rho>0.0)&(z>0.0); zs=np.where(zp,z,1.0)
    q=np.where(zp,1.0-rho/zs,0.0)
    D=S*S*np.exp(-q)+q**4/(1.0+np.exp(np.clip(q,-700,700)))
    f=1.0/(np.cosh(A*np.sqrt(p))*(1.0+GAMMA*D)**0.25)
    ts=tvw+grid3d_integrate(t*f,grid)
    print(rel,"T_s",ts,"rel",abs(ts-tref)/tref,"Dmean",float((rho*D).sum()/rho.sum()),flush=True)
