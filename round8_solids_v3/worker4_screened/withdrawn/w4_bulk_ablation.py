#!/usr/bin/env python3
"""Diagnostic only: ungated positive two-pole bulk kernel for Worker 4.

This is an mechanism ablation, not a screened-hybrid final candidate.
"""
from __future__ import annotations
import math
from typing import Any
import numpy as np
from verifier.operators import (
    grid3d_div, grid3d_grad, grid3d_helmholtz_grad_dot,
    grid3d_helmholtz_solve, grid3d_integrate, radial_grad,
    radial_grad_adjoint, radial_helmholtz_grad_dot,
    radial_helmholtz_solve, radial_integrate,
)
from verifier.schema import TF_C3, TF_V_PREFACTOR, tf_potential, vw_potential_3d, vw_potential_radial
C_KF2=(3.0*math.pi**2)**(2.0/3.0)
DELTA=math.sqrt(116.0/135.0)
ALPHA1=4.0/3.0+DELTA
ALPHA2=ALPHA1+DELTA
A1=4.0/ALPHA1
A2=4.0/ALPHA2
BETA=1.0/9.0
METADATA={
 "name":"w4_bulk_ablation_diagnostic", "empirical_parameters":[],
 "locality":"nonlocal", "claims_vP_nonnegative":False,
 "claims_vTF_excess_nonnegative":False,
 "description":"Diagnostic ungated two-pole bulk kernel; not a final screened hybrid."
}
def sympy_expression():
 return "T_vW+2*C_TF*Integral(u1^(5/3))-C_TF*Integral(u2^(5/3)); u1=S1(rho);u2=S2(rho); exact_two_pole_log_adjoint_ablation"
def _core(rho,grad,integrate,solve,grad_dot,adjoint):
 rho_p=np.maximum(np.asarray(rho,dtype=float),0.0)
 active=rho_p>0.0
 safe=np.where(active,rho_p,1.0)
 psi=np.sqrt(rho_p); psi_safe=np.where(active,psi,1.0)
 gp=grad(psi); gl=grad(np.log(safe))
 gp2=sum(g*g for g in gp); gl2=sum(g*g for g in gl)
 t_vw=integrate(0.5*gp2)
 v_vw=np.where(active,adjoint(tuple(gp))/(2.0*psi_safe),0.0)
 kf2=C_KF2*safe**(2.0/3.0)
 tp=0.0; vp=np.zeros_like(rho_p); AR=np.zeros_like(rho_p)
 for coeff,a in ((2.0,A1),(-1.0,A2)):
  ell=np.where(active,1.0/(a*(kf2+BETA*gl2)),0.0)
  u=solve(rho_p,ell); up=np.maximum(u,0.0)
  tp+=coeff*TF_C3*integrate(up**(5.0/3.0))
  w=solve(TF_V_PREFACTOR*up**(2.0/3.0),ell)
  vp+=coeff*w
  AR+=coeff*a*ell*ell*grad_dot(w,u)
 direct=(2.0/3.0)*kf2*AR/safe
 flux=tuple(2.0*BETA*AR*g for g in gl)
 vp=np.where(active,vp+direct+adjoint(flux)/safe,0.0)
 return float(t_vw+tp),v_vw+vp,vp
def eval_3d_grid(rho,grid:dict[str,Any]):
 arr=np.asarray(rho,dtype=float)
 if arr.ndim!=3 or tuple(arr.shape)!=tuple(grid.get('shape',arr.shape)):
  raise ValueError('rho must match the 3D grid')
 t,v,vp=_core(arr,lambda f:grid3d_grad(f,grid),lambda f:grid3d_integrate(f,grid),
  lambda f,e:grid3d_helmholtz_solve(f,e,grid,tol=1e-13,maxiter=3000),
  lambda a,b:grid3d_helmholtz_grad_dot(a,b,grid),lambda fl:-grid3d_div(fl,grid))
 rp=np.maximum(arr,0.0)
 return t,v,v-vw_potential_3d(rp,grid),v-tf_potential(rp)
def eval_1d_radial(r,rho):
 rr=np.asarray(r,dtype=float); arr=np.asarray(rho,dtype=float)
 if rr.ndim!=1 or arr.shape!=rr.shape or rr.size<4 or np.any(rr<=0) or np.any(np.diff(rr)<=0):
  raise ValueError('invalid radial grid')
 t,v,vp=_core(arr,lambda f:(radial_grad(f,rr),),lambda f:radial_integrate(f,rr),
  lambda f,e:radial_helmholtz_solve(f,e,rr),
  lambda a,b:radial_helmholtz_grad_dot(a,b,rr),lambda fl:radial_grad_adjoint(fl[0],rr))
 rp=np.maximum(arr,0.0)
 return t,v,v-vw_potential_radial(rr,rp),v-tf_potential(rp)
