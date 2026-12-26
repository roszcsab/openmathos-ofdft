#!/usr/bin/env python3
"""Independent FD4 checks for w2_windowed_vw_reg; no DFT/SCF driver."""
import importlib.util,json,math,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from verifier.operators import grid3d_integrate,radial_integrate
spec=importlib.util.spec_from_file_location('candidate',ROOT/'round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
out={}
# Smooth periodic nonzero-mean direction.
n=12;L=8.;h=L/n
grid={'shape':(n,n,n),'spacing':(h,h,h),'cell':(L,L,L),'periodic':True,'volume_element':h**3}
x=np.arange(n)*h;X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
rho=.8+.12*np.cos(2*np.pi*X/L)+.07*np.sin(4*np.pi*Y/L+.3)+.04*np.cos(2*np.pi*(Z+X)/L)
eta=.04+.03*np.sin(4*np.pi*X/L)+.02*np.cos(2*np.pi*Y/L)+.01*np.sin(2*np.pi*(Z-X)/L)
eps=2e-4
_,vs,_,_=m.eval_3d_grid(rho,grid)
integ=grid3d_integrate(vs*eta,grid)
def energy3(t):return m.eval_3d_grid(rho+t*eta,grid)[0]
fd=(-energy3(2*eps)+8*energy3(eps)-8*energy3(-eps)+energy3(-2*eps))/(12*eps)
out['periodic']={'integral_vs_eta':integ,'fd4':fd,'relative_error':abs(fd-integ)/max(abs(fd),abs(integ),1e-30)}
# Smooth strictly positive radial density and nonzero-mean direction.
r=np.geomspace(.02,12.,90)
rho_r=.15+np.exp(-r/3)*(1+.12*np.cos(.7*r))
eta_r=.08+.04*np.sin(.6*r)*np.exp(-.1*r)+.02*np.cos(.23*r)
_,vs,_,_=m.eval_1d_radial(r,rho_r)
integ=radial_integrate(vs*eta_r,r)
def energy1(t):return m.eval_1d_radial(r,rho_r+t*eta_r)[0]
eps=2e-5
fd=(-energy1(2*eps)+8*energy1(eps)-8*energy1(-eps)+energy1(-2*eps))/(12*eps)
out['radial']={'integral_vs_eta':integ,'fd4':fd,'relative_error':abs(fd-integ)/max(abs(fd),abs(integ),1e-30)}
# Exact extrema of the window's gradient-flux coefficient.
xmax=4-math.sqrt(13);xmin=4+math.sqrt(13)
def J(x):return x*(3-x)/(1+x)**3
jmax=J(xmax);jmin=J(xmin)
out['flux_bound']={'J_max':jmax,'J_min':jmin,'min_flux_coefficient':1-8*jmax/9,'max_flux_coefficient':1-8*jmin/9,'energy_vW_fraction_min':7/9}
print(json.dumps(out,indent=2))
(ROOT/'round9_nonlocal_breakthrough/worker2_upgrade/adjoint_checks_w2.json').write_text(json.dumps(out,indent=2)+'\n')
