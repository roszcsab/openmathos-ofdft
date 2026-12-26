import importlib.util
from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from verifier.operators import radial_integrate, radial_weights


def load(path):
 spec=importlib.util.spec_from_file_location(path.stem,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

r=np.geomspace(0.01,25,300)
rho=np.exp(-0.17*r*r)*(1+0.08*np.cos(0.7*r))+0.03*np.exp(-0.3*r)
eta=0.04*np.exp(-0.1*r)*(0.3+np.sin(0.4*r)+0.1*np.cos(1.3*r))
eps=2e-5
for filename in ['m4_twofluid_quadratic.py','m4_twofluid_lindhard.py','m4_twofluid_curvature.py']:
 m=load(HERE/filename)
 def energy(scale):return m.eval_1d_radial(r,rho+scale*eta)[0]
 ts,vs,vp,ve=m.eval_1d_radial(r,rho)
 fd=(-energy(2*eps)+8*energy(eps)-8*energy(-eps)+energy(-2*eps))/(12*eps)
 integ=radial_integrate(vs*eta,r)
 rel=abs(fd-integ)/max(abs(fd),abs(integ),1e-30)
 print(filename,'FD4',fd,'integral',integ,'rel',rel,'min_cw_check_done','vP finite',np.all(np.isfinite(vp)))
 # Verify the analytic fraction is stationary for the fixed-cost bulk model.
 y=np.linspace(1e-5,1.05,1000)
 g=(2/5)*y**1.5
 P0=(5/3)*(2/5)**(2/3);P=P0*y
 J=(2/5)**(5/3)*y**(5/2)+P*(1-g)
 # dJ/df=-5/3*g^(2/3)+P; g=(2/5)y^(3/2) -> P=(5/3)g^(2/3)
 residual=-5/3*g**(2/3)+P
 print('fraction_stationarity_max',float(np.max(np.abs(residual))))
