import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

def exact(eta):
    if eta < 1e-7:
        return 1+eta**2/3+8*eta**4/45
    if abs(eta-1)<1e-12:
        F=.5
    else:
        F=.5+(1-eta**2)/(4*eta)*math.log(abs((1+eta)/(1-eta)))
    return 1/F

def model(eta,alpha):
    beta=8/9-8/(135*alpha)
    D=8/(45*alpha**2)
    B=3*(1-beta)
    return 1-D+B*eta**2+D/(1+alpha*eta**2)

def objective(logalpha):
    alpha=math.exp(logalpha)
    num=quad(lambda x:(model(x,alpha)-exact(x))**2,0,3,epsabs=1e-11,points=[1])[0]
    den=quad(lambda x:exact(x)**2,0,3,epsabs=1e-11,points=[1])[0]
    return math.sqrt(num/den)
res=minimize_scalar(objective,bounds=(math.log(1/15),math.log(20)),method='bounded',options={'xatol':1e-13})
a=math.exp(res.x);beta=8/9-8/(135*a);c=56/(675*a*a);ng=7*beta/5
print(res)
print('alpha',a,'screen_a=alpha/4',a/4,'c',c,'beta',beta,'n_gamma',ng,'cvw',1-beta)
for e in [.1,.25,.5,.75,1,1.25,1.5,2,2.5,3]:print(e,model(e,a),exact(e))
# discrete gate metric
es=np.array([.1,.25,.5,.75,1,1.25,1.5,2,2.5,3]);ex=np.array([exact(e) for e in es]);mo=np.array([model(e,a) for e in es]);print('discrete L2',np.linalg.norm(mo-ex)/np.linalg.norm(ex),'minK',mo.min())
