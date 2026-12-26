#!/usr/bin/env python3
"""Verify exact-response constants and the quoted ellipticity floors."""
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ETA = np.array([0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0])
F_LIND = np.array([
    1.0033512219086351, 1.021555826739129, 1.0965157454762713,
    1.275870566881881, 2.0, 3.955504763460159,
    6.071629383062064, 11.361003741569327,
    18.126245322846202, 26.383915780669252,
])
X = ETA**2
B_GLOBAL = float(np.sum(X*(F_LIND-1.0))/np.sum(X*X))
B_REL = float(np.sum(X*(F_LIND-1.0)/F_LIND**2)/np.sum(X*X/F_LIND**2))

def response_check(stem, B):
    d = json.loads((ROOT / f"runs/round8/{stem}_report.json").read_text())
    lin = next(c for c in d["gates"]["gate0"]["checks"] if c["name"] == "ueg_lindhard_response")
    eta = np.array([w["eta"] for w in lin["wavevectors"]])
    measured = np.array([w["Ks_cand_over_TF"] for w in lin["wavevectors"]])
    model = 1.0 + B*eta*eta
    return {"max_abs_model_difference": float(np.max(np.abs(model-measured))),
            "machine_global_rel_L2": lin["lindhard_rel_L2_error"],
            "analytic_global_rel_L2": float(np.linalg.norm(model-F_LIND)/np.linalg.norm(F_LIND))}

GAMMA = 3.0*np.pi**2
A = np.sqrt((3.0-B_REL)/0.9)
p = np.logspace(-8.0, 6.0, 1000000)
x = A*np.sqrt(p)
emx = np.exp(-np.minimum(x, 700.0))
H = 2.0*emx/(1.0+emx*emx)
large = x > 1.0e-5
thx = np.where(large, (1.0-emx*emx)/((1.0+emx*emx)*np.where(large, x, 1.0)),
               1.0-x*x/3.0+2.0*x**4/15.0)

def floor(power):
    if power == 0.0:
        F, ratio = H, 0.0
    else:
        F = H*(1.0+GAMMA*p*p)**(-power)
        ratio = -2.0*power*GAMMA*p/(1.0+GAMMA*p*p)
    dF = F*(-0.5*A*A*thx+ratio)
    C = 0.5+0.3*dF
    i = int(np.argmin(C))
    return {"minimum": float(C[i]), "S_at_minimum": float(p[i])}

payload = {
    "B_global_exact_l2": B_GLOBAL,
    "a_global_exact_l2": float(np.sqrt((3.0-B_GLOBAL)/0.9)),
    "B_relative_exact_l2": B_REL,
    "a_relative_exact_l2": float(A),
    "response_checks": {
        "w2_jgm_l2curv": response_check("w2_jgm_l2curv", B_GLOBAL),
        "w2_jgm_relgap8": response_check("w2_jgm_relgap8", B_REL),
        "w2_jgm_relcurv": response_check("w2_jgm_relcurv", B_REL),
    },
    "relgap8_effective_sqrt_rho_gradient_coefficient": floor(0.125),
    "relgap4_effective_sqrt_rho_gradient_coefficient": floor(0.25),
}
out = Path(__file__).resolve().parent / "analytic_checks.json"
out.write_text(json.dumps(payload, indent=2) + "\n")
print(json.dumps(payload, indent=2))
