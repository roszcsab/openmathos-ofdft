#!/usr/bin/env python3
"""Independent nonzero-mean radial FD4 checks for the four W3 modules."""
import importlib.util
import json
from pathlib import Path
import numpy as np
from verifier.operators import radial_integrate

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).with_name("adjoint_checks.json")
STEMS = ("w3_twofluid_port", "w3_twofluid_s4", "w3_twofluid_qs4", "w3_twofluid_kinetic")

def load(stem):
    path = ROOT / "candidates" / f"{stem}.py"
    spec = importlib.util.spec_from_file_location(stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

r = np.geomspace(0.01, 25.0, 300)
rho = np.exp(-0.17*r*r)*(1.0+0.08*np.cos(0.7*r))+0.03*np.exp(-0.3*r)
eta = 0.04*np.exp(-0.1*r)*(0.3+np.sin(0.4*r)+0.1*np.cos(1.3*r))
eps = 2.0e-5
records = {}
for stem in STEMS:
    m = load(stem)
    def energy(scale):
        return m.eval_1d_radial(r, rho+scale*eta)[0]
    _, vs, vp, ve = m.eval_1d_radial(r, rho)
    fd = (-energy(2*eps)+8*energy(eps)-8*energy(-eps)+energy(-2*eps))/(12*eps)
    integ = radial_integrate(vs*eta, r)
    rel = abs(fd-integ)/max(abs(fd), abs(integ), 1.0e-30)
    records[stem] = {
        "directional_derivative_FD4": fd,
        "integral_vs_eta": integ,
        "relative_error": rel,
        "finite_potentials": bool(np.all(np.isfinite(vs)) and np.all(np.isfinite(vp)) and np.all(np.isfinite(ve))),
        "epsilon": eps,
        "variation_has_nonzero_mean": bool(abs(float(np.mean(eta))) > 1.0e-8),
    }
    print(stem, json.dumps(records[stem]), flush=True)
OUT.write_text(json.dumps({"kind": "independent_radial_adjoint_checks", "systems": records}, indent=2)+"\n")
