"""
Fit the organic-carbon burial rate of each Figure 5 curve to the published
trace, and report the rate that reproduces it beside the one the caption
states.

Figure 5 shows d13C of the precipitating carbonate at organic burial rates
the paper labels 0.1, 0.3 and 0.5 GtC/yr, on top of 10 GtC/yr of silicate
weathering. The model with those stated rates rebounds too early and too
shallow (README). Burial here is a free parameter, not derived from the
weathering fluxes, so the question this script asks is: what rate does each
drawn curve actually correspond to?

    python fit_fig5_burial.py
"""
import json
import os
import sys

import numpy as np
from scipy.optimize import minimize_scalar

from hs2003_boxmodel import run
from make_figures import BASE, BETA

HERE = os.path.dirname(os.path.abspath(__file__))
CURVES = json.load(open(os.path.join(HERE, 'hs2003_published_curves.json')))['fig5']['curves']


def misfit(F_burial, trace):
    t_obs, d_obs = np.array(trace['t_kyr']) * 1e3, np.array(trace['d13C'])
    o = run(years=1.5e5, F_sil=10.0, F_burial=F_burial, beta=BETA, n_out=700, **BASE)
    k = (t_obs >= o['t'][0]) & (t_obs <= o['t'][-1])
    model = np.interp(t_obs[k], o['t'], o['d13C_mineral'])
    return float(np.sqrt(np.mean((model - d_obs[k]) ** 2)))


def main():
    print("Figure 5: burial rate that reproduces each traced curve\n")
    print(f"  {'stated':>8} {'rms at stated':>14} {'fitted':>8} {'rms at fitted':>14}")
    results = {}
    for label, trace in sorted(CURVES.items(), key=lambda kv: float(kv[0].split()[0])):
        stated = float(label.split()[0])
        r0 = misfit(stated, trace)
        res = minimize_scalar(lambda B: misfit(B, trace), bounds=(0.0, 1.5),
                              method='bounded', options=dict(xatol=5e-3))
        results[label] = dict(stated=stated, fitted=float(res.x),
                              rms_stated=r0, rms_fitted=float(res.fun))
        print(f"  {stated:8.2f} {r0:14.2f} {res.x:8.3f} {res.fun:14.2f}", flush=True)
    json.dump(results, open(os.path.join(HERE, 'fig5_burial_fit.json'), 'w'), indent=1)
    print("\n  wrote fig5_burial_fit.json")
    return 0


if __name__ == '__main__':
    sys.exit(main())
