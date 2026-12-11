"""
Compare the model with Figure 7 of Higgins & Schrag (2003), and fit the
phase timings and rates the paper leaves unstated.

Figure 7 is the paper's summary of a cap carbonate sequence (paragraph 42):
a cap dolostone precipitated while carbonate platforms weather and the surface
ocean warms, then limestone once sea level rise floods the platforms and
silicate weathering dominates, then a reversal as organic carbon burial and
carbonate weathering become significant. The paper gives the starting state
(pCO2 0.04 bar, d13C of the system -5 per mil, 30 C) but no timings or rates.

The figure's curves are vector drawings in the PDF (six Bezier segments for
d13C), not plotted model output, so they are read exactly by
digitize_figures.py but are best taken as a sketch of a model run.

Three scenarios are scored against the trace:

  narrative  rates from the text: carbonate weathering 17 GtC/yr until the
             platforms flood at the published top of the dolostone (3.3 kyr),
             then silicate weathering 10 GtC/yr, carbonate weathering
             2 GtC/yr and burial 0.1 GtC/yr from 10 kyr
  paper      fitted, holding the paper's starting state and keeping each
             rate at or below the 17 GtC/yr maximum it uses elsewhere
  free       fitted, with the starting pCO2, the d13C of the system and
             the rates also free

    python fit_fig7.py                 # score the stored fits
    python fit_fig7.py --refit paper   # redo one fit (about an hour)
"""
import json
import os
import sys
import warnings

import numpy as np
from scipy.optimize import minimize

from hs2003_boxmodel import run

warnings.simplefilter('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
TRACE = json.load(open(os.path.join(HERE, 'hs2003_published_curves.json')))['fig7']
FIT_FILE = os.path.join(HERE, 'fig7_fit.json')

# name: (narrative value, paper-fit bounds, free-fit bounds)
PARAMS = {
    't_flood':  (3.3e3, (1e3, 2e4), (1e3, 2e4)),    # platforms flood (yr)
    'F_carb1':  (17.0, (0, 17), (0, 60)),           # carbonate weathering before
    'F_carb2':  (2.0, (0, 17), (0, 30)),            # and after flooding
    'F_sil2':   (10.0, (0, 17), (0, 80)),           # silicate weathering after
    'F_burial': (0.1, (0, 0.5), (0, 1.0)),          # organic carbon burial
    't_burial': (1e4, (0, 1.5e5), (0, 1.5e5)),      # burial starts (yr)
    'kinetic':  (0.45, (0, 1), (0, 1)),             # dolomite kinetic effect
    'T0':       (15.0, (0, 30), (0, 30)),           # surface T at the start (C)
    'd13C_weathered': (0.0, (-5, 5), (-5, 5)),      # preglacial carbonate
    'beta':     (1.0, (1.0, 1.0), (0, 3)),          # weathering feedback
    'pCO2':     (0.04, (0.04, 0.04), (0.02, 0.12)),  # initial (bar)
    'd13C_system': (-5.0, (-5.0, -5.0), (-8, -2)),
    'saturation': (7.0, (7.0, 7.0), (1.0, 20.0)),   # surface, x Ksp
}
NARRATIVE = {k: v[0] for k, v in PARAMS.items()}


def fig7_run(p, mineral='calcite', n_out=600):
    """One Figure 7 scenario. Before t_flood the cap dolostone precipitates
    from carbonate weathering while the surface warms from T0 to 30 C and
    the kinetic effect grows; after it, limestone of `mineral`."""
    tf = p['t_flood']
    return run(years=1.9e5, dt=10.0, pCO2=p['pCO2'], T_surface=30.0,
               T_deep=30.0, d13C_system=p['d13C_system'],
               deep_tracks_surface=True, tau_mix=50.0, warm_from_cold=True,
               saturation=p['saturation'],
               warming=(p['T0'], 30.0, tf), beta=p['beta'],
               mineral=lambda t: 'dolomite' if t < tf else mineral,
               dolomite_offset=2.0,
               kinetic=lambda t: p['kinetic'] * min(1.0, t / tf) if t < tf else 0.0,
               F_carb=lambda t: p['F_carb1'] if t < tf else p['F_carb2'],
               F_sil=lambda t: 0.0 if t < tf else p['F_sil2'],
               F_burial=lambda t: p['F_burial'] if t >= p['t_burial'] else 0.0,
               d13C_carb_weathered=p['d13C_weathered'], n_out=n_out)


def score(o):
    """rms misfit to the trace: d13C (per mil), log10 pCO2, and carbonate
    mass at the time ticks (10^21 g CaCO3)."""
    tk = o['t'] / 1e3
    d, c, m = TRACE['d13C'], TRACE['pCO2'], TRACE['time_ticks']
    rd = np.sqrt(np.mean((np.interp(d['t_kyr'], tk, o['d13C_mineral']) - d['d13C']) ** 2))
    rp = np.sqrt(np.mean((np.interp(c['t_kyr'], tk, np.log10(o['pCO2']))
                          - np.log10(c['pCO2_bar'])) ** 2))
    rm = np.sqrt(np.mean((np.interp(m['t_kyr'][1:], tk, o['CaCO3_g'] / 1e21)
                          - np.array(m['mass_1e21g'][1:])) ** 2))
    return dict(d13C=float(rd), log_pCO2=float(rp), mass=float(rm))


def objective(s):
    """d13C carries the most weight: it is what the figure is about."""
    return s['d13C'] + 0.5 * s['log_pCO2'] + 0.3 * s['mass']


def refit(mode, start=None, maxfev=1500):
    free = [k for k, v in PARAMS.items()
            if (v[1] if mode == 'paper' else v[2])[0] != (v[1] if mode == 'paper' else v[2])[1]]
    lo = np.array([(PARAMS[k][1] if mode == 'paper' else PARAMS[k][2])[0] for k in free])
    hi = np.array([(PARAMS[k][1] if mode == 'paper' else PARAMS[k][2])[1] for k in free])
    base = dict(NARRATIVE)
    for k, v in PARAMS.items():
        b = v[1] if mode == 'paper' else v[2]
        base[k] = float(np.clip(base[k], *b))
    if start:
        base.update({k: float(np.clip(start[k], lo[i], hi[i]))
                     for i, k in enumerate(free) if k in start})
    z0 = (np.array([base[k] for k in free]) - lo) / (hi - lo)
    best = [np.inf, None, None]

    def f(z):
        p = dict(base)
        p.update(dict(zip(free, lo + (hi - lo) * np.clip(z, 0, 1))))
        try:
            s = score(fig7_run(p, n_out=300))
        except Exception:
            return 1e3
        J = objective(s) + 10 * np.sum(np.clip(-z, 0, None) + np.clip(z - 1, 0, None))
        if J < best[0]:
            best[:] = [J, p, s]
            print(f"  J {J:.3f}  d13C {s['d13C']:.2f}  logpCO2 {s['log_pCO2']:.2f}  "
                  f"mass {s['mass']:.2f}", flush=True)
        return J

    minimize(f, z0, method='Nelder-Mead',
             options=dict(maxfev=maxfev, xatol=1e-3, fatol=1e-4, adaptive=True))
    return best[1]


def report(name, p):
    s = score(fig7_run(p))
    print(f"  {name:10} rms d13C {s['d13C']:.2f} per mil, log pCO2 {s['log_pCO2']:.2f}, "
          f"mass {s['mass']:.2f}e21 g")
    return s


def main():
    fits = json.load(open(FIT_FILE)) if os.path.exists(FIT_FILE) else {}
    if '--refit' in sys.argv:
        mode = sys.argv[sys.argv.index('--refit') + 1]
        print(f"refitting '{mode}'")
        p = refit(mode, start=fits.get(mode, {}).get('params'))
        fits[mode] = dict(params=p)
    print("Figure 7: misfit to the traced curves\n")
    for name, p in [('narrative', NARRATIVE)] + [(k, fits[k]['params']) for k in fits]:
        s = report(name, p)
        if name in fits:
            fits[name]['rms'] = s
    for name in fits:
        print(f"\n  {name} fit:")
        for k, v in fits[name]['params'].items():
            print(f"    {k:15} {v:10.4g}   (narrative {NARRATIVE[k]:g})")
    json.dump(fits, open(FIT_FILE, 'w'), indent=1)
    return 0


if __name__ == '__main__':
    sys.exit(main())
