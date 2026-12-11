"""
Check the time-dependent runs of Higgins & Schrag (2003) against the values
quoted in the paper: the silicate weathering sensitivity of Figure 3, the
organic carbon burial sensitivity of Figure 5, the carbonate weathering
results of paragraphs 28-29, and the Sr isotope results of paragraph 44.

    python validate_runs.py

The runs of Figures 3-5 are initialised with the whole ocean at the surface
temperature: the paper gives their starting d13C as -2.0 per mil, which a
warm, well mixed ocean reproduces (-1.7) but a warm surface over a cold deep
ocean does not (-3.9). See OPEN_CHOICES 6 in hs2003_boxmodel.py.
"""
import warnings

import numpy as np

from hs2003_boxmodel import run, run_synglacial, initial_state

warnings.simplefilter('ignore')

# Reference setup for Figs. 3-5: the ocean is warmed from the cold saturated
# glacial state at constant alkalinity, as the 30 C rows of Table 1 are, and
# warms throughout (the paper's stated starting d13C of -2.0 per mil is
# matched by a well mixed warm ocean, -1.76, not by a cold deep box, -3.9).
# beta and the surface saturation are fitted jointly to the traced curves of
# Figures 3 and 5; see OPEN_CHOICES 5 and 9.
BETA = 1.0
FIG35 = dict(pCO2=0.04, T_surface=30.0, T_deep=30.0, d13C_system=-4.65,
             tau_mix=50.0, deep_tracks_surface=True, warm_from_cold=True,
             saturation=7.0, dt=10.0)


# Paragraph 29. The paper gives no export rate and no time for these numbers.
# Paragraph 28 gives +1.75 per mil over 10^5 yr for the same weathering and
# mixing, so the +0.4 of paragraph 29 cannot be a 10^5 yr change. A run
# started at saturation with 0.25 GtC/yr of export (no burial) matches all
# four numbers at 16 kyr; without export the 500 yr gradient never exceeds
# 0.31 per mil. See README and OPEN_CHOICES 4.
P29_EXPORT = 0.25
P29_T = 1.6e4


def paragraph29(tau, years=2e4):
    kw = dict(FIG35)
    # calibrated from saturation (1x Ksp), as the export rate was fitted
    kw.update(tau_mix=tau, warm_from_cold=False, saturation=1.0)
    return run(years=years, F_carb=17.0, F_export=P29_EXPORT, beta=BETA,
               n_out=2000, **kw)


def line(label, model, paper, unit=''):
    print(f"  {label:<34} model {model:>8}   paper {paper:>8} {unit}"
          if paper else f"  {label:<34} {model}  {unit}")


def main():
    print(__doc__)

    print("Figure 3 - silicate weathering only, 10^5 yr")
    s = initial_state(pCO2=0.04, T_surface=30.0, d13C_system=-4.65,
                      deep_tracks_surface=True, warm_from_cold=True)
    line("initial d13C of calcite, 1x Ksp", f"{s.d13C_mineral():+.2f}", "-2.0", "per mil")
    s = initial_state(pCO2=0.04, T_surface=30.0, d13C_system=-4.65, saturation=7.0,
                      deep_tracks_surface=True, warm_from_cold=True)
    line("initial d13C of calcite, 7x Ksp", f"{s.d13C_mineral():+.2f}", "-2.0", "per mil")
    for beta, sat in ((BETA, 7.0), (1.5, 1.0)):
        got = []
        for F in (5.0, 10.0, 17.0):
            o = run(years=1e5, F_sil=F, beta=beta, n_out=200, **dict(FIG35, saturation=sat))
            got.append(o['d13C_mineral'][-1])
        line(f"nadir, {sat:g}x Ksp, beta={beta}",
             " ".join(f"{g:+.1f}" for g in got), "-5.2 -6.0 -6.5", "per mil")

    print("\nFigure 5 - silicate 10 GtC/yr plus organic carbon burial")
    paper = {0.1: (-6.2, 115.), 0.3: (-4.3, 95.), 0.5: (-3.0, 38.)}
    for B in (0.1, 0.3, 0.5):
        o = run(years=1.5e5, F_sil=10.0, F_burial=B, beta=BETA, n_out=800, **FIG35)
        d = o['d13C_mineral']
        i = int(np.argmin(d))
        pv, pt = paper[B]
        line(f"burial {B} GtC/yr: nadir, time",
             f"{d.min():+.1f} @{o['t'][i]/1e3:.0f}k", f"{pv:+.1f} @{pt:.0f}k", "per mil, yr")

    print("\nCarbonate weathering only, 10^5 yr, d13C of weathered rock 0 per mil")
    got = []
    for F in (5.0, 10.0, 17.0):
        o = run(years=1e5, F_carb=F, beta=BETA, n_out=200, **FIG35)
        got.append(o['d13C_mineral'][-1] - o['d13C_mineral'][0])
    line("change in d13C", " ".join(f"{g:+.2f}" for g in got),
         "+0.80 +1.35 +1.75", "per mil")

    got = []
    for dw in (-5.0, 5.0):
        o = run(years=1e5, F_carb=10.0, d13C_carb_weathered=dw, beta=BETA, n_out=200, **FIG35)
        got.append(o['d13C_mineral'][-1] - o['d13C_mineral'][0])
    line("d13C of weathered rock -5 / +5", " ".join(f"{g:+.2f}" for g in got),
         "-2.0 +4.8", "per mil")

    print("\nOcean mixing, paragraph 29 (carbonate weathering 17 GtC/yr,")
    print(f"export production {P29_EXPORT} GtC/yr with no burial, from saturation,")
    print(f"read at {P29_T/1e3:.0f} kyr)")
    for tau in (50.0, 500.0):
        o = paragraph29(tau)
        i = int(np.searchsorted(o['t'], P29_T))
        grad = (o['d13C_DIC_s'] - o['d13C_DIC_d'])[i]
        line(f"tau={tau:.0f} yr: surface-deep gradient", f"{grad:+.2f}",
             "0.1" if tau == 50 else "0.7", "per mil")
        line(f"tau={tau:.0f} yr: change in d13C",
             f"{o['d13C_mineral'][i]-o['d13C_mineral'][0]:+.2f}",
             "0.4" if tau == 50 else "0.75", "per mil")

    print("\nStrontium (paragraph 44)")
    g = run_synglacial(years=5e6, dt=2000.0)
    line("syn-glacial, 5 Myr, hydrothermal only",
         f"{g['Sr87_86'][-1]:.5f}", "0.7067", "(from 0.7075)")
    diss = 1.6e19 / 5e6     # CaCO3 dissolved as pCO2 builds, mol/yr
    g = run_synglacial(years=5e6, dt=2000.0, dissolution_mol_per_yr=diss)
    line("   with carbonate dissolution", f"{g['Sr87_86'][-1]:.5f}", "0.7067", "")
    o = run(years=1e5, pCO2=0.12, F_sil=17.0, sr=True, R_Sr0=0.7067,
            beta=BETA, n_out=200,
            **{k: v for k, v in FIG35.items() if k != 'pCO2'})
    line("post-glacial, 10^5 yr", f"{o['Sr87_86'][-1]:.5f}", "0.7076",
         "(from 0.7067)")

    print("\nFigure 6 - d13C of the ocean-atmosphere system that gives an initial")
    print("carbonate of -2 per mil at 30 C (Table 1 convention: cold deep ocean)")
    from scipy.optimize import brentq
    for p in (0.04, 0.12):
        vals = []
        for m in ('calcite', 'aragonite', 'dolomite'):
            v = brentq(lambda d: initial_state(pCO2=p, T_surface=30.0,
                                               d13C_system=d).d13C_mineral(m) + 2.0,
                       -14.0, 6.0)
            vals.append(f"{m} {v:+.2f}" + ("*" if -5.5 <= v <= -4.5 else " "))
        line(f"pCO2 = {p} bar", "  ".join(vals), "", "(* inside the boxed range)")
    print("   paper: within the box only aragonite and dolomite reach -2 per mil")

    print("\nCap carbonate thickness (paragraph 41)")
    for p in (0.04, 0.12):
        kw = {k: v for k, v in FIG35.items() if k != 'pCO2'}
        o = run(years=2e5, pCO2=p, F_sil=17.0, F_carb=0.0, beta=BETA, n_out=100, **kw)
        gtc = o['CaCO3_g'][-1] / 100.09 * 12.011 / 1e15
        thick = o['CaCO3_g'][-1] / 2.7 / (3.61e14 * 1e4)   # cm, whole sea floor
        line(f"pCO2={p} bar: total CaCO3, thickness",
             f"{gtc:.1e} GtC {thick/100:.0f}m", "6e5-1e6 GtC 8-15m", "")
        i = int(np.searchsorted(o['t'], 1e4))
        line(f"pCO2={p} bar: cap dolostone (first 10 kyr)",
             f"{o['CaCO3_g'][i] / 2.7 / 3.61e18 / 100:.1f}m", "1.5-2m", "")


if __name__ == '__main__':
    main()
