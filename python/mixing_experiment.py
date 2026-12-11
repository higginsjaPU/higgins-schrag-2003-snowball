"""
Ocean mixing and the cap carbonate d13C profile.

Two things are done here.

1. Figure 4 of Higgins & Schrag (2003) is compared with the model. The
   published figure contrasts a surface ocean turnover time of 50 yr with one
   of 500 yr, and the suppressed case plunges to -4.2 per mil at 9 kyr, then
   rebounds to -3.8 by 25 kyr before resuming its decline. Paragraph 26
   explains the steep limb: when mixing is slow, CaCO3 precipitation removes
   carbon from the surface faster than mixing resupplies it, so a large
   fraction of the surface reservoir is precipitated at each step and Rayleigh
   distillation is intensified.

2. The mechanism is taken further. At deglaciation a warm, fresh surface layer
   sits on a cold deep ocean (paragraph 18), so the two are strongly
   stratified; the stratification then breaks down and the ocean overturns.
   Running the model with a surface turnover time that starts suppressed and
   later drops gives a steep negative excursion followed by a sharp recovery
   when overturn begins, with the timing of the recovery set by when the ocean
   mixes rather than by organic carbon burial.

    python mixing_experiment.py    -> hs2003_mixing.png

Needs hs2003_published_curves.json (run digitize_figures.py first) for the
published Figure 4 comparison; it is skipped if absent.
"""
import json
import os
import warnings

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from hs2003_boxmodel import run

warnings.simplefilter('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, AQUA, INK, MUTED = '#2a78d6', '#eb6834', '#1baf7a', '#1f1f1e', '#8a897f'

# warm surface over a cold deep ocean: the stratified state at deglaciation
STRAT = dict(pCO2=0.04, T_surface=30.0, T_deep=-1.5, d13C_system=-4.65,
             F_sil=10.0, beta=1.5, dt=10.0, deep_tracks_surface=False,
             warm_from_cold=True)


def overturn(t_mix, tau_strat=5000.0, tau_mixed=50.0, width=2.0e3):
    """Surface turnover time that falls smoothly from tau_strat to tau_mixed.

    The stratification set up by the warm fresh surface layer breaks down over
    a few kyr around t_mix rather than instantaneously.
    """
    def tau(t):
        f = 1.0 / (1.0 + np.exp(-(t - t_mix) / width))
        return np.exp(np.log(tau_strat) * (1 - f) + np.log(tau_mixed) * f)
    return tau


def panel_fig4(ax):
    path = os.path.join(HERE, 'hs2003_published_curves.json')
    if os.path.exists(path):
        f4 = json.load(open(path))['fig4']['curves']
        lo = f4['lower branch']; up = f4['upper branch']
        t = np.asarray(lo['t_kyr'])
        a1, a2 = np.asarray(lo['d13C']), np.asarray(up['d13C'])
        # the traced envelope picks up occasional stray dark pixels; reject
        # points where either edge departs from its local median
        def clean(y, w=25):
            med = np.array([np.median(y[max(0, i - w):i + w + 1])
                            for i in range(len(y))])
            return np.abs(y - med) < 0.35
        keep = clean(a1) & clean(a2)
        ax.fill_between(t[keep], a1[keep], a2[keep], color=MUTED,
                        alpha=0.30, lw=0,
                        label='published Fig. 4 (traced, both curves)')
    for tau, c in ((50.0, BLUE), (500.0, ORANGE), (5000.0, AQUA)):
        o = run(years=1e5, tau_mix=tau, n_out=600, **STRAT)
        ax.plot(o['t'] / 1e3, o['d13C_mineral'], color=c, lw=2,
                label=f'model, τ = {tau:.0f} yr')
    ax.annotate('published suppressed-mixing run:\nplunge at 9 kyr, rebound by 25 kyr',
                xy=(9, -4.22), xytext=(27, -1.6), fontsize=7.5, color=INK,
                arrowprops=dict(arrowstyle='->', color=INK, lw=0.8))
    ax.set_title('Fig. 4 — surface ocean turnover time, silicate weathering 10 GtC/yr',
                 fontsize=10)
    ax.set_ylim(-8, 0)
    ax.set_ylabel('δ¹³C of carbonate (‰)')
    ax.legend(fontsize=7.5, frameon=False, loc='lower left')


def panel_overturn(ax):
    o = run(years=1e5, tau_mix=50.0, n_out=600, **STRAT)
    ax.plot(o['t'] / 1e3, o['d13C_mineral'], color=MUTED, lw=1.5, ls='--',
            label='well mixed throughout (τ = 50 yr)')
    for t_mix, c in ((1.0e4, BLUE), (2.0e4, ORANGE), (3.0e4, AQUA)):
        o = run(years=1e5, tau_mix=overturn(t_mix), n_out=900, **STRAT)
        ax.plot(o['t'] / 1e3, o['d13C_mineral'], color=c, lw=2,
                label=f'overturn at {t_mix/1e3:.0f} kyr')
        ax.axvline(t_mix / 1e3, color=c, lw=0.7, ls=':')
    ax.set_title('Stratified surface layer, then overturn (τ 5000 → 50 yr)',
                 fontsize=10)
    ax.set_ylim(-8, 0)
    ax.set_ylabel('δ¹³C of carbonate (‰)')
    ax.legend(fontsize=7.5, frameon=False, loc='lower right')
    ax.text(0.02, 0.06, 'stratification drives the excursion;\n'
                        'overturn ends it and sets the nadir',
            transform=ax.transAxes, fontsize=7.5, color=MUTED)


def report():
    print(__doc__)
    path = os.path.join(HERE, 'hs2003_published_curves.json')
    qs = (5, 9, 15, 25, 50, 99)
    if os.path.exists(path):
        f4 = json.load(open(path))['fig4']['curves']
        print("Published Figure 4, traced from the PDF:")
        for lab in ('lower branch', 'upper branch'):
            t = np.array(f4[lab]['t_kyr']); v = np.array(f4[lab]['d13C'])
            print(f"   {lab:14}" + "".join(f"{np.interp(q, t, v):9.2f}" for q in qs))
        print("   (before they cross at ~22 kyr the lower branch is the 500 yr run)")
    print(f"\nModel, constant turnover time:            " +
          "".join(f"{q:>7}k" for q in qs))
    for tau in (50.0, 500.0, 5000.0):
        o = run(years=1e5, tau_mix=tau, n_out=600, **STRAT)
        t = o['t'] / 1e3; v = o['d13C_mineral']
        print(f"   τ = {tau:5.0f} yr                        " +
              "".join(f"{np.interp(q, t, v):8.2f}" for q in qs))

    print(f"\nModel, stratified then overturning:       " +
          "".join(f"{q:>7}k" for q in qs) + "   nadir   recovery")
    for t_mix in (1.0e4, 2.0e4, 3.0e4, 5.0e4):
        o = run(years=1e5, tau_mix=overturn(t_mix), n_out=900, **STRAT)
        t = o['t'] / 1e3; v = o['d13C_mineral']
        i = int(np.argmin(v))
        rec = v[t > t[i]].max() - v.min() if (t > t[i]).any() else 0.0
        print(f"   overturn at {t_mix/1e3:4.0f} kyr               " +
              "".join(f"{np.interp(q, t, v):8.2f}" for q in qs) +
              f"{v.min():8.2f}@{t[i]:3.0f}k{rec:8.2f}")


def main():
    report()
    fig, ax = plt.subplots(2, 1, figsize=(7.2, 9), sharex=True,
                           gridspec_kw=dict(hspace=0.18))
    panel_fig4(ax[0])
    panel_overturn(ax[1])
    for a in ax:
        a.spines[['top', 'right']].set_visible(False)
        a.tick_params(labelsize=8)
        a.grid(axis='y', color='#e6e5df', lw=0.6)
    ax[-1].set_xlabel('Time (kyr)')
    ax[-1].set_xlim(0, 100)
    fig.suptitle('Ocean mixing and the cap carbonate δ¹³C profile', fontsize=11, y=0.94)
    fn = os.path.join(HERE, 'hs2003_mixing.png')
    fig.savefig(fn, dpi=160, bbox_inches='tight')
    print(f"\nwrote {fn}")


if __name__ == '__main__':
    main()
