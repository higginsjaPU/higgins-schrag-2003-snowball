"""
Redraw Figures 3, 5, 7 and 8 of Higgins & Schrag (2003) from the model.

    python make_figures.py      -> hs2003_figures.png

Values quoted in the paper are marked on each panel so the reproduction can be
judged by eye; validate_table1.py and validate_runs.py give the numbers.
"""
import os
import warnings

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from hs2003_boxmodel import run, run_synglacial, initial_state

warnings.simplefilter('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, AQUA, INK, MUTED = '#2a78d6', '#eb6834', '#1baf7a', '#1f1f1e', '#8a897f'
# Fitted jointly to the traced curves of Figures 3 and 5: the surface ocean
# is held at 7x Ksp, inside the 15-20x then declining history of paragraph
# 17, and the weathering feedback is first order (OPEN_CHOICES 5 and 9).
BETA = 1.0
SATURATION = 7.0
BASE = dict(pCO2=0.04, T_surface=30.0, T_deep=30.0, d13C_system=-4.65,
            tau_mix=50.0, deep_tracks_surface=True, warm_from_cold=True,
            saturation=SATURATION, dt=10.0)
# the setting used before December 2026, drawn dashed for comparison
OLD = dict(BASE, saturation=1.0)
OLD_BETA = 1.5


def panel_fig3(ax):
    for F, c in zip((5.0, 10.0, 17.0), (BLUE, ORANGE, AQUA)):
        for beta, kw, ls, lw in ((BETA, BASE, '-', 2.0), (OLD_BETA, OLD, '--', 1.2)):
            o = run(years=1e5, F_sil=F, beta=beta, n_out=500, **kw)
            ax.plot(o['t'] / 1e3, o['d13C_mineral'], color=c, ls=ls, lw=lw,
                    label=f"{F:.0f} GtC/yr" if beta == BETA else None)
    for y, c in zip((-5.2, -6.0, -6.5), (BLUE, ORANGE, AQUA)):
        ax.plot(100, y, '*', ms=11, color=c, mec='k', mew=0.4, zorder=5)
    ax.plot(0, -2.0, 'k*', ms=11, zorder=5)
    ax.set_title('Fig. 3  silicate weathering only', fontsize=10)
    ax.set_ylabel('δ¹³C of carbonate (‰)')
    ax.set_ylim(-7.5, 0)
    ax.legend(fontsize=7.5, frameon=False, loc='lower left', ncol=3)
    ax.text(0.98, 0.93, f'solid 7×Ksp, β={BETA:g}; dashed 1×Ksp, β={OLD_BETA:g}\n★ published values',
            transform=ax.transAxes, ha='right', va='top', fontsize=7, color=MUTED)


def panel_fig5(ax):
    paper = {0.1: (-6.2, 115.), 0.3: (-4.3, 95.), 0.5: (-3.0, 38.)}
    for B, c in zip((0.1, 0.3, 0.5), (BLUE, ORANGE, AQUA)):
        for beta, kw, ls, lw in ((BETA, BASE, '-', 2.0), (OLD_BETA, OLD, '--', 1.2)):
            o = run(years=1.5e5, F_sil=10.0, F_burial=B, beta=beta, n_out=700, **kw)
            ax.plot(o['t'] / 1e3, o['d13C_mineral'], color=c, ls=ls, lw=lw,
                    label=f"{B} GtC/yr" if beta == BETA else None)
        pv, pt = paper[B]
        ax.plot(pt, pv, '*', ms=11, color=c, mec='k', mew=0.4, zorder=5)
    ax.set_title('Fig. 5  silicate 10 GtC/yr + organic C burial', fontsize=10)
    ax.set_ylabel('δ¹³C of carbonate (‰)')
    ax.set_ylim(-7.5, 0)
    ax.legend(fontsize=7.5, frameon=False, loc='lower left', ncol=3)


def panel_fig7(ax, ax2):
    """The composite cap carbonate sequence of Figure 7, against the curves
    read from the PDF. The paper gives no timings or rates for it; the
    scenarios are those of fit_fig7.py (narrative rates from the text, and
    the stored fits)."""
    import json
    from fit_fig7 import fig7_run, NARRATIVE, TRACE, FIT_FILE
    d, c = TRACE['d13C'], TRACE['pCO2']
    ax.plot(d['t_kyr'], d['d13C'], color=INK, lw=2.4, label='published')
    ax2.plot(c['t_kyr'], c['pCO2_bar'], color=ORANGE, lw=2.4, alpha=0.45)
    fits = json.load(open(FIT_FILE)) if os.path.exists(FIT_FILE) else {}
    runs = [('narrative rates', NARRATIVE, BLUE, '--')]
    runs += [(f'{k} fit', v['params'], col, '-')
             for (k, col) in (('paper', AQUA), ('free', BLUE)) if k in fits
             for v in [fits[k]]]
    for lab, p, col, ls in runs:
        o = fig7_run(p, n_out=600)
        ax.plot(o['t'] / 1e3, o['d13C_mineral'], color=col, ls=ls, lw=1.6, label=lab)
        if lab == 'free fit':
            ax2.plot(o['t'] / 1e3, o['pCO2'], color=ORANGE, lw=1.2)
    tb = TRACE['dolostone_top']['t_kyr']
    ax.axvline(tb, color=MUTED, lw=0.8, ls=':')
    ax.text(tb + 2, 0.4, 'top of cap dolostone', fontsize=7, color=MUTED)
    ax.set_title('Fig. 7  composite cap carbonate sequence', fontsize=10)
    ax.set_ylabel('δ¹³C of carbonate (‰)')
    ax.set_ylim(-7.5, 1)
    ax.legend(fontsize=7, frameon=False, loc='lower right', ncol=2)
    ax2.set_yscale('log')
    ax2.set_ylabel('pCO₂ (bar); pale = published', color=ORANGE)
    ax2.tick_params(axis='y', labelcolor=ORANGE, labelsize=8)
    ax2.set_ylim(5e-5, 2e-1)


def panel_fig8(ax):
    g = run_synglacial(years=5e6, dt=2000.0, dissolution_mol_per_yr=1.6e19 / 5e6)
    ax.plot(g['t'] / 1e6 - 5.0, g['Sr87_86'], color=BLUE, lw=2)
    o = run(years=1e5, dt=10.0, pCO2=0.12, T_surface=30.0, T_deep=30.0,
            d13C_system=-4.65, deep_tracks_surface=True, tau_mix=50.0,
            F_sil=17.0, sr=True, R_Sr0=g['Sr87_86'][-1], n_out=400,
            beta=BETA, saturation=SATURATION, warm_from_cold=True)
    ax.plot(o['t'] / 1e3 * (5.0 / 100.0), o['Sr87_86'], color=ORANGE, lw=2)
    for y, lab in ((0.7089, 'silicate weathering'), (0.7075, 'carbonate weathering'),
                   (0.7035, 'hydrothermal')):
        ax.axhline(y, color=MUTED, lw=0.7, ls='--')
        ax.text(-4.9, y + 0.00005, lab, fontsize=7, color=MUTED)
    ax.plot(0, 0.7067, 'k*', ms=11, zorder=5)
    ax.plot(5.0, 0.7076, 'k*', ms=11, zorder=5)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_title('Fig. 8  Sr isotopes, syn- and post-glacial', fontsize=10)
    ax.set_ylabel('⁸⁷Sr/⁸⁶Sr')
    ax.set_ylim(0.7030, 0.7095)
    ax.set_xlabel('syn-glacial (Myr)          |          post-glacial (0-100 kyr)')


def main():
    fig, ax = plt.subplots(4, 1, figsize=(7.2, 13),
                           gridspec_kw=dict(hspace=0.34))
    panel_fig3(ax[0])
    panel_fig5(ax[1])
    panel_fig7(ax[2], ax[2].twinx())
    panel_fig8(ax[3])
    for a in ax[:3]:
        a.set_xlabel('Time (kyr)')
    for a in ax:
        a.spines[['top']].set_visible(False)
        a.tick_params(labelsize=8)
        a.grid(axis='y', color='#e6e5df', lw=0.6)
    fig.suptitle('Higgins & Schrag (2003) "Aftermath of a snowball Earth" — reproduced',
                 fontsize=11, y=0.905)
    fn = os.path.join(HERE, 'hs2003_figures.png')
    fig.savefig(fn, dpi=160, bbox_inches='tight')
    print(f"wrote {fn}")


if __name__ == '__main__':
    main()
