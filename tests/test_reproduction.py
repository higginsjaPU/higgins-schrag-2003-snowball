"""
Regression tests pinning the model to the results reported in
Higgins & Schrag (2003), doi:10.1029/2002GC000403.

    pytest

The tolerances are the agreement actually achieved, rounded out a little, so
that a change which quietly degrades the reproduction fails the build. They
are not claims that the model matches the paper perfectly; README.md sets out
where it does and does not.
"""
import os
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'python'))
warnings.simplefilter('ignore')

from hs2003_boxmodel import initial_state, run, run_synglacial   # noqa: E402
from validate_table1 import TABLE1, state_from_pH                # noqa: E402
import constants_check as cc                                     # noqa: E402

WARM = dict(pCO2=0.04, T_surface=30.0, T_deep=30.0, d13C_system=-4.65,
            tau_mix=50.0, deep_tracks_surface=True, warm_from_cold=True,
            saturation=7.0, dt=10.0, beta=1.0)


# --- the constants are what the paper says they are ------------------------
def test_reference_constants_match_their_published_check_values():
    assert -np.log10(cc.K0_weiss74(25)) == pytest.approx(1.5468, abs=2e-3)
    assert -np.log10(cc.K1_mehrbach(25)) == pytest.approx(5.8372, abs=2e-3)
    assert -np.log10(cc.K2_mehrbach(25)) == pytest.approx(8.9554, abs=2e-3)
    assert -np.log10(cc.Ksp_calcite_mucci83(25)) == pytest.approx(6.3693, abs=2e-3)
    assert -np.log10(cc.Ksp_aragonite_mucci83(25)) == pytest.approx(6.1883, abs=2e-3)


def test_caco3_solubility_is_retrograde():
    """Calcite and aragonite must get less soluble as the water warms."""
    assert cc.Ksp_calcite_mucci83(30) < cc.Ksp_calcite_mucci83(-1.5)
    assert cc.Ksp_aragonite_mucci83(30) < cc.Ksp_aragonite_mucci83(-1.5)


# --- Table 1 ---------------------------------------------------------------
def test_table1_pH():
    err = []
    for pCO2, d13, T, pH, mineral, sat, _ in TABLE1:
        s = initial_state(pCO2=pCO2, T_surface=T, d13C_system=d13, saturation=sat)
        err.append(s.pH_s - pH)
    err = np.array(err)
    assert np.sqrt((err ** 2).mean()) < 0.02
    assert np.abs(err).max() < 0.05


def test_table1_d13C():
    err = []
    for pCO2, d13, T, pH, mineral, sat, pub in TABLE1:
        kw = {'dolomite_offset': 2.5} if mineral == 'dolomite' else {}
        s = state_from_pH(pCO2, d13, T, pH, sat)
        err.append(s.d13C_mineral(mineral, **kw) - pub)
    err = np.array(err)
    assert np.sqrt((err ** 2).mean()) < 0.30
    assert np.abs(err).max() < 0.55


def test_temperature_effect_on_initial_d13C():
    """Paragraph 22: warming 0 -> 30 C lowers d13C of CaCO3 by about 3.4 per mil."""
    cold = initial_state(pCO2=0.04, T_surface=0.0, d13C_system=-5.0).d13C_mineral()
    warm = initial_state(pCO2=0.04, T_surface=30.0, d13C_system=-5.0).d13C_mineral()
    assert (warm - cold) == pytest.approx(-3.4, abs=0.4)


# --- Figure 3 --------------------------------------------------------------
@pytest.mark.parametrize("F_sil,published", [(5.0, -5.2), (10.0, -6.0), (17.0, -6.5)])
def test_fig3_nadir(F_sil, published):
    out = run(years=1e5, F_sil=F_sil, n_out=200, **WARM)
    assert out['d13C_mineral'][-1] == pytest.approx(published, abs=0.6)


def test_fig3_starting_value():
    s = initial_state(pCO2=0.04, T_surface=30.0, d13C_system=-4.65,
                      deep_tracks_surface=True, warm_from_cold=True)
    assert s.d13C_mineral() == pytest.approx(-2.0, abs=0.4)


# --- Figure 6 --------------------------------------------------------------
def test_fig6_only_aragonite_and_dolomite_reach_minus_two():
    """Paragraph 33, using the cold deep ocean convention of Table 1."""
    from scipy.optimize import brentq

    def needed(pCO2, mineral):
        return brentq(lambda d: initial_state(pCO2=pCO2, T_surface=30.0,
                                              d13C_system=d).d13C_mineral(mineral) + 2.0,
                      -14.0, 6.0)

    box = lambda v: -5.5 <= v <= -4.5
    assert not any(box(needed(p, 'calcite')) for p in (0.04, 0.08, 0.12))
    assert any(box(needed(p, m)) for p in (0.04, 0.08, 0.12)
               for m in ('aragonite', 'dolomite'))


# --- carbonate weathering and strontium ------------------------------------
def test_carbonate_weathering_enriches_d13C():
    """Paragraph 28: +0.80 / +1.35 / +1.75 per mil at 5 / 10 / 17 GtC/yr."""
    got = []
    for F in (5.0, 10.0, 17.0):
        o = run(years=1e5, F_carb=F, n_out=200, **WARM)
        got.append(o['d13C_mineral'][-1] - o['d13C_mineral'][0])
    assert all(g > 0 for g in got)
    assert got[0] < got[1] < got[2]
    assert got == pytest.approx([0.80, 1.35, 1.75], abs=0.45)


def test_synglacial_strontium():
    """Paragraph 44: 0.7075 falls to about 0.7067 over a 5 Myr glaciation."""
    g = run_synglacial(years=5e6, dt=2000.0, dissolution_mol_per_yr=1.6e19 / 5e6)
    assert g['Sr87_86'][-1] == pytest.approx(0.7067, abs=0.0005)
    assert g['Sr87_86'][-1] < g['Sr87_86'][0]


# --- the mixing mechanism ---------------------------------------------------
def test_paragraph_29_gradient_and_change_with_export_production():
    """Paragraph 29: changes of 0.4 / 0.75 and gradients of 0.1 / 0.7 per mil
    at 50 / 500 yr turnover, given 0.25 GtC/yr of export and no burial."""
    from validate_runs import paragraph29, P29_T
    got = []
    for tau in (50.0, 500.0):
        o = paragraph29(tau)
        i = int(np.searchsorted(o['t'], P29_T))
        got.append((o['d13C_mineral'][i] - o['d13C_mineral'][0],
                    o['d13C_DIC_s'][i] - o['d13C_DIC_d'][i]))
    (c50, g50), (c500, g500) = got
    assert [c50, c500] == pytest.approx([0.4, 0.75], abs=0.08)
    assert [g50, g500] == pytest.approx([0.1, 0.7], abs=0.06)


def test_no_export_cannot_make_the_500_yr_gradient():
    # paragraph 29 is calibrated from saturation (1x Ksp), as in validate_runs
    kw = {**WARM, 'tau_mix': 500.0, 'warm_from_cold': False, 'saturation': 1.0}
    o = run(years=1e5, F_carb=17.0, n_out=500, **kw)
    assert (o['d13C_DIC_s'] - o['d13C_DIC_d']).max() < 0.4


def test_suppressed_mixing_steepens_the_excursion():
    """Paragraph 26: slower mixing intensifies the early Rayleigh distillation."""
    fast = run(years=2e4, F_sil=10.0, n_out=100,
               **{**WARM, 'tau_mix': 50.0, 'T_deep': -1.5,
                  'deep_tracks_surface': False})
    slow = run(years=2e4, F_sil=10.0, n_out=100,
               **{**WARM, 'tau_mix': 5000.0, 'T_deep': -1.5,
                  'deep_tracks_surface': False})
    assert slow['d13C_mineral'].min() < fast['d13C_mineral'].min() - 1.0


def test_overturn_ends_the_excursion():
    """A stratified surface layer recovers once the ocean overturns."""
    def tau(t):
        return 5000.0 if t < 2.0e4 else 50.0

    o = run(years=6e4, F_sil=10.0, n_out=400, tau_mix=tau,
            **{k: v for k, v in WARM.items()
               if k not in ('tau_mix', 'T_deep', 'deep_tracks_surface')},
            T_deep=-1.5, deep_tracks_surface=False)
    t, v = o['t'], o['d13C_mineral']
    nadir = v.min()
    after = v[t > 3.0e4].max()
    assert after > nadir + 2.0


# --- Figure 5, refit ----------------------------------------------------------
def test_fig5_burial_fit():
    """Burial is a free parameter. At 7x Ksp and beta 1 the 0.5 GtC/yr curve
    is matched at its stated rate; the 0.1 and 0.3 curves need less burial
    than labelled. Pinned from fig5_burial_fit.json so the test does not
    redo the minutes-long fit."""
    import json
    f = json.load(open(os.path.join(os.path.dirname(__file__), '..', 'python',
                                    'fig5_burial_fit.json')))
    for v in f.values():
        assert v['rms_fitted'] < 0.3
        assert v['fitted'] <= v['stated'] + 0.02
    assert f['0.5 GtC/yr']['fitted'] == pytest.approx(0.5, abs=0.03)
    fitted = [f[k]['fitted'] for k in ('0.1 GtC/yr', '0.3 GtC/yr', '0.5 GtC/yr')]
    assert all(b > a for a, b in zip(fitted, fitted[1:]))      # ordering kept


# --- curve-for-curve fits at the adopted setting ------------------------------
def _curves():
    import json
    return json.load(open(os.path.join(os.path.dirname(__file__), '..', 'python',
                                       'hs2003_published_curves.json')))


def _rms(o, tr):
    t = np.array(tr['t_kyr']) * 1e3
    return np.sqrt(np.mean((np.interp(t, o['t'], o['d13C_mineral']) - np.array(tr['d13C'])) ** 2))


def test_fig3_and_fig5_curves_at_7x_ksp_beta_1():
    """At 7x Ksp and beta 1 the traced Figure 3 curves, and the Figure 5
    curves at their stated burial rates, are matched far better than at
    1x Ksp and beta 1.5 (mean 0.93 per mil over the six curves)."""
    C = _curves()
    r3 = [_rms(run(years=1e5, F_sil=F, n_out=300, **WARM), C['fig3']['curves'][f'{F:g} GtC/yr'])
          for F in (5.0, 10.0, 17.0)]
    r5 = [_rms(run(years=1.5e5, F_sil=10.0, F_burial=B, n_out=300, **WARM),
               C['fig5']['curves'][f'{B} GtC/yr']) for B in (0.1, 0.3, 0.5)]
    assert max(r3) < 0.35
    assert max(r5) < 0.75
    assert np.mean(r3 + r5) < 0.35


def test_total_caco3_in_published_range():
    """Paragraph 41: 6e5 to 1e6 GtC of CaCO3 for an initial 0.04 to 0.12 bar."""
    got = []
    for p in (0.04, 0.12):
        kw = dict(WARM, pCO2=p)
        o = run(years=2e5, F_sil=17.0, n_out=50, **kw)
        got.append(o['CaCO3_g'][-1] / 100.09 * 12.011 / 1e15)
    assert 5e5 < got[0] < 8e5
    assert 9e5 < got[1] < 1.3e6


def test_fig7_trace_from_vector_paths():
    """The Figure 7 curves read from the PDF: dolostone top at 3.3 kyr,
    nadir of -5.9 per mil near 10 kyr, ending near -1.4."""
    f = _curves()['fig7']
    d = f['d13C']
    i = int(np.argmin(d['d13C']))
    assert f['dolostone_top']['t_kyr'] == pytest.approx(3.3, abs=0.1)
    assert d['d13C'][i] == pytest.approx(-5.9, abs=0.05)
    assert 8.0 < d['t_kyr'][i] < 12.0
    assert d['d13C'][-1] == pytest.approx(-1.4, abs=0.05)
    assert f['pCO2']['pCO2_bar'][0] == pytest.approx(0.03, abs=0.002)
