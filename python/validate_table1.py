"""
Check the model against Table 1 of Higgins & Schrag (2003): the pH and the
d13C of the first carbonate precipitated after a global glaciation, for 15
combinations of pCO2, d13C of the ocean-atmosphere system, temperature,
mineralogy and CaCO3 supersaturation.

    python validate_table1.py

Two checks are run.

  given pH   Takes the paper's own pH, so carbonate speciation is fixed by the
             paper and only the isotope mass balance is being tested. This is
             independent of Ksp, which the paper does not report.

  full solve Solves for pH as well, from pCO2, temperature, supersaturation
             and Ksp, and so also tests the Ksp calibration.
"""
import numpy as np

from hs2003_boxmodel import (State, initial_state, speciate_from_pCO2,
                             V_SURFACE, V_DEEP, N_ATM_PER_BAR,
                             eps_CO2aq, eps_HCO3, eps_CO3, eps_mineral,
                             carbonate_constants)

# Table 1, read from the paper. d13C_mineral is the published result.
# (pCO2, d13C_system, T_surface, pH, mineral, saturation, d13C_mineral)
TABLE1 = [
    (0.04, -5.00, -1.5, 7.08, 'calcite',   1, -0.63),
    (0.08, -5.00, -1.5, 6.90, 'calcite',   1,  0.39),
    (0.12, -5.00, -1.5, 6.79, 'calcite',   1,  1.06),
    (0.04, -4.00, -1.5, 7.08, 'calcite',   1,  0.36),
    (0.04, -5.00, -1.5, 7.08, 'calcite',   1, -0.64),
    (0.04, -6.00, -1.5, 7.08, 'calcite',   1, -1.64),
    (0.04, -5.00, 30.0, 7.23, 'calcite',   1, -3.92),
    (0.08, -5.00, 30.0, 7.05, 'calcite',   1, -2.99),
    (0.12, -5.00, 30.0, 6.94, 'calcite',   1, -2.44),
    (0.04, -5.00, -1.5, 7.08, 'calcite',   1, -0.63),
    (0.04, -5.00, -1.5, 7.08, 'aragonite', 1,  1.07),
    (0.04, -5.00, -1.5, 7.08, 'dolomite',  1,  0.87),   # paper: 0.37 to 1.37
    (0.04, -5.00, -1.5, 7.08, 'calcite',   1, -0.63),
    (0.04, -5.00, -1.5, 7.27, 'calcite',   3, -1.84),
    (0.04, -5.00, -1.5, 7.36, 'calcite',   5, -1.51),
]


def state_from_pH(pCO2, d13C_system, T_s, pH_s, saturation, T_d=-1.5,
                  pH_d=None, kmode='linear'):
    """Build a State from the paper's pH instead of solving for it.

    The deep ocean is the cold preglacial ocean, in equilibrium with the same
    pCO2 and at saturation; for the cold rows it is identical to the surface.
    """
    H_s = 10 ** -pH_s
    if pH_d is None:
        H_d = H_s if abs(T_d - T_s) < 1e-9 else _H_deep_from_table(pCO2, T_d, kmode)
    else:
        H_d = 10 ** -pH_d
    co2, hco3, co3 = speciate_from_pCO2(pCO2, H_s, T_s, kmode)
    Ca_s = (hco3 + 2 * co3) / 2
    co2d, hco3d, co3d = speciate_from_pCO2(pCO2, H_d, T_d, kmode)
    Ca_d = (hco3d + 2 * co3d) / 2
    return State(pCO2, T_s, T_d, d13C_system, saturation, H_s, Ca_s, H_d, Ca_d, kmode)


def _H_deep_from_table(pCO2, T_d, kmode):
    """Cold deep ocean: same pCO2, saturation 1, Ksp calibrated to Table 1."""
    return 10 ** -initial_state(pCO2=pCO2, T_surface=T_d, saturation=1.0,
                                kmode=kmode).pH_s


def main():
    print(__doc__)
    print(f"{'pCO2':>5} {'d13Csys':>8} {'T':>6} {'mineral':>10} {'sat':>4} "
          f"| {'pH paper':>8} {'pH model':>8} "
          f"| {'d13C paper':>10} {'given pH':>9} {'full':>8}")
    print("-" * 96)
    e_given, e_full, e_pH = [], [], []
    for pCO2, d13, T, pH, mineral, sat, d13C_pub in TABLE1:
        kw = {}
        if mineral == 'dolomite':
            kw['dolomite_offset'] = 2.5      # paper gives 2 to 3 per mil
        s1 = state_from_pH(pCO2, d13, T, pH, sat)
        d_given = s1.d13C_mineral(mineral, **kw)
        s2 = initial_state(pCO2=pCO2, T_surface=T, d13C_system=d13,
                           saturation=sat, T_deep=-1.5)
        d_full = s2.d13C_mineral(mineral, **kw)
        e_given.append(d_given - d13C_pub)
        e_full.append(d_full - d13C_pub)
        e_pH.append(s2.pH_s - pH)
        print(f"{pCO2:5.2f} {d13:8.2f} {T:6.1f} {mineral:>10} {sat:4d} "
              f"| {pH:8.2f} {s2.pH_s:8.2f} "
              f"| {d13C_pub:10.2f} {d_given:9.2f} {d_full:8.2f}")

    e_given, e_full, e_pH = np.array(e_given), np.array(e_full), np.array(e_pH)
    cold = np.array([r[2] < 0 for r in TABLE1])
    print("-" * 96)
    print(f"d13C of carbonate, model - paper (per mil):")
    print(f"   given the paper's pH : mean {e_given.mean():+.2f}  "
          f"rms {np.sqrt((e_given**2).mean()):.2f}  max |err| {np.abs(e_given).max():.2f}")
    print(f"      cold rows (-1.5 C): mean {e_given[cold].mean():+.2f}  "
          f"rms {np.sqrt((e_given[cold]**2).mean()):.2f}")
    print(f"      warm rows (30 C)  : mean {e_given[~cold].mean():+.2f}  "
          f"rms {np.sqrt((e_given[~cold]**2).mean()):.2f}")
    print(f"   solving for pH too   : mean {e_full.mean():+.2f}  "
          f"rms {np.sqrt((e_full**2).mean()):.2f}  max |err| {np.abs(e_full).max():.2f}")
    print(f"pH, model - paper        : mean {e_pH.mean():+.3f}  "
          f"rms {np.sqrt((e_pH**2).mean()):.3f}  max |err| {np.abs(e_pH).max():.3f}")

    # the sensitivities the paper quotes in the text
    print("\nSensitivities quoted in the text:")
    a = initial_state(pCO2=0.04, T_surface=-1.5, d13C_system=-4.0).d13C_mineral()
    b = initial_state(pCO2=0.04, T_surface=-1.5, d13C_system=-6.0).d13C_mineral()
    print(f"   d13C_system -4 -> -6 per mil: {a:+.2f} -> {b:+.2f} "
          f"(paper: +0.4 -> -1.6)")
    c = initial_state(pCO2=0.12, T_surface=-1.5, d13C_system=-5.0).d13C_mineral()
    d = initial_state(pCO2=0.04, T_surface=-1.5, d13C_system=-5.0).d13C_mineral()
    print(f"   pCO2 0.12 -> 0.04 bar       : {c:+.2f} -> {d:+.2f} "
          f"(paper: +1.06 -> -0.63)")
    w = initial_state(pCO2=0.04, T_surface=0.0, d13C_system=-5.0).d13C_mineral()
    h = initial_state(pCO2=0.04, T_surface=30.0, d13C_system=-5.0).d13C_mineral()
    print(f"   surface 0 -> 30 C           : {w:+.2f} -> {h:+.2f}, "
          f"change {h-w:+.2f} (paper: -3.4)")
    s0 = initial_state(pCO2=0.04, T_surface=0.0, d13C_system=-5.0)
    s30 = initial_state(pCO2=0.04, T_surface=30.0, d13C_system=-5.0,
                        deep_tracks_surface=True)
    hyd0 = s0.d13C_DIC_surface() - s0.d13C_CO2g()
    hyd30 = s30.d13C_DIC_surface() - s30.d13C_CO2g()
    print(f"   DIC-CO2(g) enrichment       : {hyd0:.1f} -> {hyd30:.1f} per mil, "
          f"change {hyd30-hyd0:+.1f} (paper: 8 -> 5.5, change -2.5)")

    # carbon partitioning at 0.12 bar (paragraph 21)
    s = initial_state(pCO2=0.12, T_surface=-1.5, d13C_system=-5.0)
    inv = s.inventory()
    tot = sum(inv.values())
    atm = inv['atm'] / tot
    surf = (inv['CO2aq_s'] + inv['HCO3_s'] + inv['CO3_s']) / tot
    print(f"   C partitioning at 0.12 bar  : atmosphere {atm*100:.0f}%, "
          f"deep {(1-atm-surf)*100:.0f}%, surface {surf*100:.0f}% "
          f"(paper: 34 / 65 / 1)")
    print(f"   ocean:atmosphere C ratio    : {(1-atm)/atm:.1f}:1 (paper: ~2:1)")


if __name__ == '__main__':
    main()
