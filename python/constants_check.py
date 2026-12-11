"""
Check every equilibrium constant and fractionation factor in Figure 2 of
Higgins & Schrag (2003) against the standard formulations, and work out what
CaCO3 solubility the paper's Table 1 actually implies.

    python constants_check.py

Reference formulations are from the appendix of

    Zeebe, R.E. and Wolf-Gladrow, D. (2001) CO2 in Seawater: Equilibrium,
    Kinetics, Isotopes. Elsevier Oceanography Series 65.

    A.3   K0   Weiss (1974)
    A.1   K1, K2  Mehrbach et al. (1973) refitted by Dickson & Millero (1987),
                  and the DOE (1994) / Roy et al. (1993) set
    A.10  Ksp  Mucci (1983), calcite and aragonite
    A.11  pressure corrections, Millero (1979, 1995)

Figure 2 of the paper cites Mehrbach et al. (1973) and Weiss (1974) for K0, K1
and K2, so the Mehrbach column is the like-for-like comparison.
"""
import numpy as np

from hs2003_boxmodel import (carbonate_constants, speciate_from_pCO2, ksp,
                             eps_CO2aq, eps_HCO3, eps_CO3, eps_mineral)

S = 35.0

# ---------------------------------------------------------------------------
# Reference formulations (Zeebe & Wolf-Gladrow 2001, Appendix A)
# ---------------------------------------------------------------------------
def K0_weiss74(Tc, S=S):
    """Henry's constant, mol (kg-soln)-1 atm-1. Check: pK0 = 1.5468 at 25 C."""
    T = Tc + 273.15
    return np.exp(9345.17 / T - 60.2409 + 23.3585 * np.log(T / 100)
                  + S * (0.023517 - 0.00023656 * T + 0.0047036 * (T / 100) ** 2))


def K1_mehrbach(Tc, S=S):
    """Mehrbach et al. (1973) refit by Dickson & Millero (1987), pH_sws."""
    T = Tc + 273.15
    return 10 ** -(3670.7 / T - 62.008 + 9.7944 * np.log(T)
                   - 0.0118 * S + 0.000116 * S ** 2)


def K2_mehrbach(Tc, S=S):
    T = Tc + 273.15
    return 10 ** -(1394.7 / T + 4.777 - 0.0184 * S + 0.000118 * S ** 2)


def K1_roy(Tc, S=S):
    """DOE (1994) / Roy et al. (1993). Check: pK1 = 5.8563 at 25 C."""
    T = Tc + 273.15
    return np.exp(2.83655 - 2307.1266 / T - 1.5529413 * np.log(T)
                  - (0.207608410 + 4.0484 / T) * np.sqrt(S)
                  + 0.0846834 * S - 0.00654208 * S ** 1.5
                  + np.log(1 - 0.001005 * S))


def K2_roy(Tc, S=S):
    T = Tc + 273.15
    return np.exp(-9.226508 - 3351.6106 / T - 0.2005743 * np.log(T)
                  - (0.106901773 + 23.9722 / T) * np.sqrt(S)
                  + 0.1130822 * S - 0.00846934 * S ** 1.5
                  + np.log(1 - 0.001005 * S))


def Ksp_calcite_mucci83(Tc, S=S):
    """Mucci (1983) stoichiometric solubility product, mol2 (kg-soln)-2.
    Check: -log Ksp = 6.3693 at S = 35, 25 C."""
    T = Tc + 273.15
    return 10 ** (-171.9065 - 0.077993 * T + 2839.319 / T + 71.595 * np.log10(T)
                  + (-0.77712 + 0.0028426 * T + 178.34 / T) * np.sqrt(S)
                  - 0.07711 * S + 0.0041249 * S ** 1.5)


def Ksp_aragonite_mucci83(Tc, S=S):
    """Check: -log Ksp = 6.1883 at S = 35, 25 C."""
    T = Tc + 273.15
    return 10 ** (-171.945 - 0.077993 * T + 2903.293 / T + 71.595 * np.log10(T)
                  + (-0.068393 + 0.0017276 * T + 88.135 / T) * np.sqrt(S)
                  - 0.10018 * S + 0.0059415 * S ** 1.5)


def eps_HCO3_mook74(Tc):
    """HCO3- relative to CO2(g), per mil. Mook et al. (1974)."""
    return 9483.0 / (Tc + 273.15) - 23.89


def eps_CO2aq_mook74(Tc):
    return -373.0 / (Tc + 273.15) + 0.19


def eps_calcite_romanek92(Tc):
    """Calcite relative to CO2(g), per mil. Romanek et al. (1992)."""
    return 11.98 - 0.12 * Tc


# values printed in Figure 2 of the paper
FIG2 = {'k0': (6.29e-2, 2.52e-2), 'k1': (6.33e-7, 10.47e-7), 'k2': (3.53e-10, 8.77e-10)}


def check_reference_values():
    print("Reference formulations reproduce their published check values at S=35, 25 C:")
    for name, got, want in (
            ('pK0  Weiss (1974)', -np.log10(K0_weiss74(25)), 1.5468),
            ('pK1  Roy/DOE', -np.log10(K1_roy(25)), 5.8563),
            ('pK2  Roy/DOE', -np.log10(K2_roy(25)), 8.9249),
            ('pK1  Mehrbach', -np.log10(K1_mehrbach(25)), 5.8372),
            ('pK2  Mehrbach', -np.log10(K2_mehrbach(25)), 8.9554),
            ('pKsp calcite  Mucci (1983)', -np.log10(Ksp_calcite_mucci83(25)), 6.3693),
            ('pKsp aragonite Mucci (1983)', -np.log10(Ksp_aragonite_mucci83(25)), 6.1883)):
        flag = 'ok' if abs(got - want) < 0.002 else 'MISMATCH'
        print(f"   {name:30} {got:8.4f}  book {want:8.4f}  {flag}")


def check_fig2_constants():
    print("\nFigure 2 of the paper vs the formulations it cites (S = 35)")
    print(f"{'':6} {'':>12} {'0 C':>26}   {'30 C':>26}")
    print(f"{'':6} {'':>12} {'paper':>11}{'Mehrbach/Weiss':>15}   "
          f"{'paper':>11}{'Mehrbach/Weiss':>15}")
    refs = {'k0': K0_weiss74, 'k1': K1_mehrbach, 'k2': K2_mehrbach}
    for k in ('k0', 'k1', 'k2'):
        p0, p30 = FIG2[k]
        r0, r30 = refs[k](0.0), refs[k](30.0)
        print(f"   {k:4} {'':9} {p0:11.3e}{r0:15.3e}   {p30:11.3e}{r30:15.3e}")
        print(f"   {'':4} {'ratio':>11} {'':11}{p0/r0:15.3f}   {'':11}{p30/r30:15.3f}")
    print("   (Roy/DOE for comparison: "
          f"k1 {K1_roy(0):.3e} / {K1_roy(30):.3e}, "
          f"k2 {K2_roy(0):.3e} / {K2_roy(30):.3e})")


def check_fractionations():
    print("\nCarbon isotope fractionations relative to CO2(g), per mil")
    print(f"{'':34}{'0 C':>9}{'30 C':>9}{'slope':>9}")
    for name, f in (('eps HCO3-, as printed in Fig. 2', lambda T: 0.1141 * T + 10.78),
                    ('eps HCO3-, sign corrected', eps_HCO3),
                    ('eps HCO3-, Mook et al. (1974)', eps_HCO3_mook74),
                    ('eps CO3=, as printed in Fig. 2', lambda T: 0.052 * T + 7.22),
                    ('eps CO3=, sign corrected', eps_CO3),
                    ('eps CO2aq, Fig. 2', eps_CO2aq),
                    ('eps CO2aq, Mook et al. (1974)', eps_CO2aq_mook74),
                    ('eps calcite, Fig. 2', lambda T: eps_mineral(T, 'calcite')),
                    ('eps calcite, Romanek et al. (1992)', eps_calcite_romanek92)):
        a, b = f(0.0), f(30.0)
        print(f"   {name:31}{a:9.2f}{b:9.2f}{(b-a)/30:9.4f}")


def check_ksp():
    import numpy as np
    from scipy.optimize import brentq
    from hs2003_boxmodel import carbonate_constants

    print("\nCaCO3 solubility implied by Table 1, assuming every row sits at its")
    print("stated saturation (2[Ca] = Alk, the paper's own Figure 2 constants):")
    rows = [(0.04, -1.5, 7.08, 1), (0.08, -1.5, 6.90, 1), (0.12, -1.5, 6.79, 1),
            (0.04, 30.0, 7.23, 1), (0.08, 30.0, 7.05, 1), (0.12, 30.0, 6.94, 1),
            (0.04, -1.5, 7.27, 3), (0.04, -1.5, 7.36, 5)]
    print(f"{'pCO2':>5}{'T':>7}{'pH':>6}{'sat':>4}{'[Ca] mM':>9}{'Ksp implied':>13}"
          f"{'/calcite':>10}{'/aragonite':>12}")
    for pCO2, T, pH, X in rows:
        co2, hco3, co3 = speciate_from_pCO2(pCO2, 10 ** -pH, T)
        Ca = (hco3 + 2 * co3) / 2
        Ki = Ca * co3 / X
        print(f"{pCO2:5.2f}{T:7.1f}{pH:6.2f}{X:4d}{Ca*1e3:9.2f}{Ki:13.3e}"
              f"{Ki/Ksp_calcite_mucci83(T):10.2f}{Ki/Ksp_aragonite_mucci83(T):12.2f}")
    print("   Taken at face value the 30 C rows need a Ksp ~6x the laboratory")
    print("   value, i.e. solubility rising steeply with temperature, which is")
    print("   backwards: calcite and aragonite are retrograde.")

    print("\nThe 30 C rows are not saturation calculations. Warming the cold")
    print("saturated ocean at constant alkalinity and re-equilibrating with the")
    print("same pCO2 reproduces their pH directly:")
    print(f"{'pCO2':>5}{'pH warm model':>15}{'pH warm paper':>15}"
          f"{'omega (Mucci calcite)':>23}")
    for pCO2, pH_cold, pH_warm in ((0.04, 7.08, 7.23), (0.08, 6.90, 7.05),
                                   (0.12, 6.79, 6.94)):
        co2, hco3, co3 = speciate_from_pCO2(pCO2, 10 ** -pH_cold, -1.5)
        Alk = hco3 + 2 * co3
        Ca = Alk / 2
        k0, k1, k2 = carbonate_constants(30.0)
        c2 = k0 * pCO2
        H = brentq(lambda h: c2 * (k1 / h + 2 * k1 * k2 / h ** 2) - Alk,
                   1e-12, 1e-2, xtol=1e-20)
        om = Ca * (k1 * k2 * c2 / H ** 2) / Ksp_calcite_mucci83(30.0)
        print(f"{pCO2:5.2f}{-np.log10(H):15.3f}{pH_warm:15.2f}{om:23.1f}")
    print("   Warming leaves the surface 6.6-8.1x supersaturated, which is the")
    print("   paper's own mechanism for starting cap carbonate precipitation.")

    print("\nSo only the cold rows constrain Ksp, and they sit on Mucci's")
    print("aragonite value, drifting up with [Ca] as activity coefficients would:")
    for pCO2, pH, X in ((0.04, 7.08, 1), (0.08, 6.90, 1), (0.12, 6.79, 1),
                        (0.04, 7.27, 3), (0.04, 7.36, 5)):
        co2, hco3, co3 = speciate_from_pCO2(pCO2, 10 ** -pH, -1.5)
        Ca = (hco3 + 2 * co3) / 2
        r = Ca * co3 / X / Ksp_aragonite_mucci83(-1.5)
        print(f"   [Ca] {Ca*1e3:5.2f} mM -> {r:.2f} x Mucci aragonite")

    print("\nTemperature dependence at S = 35 (mol2 kg-2):")
    print(f"{'T (C)':>7}{'Mucci calcite':>15}{'Mucci aragonite':>17}{'model':>12}")
    for T in (-1.5, 0, 10, 20, 25, 30):
        print(f"{T:7.1f}{Ksp_calcite_mucci83(T):15.3e}"
              f"{Ksp_aragonite_mucci83(T):17.3e}{ksp(T, 0.0103):12.3e}")
    print(f"\n   -1.5 -> 30 C: Mucci calcite x{Ksp_calcite_mucci83(30)/Ksp_calcite_mucci83(-1.5):.3f}, "
          f"model x{ksp(30, 0.0103)/ksp(-1.5, 0.0103):.3f} -- both retrograde, as they should be.")


def main():
    print(__doc__)
    check_reference_values()
    check_fig2_constants()
    check_fractionations()
    check_ksp()


if __name__ == '__main__':
    main()
