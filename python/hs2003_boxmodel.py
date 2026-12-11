"""
Three-box ocean-atmosphere model of carbon and strontium cycling in the
aftermath of a snowball Earth.

Reproduction of the model described in

    Higgins, J.A. and Schrag, D.P. (2003) Aftermath of a snowball Earth.
    Geochemistry, Geophysics, Geosystems 4(3), 1028.
    doi:10.1029/2002GC000403

No code survives from the 2003 study, so this is a reimplementation from the
paper's Model Description (section 3), the constants and fractionation factors
in its Figure 2, and the parameter values quoted throughout the text. Every
choice that the paper leaves open is collected in OPEN_CHOICES below and is
exposed as a parameter, so alternatives can be tested.

Boxes
-----
    atmosphere          well mixed, N_ATM_PER_BAR mol per bar of CO2
    surface ocean       100 m thick, in chemical and isotopic equilibrium with
                        the atmosphere at every step (paper paragraph 14)
    deep ocean          3700 m thick

Processes (paper paragraph 15)
------------------------------
    chemical weathering of carbonate and silicate rocks
    export production and burial of organic carbon
    mixing between the surface and deep ocean
    precipitation of CaCO3 from the surface ocean

Conventions
-----------
Weathering rates are quoted in the paper in GtC/yr and are riverine
bicarbonate fluxes (the "50 times present, or 17 GtC/yr" of paragraph 17).
One mol of HCO3- carries half a mol of Ca2+, so a weathering rate F in mol
HCO3/yr delivers F/2 mol Ca/yr and F eq/yr of alkalinity. Carbonate weathering
(CaCO3 + CO2 + H2O -> Ca2+ + 2HCO3-) adds F/2 mol/yr of rock carbon to the
ocean-atmosphere system; silicate weathering (CaSiO3 + 2CO2 + H2O -> Ca2+ +
2HCO3- + SiO2) adds none, since both carbons come from the atmosphere.

Alkalinity is Alk = [HCO3-] + 2[CO3^2-] and is carried by Ca2+ alone, so
2[Ca2+] = Alk (paper paragraph 13: "we consider all changes in alkalinity to
be driven by changes in Ca2+ ... we also neglect borate and other
nonconservative anions").

Usage
-----
    from hs2003_boxmodel import initial_state, run
    s = initial_state(pCO2=0.04, T_surface=-1.5, d13C_system=-5.0)
    print(s.d13C_mineral('calcite'))

    out = run(scenario='silicate', F_sil=10.0, years=1e5)
"""

import warnings

import numpy as np
from scipy.optimize import brentq


class ModelError(RuntimeError):
    """Raised when the carbonate system has no solution (carbon exhausted)."""


def _solve_bracketed(f, lo=1e-14, hi=1e-1):
    """brentq on [lo, hi], widened once, with a clear error if it still fails."""
    for a, b in ((lo, hi), (lo * 1e-3, hi * 1e2)):
        try:
            if f(a) * f(b) < 0:
                return brentq(f, a, b, xtol=1e-20, rtol=1e-13)
        except (ValueError, OverflowError, ZeroDivisionError):
            pass
    raise ModelError("no solution for [H+]: the carbonate system is exhausted "
                     "(alkalinity exceeds what the remaining DIC can support)")

OPEN_CHOICES = """
Details the 2003 paper does not state, with the choice made here:

1. Ksp. Figure 2 defines ksp = [Ca2+][CO3^2-] but gives no value. The value
   implied by the cold rows of Table 1 (via 2[Ca] = Alk) sits on the Mucci
   (1983) aragonite solubility product at the lowest [Ca] (1.06x it) and rises
   to 1.47x it at the highest, i.e. with ionic strength, which is what carrying
   activity coefficients would do. ksp_mode='table1' (default) is Mucci
   aragonite times that fitted factor; 'mucci_aragonite' and 'mucci_calcite'
   are the unmodified laboratory values and 'constant' is a fixed number.
   Ksp affects pH and [Ca], and so d13C only indirectly; given the paper's own
   pH the d13C calculation is independent of it (see validate_table1.py).

2. Temperature dependence of k0, k1, k2. Figure 2 gives values at 0 and 30 C
   only. Default 'linear' interpolates linearly in T; 'vanthoff' interpolates
   ln K linearly in 1/T. The two differ by under 2% over 0-30 C.

3. Signs in two Figure 2 fractionations. The figure prints
   eps(CO2g->HCO3-) = 0.1141T + 10.78 and eps(CO2g->CO3^2-) = 0.052T + 7.22,
   but both slopes must be negative: Mook et al. (1974) has the HCO3-
   enrichment falling from 10.8 per mil at 0 C to 7.4 per mil at 30 C, and the
   paper itself (paragraph 22) says the hydration enrichment "drops from 8 per
   mil to 5.5 per mil" between 0 and 30 C. The printed plus signs are
   typographic; negative slopes are used here.

4. Organic carbon. The paper quotes a burial rate (0.1-0.5 GtC/yr) and
   describes export production as a separate transfer to the deep box. Burial
   is imposed here and export is set to burial/f_burial with f_burial = 0.1 by
   default; results depend almost entirely on the burial rate. Paragraph 27
   treats "the amount of export production and the burial rate" as two
   parameters, so export can also be set on its own (F_export, GtC/yr), with
   or without burial. Export with no burial is a biological pump: it moves
   carbon to the deep box and leaves the surface heavier. No rate is given;
   0.25 GtC/yr reproduces all four numbers of paragraph 29 (validate_runs.py).

5. Silicate weathering feedback. Paragraph 17 calls it "an exponential
   decrease in the silicate weathering rate over time as pCO2 drops". It is
   implemented as F_sil proportional to (pCO2/pCO2_initial)**beta with
   beta = 1, which decays nearly exponentially in time. Fitted jointly with
   the saturation of choice 9 to the traced Figures 3 and 5, beta comes out
   at 1.0.

6. The 30 C rows of Table 1 are not independent saturation calculations.
   They are reproduced to within 0.02 pH units by taking the cold saturated
   ocean and warming it to 30 C at constant alkalinity, in equilibrium with
   the same pCO2 (initial_state(..., warm_from_cold=True), which is what
   run() does when T_surface differs from T_cold). The "saturation (xKsp)"
   column of Table 1 therefore describes the cold state; warming leaves the
   surface 6.6 to 8.1 times supersaturated, consistent with the paper's own
   account of deglaciation driving the surface to 10-20x supersaturation.

7. Sr inventory. Paragraph 43 says "3x present (1.2 x 10^17 mol Sr)", but
   1.2e17 mol is approximately the present inventory (87 uM over 1.37e21 L).
   The explicit number is used.

8. Continental Sr flux. Paragraph 43 gives Sr concentrations for the weathered
   rocks (1000 ppm silicate, 500 ppm carbonate) but not their Ca contents, so
   the Sr flux cannot be derived from the weathering rate as stated. It is set
   here by the molar Sr/Ca of the dissolving rock (SRCA_SILICATE,
   SRCA_CARBONATE), calibrated to the post-glacial rise in Figure 8. Taking
   the flux instead as 75% of the modern Sr input scaled by weathering
   intensity drives seawater to the silicate end-member (0.7089), which the
   paper does not show.

9. Supersaturation history. Paragraph 17 describes "an increase from 15 to
   20x Ksp over an initial period in the model, followed by decrease as the
   weathering rate is reduced". No schedule is given, so precipitation holds
   the surface at a fixed `saturation`. The glacial ocean starts at the same
   multiple of Ksp, as in Table 1, before warming. Fitting the saturation and
   beta of choice 5 together to the traced curves of Figures 3 and 5 (at
   their stated burial rates) gives 6.8x Ksp and beta 1.0; 7x and beta 1 are
   used for the Figure 3-8 runs. This cut the mean rms over the six curves
   from 0.93 to 0.33 per mil and brought the total CaCO3 of paragraph 41
   into the published range. The earlier choice, 1x Ksp with beta 1.5,
   matched the Figure 3 nadirs alone.

10. Dissolution. Paragraph 15 allows mixing to cause "precipitation or
   dissolution of CaCO3"; only precipitation is modelled. After the first
   step the surface never falls below 0.96x Ksp in the runs here.

11. Geometry. Ocean area 3.61e14 m2 and 1.773e20 mol of air per bar are
   standard values the paper does not state. They set the carbon
   partitioning (29/69/2% here against the paper's 34/65/1%).

12. Mixing. The surface-deep exchange is 1/tau of the surface volume per
   year. Applying it per 10-yr step instead (tau ten times longer) was
   tested as a cause of the ten-fold gap in the surface-deep gradient. The
   cause turned out to be the missing export production of choice 4, and
   the per-year reading is kept.
"""

# ---------------------------------------------------------------------------
# Fixed geometry and unit conversions
# ---------------------------------------------------------------------------
AREA_OCEAN = 3.61e14          # m2
Z_SURFACE = 100.0             # m, paper paragraph 13
Z_DEEP = 3700.0               # m, paper paragraph 13
V_SURFACE = AREA_OCEAN * Z_SURFACE * 1e3        # L
V_DEEP = AREA_OCEAN * Z_DEEP * 1e3              # L
V_OCEAN = V_SURFACE + V_DEEP                    # L
N_ATM_PER_BAR = 1.773e20      # mol of atmosphere per bar
MOL_PER_GTC = 1e15 / 12.011   # mol C per GtC
G_CACO3_PER_MOL = 100.09

# Figure 2: carbonate equilibria at 0 and 30 C
K0_0C, K0_30C = 6.29e-2, 2.52e-2          # mol L-1 bar-1
K1_0C, K1_30C = 6.33e-7, 10.47e-7
K2_0C, K2_30C = 3.53e-10, 8.77e-10

# Activity factor applied to the Mucci (1983) aragonite solubility product to
# reproduce the cold rows of Table 1 (see OPEN_CHOICES 1). Fitted to those five
# rows, it reproduces each to within 1.5%, and is 1.0 at [Ca] = 8.3 mM.
KSP_ACTIVITY_FIT = (0.6139, 46.3483)      # factor = a + b*[Ca], Ca in mol/L
KSP_CONSTANT = 8.0e-7

# Sr system (paper paragraphs 43-44)
SR_INVENTORY = 1.2e17         # mol
F_SR_HYDROTHERMAL = 9.0e9     # mol/yr
F_SR_CONTINENTAL = 2.7e10     # mol/yr, 75% of the present-day total 3.6e10
R_SR_HYDROTHERMAL = 0.7035
R_SR_SILICATE = 0.7089
R_SR_CARBONATE = 0.7075
SR_PPM_CARBONATE = 500.0      # abiotic aragonite, Carpenter et al. (1992)
SR_PPM_SILICATE = 1000.0      # silicate rocks, paper paragraph 43
# Molar Sr/Ca of the dissolving rock, which sets the continental Sr flux from
# the weathering Ca flux. The paper gives Sr concentrations but not the Ca
# content of the rock, so this cannot be derived from the text; the defaults
# are calibrated to the post-glacial rise of Figure 8 (see OPEN_CHOICES 8),
# at 7x Ksp and beta 1 (2.5e-3 at the earlier 1x Ksp and beta 1.5).
SRCA_SILICATE = 1.43e-3
SRCA_CARBONATE = 5.7e-4


# ---------------------------------------------------------------------------
# Equilibrium constants and fractionation factors (Figure 2)
# ---------------------------------------------------------------------------
def _interp(v0, v30, T, mode):
    """Interpolate a constant given at 0 and 30 C to temperature T (deg C)."""
    if mode == 'linear':
        return v0 + (v30 - v0) * (T / 30.0)
    if mode == 'vanthoff':
        T0, T30, TK = 273.15, 303.15, T + 273.15
        lnv = np.log(v0) + (np.log(v30) - np.log(v0)) * (1 / T0 - 1 / TK) / (1 / T0 - 1 / T30)
        return np.exp(lnv)
    raise ValueError(f"unknown interpolation mode {mode!r}")


def carbonate_constants(T, mode='linear'):
    """Return (k0, k1, k2) at temperature T in deg C."""
    return (_interp(K0_0C, K0_30C, T, mode),
            _interp(K1_0C, K1_30C, T, mode),
            _interp(K2_0C, K2_30C, T, mode))


def ksp_calcite_mucci(T, S=35.0):
    """Stoichiometric solubility product of calcite, Mucci (1983), mol2 kg-2.

    Zeebe & Wolf-Gladrow (2001) appendix A.10. Check value: -log Ksp = 6.3693
    at S = 35, 25 C.
    """
    TK = T + 273.15
    return 10 ** (-171.9065 - 0.077993 * TK + 2839.319 / TK + 71.595 * np.log10(TK)
                  + (-0.77712 + 0.0028426 * TK + 178.34 / TK) * np.sqrt(S)
                  - 0.07711 * S + 0.0041249 * S ** 1.5)


def ksp_aragonite_mucci(T, S=35.0):
    """Same for aragonite. Check value: -log Ksp = 6.1883 at S = 35, 25 C."""
    TK = T + 273.15
    return 10 ** (-171.945 - 0.077993 * TK + 2903.293 / TK + 71.595 * np.log10(TK)
                  + (-0.068393 + 0.0017276 * TK + 88.135 / TK) * np.sqrt(S)
                  - 0.10018 * S + 0.0059415 * S ** 1.5)


def ksp(T, Ca=None, mode='table1'):
    """CaCO3 solubility product [Ca2+][CO3^2-] (mol2 L-2). See OPEN_CHOICES 1.

    modes: 'table1'          Mucci aragonite x an activity factor fitted to the
                             cold rows of Table 1 (default; reproduces the paper)
           'mucci_aragonite' Mucci (1983) aragonite, unmodified
           'mucci_calcite'   Mucci (1983) calcite, unmodified
           'constant'        a fixed value
    """
    if mode == 'constant':
        return KSP_CONSTANT
    if mode == 'mucci_calcite':
        return ksp_calcite_mucci(T)
    if mode == 'mucci_aragonite':
        return ksp_aragonite_mucci(T)
    if mode == 'table1':
        a, b = KSP_ACTIVITY_FIT
        f = a + b * (0.0 if Ca is None else Ca)
        return ksp_aragonite_mucci(T) * f
    raise ValueError(f"unknown ksp mode {mode!r}")


def eps_CO2aq(T):
    """CO2(aq) relative to CO2(g), per mil (Mook et al. 1974; T in deg C)."""
    return -0.373 * (1000.0 / (T + 273.15)) + 0.19


def eps_HCO3(T):
    """HCO3- relative to CO2(g), per mil. Sign per OPEN_CHOICES 3."""
    return -0.1141 * T + 10.78


def eps_CO3(T):
    """CO3^2- relative to CO2(g), per mil. Sign per OPEN_CHOICES 3."""
    return -0.052 * T + 7.22


def eps_mineral(T, mineral='calcite', dolomite_offset=2.0, kinetic=0.0):
    """Carbonate mineral relative to CO2(g), per mil (Figure 2).

    dolomite is given relative to HCO3- (2 to 3 per mil); `kinetic` reduces the
    HCO3--mineral fractionation to mimic the kinetic effect of paragraph 37
    (kinetic=1 gives d13C_mineral = d13C_HCO3).
    """
    if mineral == 'calcite':
        e = 11.98 - 0.12 * T
    elif mineral == 'aragonite':
        e = 13.88 - 0.13 * T
    elif mineral == 'dolomite':
        e = eps_HCO3(T) + dolomite_offset
    else:
        raise ValueError(f"unknown mineral {mineral!r}")
    if kinetic:
        e = eps_HCO3(T) + (1 - kinetic) * (e - eps_HCO3(T))
    return e


EPS_ORG = -27.0   # Corg relative to HCO3- (Figure 2)


# ---------------------------------------------------------------------------
# Carbonate speciation
# ---------------------------------------------------------------------------
def speciate_from_pCO2(pCO2, H, T, kmode='linear'):
    """Species concentrations (mol/L) for water in equilibrium with pCO2."""
    k0, k1, k2 = carbonate_constants(T, kmode)
    co2 = k0 * pCO2
    hco3 = k1 * co2 / H
    co3 = k1 * k2 * co2 / H ** 2
    return co2, hco3, co3


def solve_H_closed(DIC, Alk, T, kmode='linear'):
    """Solve for [H+] in a closed box from DIC and alkalinity (mol/L)."""
    k0, k1, k2 = carbonate_constants(T, kmode)

    def f(H):
        co2 = DIC / (1 + k1 / H + k1 * k2 / H ** 2)
        return co2 * (k1 / H + 2 * k1 * k2 / H ** 2) - Alk

    return _solve_bracketed(f)


def solve_H_open(C_total, Alk, T, V, kmode='linear', n_atm=N_ATM_PER_BAR):
    """Solve for [H+] in a surface box that is in equilibrium with the atmosphere.

    C_total is the carbon (mol) in atmosphere + surface box, Alk the surface
    alkalinity (mol/L) and V the surface volume (L).
    """
    k0, k1, k2 = carbonate_constants(T, kmode)

    def f(H):
        co2 = Alk / (k1 / H + 2 * k1 * k2 / H ** 2)      # from the alkalinity
        Ma = (co2 / k0) * n_atm                           # atmospheric CO2
        dic = co2 * (1 + k1 / H + k1 * k2 / H ** 2)
        return Ma + V * dic - C_total

    return _solve_bracketed(f)


# ---------------------------------------------------------------------------
# Initial state
# ---------------------------------------------------------------------------
class State:
    """Initial ocean-atmosphere state at the moment of deglaciation.

    Built from the variables the paper specifies in Table 1: pCO2, the d13C of
    the whole ocean-atmosphere system, the temperature of the surface ocean
    and the degree of CaCO3 supersaturation.
    """

    def __init__(self, pCO2, T_surface, T_deep, d13C_system, saturation,
                 H_s, Ca_s, H_d, Ca_d, kmode):
        self.pCO2 = pCO2
        self.T_s, self.T_d = T_surface, T_deep
        self.d13C_system = d13C_system
        self.saturation = saturation
        self.H_s, self.Ca_s, self.H_d, self.Ca_d = H_s, Ca_s, H_d, Ca_d
        self.kmode = kmode
        self.co2_s, self.hco3_s, self.co3_s = speciate_from_pCO2(pCO2, H_s, T_surface, kmode)
        self.co2_d, self.hco3_d, self.co3_d = speciate_from_pCO2(pCO2, H_d, T_deep, kmode)
        self.DIC_s = self.co2_s + self.hco3_s + self.co3_s
        self.DIC_d = self.co2_d + self.hco3_d + self.co3_d
        self.M_atm = pCO2 * N_ATM_PER_BAR

    @property
    def pH_s(self):
        return -np.log10(self.H_s)

    @property
    def pH_d(self):
        return -np.log10(self.H_d)

    def inventory(self):
        """Carbon in each species (mol) across atmosphere + both ocean boxes."""
        return {
            'atm': self.M_atm,
            'CO2aq_s': self.co2_s * V_SURFACE, 'HCO3_s': self.hco3_s * V_SURFACE,
            'CO3_s': self.co3_s * V_SURFACE,
            'CO2aq_d': self.co2_d * V_DEEP, 'HCO3_d': self.hco3_d * V_DEEP,
            'CO3_d': self.co3_d * V_DEEP,
        }

    def d13C_CO2g(self):
        """d13C of atmospheric CO2 from isotope mass balance over the system."""
        inv = self.inventory()
        total = sum(inv.values())
        weighted = (
            inv['CO2aq_s'] * eps_CO2aq(self.T_s) + inv['HCO3_s'] * eps_HCO3(self.T_s)
            + inv['CO3_s'] * eps_CO3(self.T_s)
            + inv['CO2aq_d'] * eps_CO2aq(self.T_d) + inv['HCO3_d'] * eps_HCO3(self.T_d)
            + inv['CO3_d'] * eps_CO3(self.T_d)
        ) / total
        return self.d13C_system - weighted

    def d13C_mineral(self, mineral='calcite', **kw):
        """d13C of the first carbonate precipitated from the surface ocean."""
        return self.d13C_CO2g() + eps_mineral(self.T_s, mineral, **kw)

    def d13C_DIC_surface(self):
        d = self.d13C_CO2g()
        return d + (self.co2_s * eps_CO2aq(self.T_s) + self.hco3_s * eps_HCO3(self.T_s)
                    + self.co3_s * eps_CO3(self.T_s)) / self.DIC_s


def initial_state(pCO2=0.04, T_surface=-1.5, d13C_system=-5.0, saturation=1.0,
                  T_deep=None, deep_tracks_surface=False, kmode='linear',
                  ksp_mode='table1', ksp_value=None, deep_saturation=None,
                  T_cold=-1.5, warm_from_cold=True):
    """Build the state at deglaciation from the variables of Table 1.

    The glacial ocean sits at T_cold, at `saturation` x Ksp and in equilibrium
    with the atmosphere, with 2[Ca2+] = Alk. If the surface is warmer than that
    it is warmed at constant alkalinity and re-equilibrated with the same pCO2,
    which is how the 30 C rows of Table 1 were built (OPEN_CHOICES 6): warming
    leaves it strongly supersaturated rather than at `saturation`. Setting
    warm_from_cold=False instead solves the warm surface at `saturation`.

    The deep ocean stays at T_cold unless deep_tracks_surface is set, in which
    case the whole ocean is warmed together.
    """
    def solve_saturated(T, sat):
        """Water at sat x Ksp in equilibrium with pCO2; returns H and [Ca]."""
        k0, k1, k2 = carbonate_constants(T, kmode)
        co2 = k0 * pCO2

        def f(H):
            hco3 = k1 * co2 / H
            co3 = k1 * k2 * co2 / H ** 2
            Ca = (hco3 + 2 * co3) / 2.0
            Ks = ksp_value if ksp_value is not None else ksp(T, Ca, ksp_mode)
            return Ca * co3 - sat * Ks

        H = _solve_bracketed(f)
        hco3 = k1 * co2 / H
        co3 = k1 * k2 * co2 / H ** 2
        return H, (hco3 + 2 * co3) / 2.0

    def warm_at_constant_alk(T, Alk):
        """Warm water of fixed alkalinity, re-equilibrated with pCO2."""
        k0, k1, k2 = carbonate_constants(T, kmode)
        co2 = k0 * pCO2
        return _solve_bracketed(
            lambda H: co2 * (k1 / H + 2 * k1 * k2 / H ** 2) - Alk)

    H_cold, Ca_cold = solve_saturated(T_cold, saturation)
    warmed = warm_from_cold and abs(T_surface - T_cold) > 1e-9
    if warmed:
        H_s, Ca_s = warm_at_constant_alk(T_surface, 2 * Ca_cold), Ca_cold
    else:
        H_s, Ca_s = solve_saturated(T_surface, saturation)

    if T_deep is None:
        T_deep = T_surface if deep_tracks_surface else T_cold
    if abs(T_deep - T_surface) < 1e-9:
        H_d, Ca_d = H_s, Ca_s
    elif deep_saturation is not None:
        H_d, Ca_d = solve_saturated(T_deep, deep_saturation)
    else:
        H_d, Ca_d = H_cold, Ca_cold
    return State(pCO2, T_surface, T_deep, d13C_system, saturation,
                 H_s, Ca_s, H_d, Ca_d, kmode)


# ---------------------------------------------------------------------------
# Time-dependent model
# ---------------------------------------------------------------------------
def run(years=1.0e5, dt=10.0,
        pCO2=0.04, T_surface=30.0, T_deep=-1.5, d13C_system=-5.0,
        saturation=1.0, mineral='calcite',
        F_sil=0.0, F_carb=0.0, d13C_carb_weathered=0.0,
        sil_feedback=True, beta=1.0,
        F_burial=0.0, f_burial=0.1, F_export=None,
        tau_mix=50.0, kmode='linear', ksp_mode='table1', ksp_value=None,
        sr=False, srca_silicate=None, srca_carbonate=None,
        Sr0=SR_INVENTORY, R_Sr0=R_SR_CARBONATE,
        warming=None, kinetic=0.0, dolomite_offset=2.0,
        n_out=1000, deep_tracks_surface=False, warm_from_cold=False):
    """Integrate the post-glacial model.

    Parameters
    ----------
    years, dt      : run length and time step (yr). The paper uses dt = 10 yr.
    F_sil, F_carb  : silicate and carbonate weathering (GtC/yr, as riverine
                     bicarbonate; see the module docstring)
    sil_feedback   : scale F_sil by (pCO2/pCO2_init)**beta (OPEN_CHOICES 5)
    F_burial       : organic carbon burial (GtC/yr)
    f_burial       : buried fraction of export production (OPEN_CHOICES 4)
    F_export       : export production (GtC/yr), set on its own. None (the
                     default) makes it F_burial/f_burial. It is never less
                     than the burial rate.
    tau_mix        : surface ocean turnover time (yr); the paper uses 50 or
                     500. May be a function of time, for a stratified ocean
                     whose overturn restarts partway through the run.
    saturation     : surface ocean CaCO3 supersaturation, in multiples of Ksp
    mineral        : 'calcite', 'aragonite' or 'dolomite', or a function of
                     time returning one (dolostone then limestone, Figure 7)
    warming        : optional (T_start, T_end, duration_yr) ramp for the
                     surface ocean, for the cap dolostone case of paragraph 37
    sr             : also integrate the Sr system
    Returns a dict of arrays.
    """
    # warm_from_cold is off by default here so that the run starts in
    # equilibrium at `saturation`; switching it on starts the surface
    # supersaturated by warming, as the 30 C rows of Table 1 are built, and
    # the first steps then precipitate that excess.
    st = initial_state(pCO2, T_surface if warming is None else warming[0],
                       d13C_system, saturation, T_deep, deep_tracks_surface,
                       kmode, ksp_mode, ksp_value,
                       warm_from_cold=warm_from_cold)

    # prognostic variables: carbon as mol, isotopes as mol x permil
    C_as = st.M_atm + st.DIC_s * V_SURFACE          # atmosphere + surface
    Alk_s, Alk_d = 2 * st.Ca_s, 2 * st.Ca_d
    C_d = st.DIC_d * V_DEEP
    # Isotope inventories. The atmosphere+surface and the deep ocean share one
    # d13C of CO2(g); each reservoir's mean d13C is that plus its own
    # inventory-weighted fractionation, so the two differ even at t = 0.
    d_CO2g0 = st.d13C_CO2g()
    off_as = (st.co2_s * eps_CO2aq(st.T_s) + st.hco3_s * eps_HCO3(st.T_s)
              + st.co3_s * eps_CO3(st.T_s)) * V_SURFACE / C_as
    off_d = (st.co2_d * eps_CO2aq(st.T_d) + st.hco3_d * eps_HCO3(st.T_d)
             + st.co3_d * eps_CO3(st.T_d)) / st.DIC_d
    I_as, I_d = C_as * (d_CO2g0 + off_as), C_d * (d_CO2g0 + off_d)
    pCO2_init = pCO2

    if sr:
        Sr_conc = Sr0 / V_OCEAN
        Sr_s, Sr_d = Sr_conc * V_SURFACE, Sr_conc * V_DEEP
        R_s = R_Sr0
        R_d = R_Sr0
        srca_solid = (SR_PPM_CARBONATE * 1e-6 / 87.62) * G_CACO3_PER_MOL  # mol Sr per mol CaCO3
        srca_sil = SRCA_SILICATE if srca_silicate is None else srca_silicate
        srca_carb = SRCA_CARBONATE if srca_carbonate is None else srca_carbonate

    # tau_mix may be a constant or a function of time, so that the
    # stratification set up by a warm fresh surface layer at deglaciation can
    # be allowed to break down (paper paragraphs 18 and 26).
    tau0 = tau_mix(0.0) if callable(tau_mix) else tau_mix
    if dt > tau0:
        warnings.warn(f"dt ({dt:g} yr) exceeds tau_mix ({tau0:g} yr); the "
                      f"surface box is fully exchanged every step. The paper "
                      f"uses dt = 10 yr.")
    nstep = int(round(years / dt))
    every = max(1, nstep // n_out)
    rec = {k: [] for k in ('t', 'pCO2', 'pH_s', 'pH_d', 'T_s', 'd13C_mineral',
                           'd13C_DIC_s', 'd13C_DIC_d', 'd13C_CO2g', 'DIC_s',
                           'DIC_d', 'Alk_s', 'Ca_s', 'omega', 'CaCO3_cum',
                           'F_sil', 'Sr', 'Sr87_86', 'C_total')}
    CaCO3_cum = 0.0

    stopped_at = None
    for i in range(nstep + 1):
        t = i * dt
        T_s = st.T_s if warming is None else (
            warming[0] + (warming[1] - warming[0]) * min(1.0, t / warming[2]))

        # --- equilibrate atmosphere + surface, then precipitate CaCO3 -------
        try:
            H_s = solve_H_open(C_as, Alk_s, T_s, V_SURFACE, kmode)
        except ModelError:
            stopped_at = t
            warnings.warn(f"run truncated at {t:.0f} yr: the ocean-atmosphere "
                          f"system ran out of carbon (no CaCO3 saturation "
                          f"solution). Reduce the weathering rate or use a "
                          f"stronger feedback (beta).")
            break
        k0, k1, k2 = carbonate_constants(T_s, kmode)
        co2_s = Alk_s / (k1 / H_s + 2 * k1 * k2 / H_s ** 2)
        co3_s = k1 * k2 * co2_s / H_s ** 2
        Ca_s = Alk_s / 2.0
        Ks = ksp_value if ksp_value is not None else ksp(T_s, Ca_s, ksp_mode)

        precip = 0.0
        if Ca_s * co3_s > saturation * Ks:
            def excess(P):
                # P mol of CaCO3 removes P mol C and 2P eq of alkalinity
                a = Alk_s - 2 * P / V_SURFACE
                H = solve_H_open(C_as - P, a, T_s, V_SURFACE, kmode)
                c2 = a / (k1 / H + 2 * k1 * k2 / H ** 2)
                c3 = k1 * k2 * c2 / H ** 2
                Ca = a / 2.0
                Kl = ksp_value if ksp_value is not None else ksp(T_s, Ca, ksp_mode)
                return Ca * c3 - saturation * Kl

            hi = min(C_as * 0.5, Alk_s * V_SURFACE / 2 * 0.5)
            if excess(hi) > 0:
                precip = hi
            else:
                precip = brentq(excess, 0.0, hi, xtol=1.0, rtol=1e-10)
            d13C_precip = None   # computed below after re-equilibration

        # state after precipitation
        C_as -= precip
        Alk_s -= 2 * precip / V_SURFACE
        H_s = solve_H_open(C_as, Alk_s, T_s, V_SURFACE, kmode)
        co2_s = Alk_s / (k1 / H_s + 2 * k1 * k2 / H_s ** 2)
        hco3_s = k1 * co2_s / H_s
        co3_s = k1 * k2 * co2_s / H_s ** 2
        DIC_s = co2_s + hco3_s + co3_s
        pCO2_now = co2_s / k0
        M_atm = pCO2_now * N_ATM_PER_BAR
        Ca_s = Alk_s / 2.0
        # Ksp at the post-precipitation [Ca], so the recorded omega is the
        # state's own (it was the pre-precipitation value before 2026-12)
        Ks = ksp_value if ksp_value is not None else ksp(T_s, Ca_s, ksp_mode)

        # isotopes: d13C of CO2(g) from the atmosphere+surface inventory
        inv_as = {'atm': M_atm, 'co2': co2_s * V_SURFACE,
                  'hco3': hco3_s * V_SURFACE, 'co3': co3_s * V_SURFACE}
        tot_as = sum(inv_as.values())
        offset = (inv_as['co2'] * eps_CO2aq(T_s) + inv_as['hco3'] * eps_HCO3(T_s)
                  + inv_as['co3'] * eps_CO3(T_s)) / tot_as
        d_as = I_as / C_as                 # mean d13C of atmosphere + surface
        d_CO2g = d_as - offset
        kin = kinetic(t) if callable(kinetic) else kinetic
        min_t = mineral(t) if callable(mineral) else mineral
        d_min = d_CO2g + eps_mineral(T_s, min_t, dolomite_offset, kin)
        if precip:
            I_as -= precip * d_min
            CaCO3_cum += precip

        try:
            H_d = solve_H_closed(C_d / V_DEEP, Alk_d, T_deep, kmode)
        except ModelError:
            stopped_at = t
            warnings.warn(f"run truncated at {t:.0f} yr: the deep ocean ran "
                          f"out of carbon.")
            break
        k0d, k1d, k2d = carbonate_constants(T_deep, kmode)
        co2_d = (C_d / V_DEEP) / (1 + k1d / H_d + k1d * k2d / H_d ** 2)
        hco3_d = k1d * co2_d / H_d
        co3_d = k1d * k2d * co2_d / H_d ** 2
        d_d = I_d / C_d
        off_d = (co2_d * eps_CO2aq(T_deep) + hco3_d * eps_HCO3(T_deep)
                 + co3_d * eps_CO3(T_deep)) / (co2_d + hco3_d + co3_d)

        if i % every == 0 or i == nstep:
            rec['t'].append(t)
            rec['pCO2'].append(pCO2_now)
            rec['pH_s'].append(-np.log10(H_s))
            rec['pH_d'].append(-np.log10(H_d))
            rec['T_s'].append(T_s)
            rec['d13C_mineral'].append(d_min)
            # surface DIC, so weighted over the surface box alone; `offset`
            # above is weighted over atmosphere + surface and is not this
            rec['d13C_DIC_s'].append(d_CO2g + (co2_s * eps_CO2aq(T_s)
                                               + hco3_s * eps_HCO3(T_s)
                                               + co3_s * eps_CO3(T_s)) / DIC_s)
            rec['d13C_DIC_d'].append(d_d)
            rec['d13C_CO2g'].append(d_CO2g)
            rec['DIC_s'].append(DIC_s)
            rec['DIC_d'].append(C_d / V_DEEP)
            rec['Alk_s'].append(Alk_s)
            rec['Ca_s'].append(Ca_s)
            rec['omega'].append(Ca_s * co3_s / Ks)
            # silicate weathering at this state (sampled with the state, not
            # appended every step and truncated, which misaligned it)
            F_sil_t = F_sil(t) if callable(F_sil) else F_sil
            rec['F_sil'].append(F_sil_t * (pCO2_now / pCO2_init) ** beta
                                if sil_feedback else F_sil_t)
            rec['CaCO3_cum'].append(CaCO3_cum)
            rec['C_total'].append(C_as + C_d)
            if sr:
                rec['Sr'].append((Sr_s + Sr_d) / V_OCEAN)
                rec['Sr87_86'].append((Sr_s * R_s + Sr_d * R_d) / (Sr_s + Sr_d))
            else:
                rec['Sr'].append(np.nan)
                rec['Sr87_86'].append(np.nan)
        if i == nstep:
            break

        # --- fluxes over the step ------------------------------------------
        # each weathering/burial rate may be a constant or a function of time
        F_sil_t = F_sil(t) if callable(F_sil) else F_sil
        F_carb_t = F_carb(t) if callable(F_carb) else F_carb
        F_bur_t = F_burial(t) if callable(F_burial) else F_burial
        fs = F_sil_t * (pCO2_now / pCO2_init) ** beta if sil_feedback else F_sil_t
        Fs = fs * MOL_PER_GTC          # mol HCO3/yr
        Fc = F_carb_t * MOL_PER_GTC

        # weathering: alkalinity to the surface; carbonate weathering also
        # delivers rock carbon
        Alk_s += (Fs + Fc) * dt / V_SURFACE
        C_as += (Fc / 2.0) * dt
        I_as += (Fc / 2.0) * dt * d13C_carb_weathered

        # organic carbon: export to the deep box, a fraction of it buried.
        # The export is capped at a quarter of the surface+atmosphere carbon
        # per step so that an explicit step cannot drive the reservoir
        # negative when the ocean has been drawn down.
        F_exp_t = F_export(t) if callable(F_export) else F_export
        if F_bur_t > 0 or (F_exp_t or 0.0) > 0:
            B = F_bur_t * MOL_PER_GTC
            E = B / f_burial if F_exp_t is None else max(F_exp_t * MOL_PER_GTC, B)
            E = min(E, 0.25 * C_as / dt)
            B = min(B, E)
            d_org = (d_CO2g + eps_HCO3(T_s)) + EPS_ORG
            C_as -= E * dt
            I_as -= E * dt * d_org
            C_d += (E - B) * dt
            I_d += (E - B) * dt * d_org

        # Mixing between the surface and deep boxes. Written as an
        # exponential relaxation so that the exchanged volume saturates at the
        # surface volume: an explicit Fmix*dt overshoots once dt approaches
        # tau_mix and drives concentrations negative.
        tau_t = tau_mix(t) if callable(tau_mix) else tau_mix
        Fmix = V_SURFACE / tau_t                       # L/yr exchanged each way
        ex = V_SURFACE * (1.0 - np.exp(-Fmix * dt / V_SURFACE))   # L exchanged
        dC = ex * (C_d / V_DEEP) - ex * DIC_s
        dI = ex * (C_d / V_DEEP) * d_d - ex * DIC_s * (d_CO2g + (
            co2_s * eps_CO2aq(T_s) + hco3_s * eps_HCO3(T_s)
            + co3_s * eps_CO3(T_s)) / DIC_s)
        dA = ex * Alk_d - ex * Alk_s
        C_as += dC
        I_as += dI
        Alk_s += dA / V_SURFACE
        C_d -= dC
        I_d -= dI
        Alk_d -= dA / V_DEEP

        if not (np.isfinite(C_as) and np.isfinite(C_d)) or C_as <= 0 or C_d <= 0:
            stopped_at = t
            warnings.warn(f"run truncated at {t:.0f} yr: carbon reservoir "
                          f"exhausted.")
            break

        if sr:
            # continental Sr tracks the Ca delivered by each weathering flux
            Sr_in_sil = (Fs / 2.0) * srca_sil * dt
            Sr_in_carb = (Fc / 2.0) * srca_carb * dt
            Sr_in_hyd = F_SR_HYDROTHERMAL * dt
            Sr_out = precip * srca_solid
            num = (Sr_s * R_s + Sr_in_sil * R_SR_SILICATE
                   + Sr_in_carb * R_SR_CARBONATE + Sr_in_hyd * R_SR_HYDROTHERMAL
                   - Sr_out * R_s)
            Sr_s = Sr_s + Sr_in_sil + Sr_in_carb + Sr_in_hyd - Sr_out
            R_s = num / Sr_s
            # mixing of Sr
            ds = ex * (Sr_d / V_DEEP) - ex * (Sr_s / V_SURFACE)
            dsI = ex * (Sr_d / V_DEEP) * R_d - ex * (Sr_s / V_SURFACE) * R_s
            Sr_s_new = Sr_s + ds
            R_s = (Sr_s * R_s + dsI) / Sr_s_new
            Sr_s = Sr_s_new
            Sr_d_new = Sr_d - ds
            R_d = (Sr_d * R_d - dsI) / Sr_d_new
            Sr_d = Sr_d_new

    out = {k: np.asarray(v) for k, v in rec.items()}
    out['stopped_at'] = stopped_at
    out['CaCO3_g'] = out['CaCO3_cum'] * G_CACO3_PER_MOL
    return out


def run_synglacial(years=5.0e6, dt=1000.0, Sr0=SR_INVENTORY,
                   R0=R_SR_CARBONATE, dissolution_mol_per_yr=0.0):
    """Sr isotope evolution during the glaciation (paper paragraph 44).

    Continental weathering is shut down, so the only inputs are hydrothermal Sr
    at 0.7035 and Sr released by the dissolution of preglacial carbonate (at
    0.7075) as pCO2 builds up and acidifies the ocean.
    """
    n = int(years / dt)
    t = np.zeros(n + 1)
    R = np.zeros(n + 1)
    Sr = np.zeros(n + 1)
    Sr[0], R[0] = Sr0, R0
    srca_solid = (SR_PPM_CARBONATE * 1e-6 / 87.62) * G_CACO3_PER_MOL
    for i in range(n):
        dSr_h = F_SR_HYDROTHERMAL * dt
        dSr_c = dissolution_mol_per_yr * srca_solid * dt
        tot = Sr[i] + dSr_h + dSr_c
        R[i + 1] = (Sr[i] * R[i] + dSr_h * R_SR_HYDROTHERMAL
                    + dSr_c * R_SR_CARBONATE) / tot
        Sr[i + 1] = tot
        t[i + 1] = (i + 1) * dt
    return {'t': t, 'Sr87_86': R, 'Sr': Sr}


if __name__ == '__main__':
    print(__doc__.split('Usage')[0])
    print(OPEN_CHOICES)
    s = initial_state(pCO2=0.04, T_surface=-1.5, d13C_system=-5.0)
    print(f"check: pCO2 0.04 bar, -1.5 C, d13C_system -5 per mil, saturation 1")
    print(f"  pH {s.pH_s:.2f}   [Ca] {s.Ca_s*1e3:.2f} mM   "
          f"d13C calcite {s.d13C_mineral('calcite'):+.2f} per mil "
          f"(paper Table 1: pH 7.08, -0.63)")
