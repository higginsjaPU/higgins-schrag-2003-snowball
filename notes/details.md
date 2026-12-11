# Details behind the README

The full record of how the model was built and checked: the parameters the paper leaves open, the tests behind each result, and the check of the constants. The README summarises it.

## The model

Three boxes: atmosphere, a 100 m surface ocean held in chemical and isotopic equilibrium with it at every step, and a 3700 m deep ocean. Each 10-yr step applies chemical weathering of carbonate and silicate rocks, export production and burial of organic carbon, surface–deep mixing, and precipitation of CaCO₃ from the surface ocean whenever [Ca²⁺][CO₃²⁻] exceeds the prescribed supersaturation. Alkalinity is carried by Ca²⁺ alone (2[Ca²⁺] = [HCO₃⁻] + 2[CO₃²⁻]). Carbon isotopes are carried through all species with the Figure 2 fractionations; Sr and ⁸⁷Sr/⁸⁶Sr are optional.

Weathering rates are quoted by the paper in GtC/yr and are riverine bicarbonate fluxes. Its own arithmetic (7× concentration × 7× runoff ≈ 50× present = 17 GtC/yr) implies a present-day flux of 0.34 GtC/yr, which is the modern riverine HCO₃⁻ flux. One mol of HCO₃⁻ carries half a mol of Ca²⁺, so carbonate weathering adds half its quoted carbon to the ocean–atmosphere system and silicate weathering adds none.

## Parameters: from the paper, and what had to be assumed

The constants and the carbon isotope fractionation factors are Figure 2's,
used as printed apart from two signs that must be negative (see *Apparent
errors* below); they are checked against the formulations the figure cites in
*Checking the constants* below. The weathering fluxes, pCO₂, temperatures,
supersaturations and δ¹³C of the system are the values the paper quotes. What
the paper leaves open is listed in `OPEN_CHOICES` at the top of
`hs2003_boxmodel.py`; the ones that matter:

1. **Ksp is never given.** Figure 2 defines ksp = [Ca²⁺][CO₃²⁻] but reports no value, so it was reconstructed from Table 1 (see *Checking the constants* below). The model now uses the Mucci (1983) aragonite solubility product times a small activity factor fitted to the cold rows.

2. **The silicate weathering feedback** is described only as "an exponential decrease in the silicate weathering rate over time as pCO₂ drops". It is implemented as F ∝ (pCO₂/pCO₂₀)^β. β is fitted together with the supersaturation of item 5, and comes out at 1.0, the plain first-order reading.

3. **The continental Sr flux** cannot be derived from the paper, which gives Sr concentrations for the weathered rocks but not their Ca contents. It is set by the molar Sr/Ca of the dissolving rock, calibrated to the post-glacial rise in Figure 8. Scaling the modern Sr input by weathering intensity instead drives seawater all the way to the silicate end-member (0.7089), which the paper does not show.

4. **The deep ocean in the warm runs.** Table 1's warm rows are reproduced with a cold deep ocean, which is the physical situation at the instant of deglaciation. Figures 3–5 are reproduced with the whole ocean warm: the paper's stated Figure 3 starting value of −2.0‰ is matched by a well mixed warm ocean (−2.5‰ at 7× Ksp, −1.8‰ at 1× Ksp) and not by a warm surface over a cold deep box (−3.9‰). Paragraph 22 describes a third case, a deep ocean that warms "over the next several thousand years as mixing proceeded", which is not implemented.

5. **The supersaturation history is simplified.** Paragraph 17 has the surface rise "from 15 to 20× Ksp over an initial period", then fall as weathering declines. No schedule is given, so precipitation holds the surface at a fixed multiple of Ksp, and the glacial ocean starts at the same multiple before warming, as in Table 1. The multiple and β were fitted together to the six traced curves of Figures 3 and 5, with Figure 5 at its stated burial rates. The fit gives 6.8× Ksp and β = 1.0, and the runs use **7× Ksp and β = 1**. Against the earlier choice of 1× Ksp and β = 1.5, which was fitted to the Figure 3 nadirs alone, the mean rms over the six curves falls from 0.93 to 0.33‰. The total CaCO₃ of paragraph 41 also moves into the published range (`OPEN_CHOICES` 5 and 9). The paragraph 29 runs stay at 1× Ksp, where their export rate was fitted.

6. **Export production.** Paragraph 27 treats export production and burial as two parameters but gives a rate only for burial. Export can be set on its own (`F_export`). The paragraph 29 runs use 0.25 GtC/yr with no burial, the rate that reproduces that paragraph (see *Ocean mixing* below). It is the second fitted parameter, and it is used only there; the other runs are unchanged.

7. **Smaller choices the paper leaves open**: no dissolution of CaCO₃ when undersaturated (paragraph 15 allows it; the surface never falls below 0.96× Ksp after the first step); ocean area 3.61 × 10¹⁴ m² and 1.773 × 10²⁰ mol of air per bar, standard values that set the 29/69/2% carbon partitioning quoted below; constants interpolated linearly in temperature between the two values Figure 2 gives (`OPEN_CHOICES` 2, 10, 11).

## What it reproduces

**Table 1, the initial δ¹³C of carbonate, 15 cases.** pH matches to **0.009 rms, 0.025 maximum**, using the Mucci (1983) aragonite solubility product (see below). The warm rows are predicted, not fitted. δ¹³C of the precipitated carbonate matches to **0.21‰ rms, 0.42‰ maximum**, with a small bias that changes sign between the cold rows (+0.12‰) and the warm rows (−0.20‰).

**Every sensitivity quoted in the text:**

| | model | paper |
|---|---|---|
| δ¹³C of system −4 → −6‰ | +0.49 → −1.51‰ | +0.4 → −1.6‰ |
| pCO₂ 0.12 → 0.04 bar | +1.21 → −0.51‰ | +1.06 → −0.63‰ |
| surface 0 → 30 °C | change −3.55‰ | −3.4‰ |
| DIC–CO₂(g) enrichment, 0 → 30 °C | 9.4 → 6.9‰ (−2.5) | 8 → 5.5‰ (−2.5) |
| C partitioning at 0.12 bar (atm/deep/surface) | 29 / 69 / 2 % | 34 / 65 / 1 % |
| ocean:atmosphere C ratio at 0.12 bar | 2.4 : 1 | ~2 : 1 |
| aragonite vs calcite | +1.9‰ | +1 to +2‰ |
| dolomite vs calcite (ε 2–3‰) | +0.8 to +1.8‰ | +1 to +2‰ |

**Carbonate weathering (paragraph 28).** Over 10⁵ yr at 5 / 10 / 17 GtC/yr the model gives **+1.15 / +1.56 / +1.93‰** against the published +0.80 / +1.35 / +1.75‰. Varying the δ¹³C of the weathered rock from −5 to +5‰ gives **−1.04 to +4.17‰** against the published −2.0 to +4.8‰. This range was closer at 1× Ksp and β = 1.5 (−2.29 to +5.16‰). At 7× Ksp each run starts by precipitating some of its warming excess, which raises δ¹³C by a few tenths in the first kyr and compresses the change that follows.

**Ocean mixing (paragraph 29).** All four numbers match with 0.25 GtC/yr of export production and no burial, in a carbonate-weathering run (17 GtC/yr) started at saturation and read at 16 kyr:

| turnover | change in δ¹³C, model / paper | surface–deep gradient, model / paper |
|---|---|---|
| 50 yr | +0.43 / +0.4‰ | 0.10 / 0.1‰ |
| 500 yr | +0.69 / +0.75‰ | 0.74 / 0.7‰ |

Two things had to be chosen. The export rate is not given. The time is not given either, and it cannot be 10⁵ yr: paragraph 28 gives +1.75‰ over 10⁵ yr for the same weathering rate and turnover, and the model agrees (+1.58‰), so the +0.4‰ of paragraph 29 must be an earlier reading. The two choices are fitted to four numbers. Without export the gradient cannot be reached: the 500 yr gradient never exceeds 0.31‰, because carbonate weathering alone moves the surface and deep together. Export is a biological pump and holds the surface heavier than the deep, by an amount that scales with the turnover time. Adding the same export to the Figure 3 runs and to paragraph 28 moves them by under 0.07‰.

**Strontium (paragraph 44).** The syn-glacial drift over a 5 Myr glaciation with only hydrothermal input, buffered by carbonate dissolution, gives **0.7075 → 0.7064** against the published 0.7075 → 0.7067. The post-glacial recovery reaches **0.7076** against the published 0.7076. This one is calibrated (see item 3 above): the silicate Sr/Ca is 1.43 × 10⁻³ at 7× Ksp and β = 1, and was 2.5 × 10⁻³ at the earlier setting.

**Figure 3, silicate weathering.** The run starts at **−2.5‰** and reads −2.15‰ at 2.6 kyr, against the published start of −2.0‰ and a traced −2.4‰ at 2.6 kyr. The traced curves match to **0.32 / 0.24 / 0.05‰ rms**:

| silicate weathering | 5 | 10 | 17 GtC/yr |
|---|---|---|---|
| model, 7× Ksp, β = 1 | −4.7 | −5.8 | −6.5‰ |
| model, 1× Ksp, β = 1.5 (earlier) | −5.1 | −6.3 | −7.0‰ |
| paper | −5.2 | −6.0 | −6.5‰ |

**Figure 5, organic carbon burial.** At the stated 0.1 / 0.3 / 0.5 GtC/yr the traced curves match to **0.69 / 0.49 / 0.17‰ rms**, against 0.84 / 1.59 / 2.09‰ at the earlier setting.

**Total CaCO₃ precipitated (paragraph 41)** is **6.8 × 10⁵ and 1.2 × 10⁶ GtC** for 0.04 and 0.12 bar, against the published 6 × 10⁵ to 1 × 10⁶ GtC. At the earlier setting it was 3.5 × 10⁵ to 6.3 × 10⁵ GtC. The cap dolostone, the CaCO₃ of the first 10⁴ yr, is **2.1–2.8 m** over the whole sea floor against the published 1.5–2 m. The total is 6–10 m against the published 8–15 m. The paper's own masses and thicknesses disagree (see *Apparent errors*).

## What it does not reproduce

**Figure 5 at its stated rates, for the two lower curves.** The 0.5 GtC/yr
curve is matched at its label, but the 0.1 and 0.3 curves rebound too early
and too shallow. Burial here is a free parameter, not derived from the
weathering fluxes, so `fit_fig5_burial.py` asks what rate each drawn curve
corresponds to:

| labelled | rms at labelled | fitted | rms at fitted |
|---|---|---|---|
| 0.1 GtC/yr | 0.69‰ | **0.003** GtC/yr | 0.27‰ |
| 0.3 GtC/yr | 0.49‰ | **0.195** GtC/yr | 0.07‰ |
| 0.5 GtC/yr | 0.17‰ | **0.508** GtC/yr | 0.16‰ |

At the earlier setting (1× Ksp, β = 1.5) all three needed about 0.2 GtC/yr
less than labelled (0.009 / 0.131 / 0.289). Now only the lower two do, and
the 0.1 GtC/yr curve is still indistinguishable from no burial at all.
`fig5_burial_fit.json` holds the fitted values.

Tests at the earlier setting also failed to fix the labels. The rms values
below are for the 0.1 / 0.3 / 0.5 curves at the stated labels.

| test (1× Ksp, β = 1.5) | rms |
|---|---|
| silicate weathering imposed as the no-burial time series, so burial cannot slow it | 0.68 / 1.37 / 2.57‰ |
| buried fraction of export from 1 to 0.01, mixing time 50 or 500 yr | 0.70 / 1.25 / 1.58‰ at best |
| a fixed export production with burial varied beneath it (paragraph 27) | 0.74–1.58‰ |
| burial at half the label, as for the riverine weathering fluxes | 0.40 / 0.29 / 0.48‰ |
| burial at the label minus 0.2 GtC/yr | 0.18 / 0.37 / 0.34‰ |

The traces point to a threshold. At 99 kyr the 0.1 GtC/yr curve of Figure 5
(−5.94‰) sits within 0.1‰ of the 10 GtC/yr no-burial curve of Figure 3
(−5.85‰), so the first 0.1 GtC/yr or so of burial had almost no effect in
the original model. Here it raises the 99 kyr value by about 0.8‰.

## Figure 7

Figure 7 is the paper's synthesis of the whole sequence: cap dolostone, then
limestone, with δ¹³C and pCO₂ plotted against the mass of carbonate deposited.
The paper gives its rates in paragraphs 42–44 but not every value a run needs.
`digitize_figures.py` reads both curves from the vector paths in the PDF
(`fig7` in `hs2003_published_curves.json`). `fit_fig7.py` compares three runs
with the trace. Each runs dolostone until the platforms flood and calcite after,
at 7× Ksp and β = 1 unless fitted.

| run | what is fitted | δ¹³C rms | log pCO₂ rms | mass rms (10²¹ g) |
|---|---|---|---|---|
| narrative | nothing; the rates of paragraphs 42–44 | 1.27‰ | 1.25 | 0.93 |
| paper | timings and rates, within the paper's ranges | 0.99‰ | 1.08 | 0.36 |
| free | everything, including β, initial pCO₂, saturation and system δ¹³C | 0.22‰ | 0.32 | 0.57 |

The paper fit is poor, and it only reaches 0.99‰ by moving parameters to
the edges of their ranges. Carbonate weathering during the dolostone falls
to zero. The dolomite kinetic effect falls to zero. The surface starts at
30 °C, and silicate weathering after flooding reaches its 17× ceiling.
Within the stated ranges the model cannot draw Figure 7.

The free fit matches the δ¹³C curve to 0.2‰, but only with values outside
the paper:

- carbonate weathering 53× before flooding and 4× after;
- silicate weathering 78×;
- no organic burial;
- a dolomite kinetic effect of 0.15;
- preglacial carbonate at −1.8‰ and system δ¹³C at −6.3‰;
- β 1.1 and initial pCO₂ 0.036 bar, close to the 0.030 bar drawn.

Its saturation is 1.3× Ksp. Figures 3 and 5 fit best at about 7× (above),
so no single saturation fits Figures 3, 5 and 7 together. Figure 7 is a
drawing (see "Apparent errors"), so this is weak evidence. It may mean the
figure was sketched from an earlier version of the model than Figures 3–5.
`make_figures.py` plots the trace and all three runs.

## Figure 4, and the digitized curves

`digitize_figures.py` traces the published curves of Figures 3, 4 and 5 out of the paper PDF. The figures are drawn into the page rather than embedded as images, so the page is rendered at 600 dpi and the curves are followed column by column, with the axes calibrated from the coordinates of the tick labels in the PDF text layer. The trace recovers the values quoted in the text: Figure 5's minima come out at −3.00‰ at 37.7 kyr and −4.31‰ at 91.7 kyr against the published "−3.0 at 3.8 × 10⁴" and "−4.3 at 9.5 × 10⁴".

That makes Figure 4 readable quantitatively for the first time here, and it is the most interesting of the three. With a 500 yr surface turnover the published run **plunges to −4.22‰ at 9 kyr, rebounds to −3.76‰ by 25 kyr, and only then resumes its decline**, crossing the well mixed (50 yr) run at about 22 kyr. Paragraph 26 gives the mechanism for the steep limb: when mixing is slow, CaCO₃ precipitation strips carbon from the surface faster than mixing resupplies it, so a large fraction of the surface reservoir is precipitated at each step and Rayleigh distillation is intensified.

`mixing_experiment.py` follows that mechanism through. The model reproduces the *sense* of Figure 4 (suppressed mixing steepens the early drop and the two runs cross) but not the sharp plunge-and-rebound at the same turnover time: at τ = 500 yr the excursion is too shallow and monotonic, and the published depth is only reached at τ ≈ 5000 yr. The reason is visible in the carbon inventories: the surface box is dominated by the atmosphere it equilibrates with, and at τ = 500 yr the deep ocean resupplies carbon about three times faster than precipitation removes it, so the surface is never stripped.

Further attempts did not reproduce the plunge either. Turnover times from 500 to 2000 yr, β from 1 to 2, a deep ocean that starts saturated instead of carrying the warming excess, and a stratified ocean that overturns partway through were all fitted to the traced 500 yr curve. Turnover times of 1000–2000 yr give a plunge and rebound, but later and deeper than published, and the run never rejoins the well mixed one. The overturn version rebounds far too much. The best fit is still the plain 500 yr run at β = 1 (0.45‰ rms). Export production at 500 yr damps the early drop rather than steepening it. The plunge stays unexplained. These tests were made at 1× Ksp and β = 1.5, and `mixing_experiment.py` keeps that setting. At the adopted 7× Ksp and β = 1 the 500 yr run reads −3.0‰ at 9 kyr and −3.7‰ at 25 kyr, against the published −4.2 and −3.8‰, so the plunge is still missing.

## Checking the constants against the standard formulations

`constants_check.py` compares every number in Figure 2 against the formulations it cites, taken from the appendix of Zeebe & Wolf-Gladrow (2001), *CO₂ in Seawater: Equilibrium, Kinetics, Isotopes*. Each reference formulation is verified against its own published check value first.

**K₀ is exactly Weiss (1974).** The paper's 6.29×10⁻² and 2.52×10⁻² at 0 and 30 °C reproduce it to 0.1%.

**K₁ and K₂ are about 20% low at 0 °C and 34% low at 30 °C** relative to Mehrbach et al. (1973) as refitted by Dickson & Millero (1987) (7.83×10⁻⁷ and 1.60×10⁻⁶ for K₁; 4.14×10⁻¹⁰ and 1.32×10⁻⁹ for K₂). The offset is about 0.16–0.18 in pK and grows with temperature, which is the size and sign of the NBS-to-seawater pH scale conversion: Figure 2 appears to use Mehrbach's **original NBS-scale constants** rather than the modern seawater-scale refit. That was a normal choice in 2003, but it means the model's pH values are on the NBS scale and are not directly comparable with modern seawater-scale pH.

**The fractionation factors are right** apart from the two printed signs. ε(CO₂aq) matches Mook et al. (1974) exactly and ε(calcite) matches Romanek et al. (1992) exactly.

**There is no anomalous CaCO₃ solubility.** Taken at face value, Table 1 appears to need a Ksp that *rises* by a factor of 3.5 from −1.5 to 30 °C. That is impossible, because calcite and aragonite are both retrograde (Mucci 1983 gives 4.284×10⁻⁷ at −1.5 °C and 4.231×10⁻⁷ at 30 °C, essentially flat). The resolution is that **the 30 °C rows are not saturation calculations at all.** Warming the cold saturated ocean to 30 °C at constant alkalinity and re-equilibrating with the same pCO₂ reproduces their pH directly:

| pCO₂ | pH, warmed at constant alkalinity | pH, Table 1 | resulting Ω |
|---|---|---|---|
| 0.04 | 7.247 | 7.23 | 6.6 |
| 0.08 | 7.070 | 7.05 | 7.7 |
| 0.12 | 6.962 | 6.94 | 8.1 |

So the "Saturation (×Ksp)" column of Table 1 describes the *cold* state, and warming leaves the surface 6.6–8.1× supersaturated, which is exactly the paper's own mechanism for starting cap carbonate precipitation, and close to the 10–20× it quotes. Only the cold rows constrain Ksp, and they land on **Mucci's aragonite value** (1.06× it at [Ca] = 9.6 mM), drifting to 1.47× at [Ca] = 18.5 mM as activity coefficients would. The model therefore now uses real Mucci solubility with a fitted activity factor, and its Ksp is retrograde like the laboratory value.

This replaced an earlier guess in this reproduction that the original had used an unphysical Ksp. It did not; the temperature signal was a modelling convention, and recovering it improved the fit. Table 1's pH now matches to 0.009 rms with the warm rows predicted rather than fitted, and the Figure 3 nadirs improved from 0.83‰ to 0.33‰ rms.

## Apparent errors in the paper

- **Figure 2 prints two fractionations with the wrong sign**: ε(CO₂g→HCO₃⁻) = 0.1141T + 10.78 and ε(CO₂g→CO₃²⁻) = 0.052T + 7.22. Both slopes must be negative. With the printed signs the HCO₃⁻ enrichment would *rise* with temperature, contradicting Mook et al. (1974), which the figure cites, and contradicting the paper's own statement (paragraph 22) that the hydration enrichment "drops from 8‰ to 5.5‰" between 0 and 30 °C. Negative slopes are used here and reproduce that −2.5‰ change exactly.
- **Table 1's supersaturation rows are not monotonic**: 1, 3 and 5 × Ksp give −0.63, −1.84 and −1.51‰, but the paper's own argument (paragraph 25, higher pH → lower δ¹³C) requires δ¹³C to fall steadily as saturation rises. The model gives −0.51, −1.42, −1.78‰, which brackets the published pair; the −1.84 value looks like a transposition.
- **Figure 3's stated initial δ¹³C of −2.0‰** (calcite, 30 °C, 0.04 bar, δ¹³C of the system −4.65‰) is inconsistent with Table 1, which gives −3.92‰ at the same conditions with δ¹³C of the system −5.0‰, i.e. about −3.6‰ at −4.65‰.
- **Paragraph 41's totals and thicknesses disagree.** At 2.7 g/cm³ over the whole sea floor (3.61 × 10¹⁴ m²), 6 × 10⁵ GtC of CaCO₃ makes a 5.1 m layer and 1 × 10⁶ GtC makes 8.6 m, not the stated 8–15 m. The stated thicknesses are 1.6–1.75× too large for the stated masses. Porosity of about 40% would account for it, but none is mentioned.
- **Figure 7's mass axis is labelled 10²¹ gC.** Its full height, 6.5 × 10²¹ gC, would be 6.5 × 10⁶ GtC, ten times the largest total in paragraph 41. Read as 10²¹ g CaCO₃ it is 7.8 × 10⁵ GtC, inside the stated range. The label should be g CaCO₃.
- **Figure 7 starts at 0.03 bar.** Paragraph 42 gives an initial pCO₂ of 0.04 bar; the pCO₂ curve of the figure starts at 0.030 and stays there through the cap dolostone.
- **Figure 7 is drawn, not plotted.** In the PDF its δ¹³C curve is six Bézier segments and its pCO₂ curve a 14-segment polyline. The model curves of Figures 3–5 are embedded images of plotted output. Figure 7 is the authors' sketch of a model run, so no run can be expected to match it closely.
- **"Sr inventories ~3× present (1.2 × 10¹⁷ mol Sr)"** (paragraph 43): 1.2 × 10¹⁷ mol is approximately the *present* inventory (87 µM over 1.37 × 10²¹ L). The explicit number is used here.
