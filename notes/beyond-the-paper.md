# Beyond the paper: a stratified surface layer as an alternative to burial

This is additional analysis, not a reproduction of the paper. It uses a
time-varying surface turnover time that the paper does not describe, and
asks whether the onset of ocean overturn can turn the carbon isotope
excursion around without any organic carbon burial. The reproduction in the
repository root does not depend on it.

Context: `mixing_experiment.py` follows the mechanism of paragraph 26
through, and the model reproduces the *sense* of Figure 4 but not its sharp
plunge-and-rebound at the stated turnover time (see *Figure 4, and the
digitized curves* in [details.md](details.md)).

The mechanism does work when the stratification is strong enough. At deglaciation a warm fresh surface layer sits on a cold deep ocean, and running with a turnover time that starts suppressed and later falls gives:

| overturn begins | nadir | recovery after overturn |
|---|---|---|
| 10 kyr | −5.7‰ at 10 kyr | +4.3‰ |
| 20 kyr | −6.8‰ at 15 kyr | +5.6‰ |
| 30 kyr | −7.2‰ at 20 kyr | +6.0‰ |
| never (τ = 50 yr) | −6.5‰ at 100 kyr | none |

So a stratified surface layer produces a steep negative excursion, and the onset of overturn ends it and sets the position of the nadir. The timing of the recovery is controlled by when the ocean mixes rather than by organic carbon burial. The modelled recovery is larger and more abrupt than the observed cap carbonate rebound, so taken literally it overshoots, but it is an alternative to organic carbon burial for turning the excursion around, and it needs no tuning of a burial flux.

