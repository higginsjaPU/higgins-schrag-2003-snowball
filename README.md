# Higgins & Schrag (2003) snowball Earth box model

<!-- DOI badge goes here once the repository is connected to Zenodo and a release is made -->

> Higgins, J.A. & Schrag, D.P. (2003). Aftermath of a snowball Earth.
> *G-cubed* 4(3), 1028. doi:10.1029/2002GC000403

No code survives from the 2003 study. This is a reimplementation of its
three-box ocean–atmosphere model, written from the paper and checked against
every number it reports. Assumptions are listed in `OPEN_CHOICES` in
`python/hs2003_boxmodel.py`, and the full record is in
[notes/details.md](notes/details.md).

## Results

| | model | paper |
|---|---|---|
| Table 1, pH (15 cases) | 0.009 rms | |
| Table 1, δ¹³C of carbonate | 0.21‰ rms | |
| δ¹³C sensitivities in the text (5) | each within 0.15‰ | |
| ocean mixing, 50 / 500 yr | +0.43 / +0.69‰ | +0.4 / +0.75‰ |
| ⁸⁷Sr/⁸⁶Sr after glaciation | 0.7064 | 0.7067 |
| Figure 3 at 100 kyr, 5 / 10 / 17 GtC/yr | −4.7 / −5.8 / −6.5‰ | −5.2 / −6.0 / −6.5‰ |
| total CaCO₃ | 0.7–1.2 × 10⁶ GtC | 0.6–1.0 × 10⁶ GtC |

**Not reproduced:**

- Figure 4. The early plunge to −4.2‰ at 500 yr turnover (model −3.0‰).
- Figure 5. The 0.1 and 0.3 GtC/yr curves match only at about 0.0 and 0.2 GtC/yr burial.
- Figure 7. Within the paper's parameter ranges the δ¹³C curve is missed by 1.0‰ rms.

## Apparent errors in the paper

1. Two fractionations in Figure 2 have the wrong sign of temperature dependence.
2. Table 1's δ¹³C at 3× Ksp (−1.84‰) looks transposed.
3. Figure 3's starting δ¹³C (−2.0‰) disagrees with Table 1 (about −3.6‰).
4. Paragraph 41's CaCO₃ masses give 5–9 m, not the stated 8–15 m.
5. Figure 7's axis should read g CaCO₃, not gC. The figure is a drawing, not model output.

## Running it

Needs numpy, scipy and matplotlib.

```
cd python
python validate_table1.py
python validate_runs.py
python make_figures.py
pytest ../tests
```
