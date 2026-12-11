"""
Digitise the published curves of Figures 3, 4, 5 and 7 of Higgins & Schrag (2003)
from the paper PDF, so the reproduction can be compared curve-for-curve
instead of only at the endpoints quoted in the text.

    python digitize_figures.py [path/to/Higgins_et_al_GCUBED_2003.pdf]
        -> hs2003_published_curves.json

The figures are drawn into the page rather than embedded as images, so the
page is rendered at high resolution and the black curves are traced column by
column. Axis calibration comes from the coordinates of the tick labels in the
PDF text layer, so it carries no manual pointing error. Text inside the plot
frame (the curve annotations) is masked out before tracing.

Figure 7 is different: its curves are stored as vector paths, so they are read
exactly from the path coordinates instead of from a rendered image.
"""
import json
import os
import sys

import numpy as np
import pymupdf

DEFAULT_PDF = os.path.expanduser(
    "~/Desktop/Higgins writing/Higgins_et_al_GCUBED_2003.pdf")
DPI = 600
SCALE = DPI / 72.0

# page index, and the axis tick labels used for calibration (value -> label text)
FIGS = {
    'fig3': dict(page=9, curves=['5 GtC/yr', '10 GtC/yr', '17 GtC/yr'],
                 note='silicate weathering only'),
    # The two curves of Figure 4 cross and then overlap within the line
    # width, so they are traced as an envelope (the upper and lower edge of
    # the inked region) rather than as two identified curves.
    'fig4': dict(page=10, curves=['upper branch', 'lower branch'],
                 mode='envelope',
                 note='silicate weathering, mixing 50 yr (thin) and 500 yr '
                      '(heavy); before they cross at ~22 kyr the lower branch '
                      'is the 500 yr run'),
    'fig5': dict(page=11, curves=['0.5 GtC/yr', '0.3 GtC/yr', '0.1 GtC/yr'],
                 note='silicate 10 GtC/yr plus organic carbon burial'),
}


def axis_calibration(page):
    """Map PDF points to data units from the positions of the tick labels."""
    xs, ys = {}, {}
    for b in page.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l["spans"]:
                t = s["text"].strip()
                x0, y0, x1, y1 = s["bbox"]
                xc, yc = (x0 + x1) / 2, (y0 + y1) / 2
                if y1 > 400 or len(t) > 4:
                    continue
                if t in ('0', '20', '40', '60', '80', '100') and yc > 340:
                    xs[float(t)] = xc
                if t in ('-1', '-2', '-3', '-4', '-5', '-6', '-7') and xc < 190:
                    ys[float(t)] = yc
    if len(xs) < 3 or len(ys) < 4:
        raise RuntimeError(f"could not calibrate axes (found {xs}, {ys})")
    # least squares, so every tick contributes
    xv = np.array(sorted(xs)); xp = np.array([xs[v] for v in xv])
    yv = np.array(sorted(ys)); yp = np.array([ys[v] for v in yv])
    ax, bx = np.polyfit(xp, xv, 1)      # data = ax * pdf_x + bx
    ay, by = np.polyfit(yp, yv, 1)
    return (ax, bx), (ay, by), (min(xp), max(xp)), (min(yp), max(yp))


def text_mask_boxes(page):
    """Bounding boxes of text, in PDF points, to exclude from curve tracing."""
    boxes = []
    for b in page.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l["spans"]:
                if s["text"].strip():
                    x0, y0, x1, y1 = s["bbox"]
                    boxes.append((x0 - 1.5, y0 - 1.5, x1 + 1.5, y1 + 1.5))
    return boxes


def trace(pdf=DEFAULT_PDF, verbose=True):
    doc = pymupdf.open(pdf)
    out = {}
    for name, spec in FIGS.items():
        page = doc[spec['page']]
        (ax, bx), (ay, by), (px0, px1), (py0, py1) = axis_calibration(page)
        pix = page.get_pixmap(dpi=DPI)
        img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
        grey = img[:, :, :3].mean(axis=2)
        dark = grey < 110

        # blank out text and everything outside the plot frame
        for (tx0, ty0, tx1, ty1) in text_mask_boxes(page):
            c0, r0 = int(tx0 * SCALE), int(ty0 * SCALE)
            c1, r1 = int(np.ceil(tx1 * SCALE)), int(np.ceil(ty1 * SCALE))
            dark[max(r0, 0):r1, max(c0, 0):c1] = False
        # The left inset clears the inward-pointing y-axis tick marks, which
        # would otherwise be traced as curve points in the first few kyr.
        col0 = int((px0 + 7.0) * SCALE)
        col1 = int((px1 - 2.5) * SCALE)

        # Row window strictly inside the frame, so the axis lines at d13C = 0
        # and -7 are not mistaken for curves.
        def row_of(val):
            return (val - by) / ay * SCALE
        r_top, r_bot = row_of(-0.12), row_of(-6.88)
        row_lo, row_hi = int(min(r_top, r_bot)), int(max(r_top, r_bot))

        def runs_at(col):
            rows = np.where(dark[row_lo:row_hi, col])[0] + row_lo
            if rows.size == 0:
                return []
            brk = np.where(np.diff(rows) > 3)[0]
            out = [r for r in np.split(rows, brk + 1) if r.size >= 2]
            return sorted(float(r.mean()) for r in out)

        # Follow each curve from the column where they are best separated,
        # walking outward in both directions. Curves are matched to runs by
        # predicting the next position from the local slope, so that two
        # curves which cross (Figure 4) keep their identities instead of
        # swapping at the crossing.
        ncurve = len(spec['curves'])
        cols = list(range(col0, col1))
        if spec.get('mode') == 'envelope':
            series = [[], []]
            for c in cols:
                rr = runs_at(c)
                if not rr:
                    continue
                t = ax * (c / SCALE) + bx
                series[0].append((t, ay * (min(rr) / SCALE) + by))
                series[1].append((t, ay * (max(rr) / SCALE) + by))
            out[name] = {'note': spec['note'], 'curves': {}}
            for lab, pts in zip(spec['curves'], series):
                out[name]['curves'][lab] = {'t_kyr': [p[0] for p in pts],
                                            'd13C': [p[1] for p in pts]}
                if verbose and pts:
                    vv = [p[1] for p in pts]
                    print(f"  {name} {lab:13}: {len(pts):4d} points, "
                          f"start {vv[0]:+.2f}, end {vv[-1]:+.2f}, min {min(vv):+.2f}")
            continue
        resolved = [c for c in cols if len(runs_at(c)) == ncurve]
        if not resolved:
            raise RuntimeError(f"{name}: never resolved {ncurve} separate curves")
        # seed where the curves are furthest apart, which is where their
        # identities are least ambiguous
        seed = max(resolved, key=lambda c: (lambda r: max(r) - min(r))(runs_at(c)))

        def walk(direction):
            pos = list(runs_at(seed))
            vel = [0.0] * ncurve
            got = {k: [] for k in range(ncurve)}
            c = seed
            while col0 <= c < col1:
                rr = runs_at(c)
                if rr:
                    for k in range(ncurve):
                        pred = pos[k] + vel[k] * direction
                        best = min(rr, key=lambda r: abs(r - pred))
                        vel[k] = 0.7 * vel[k] + 0.3 * (best - pos[k]) * direction
                        pos[k] = best
                        got[k].append((ax * (c / SCALE) + bx,
                                       ay * (best / SCALE) + by))
                c += direction
            return got

        left, right = walk(-1), walk(+1)
        series = [sorted(left[k] + right[k]) for k in range(ncurve)]
        series = [[p for i, p in enumerate(ss) if i == 0 or p[0] != ss[i-1][0]]
                  for ss in series]

        out[name] = {'note': spec['note'], 'curves': {}}
        for lab, pts in zip(spec['curves'], series):
            tt = [p[0] for p in pts]
            vv = [p[1] for p in pts]
            out[name]['curves'][lab] = {'t_kyr': tt, 'd13C': vv}
            if verbose and tt:
                print(f"  {name} {lab:11}: {len(tt):4d} points, "
                      f"t {min(tt):5.1f}-{max(tt):5.1f} kyr, "
                      f"start {vv[0]:+.2f}, end {vv[-1]:+.2f}, min {min(vv):+.2f}")
    return out


# Figure 7 (page 17 of the PDF). Its curves are vector paths. Page coordinates
# of the axes, read from the tick marks of the figure:
F7 = dict(page=16,
          d13C_x=(148.79, 351.55),            # -6 and 0 per mil
          mass_y=(446.77, 114.01),            # 0 and 6.5 x 10^21 g
          pco2_x=(430.37, 462.29),            # 1e-3 and 1e-2 bar
          # time ticks on the mass axis: (page y, kyr)
          time_ticks=[(446.77, 0), (385.94, 10), (304.09, 30), (251.29, 50),
                      (210.67, 70), (180.22, 90), (161.94, 110), (144.68, 130),
                      (134.52, 150), (126.40, 170), (120.31, 190)],
          boundary_y=426.8)                   # top of the cap dolostone


def trace_fig7(doc, verbose=True):
    """Read the d13C and pCO2 curves of Figure 7 from its vector paths.

    The vertical axis is linear in carbonate mass, with time marked on it
    at uneven spacing. The axis is labelled 10^21 gC, but its 6.5 total only
    fits the model as grams of CaCO3, so that is how it is read here.
    """
    page = doc[F7['page']]
    paths = page.get_drawings()
    # the d13C curve is the one path made of Bezier segments; pCO2 is the
    # longest heavy (3 pt) polyline right of the d13C panel
    bez = [d for d in paths if d['items'] and all(i[0] == 'c' for i in d['items'])]
    assert len(bez) == 1, 'Figure 7: expected one Bezier path (d13C)'
    lines = [d for d in paths if d['items'] and (d.get('width') or 0) >= 2.5
             and all(i[0] == 'l' for i in d['items'])
             and min(i[1].x for i in d['items']) > F7['d13C_x'][1]]
    pco2_path = max(lines, key=lambda d: len(d['items']))

    (x6, x0), (y0, y65), (x3, x2) = F7['d13C_x'], F7['mass_y'], F7['pco2_x']
    ty = np.array([a for a, b in F7['time_ticks']])[::-1]
    tt = np.array([b for a, b in F7['time_ticks']], float)[::-1]
    d13 = lambda x: -6 + 6 * (x - x6) / (x0 - x6)
    mass = lambda y: 6.5 * (y0 - y) / (y0 - y65)
    tkyr = lambda y: np.interp(y, ty, tt)

    pts = []
    for it in bez[0]['items']:
        P = [np.array([q.x, q.y]) for q in it[1:]]
        for s in np.linspace(0, 1, 40):
            pts.append((1-s)**3*P[0] + 3*(1-s)**2*s*P[1] + 3*(1-s)*s**2*P[2] + s**3*P[3])
    pts = np.array(sorted(pts, key=lambda r: -r[1]))
    pc = []
    for it in pco2_path['items']:
        a, b = it[1], it[2]
        for s in np.linspace(0, 1, 10):
            pc.append((a.x + s * (b.x - a.x), a.y + s * (b.y - a.y)))
    pc = np.array(sorted(pc, key=lambda r: -r[1]))

    out = {'note': 'composite cap carbonate sequence; read from the vector '
                   'paths. Vertical axis linear in carbonate mass (labelled '
                   '10^21 gC, read as g CaCO3); time ticks map to it unevenly.',
           'time_ticks': {'mass_1e21g': [float(mass(a)) for a, b in F7['time_ticks']],
                          't_kyr': [b for a, b in F7['time_ticks']]},
           'dolostone_top': {'mass_1e21g': float(mass(F7['boundary_y'])),
                             't_kyr': float(tkyr(F7['boundary_y']))},
           'd13C': {'t_kyr': [round(float(v), 4) for v in tkyr(pts[:, 1])],
                    'mass_1e21g': [round(float(v), 4) for v in mass(pts[:, 1])],
                    'd13C': [round(float(v), 4) for v in d13(pts[:, 0])]},
           'pCO2': {'t_kyr': [round(float(v), 4) for v in tkyr(pc[:, 1])],
                    'mass_1e21g': [round(float(v), 4) for v in mass(pc[:, 1])],
                    'pCO2_bar': [float('%.4g' % 10 ** (-3 + (x - x3) / (x2 - x3)))
                                 for x in pc[:, 0]]}}
    if verbose:
        d = out['d13C']; i = int(np.argmin(d['d13C']))
        print(f"  fig7 d13C: {len(d['d13C'])} points, start {d['d13C'][0]:+.2f}, "
              f"min {d['d13C'][i]:+.2f} at {d['t_kyr'][i]:.1f} kyr, end {d['d13C'][-1]:+.2f}")
    return out


def main():
    pdf = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_PDF
    if not os.path.exists(pdf):
        sys.exit(f"paper PDF not found at {pdf}\n"
                 f"pass its path as an argument")
    print(__doc__)
    print(f"tracing {pdf}")
    out = trace(pdf)
    out['fig7'] = trace_fig7(pymupdf.open(pdf))
    here = os.path.dirname(os.path.abspath(__file__))
    fn = os.path.join(here, 'hs2003_published_curves.json')
    json.dump(out, open(fn, 'w'))
    print(f"\nwrote {fn}")

    # sanity check against the values quoted in the text
    print("\ncheck against the numbers quoted in the paper:")
    f3 = out['fig3']['curves']
    for lab, want in (('5 GtC/yr', -5.2), ('10 GtC/yr', -6.0), ('17 GtC/yr', -6.5)):
        v = f3[lab]['d13C'][-1]
        print(f"   Fig 3 {lab:10} end {v:+.2f}  text {want:+.1f}")
    f4 = out['fig4']['curves']
    for lab in f4:
        t = np.array(f4[lab]['t_kyr']); v = np.array(f4[lab]['d13C'])
        print(f"   Fig 4 {lab:13} " + "  ".join(
            f"{q}k:{np.interp(q, t, v):+.2f}" for q in (2, 5, 9, 15, 25, 50, 99)))
    f5 = out['fig5']['curves']
    for lab, wv, wt in (('0.1 GtC/yr', -6.2, 115.), ('0.3 GtC/yr', -4.3, 95.),
                        ('0.5 GtC/yr', -3.0, 38.)):
        v = np.array(f5[lab]['d13C']); t = np.array(f5[lab]['t_kyr'])
        i = int(np.argmin(v))
        print(f"   Fig 5 {lab:10} min {v.min():+.2f} @{t[i]:5.1f} kyr  "
              f"text {wv:+.1f} @{wt:.0f} (nadir may lie beyond the plotted 100 kyr)")
    f7 = out['fig7']
    print(f"   Fig 7 top of dolostone at {f7['dolostone_top']['t_kyr']:.1f} kyr; "
          + "  ".join(f"{q}k:{np.interp(q, f7['d13C']['t_kyr'], f7['d13C']['d13C']):+.2f}"
                      for q in (0, 10, 50, 100, 190)))


if __name__ == '__main__':
    main()
