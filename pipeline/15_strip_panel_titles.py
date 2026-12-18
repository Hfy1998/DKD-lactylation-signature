# 15_strip_panel_titles.py ----
# Final pass of the submission figure chain (run AFTER 14_standardize_letters.py):
# erase the renderer's in-panel titles, which duplicate the figure legends
# (every caption identifies its panels, so the titles are redundant; external
# review round 2026-12-17/18, author-approved batch A34). The erase is a
# geometry-preserving image operation on the assembled canvases: the panel
# layout, the redrawn lowercase letters, and the lettering table of
# 14_standardize_letters.py all stay valid, and re-running the chain
# 13_figures.R -> assemble_figures.py -> 14 -> 15 reproduces the submitted
# figures exactly. Each rectangle is verified before erasing: it must contain
# letter-like ink (a title) and NO ink within 2 px of its border ring.
# Usage: python pipeline/15_strip_panel_titles.py [--apply] [FigX...tif]
#        (dry run by default: reports ink counts per rectangle; passing
#        canvas filenames processes only those - e.g. to strip a canvas
#        that was added to FIGS after the others were already applied)

import os
import sys

import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "figures")

# Per-figure erase rectangles (x0, x1, y0, y1) on the 4110-px canvases,
# measured from the assembled TIFFs (274/275/276 series, 2026-12-18).
FIGS = {
    "Fig2_pca_volcano_heatmap.tif": {           # submission Fig. 2 (a PCA, b volcano, c heatmap)
        "a": (300, 1420, 148, 245),
        "b": (2300, 3340, 148, 245),
        "c": (520, 2600, 1838, 1958),
    },
    "Fig4_candidates.tif": {                    # submission Fig. 3 (a Venn, b candidate bars)
        "b": (310, 2090, 1955, 2068),           # panel a (Venn) has no title
    },
    "Fig6_ml_screening.tif": {                  # submission Fig. 4 (a-e)
        "a": (300, 1300, 148, 240),
        "b": (1620, 2700, 148, 240),
        "c": (3020, 3910, 148, 240),
        "d": (300, 1340, 1762, 1850),
        "e": (2800, 3890, 1760, 1860),
    },
    "Fig7_validation.tif": {                    # submission Fig. 5 (b calibration, c DCA; a has no title)
        "b": (200, 2000, 3590, 3705),
        "c": (2570, 3650, 3470, 3545),
    },
    "Fig8_immune.tif": {                         # submission Fig. 6 (a boxplots, b correlation heatmap)
        "a": (300, 2880, 100, 200),
        "b": (500, 3040, 2815, 2920),
    },
    "Fig9_scrna_localization.tif": {            # submission Fig. 7 (a-d)
        "a": (320, 1500, 150, 240),
        "b": (2470, 3120, 150, 240),
        "c": (300, 1060, 1695, 1775),
        "d": (2190, 2920, 1695, 1775),
    },
}


def rect_report(gray, x0, x1, y0, y1):
    """(ink_px_inside, ink_px_in_border_ring, letter_comps_inside) for one rectangle."""
    ring = 2
    inner = gray[y0:y1, x0:x1]
    ink_in = int((inner < 150).sum())
    # 2-px ring just OUTSIDE each edge (clipped to the canvas)
    H, W = gray.shape
    ringmask = np.zeros_like(gray, bool)
    ringmask[max(0, y0 - ring):y0, max(0, x0 - ring):min(W, x1 + ring)] = True
    ringmask[y1:min(H, y1 + ring), max(0, x0 - ring):min(W, x1 + ring)] = True
    ringmask[max(0, y0 - ring):min(H, y1 + ring), max(0, x0 - ring):x0] = True
    ringmask[max(0, y0 - ring):min(H, y1 + ring), x1:min(W, x1 + ring)] = True
    ink_ring = int((gray < 150)[ringmask].sum())
    dark = inner < 150
    if not dark.any():
        comps = 0
    else:
        from scipy import ndimage
        lab, n = ndimage.label(dark)
        comps = 0
        for i in range(1, n + 1):
            m = lab == i
            ys, xs = np.where(m)
            h, w = ys.max() - ys.min() + 1, xs.max() - xs.min() + 1
            if 8 <= h <= 110 and 4 <= w <= 80 and m.sum() >= 40:
                comps += 1
    return ink_in, ink_ring, comps


def main():
    args = sys.argv[1:]
    apply = "--apply" in args
    only = [a for a in args if a.endswith(".tif")]   # optional canvas filter
    problems = []
    for fname, rects in FIGS.items():
        if only and fname not in only:
            continue
        path = os.path.join(SRC, fname)
        im = Image.open(path)
        rgb = np.array(im.convert("RGB"))
        gray = np.array(im.convert("L"))
        print(fname)
        changed = False
        for tag, (x0, x1, y0, y1) in rects.items():
            ink_in, ink_ring, comps = rect_report(gray, x0, x1, y0, y1)
            ok = ink_in > 400 and ink_ring == 0 and comps >= 4
            print("  %s x %d..%d y %d..%d  ink=%5d ring=%3d letters=%2d  %s"
                  % (tag, x0, x1, y0, y1, ink_in, ink_ring, comps, "OK" if ok else "REFUSED"))
            if not ok:
                problems.append((fname, tag))
                continue
            if apply:
                rgb[y0:y1, x0:x1] = 255
                changed = True
        if apply and changed and not problems:
            for attempt in range(6):
                try:
                    Image.fromarray(rgb).save(path, format="TIFF",
                                              dpi=im.info.get("dpi", (600, 600)),
                                              compression="tiff_lzw")
                    break
                except OSError:
                    import time
                    time.sleep(0.8)
            else:
                raise SystemExit(f"{fname}: save failed (file locked?)")
        im.close()
    if problems:
        print("REFUSED rectangles:", problems)
        raise SystemExit("dry run found problems - nothing applied" if not apply else "partial apply")
    if apply:
        print("TITLES_STRIPPED")
    else:
        print("DRY RUN OK - re-run with --apply")


if __name__ == "__main__":
    main()
