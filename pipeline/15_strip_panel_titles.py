# 15_strip_panel_titles.py ----
# Final pass of the figure chain (run AFTER 14_standardize_letters.py):
# erase the renderer's in-panel titles, which duplicate the figure legends
# (every caption identifies its panels, so the titles are redundant). The erase is a
# geometry-preserving image operation on the assembled canvases: the panel
# layout, the redrawn lowercase letters, and the lettering table of
# 14_standardize_letters.py all stay valid, and re-running the chain
# 13_figures.R -> assemble_figures.py -> 14 -> 15 produces the
# figures exactly. Each rectangle is checked before erasing: it must contain
# letter-like ink (a title) and NO ink within 2 px of its border ring.
# Usage: python pipeline/15_strip_panel_titles.py [--apply] [FigX...tif]
#        (dry run by default: reports ink counts per rectangle; passing
#        canvas filenames processes only those - e.g. to strip a canvas
#        of the full canvas layout)

import os
import sys

import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "figures")

# Per-figure erase rectangles (x0, x1, y0, y1) on the 4110-px canvases,
# measured from the assembled TIFFs. Recalibrated 2026-12-26 for the
# base_size 8 -> 10 re-render: the in-panel titles grew ~25% (and Fig4's bar
# panel moved up ~300 px with the wider base-10 autocrop bbox), so 13 of the
# old rectangles no longer enclosed their titles.
FIGS = {
    "Fig2_pca_volcano_heatmap.tif": {           # main-text Fig. 2 (a PCA, b volcano, c heatmap)
        "a": (383, 1428, 176, 266),
        "b": (2397, 3353, 177, 265),
        "c": (520, 2600, 1838, 1958),
    },
    "Fig4_candidates.tif": {                    # main-text Fig. 3 (a Venn, b candidate bars)
        "b": (412, 2601, 1861, 1967),           # panel a (Venn) has no title; +243 px after the label fix
    },
    "Fig6_ml_screening.tif": {                  # main-text Fig. 4 (a-e)
        # a/c/d re-measured 2026-12-27 for the k-grid 1:23 re-render (the
        # top-row panels re-flowed; d's title widened with the 2-hub boxplot)
        "a": (424, 1353, 174, 267),
        # b/c x extents re-measured 2026-12-28 (r14): the display-level HGNC
        # mapping (HIST1H4B -> H4C2) narrowed the xgb panel's y-axis label
        # column and the patchwork top row re-flowed. The b title moved right
        # (glyphs now at x 1766..2737, past the old x1 2735) and the c title
        # left (glyphs at 3104..3920, its opening 'X' sat outside the old
        # x0 3126). x1 2757 keeps the ring 5 px clear of the redrawn 'c'
        # letter (x 2764..2827).
        "b": (1746, 2757, 174, 268),
        "c": (3084, 3940, 174, 268),
        "d": (423, 1397, 1774, 1855),
        "e": (2800, 3935, 1755, 1862),   # 2026-12-27: right edge extended over the reflowed title's closing paren (ink to x3916; panel border at x4018)
    },
    "Fig7_validation.tif": {                    # main-text Fig. 5 (b calibration, c DCA; a has no title)
        "b": (197, 2010, 3598, 3701),
        "c": (2570, 3650, 3470, 3545),
    },
    "Fig8_immune.tif": {                         # main-text Fig. 6 (a boxplots, b correlation heatmap)
        "a": (376, 2925, 130, 220),
        "b": (500, 3040, 2815, 2920),
    },
    "Fig9_scrna_localization.tif": {            # main-text Fig. 7 (a-d)
        "a": (389, 726, 177, 257),
        "b": (2522, 3105, 177, 257),
        "c": (391, 1070, 1741, 1807),
        "d": (2226, 2905, 1741, 1807),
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
