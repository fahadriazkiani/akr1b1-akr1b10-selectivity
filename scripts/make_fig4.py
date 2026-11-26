"""
Compose Figure 4 from the two ChimeraX renders.

RUN from the Carthamus Project folder:
    python scripts/make_fig4.py

Needs: figures/fig4a_AKR1B1.png
       figures/fig4b_AKR1B10.png
       (both saved from ChimeraX with the same camera)

Writes: figures/fig4_binding_modes.png   300 dpi
        figures/fig4_binding_modes.pdf

Why the crop is computed from BOTH images together. ChimeraX writes the whole
viewport, so each render carries a large blank margin, and the margin differs
between the two because the ligands sit in different places. Cropping each
image to its own content would shift and rescale the panels relative to each
other, and the reader would no longer be comparing like with like. So the
content box is measured across both images, the union is taken, and that one
box is applied to both. The panels stay on a common frame of reference, which
is the whole point of a side-by-side.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

PANELS = [("figures/fig4a_AKR1B1.png", "a", "AKR1B1",
           "Thr113 · Ala299 · Leu300 · Cys303"),
          ("figures/fig4b_AKR1B10.png", "b", "AKR1B10",
           "Gln114 · Asn300 · Val301 · Ser304")]
OUT = "figures/fig4_binding_modes"
MM = 1 / 25.4
INK, MUTED = "#0b0b0b", "#52514e"
MARGIN = 40          # pixels of white kept around the content


def content_box(img, threshold=247):
    """Bounding box of everything that is not background white."""
    grey = np.asarray(img.convert("L"))
    ink = grey < threshold
    rows = np.where(ink.any(axis=1))[0]
    cols = np.where(ink.any(axis=0))[0]
    if not len(rows) or not len(cols):
        return None
    return cols[0], rows[0], cols[-1] + 1, rows[-1] + 1


def main():
    images = []
    for path, _, _, _ in PANELS:
        if not os.path.exists(path):
            sys.exit(f"missing {path} - save it from ChimeraX first")
        images.append(Image.open(path).convert("RGB"))

    sizes = {im.size for im in images}
    if len(sizes) != 1:
        print(f"   WARNING: the two renders are different sizes {sizes}.")
        print("   They must come from the same camera and the same width"
              " setting, or the panels will not be comparable.")

    boxes = [content_box(im) for im in images]
    if any(b is None for b in boxes):
        sys.exit("one of the images appears to be blank")

    # union of both content boxes, so one identical crop serves both
    l = max(0, min(b[0] for b in boxes) - MARGIN)
    t = max(0, min(b[1] for b in boxes) - MARGIN)
    r = min(images[0].width, max(b[2] for b in boxes) + MARGIN)
    bo = min(images[0].height, max(b[3] for b in boxes) + MARGIN)
    print(f"   content box used for both panels: "
          f"x {l}-{r}, y {t}-{bo}  ({r-l} x {bo-t} px)")
    for (path, _, _, _), box in zip(PANELS, boxes):
        print(f"      {os.path.basename(path):<24} own content "
              f"x {box[0]}-{box[2]}, y {box[1]}-{box[3]}")

    cropped = [im.crop((l, t, r, bo)) for im in images]

    aspect = (bo - t) / (r - l)
    width_mm = 170
    fig, axes = plt.subplots(1, 2, figsize=(width_mm * MM,
                                            width_mm * MM * aspect / 2 + 14 * MM))
    for ax, im, (_, letter, enzyme, residues) in zip(axes, cropped, PANELS):
        ax.imshow(np.asarray(im), interpolation="lanczos")
        ax.set_axis_off()
        ax.set_title(f"{letter}   {enzyme}", loc="left", fontsize=9,
                     fontweight="bold", color=INK, pad=4)
        ax.text(0.0, -0.03, residues, transform=ax.transAxes, fontsize=7,
                color=MUTED, ha="left", va="top")

    # push the panels to the edges; the default margins leave a dead band
    # between the images and the caption
    fig.subplots_adjust(wspace=0.04, left=0.01, right=0.99,
                        top=0.93, bottom=0.10)
    fig.text(0.5, -0.01,
             "Isorhamnetin, the top-ranked aglycone, in the two enzymes, "
             "drawn from one camera after superimposing the structures\n"
             "(backbone RMSD 0.728 Å over 303 aligned pairs). Blue: the four "
             "positions at which the enzymes differ. Green: the NADP cofactor.\n"
             "Orange: the docked pose. Hydrogens are hidden.",
             ha="center", va="top", fontsize=6.5, color=MUTED)

    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}.{ext}", dpi=300, bbox_inches="tight",
                    pad_inches=0.03, facecolor="white")
    plt.close(fig)
    print(f"\n   written: {OUT}.png and {OUT}.pdf")
    print("\n   Look at it before using it. The apparent orientation of a "
          "ligand\n   depends on the camera; the evidence for the difference "
          "is the contact\n   data in Figure 3 and the statistics, not how "
          "flat it looks here.")


if __name__ == "__main__":
    main()
