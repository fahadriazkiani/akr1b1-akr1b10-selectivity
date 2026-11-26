"""
Build the publication figures.

RUN from the Carthamus Project folder:
    python scripts/make_figures2.py

Needs: results/selectivity.csv
       results/interactions_v4_AKR1B1.csv
       results/interactions_v4_AKR1B10.csv
       results/interaction_pairs_v4.csv
       admet/admet_reference.csv

Writes into figures/ , each as PNG at 300 dpi for submission and PDF for
scaling without loss:

    fig1_pocket_correlation   the main result, two panels
    fig2_deglycosylation      what removing the sugar does, by chemotype
    fig3_contact_map          which positions each compound touches, both enzymes

RESIDUES ARE MATCHED BY ALIGNED POSITION, NOT BY NAME. This matters and an
earlier draft of this script got it wrong. The four positions that differ
carry different residue names in the two enzymes - position 113 is threonine
in AKR1B1 and glutamine in AKR1B10, 299 is alanine against asparagine, 300
leucine against valine, 303 cysteine against serine. Matching on the name
would silently report zero contacts at all four positions in AKR1B10, which
is false. Each panel of figure 3 therefore prints the residue name belonging
to its own enzyme, over a shared position.

Design choices, so they can be defended or changed deliberately:

The three category colours are blue #2a78d6, orange #eb6834 and aqua #1baf7a.
That set was checked for colour-vision deficiency across every pair, not just
neighbouring ones, because a scatter puts all three on screen at once: worst
deuteranopia separation 9.2, worst normal-vision separation 24.0, both above
threshold. A fourth colour would have broken it, so the control drugs are
marked by shape and a written label rather than a fourth hue. Every marker
carries a thin dark edge, which keeps the aqua legible on white paper.

Legends sit outside the plotting area. In the first draft the legend sat on
top of the data and collided with a point label.
"""
import os
import csv
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = "figures"
MM = 1 / 25.4

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, FAINT, EMPTY = "#0b0b0b", "#52514e", "#d8d7d2", "#f2f1ee"

POCKET_POS = [113, 299, 300, 303]      # the positions that differ
CONSERVED_POS = [20, 48, 79, 111]      # conserved active site, for comparison

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7,
    "axes.titlesize": 8, "axes.labelsize": 7.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "grid.color": FAINT, "grid.linewidth": 0.5,
    "figure.dpi": 150, "savefig.dpi": 300,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
})


# ------------------------------------------------------------------- data
def load():
    sel = {}
    with open("results/selectivity.csv", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            sel[r["id"]] = float(r["selectivity"])

    # contacts keyed by ALIGNED POSITION; resname kept separately per enzyme
    pos = {"AKR1B1": defaultdict(set), "AKR1B10": defaultdict(set)}
    resname = {"AKR1B1": {}, "AKR1B10": {}}
    for tgt in pos:
        with open(f"results/interactions_v4_{tgt}.csv", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                if not r["aligned_pos"]:
                    continue
                p = int(r["aligned_pos"])
                pos[tgt][r["compound"]].add(p)
                resname[tgt][p] = r["resname"].title()

    names = {}
    try:
        with open("admet/admet_reference.csv", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                names[r["id"]] = r["name"]
    except OSError:
        pass

    pairs = []
    try:
        with open("results/interaction_pairs_v4.csv", encoding="utf-8-sig") as fh:
            pairs = list(csv.DictReader(fh))
    except OSError:
        pass
    return sel, pos, resname, names, pairs


def spearman(x, y):
    n = len(x)
    def rank(v):
        o = sorted(range(n), key=lambda i: v[i]); r = [0.0] * n; i = 0
        while i < n:
            j = i
            while j + 1 < n and v[o[j + 1]] == v[o[i]]:
                j += 1
            a = (i + j) / 2 + 1
            for k in range(i, j + 1):
                r[o[k]] = a
            i = j + 1
        return r
    rx, ry = rank(x), rank(y)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = (sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)) ** 0.5
    return num / den if den else 0.0


def group_of(cid, parents):
    if cid.startswith("CTRL"):
        return "control"
    if cid.endswith("_AGLYC") or "_HYD" in cid:
        return "product"
    if cid in parents:
        return "glycoside"
    return "other"


GROUP_STYLE = {
    "other":     (AQUA, "s", "Other plant constituent"),
    "glycoside": (BLUE, "o", "Glycoside"),
    "product":   (ORANGE, "^", "Aglycone or hydrolysis product"),
    "control":   ("none", "D", "Reference drug"),
}


def spread(values, minimum_gap):
    """Nudge overlapping label positions apart, keeping their order."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = list(values)
    for k in range(1, len(order)):
        prev, cur = order[k - 1], order[k]
        if out[cur] - out[prev] < minimum_gap:
            out[cur] = out[prev] + minimum_gap
    return out


# ------------------------------------------------------- figure 1
def figure1(sel, pos, names, parents):
    ids = sorted(sel, key=lambda c: -sel[c])
    y = np.array([sel[c] for c in ids])
    n_pocket = np.array([len(pos["AKR1B1"][c] & set(POCKET_POS)) for c in ids])
    n_total = np.array([len(pos["AKR1B1"][c]) for c in ids])
    rho_p = spearman(list(n_pocket), list(y))
    rho_t = spearman(list(n_total), list(y))

    fig, axes = plt.subplots(1, 2, figsize=(170 * MM, 80 * MM))
    rng = np.random.default_rng(42)

    for ax, xv, rho, xlabel, title, jitter in (
        (axes[0], n_pocket, rho_p,
         "Differing positions contacted in AKR1B1 (of 4)",
         "a   Specificity-pocket contact", True),
        (axes[1], n_total, rho_t,
         "Total positions contacted in AKR1B1",
         "b   Null model: contact count alone", False),
    ):
        ax.axhline(0, color=FAINT, lw=0.8, zorder=1)
        ax.grid(axis="y", zorder=0)
        ax.set_axisbelow(True)

        for grp in ("other", "glycoside", "product", "control"):
            colour, marker, label = GROUP_STYLE[grp]
            idx = [i for i, c in enumerate(ids) if group_of(c, parents) == grp]
            if not idx:
                continue
            xs = xv[idx].astype(float)
            if jitter:
                xs = xs + rng.uniform(-0.17, 0.17, size=len(idx))
            ax.scatter(xs, y[idx], s=30 if grp != "control" else 44,
                       facecolor=colour, edgecolor=INK,
                       linewidth=0.7 if grp != "control" else 1.1,
                       marker=marker, alpha=0.95, zorder=3,
                       label=label if ax is axes[0] else None)

        ctrl = [(i, c) for i, c in enumerate(ids) if c.startswith("CTRL")]
        ys = spread([y[i] for i, _ in ctrl], 0.26)
        for (i, c), yy in zip(ctrl, ys):
            ax.annotate(names.get(c, c).split()[0],
                        xy=(xv[i], y[i]),
                        xytext=(xv[i] + (0.22 if jitter else 0.7), yy),
                        fontsize=6.5, color=INK, va="center", ha="left",
                        zorder=4,
                        arrowprops=dict(arrowstyle="-", lw=0.5, color=MUTED,
                                        shrinkA=0, shrinkB=2))

        ax.set_xlabel(xlabel)
        ax.set_title(title, loc="left", color=INK, fontweight="bold", pad=6)
        ax.text(0.97, 0.04, f"Spearman $\\rho$ = {rho:+.3f}\nn = {len(ids)}",
                transform=ax.transAxes, ha="right", va="bottom",
                fontsize=7, color=MUTED)

    axes[0].set_xticks([0, 1, 2, 3, 4])
    axes[0].set_xlim(-0.6, 4.9)
    axes[0].set_ylabel("Predicted selectivity, AKR1B10 − AKR1B1 (kcal mol$^{-1}$)")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, -0.09), handletextpad=0.4, columnspacing=1.6)
    fig.text(0.5, -0.17,
             "Positive selectivity favours aldose reductase. Panel b uses the same "
             "compounds and the same vertical axis,\nso the weaker trend there is "
             "what makes the pocket result in panel a worth reporting.",
             ha="center", fontsize=6.5, color=MUTED)
    save(fig, "fig1_pocket_correlation")
    return rho_p, rho_t


# ------------------------------------------------------- figure 2
def figure2(pairs):
    if not pairs:
        print("   no pair file, skipping figure 2")
        return
    # The chemotype column was derived from the parent compound, which puts the
    # two caffeoylquinic ester hydrolysis products in with the flavonoids. They
    # are a different bond being broken, so they are separated here.
    def chem(r):
        if "_HYD" in r["aglycone"]:
            return "ester"
        return "sesq" if r["parent"].startswith("S") else "flav"

    style = {"flav": (BLUE, "Flavonoid / phenolic glycoside"),
             "sesq": (ORANGE, "Sesquiterpene fucoside"),
             "ester": (AQUA, "Caffeoylquinic ester (hydrolysis)")}

    fig, ax = plt.subplots(figsize=(120 * MM, 95 * MM))
    ax.axhline(0, color=FAINT, lw=0.8, zorder=1)
    ax.grid(axis="y", zorder=0)
    ax.set_axisbelow(True)

    rows, seen = [], set()
    for r in pairs:
        try:
            y0, y1 = float(r["sel_parent"]), float(r["sel_product"])
        except (ValueError, KeyError):
            continue
        k = chem(r)
        colour, label = style[k]
        ax.plot([0, 1], [y0, y1], color=colour, lw=1.4, alpha=0.85, zorder=2,
                label=label if label not in seen else None,
                solid_capstyle="round")
        seen.add(label)
        ax.scatter([0, 1], [y0, y1], s=22, facecolor=colour, edgecolor=INK,
                   linewidth=0.6, zorder=3)
        if abs(y1 - y0) >= 1.0:
            # C06 and C12 share one aglycone, so two lines end on the same
            # point; label that endpoint once, not twice
            txt = r["aglycone"].replace("_AGLYC", "").replace("_", " ")
            if txt not in {t for _, t, _ in rows}:
                rows.append((y1, txt, colour))

    if rows:
        rows.sort(key=lambda t: t[0])
        placed = spread([t[0] for t in rows], 0.17)
        for (yv, txt, colour), yy in zip(rows, placed):
            ax.annotate(txt, xy=(1.02, yv), xytext=(1.12, yy),
                        fontsize=6, color=INK, va="center", ha="left",
                        arrowprops=dict(arrowstyle="-", lw=0.5, color=MUTED,
                                        shrinkA=0, shrinkB=1))

    ax.set_xlim(-0.12, 1.62)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Intact glycoside", "Sugar removed"])
    ax.set_ylabel("Predicted selectivity, AKR1B10 − AKR1B1 (kcal mol$^{-1}$)")
    ax.set_title("Deglycosylation moves the chemotypes in opposite directions",
                 loc="left", color=INK, fontweight="bold", pad=8)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=1,
              frameon=False, handletextpad=0.6, labelspacing=0.3)
    save(fig, "fig2_deglycosylation")


# ------------------------------------------------------- figure 3
def figure3(sel, pos, resname):
    ids = sorted(sel, key=lambda c: -sel[c])
    cols = POCKET_POS + CONSERVED_POS

    fig, axes = plt.subplots(1, 2, figsize=(150 * MM, 210 * MM), sharey=True,
                             gridspec_kw={"wspace": 0.06})
    for ax, tgt in zip(axes, ("AKR1B1", "AKR1B10")):
        grid = np.array([[1.0 if p in pos[tgt][c] else 0.0 for p in cols]
                         for c in ids])
        ax.imshow(grid, cmap=matplotlib.colors.ListedColormap([EMPTY, BLUE]),
                  aspect="auto", vmin=0, vmax=1, interpolation="nearest")
        for x in range(len(cols) + 1):
            ax.axvline(x - 0.5, color="white", lw=0.9)
        for yy in range(len(ids) + 1):
            ax.axhline(yy - 0.5, color="white", lw=0.5)
        ax.axvline(len(POCKET_POS) - 0.5, color=INK, lw=1.3)

        ax.set_xticks(range(len(cols)))
        # each panel names the residue belonging to ITS OWN enzyme
        ax.set_xticklabels([f"{resname[tgt].get(p, '?')}{p}" for p in cols],
                           rotation=90, fontsize=6.5)
        ax.set_title(tgt, loc="left", color=INK, fontweight="bold", pad=6)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0)

    axes[0].set_yticks(range(len(ids)))
    axes[0].set_yticklabels([f"{c}  {sel[c]:+.2f}" for c in ids], fontsize=5.2)
    axes[0].set_ylabel("Compound, ordered by predicted selectivity", labelpad=2)

    # placed below the axes box; bbox="tight" on save pulls it into the canvas
    fig.text(0.5, -0.012,
             "Left of the black rule: the four positions where the enzymes differ, "
             "each panel labelled with its own residue.\n"
             "Right of it: four conserved active-site residues, for comparison. "
             "A filled square means the contact\nwas reproduced in at least two of "
             "three docking runs.",
             ha="center", va="top", fontsize=6.5, color=MUTED)
    save(fig, "fig3_contact_map")


# ------------------------------------------------------------------- io
def save(fig, stem):
    os.makedirs(OUT, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{stem}.{ext}"))
    plt.close(fig)
    print(f"   {stem}.png and .pdf")


def main():
    sel, pos, resname, names, pairs = load()
    parents = {r["parent"] for r in pairs}
    print(f"{len(sel)} compounds, {len(pairs)} pairs")
    print("residue at each differing position:")
    for p in POCKET_POS:
        print(f"   {p:>4}  AKR1B1 {resname['AKR1B1'].get(p,'?'):<5}"
              f"AKR1B10 {resname['AKR1B10'].get(p,'?')}")
    print("\nwriting figures/")
    rho_p, rho_t = figure1(sel, pos, names, parents)
    figure2(pairs)
    figure3(sel, pos, resname)
    print(f"\nFigure 1 reports rho = {rho_p:+.3f} for the pocket and "
          f"{rho_t:+.3f} for the null model.")
    print("These must match results/pocket_stats.txt.")


if __name__ == "__main__":
    main()
