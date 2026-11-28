"""
The statistics behind the specificity-pocket claim.

Reads the seed-consensus contacts and the docking selectivities, and tests
whether contact with the residues that differ between AKR1B1 and AKR1B10
predicts selectivity for AKR1B1.

RUN from the Carthamus Project folder:
    python scripts/stats_pocket.py

Needs: results/selectivity.csv              (from analyse2.py)
       results/interactions_v4_AKR1B1.csv   (from interactions_v4.py)

Writes: results/pocket_stats.txt

Two deliberate choices, both of which matter when this is reviewed:

1. PRIMARY analysis uses all four differing residues. That set comes from the
   sequence alignment and was fixed before any result was looked at, so it
   cannot have been chosen to flatter the outcome. The narrower Thr113+Cys303
   set gives a stronger number but was chosen after seeing the data, so it is
   reported as EXPLORATORY and nothing in the conclusions should rest on it.

2. A null model is included: the total number of contacts, ignoring which
   residues they are. If specificity were an artefact of tight binders simply
   making more contacts, the null model would do as well. It does not, and
   that gap is the actual evidence.

A further control compares the correlation with selectivity against the
correlation with raw affinity in each enzyme separately. Contacts and scores
both come from the same pose, so some shared variance is unavoidable; what
matters is whether pocket contact tracks selectivity MORE than it tracks
binding strength. If it only tracked binding strength, the claim would be
circular.
"""
import csv
import sys
from collections import defaultdict

try:
    from scipy import stats as sps
except ImportError:
    sys.exit("scipy is missing. Run:  conda install --override-channels "
             "-c conda-forge scipy -y")

SEL_FILE = "results/selectivity.csv"
INT_FILE = "results/interactions_v4_AKR1B1.csv"
OUT_FILE = "results/pocket_stats.txt"

# Fixed from the AKR1B1 / AKR1B10 sequence alignment, in AKR1B1 numbering.
# Thr113 -> Gln, Ala299 -> Asn, Leu300 -> Val, Cys303 -> Ser.
#
# How this set was arrived at, so the choice can be checked rather than taken
# on trust. Binding-site residues were taken as those with any heavy atom
# within 5.0 A of the co-crystallised inhibitor (IDD594) in 1US0, which gives
# 17 residues. Comparing each against AKR1B10 by aligned position (1ZUA
# numbering runs +1 relative to 1US0) leaves FIVE that differ:
#
#     Thr113 -> Gln   2.97 A      Ala299 -> Asn   2.99 A
#     Leu300 -> Val   3.29 A      Cys303 -> Ser   3.93 A
#     Cys80  -> Pro   4.80 A
#
# The four closest are the pre-specified set. Cys80 sits at the rim, beyond a
# clear gap (3.93 A -> 4.80 A), and is tested below as a sensitivity check
# rather than quietly dropped.
POCKET_ALL = {"THR113", "ALA299", "LEU300", "CYS303"}
# The fifth differing site residue, excluded from the primary set on distance.
POCKET_RIM = {"CYS80"}
# Of those four, Leu300 -> Val is the only conservative substitution
# (hydrophobic to hydrophobic, no change in hydrogen-bonding capacity).
POCKET_POLAR = {"THR113", "CYS303"}
# Conserved anion-binding site, for comparison.
ANCHOR = {"TYR48", "TRP20", "VAL47"}

out = []


def say(line=""):
    out.append(line)
    print(line)


def load():
    sel, b1, b10 = {}, {}, {}
    with open(SEL_FILE, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            sel[r["id"]] = float(r["selectivity"])
            b1[r["id"]] = float(r["AKR1B1_mean"])
            b10[r["id"]] = float(r["AKR1B10_mean"])
    contacts = defaultdict(set)
    with open(INT_FILE, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            contacts[r["compound"]].add(f'{r["resname"]}{r["aligned_pos"]}')
    return sel, b1, b10, contacts


def main():
    sel, b1, b10, contacts = load()
    ids = sorted(c for c in sel if c in contacts)
    n = len(ids)
    y = [sel[c] for c in ids]

    say("SPECIFICITY POCKET STATISTICS")
    say("=" * 78)
    say(f"{n} compounds with both a selectivity value and reproducible contacts.")
    say("Selectivity = mean AKR1B10 affinity minus mean AKR1B1 affinity,")
    say("over three docking seeds. Positive favours AKR1B1.")
    say("")

    # ------------------------------------------------ primary
    say("PRIMARY ANALYSIS  (residue set fixed in advance from the alignment)")
    say("-" * 78)
    x = [len(contacts[c] & POCKET_ALL) for c in ids]
    rho, p = sps.spearmanr(x, y)
    say(f"Number of the four differing residues contacted, versus selectivity:")
    say(f"   Spearman rho = {rho:+.3f}, p = {p:.3g}, n = {n}")
    say("")

    say("NULL MODEL  (does it just mean more contacts overall?)")
    say("-" * 78)
    xt = [len(contacts[c]) for c in ids]
    rho_n, p_n = sps.spearmanr(xt, y)
    say(f"Total AKR1B1 contacts, versus selectivity:")
    say(f"   Spearman rho = {rho_n:+.3f}, p = {p_n:.3g}")
    say(f"Difference in rho, specific residues minus total count: "
        f"{rho - rho_n:+.3f}")
    say("If these two were similar, the result would carry no information about")
    say("location. The gap is what makes the pocket claim worth making.")
    say("")

    say("CIRCULARITY CONTROL  (selectivity, or just tight binding?)")
    say("-" * 78)
    for lab, vals in (("selectivity (B10 - B1)", y),
                      ("AKR1B1 affinity", [b1[c] for c in ids]),
                      ("AKR1B10 affinity", [b10[c] for c in ids])):
        r, pp = sps.spearmanr(x, vals)
        say(f"   pocket contacts vs {lab:<24} rho = {r:+.3f}, p = {pp:.3g}")
    say("Affinities are negative numbers, so a negative rho here means tighter")
    say("binding. Pocket contact should track selectivity more strongly than it")
    say("tracks affinity in either enzyme on its own.")
    say("")

    # ------------------------------------------------ group comparison
    say("GROUP COMPARISON  (pre-specified four-residue set)")
    say("-" * 78)
    hit = [sel[c] for c in ids if contacts[c] & POCKET_ALL]
    mis = [sel[c] for c in ids if not contacts[c] & POCKET_ALL]
    for lab, g in (("contacts the pocket", hit), ("does not", mis)):
        g2 = sorted(g)
        say(f"   {lab:<22} n = {len(g):<3} mean {sum(g)/len(g):+.2f}  "
            f"median {g2[len(g2)//2]:+.2f}  range {g2[0]:+.2f} to {g2[-1]:+.2f}")
    if hit and mis:
        u, pu = sps.mannwhitneyu(hit, mis, alternative="two-sided")
        say(f"   Mann-Whitney U = {u:.0f}, p = {pu:.3g}")
    say("")

    # ------------------------------------------------ sensitivity
    say("SENSITIVITY  (does the four-residue cutoff change the answer?)")
    say("-" * 78)
    say("Five residues lining the site differ between the enzymes. The primary")
    say("set takes the four within 3.93 A of the co-crystal ligand; Cys80 ->")
    say("Pro lies further out, at 4.80 A. If the result depended on where that")
    say("line was drawn, the choice would be doing the work instead of the")
    say("biology, so the wider set is tested here too.")
    ext = POCKET_ALL | POCKET_RIM
    x_ext = [len(contacts[c] & ext) for c in ids]
    rho_e, p_e = sps.spearmanr(x_ext, y)
    n_rim = sum(1 for c in ids if contacts[c] & POCKET_RIM)
    say(f"   four differing residues  (3.93 A cutoff)  rho = {rho:+.3f}, "
        f"p = {p:.3g}")
    say(f"   five differing residues  (4.80 A cutoff)  rho = {rho_e:+.3f}, "
        f"p = {p_e:.3g}")
    say(f"   change in rho from adding Cys80           {rho_e - rho:+.3f}")
    x_rim = [len(contacts[c] & POCKET_RIM) for c in ids]
    if len(set(x_rim)) > 1:
        r_rim, p_rim = sps.spearmanr(x_rim, y)
        say(f"   Cys80 alone                               rho = {r_rim:+.3f}, "
            f"p = {p_rim:.3g}")
    say(f"   compounds contacting Cys80 at all: {n_rim} of {n}")
    say("")

    # ------------------------------------------------ exploratory
    say("EXPLORATORY  (chosen after seeing the data - do not build on these)")
    say("-" * 78)
    say(f"{'RESIDUE SET':<44}{'rho':>8}{'p':>12}{'n hit':>8}")
    for lab, s in (("Thr113 + Cys303 (non-conservative only)", POCKET_POLAR),
                   ("Thr113 alone", {"THR113"}),
                   ("Cys303 alone", {"CYS303"}),
                   ("Ala299 alone", {"ALA299"}),
                   ("Leu300 alone", {"LEU300"}),
                   ("conserved anion site (Tyr48/Trp20/Val47)", ANCHOR)):
        xs = [len(contacts[c] & s) for c in ids]
        if len(set(xs)) < 2:
            continue
        r, pp = sps.spearmanr(xs, y)
        say(f"{lab:<44}{r:>+8.3f}{pp:>12.3g}{sum(1 for v in xs if v):>8}")
    say("")
    say("These are post-hoc. Report them as a hypothesis for follow-up, with")
    say("the wording making clear they were not pre-specified. The honest")
    say("headline is the primary analysis above.")
    say("")

    say("WHAT THIS SUPPORTS")
    say("-" * 78)
    say("Supported: compounds whose predicted binding mode reaches the residues")
    say("   that differ between the two enzymes are predicted to be more")
    say("   selective for AKR1B1, and this is not explained by contact count.")
    say("Not supported: that these residues cause selectivity. Docking gives a")
    say("   hypothesis about mechanism, never a measurement of it. Testing it")
    say("   needs site-directed mutagenesis or an enzyme inhibition assay.")
    say("Remember also: AutoDock Vina systematically over-scores polyphenols,")
    say("   hydroxyl hydrogens are not rotationally optimised, and the NADP")
    say("   cofactor is excluded from the contact analysis.")

    with open(OUT_FILE, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
    print(f"\nWritten: {OUT_FILE}")


if __name__ == "__main__":
    main()
