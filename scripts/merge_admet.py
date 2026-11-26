"""
Merge the SwissADME output onto the docking results.

RUN from the Carthamus Project folder:
    python scripts/merge_admet.py

Needs: admet/swissadme_raw.csv     (downloaded from swissadme.ch)
       admet/admet_reference.csv   (selectivity + pocket contacts)

Writes: admet/admet_merged.csv     one row per compound, everything joined
        admet/admet_summary.txt    the readable summary

How to read the output, because these filters are routinely over-interpreted:

Lipinski, Veber, Egan, Muegge are rules of thumb for ORAL absorption. A
violation is not a failure; it means the compound is unlikely to be absorbed
well from the gut in its current form. Many useful drugs violate them.

PAINS and Brenk flag substructures that misbehave in screening assays.
Catechols and related polyphenol motifs trigger PAINS routinely, and so does
epalrestat, which is an approved drug. Treat an alert as a reason to be
careful with assay design, not as a verdict on the molecule.

The three control drugs are included for calibration. If a predictor marks
epalrestat, sorbinil and tolrestat as unsuitable, the predictor is wrong for
this chemical series, not the compounds.
"""
import csv
import os
import sys
from math import sqrt, erfc

RAW = "admet/swissadme_raw.csv"
REF = "admet/admet_reference.csv"
MERGED = "admet/admet_merged.csv"
SUMMARY = "admet/admet_summary.txt"

KEEP = ["MW", "TPSA", "#Rotatable bonds", "#H-bond donors", "#H-bond acceptors",
        "Consensus Log P", "ESOL Class", "GI absorption", "BBB permeant",
        "Pgp substrate", "CYP1A2 inhibitor", "CYP2C9 inhibitor",
        "CYP2D6 inhibitor", "CYP3A4 inhibitor", "Lipinski #violations",
        "Veber #violations", "Egan #violations", "Bioavailability Score",
        "PAINS #alerts", "Brenk #alerts", "Synthetic Accessibility"]

out = []


def say(s=""):
    out.append(s)
    print(s)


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


def pval(r, n):
    if abs(r) >= 1 or n < 3:
        return 0.0
    t = abs(r) * sqrt((n - 2) / (1 - r * r))
    return erfc(t / sqrt(2))


def num(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def main():
    for f in (RAW, REF):
        if not os.path.exists(f):
            sys.exit(f"Missing {f}")

    ad = {r["Molecule"].strip(): r
          for r in csv.DictReader(open(RAW, encoding="utf-8-sig"))}
    ref = list(csv.DictReader(open(REF, encoding="utf-8-sig")))

    unmatched = [r["id"] for r in ref if r["id"] not in ad]
    if unmatched:
        say(f"WARNING: no SwissADME row for: {', '.join(unmatched)}")
        say("")

    # ---------------------------------------------------------- merged file
    cols = ["id", "name", "selectivity", "confidence", "AKR1B1_mean",
            "AKR1B10_mean", "n_pocket_residues", "pocket_residues",
            "polar_pocket"] + KEEP + ["oral_ok", "smiles"]
    with open(MERGED, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in ref:
            a = ad.get(r["id"], {})
            row = {k: r.get(k, "") for k in
                   ("id", "name", "selectivity", "confidence", "AKR1B1_mean",
                    "AKR1B10_mean", "n_pocket_residues", "pocket_residues",
                    "polar_pocket", "smiles")}
            for k in KEEP:
                row[k] = a.get(k, "")
            row["oral_ok"] = ("yes" if a.get("Lipinski #violations") == "0"
                              and a.get("GI absorption") == "High" else "no")
            w.writerow(row)

    rows = [r for r in ref if r["id"] in ad]
    say("ADMET MERGED ONTO DOCKING RESULTS")
    say("=" * 100)
    say(f"{len(rows)} compounds.")
    say("")

    # ---------------------------------------------------------- calibration
    say("CALIBRATION - the three reference drugs")
    say("-" * 100)
    say(f"{'ID':<16}{'SEL':>7}{'MW':>8}{'Lip':>5}{'Bioav':>7}{'GI':>7}"
        f"{'PAINS':>7}{'Brenk':>7}  NAME")
    for r in rows:
        if not r["id"].startswith("CTRL"):
            continue
        a = ad[r["id"]]
        say(f"{r['id']:<16}{num(r['selectivity'],0):>+7.2f}{num(a['MW'],0):>8.1f}"
            f"{a['Lipinski #violations']:>5}{a['Bioavailability Score'] or '-':>7}"
            f"{a['GI absorption'][:4] or '-':>7}{a['PAINS #alerts']:>7}"
            f"{a['Brenk #alerts']:>7}  {r['name'][:30]}")
    say("These are real drugs. Whatever they score is the pass mark for this series.")
    say("")

    # ---------------------------------------------------------- blanks
    blanks = [r["id"] for r in rows if not ad[r["id"]].get("GI absorption")]
    if blanks:
        say("COMPOUNDS WITH NO ABSORPTION PREDICTION")
        say("-" * 100)
        for cid in blanks:
            say(f"   {cid}: SwissADME returned no BOILED-Egg result. This happens "
                f"for permanently charged species.")
            say(f"      SMILES as submitted: {ad[cid].get('Canonical SMILES','')}")
        say("   A compound with no absorption prediction cannot be presented as "
            "orally available.")
        say("   Check whether the charged form is the one that exists at pH 7.4.")
        say("")

    # ---------------------------------------------------------- independence
    say("IS THE SELECTIVITY RESULT JUST A SIZE EFFECT?")
    say("-" * 100)
    y = [num(r["selectivity"], 0) for r in rows]
    for lab, key in (("molecular weight", "MW"), ("TPSA", "TPSA"),
                     ("rotatable bonds", "#Rotatable bonds"),
                     ("H-bond donors", "#H-bond donors")):
        x = [num(ad[r["id"]][key], 0) for r in rows]
        rr = spearman(x, y)
        say(f"   selectivity vs {lab:<20} rho = {rr:+.3f}, p = {pval(rr,len(rows)):.3g}")
    say("   Weak correlations here mean selectivity is not a restatement of size,")
    say("   so any change in drug-likeness is a separate finding, not the same one.")
    say("")

    # ---------------------------------------------------------- pairs
    say("WHAT REMOVING THE SUGAR DOES TO ORAL DRUG-LIKENESS")
    say("-" * 100)
    byid = {r["id"]: r for r in rows}
    pairs = []
    for r in rows:
        cid = r["id"]
        stem = None
        if cid.endswith("_AGLYC"):
            stem = cid[:-len("_AGLYC")]
        elif "_HYD" in cid:
            stem = cid.split("_HYD")[0]
        if not stem:
            continue
        for parent in stem.split("_"):
            if parent in byid:
                pairs.append((parent, cid))

    say(f"{'PAIR':<28}{'dSEL':>7}   {'MW':>14} {'Lipinski':>12} {'GI absorption':>20}")
    flips = 0
    for p, c in pairs:
        A, B = ad[p], ad[c]
        ds = num(byid[c]["selectivity"], 0) - num(byid[p]["selectivity"], 0)
        gi = (A["GI absorption"] or "?", B["GI absorption"] or "?")
        if gi == ("Low", "High"):
            flips += 1
        say(f"{p + ' -> ' + c:<28}{ds:>+7.2f}   {num(A['MW'],0):>5.0f} -> {num(B['MW'],0):<5.0f} "
            f"{A['Lipinski #violations']:>5} -> {B['Lipinski #violations']:<5} "
            f"{gi[0]:>9} -> {gi[1]:<9}")
    say(f"   Gut absorption goes Low to High in {flips} of {len(pairs)} pairs.")
    say("")

    # ---------------------------------------------------------- alerts
    say("PAINS ALERTS")
    say("-" * 100)
    flagged = [r for r in rows if ad[r["id"]]["PAINS #alerts"] not in ("", "0")]
    say(f"   {len(flagged)} of {len(rows)} compounds flagged.")
    say("   Epalrestat, an approved drug, is among them. A PAINS alert on a")
    say("   catechol-type polyphenol is expected and is not a disqualification;")
    say("   it means assay interference must be controlled for if this is ever")
    say("   tested experimentally. Report the alerts, do not hide them, and do")
    say("   not use them to rank compounds.")
    say("")

    say("HOW TO USE THIS IN THE PAPER")
    say("-" * 100)
    say("   ADMET here is descriptive, not a selection step. The compounds were")
    say("   chosen by what the plant contains, not by predicted drug-likeness,")
    say("   and nothing was dropped on the basis of these numbers. Say so.")
    say("   These are predictions from models trained mostly on synthetic drug")
    say("   molecules; natural-product glycosides sit outside that training set.")

    with open(SUMMARY, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
    print(f"\nWritten: {MERGED}")
    print(f"         {SUMMARY}")


if __name__ == "__main__":
    main()
