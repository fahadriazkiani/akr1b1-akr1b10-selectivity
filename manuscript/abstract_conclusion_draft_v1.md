# Title, Abstract, Keywords and Conclusion — draft v1

> Draft for internal review. All figures quoted here are taken from
> `results/pocket_stats.txt` and `results/selectivity.csv`. If any analysis is
> re-run, re-check them. No references are cited in an abstract, so there are
> no `[CITE:]` markers in that section.

---

## Title

The working title, as a question, is unusual for a journal and strong for a
repository. Three options, in descending order of directness:

1. **Does reaching the specificity pocket predict AKR1B1/AKR1B10 selectivity?
   A comparative docking study of *Carthamus oxyacantha* constituents**
   Keeps the question. Memorable, and honest about what was tested. Some
   editors dislike interrogative titles; most do not.

2. **Contact with the four divergent binding-site residues predicts predicted
   AKR1B1 selectivity over AKR1B10 across 54 *Carthamus oxyacantha*
   constituents**
   States the finding. Clumsy on "predicts predicted", which would need
   rewording, but it is the most informative form.

3. **A pre-specified structural hypothesis for AKR1B1/AKR1B10 selectivity,
   tested across 54 *Carthamus oxyacantha* constituents by comparative
   docking and interaction fingerprinting**
   Leads with the methodological point, which is the paper's real
   contribution. Longest of the three.

Recommendation: option 1 for the preprint, option 3 if a journal objects to a
question.

---

## Abstract

> Unstructured, 245 words. Elsevier journals typically cap at 250, so there
> is almost no slack — check the count again after any edit.

Aldose reductase (AKR1B1) catalyses the first step of the polyol pathway and
has been a target in diabetic complications for four decades, yet only one
inhibitor is in clinical use. A recurring obstacle is the paralogue AKR1B10,
which shares the same fold and an almost identical active site and whose
inhibition is undesirable. The two enzymes differ at only a few binding-site
positions, so selectivity must derive from those positions, and we tested
whether reaching them predicts it. Of the seventeen residues lining the
inhibitor site in 1US0, five differ between the enzymes; the four closest to
the ligand — Thr113→Gln, Ala299→Asn, Leu300→Val and Cys303→Ser — were fixed as
the specificity-pocket set before any docking result was examined. Fifty-four
constituents of *Carthamus oxyacantha*, including aglycones generated for each
glycoside and three reference drugs, were docked into both enzymes across
three random seeds, and contacts were assigned by interaction fingerprinting.
The number of differing positions contacted correlated with predicted
selectivity (Spearman ρ = +0.627, p = 3.9 × 10⁻⁷, n = 54). The correlation was
not reproduced by total contact count (ρ = +0.360), did not depend on the
residue cutoff (ρ = +0.630), and tracked selectivity rather than affinity,
being absent against AKR1B10 affinity (ρ = +0.058, p = 0.68). Removing the
sugar from matched glycoside pairs altered selectivity in opposite directions
depending on compound class. No compound was tested experimentally; these
results are a hypothesis, and mutagenesis of Cys303 and Thr113 would test it.

---

## Keywords

> Six, covering target, method, system and finding. Most Elsevier journals
> accept 1–7.

aldose reductase; AKR1B10; isoform selectivity; molecular docking; interaction
fingerprinting; *Carthamus oxyacantha*

---

## Conclusion

Across 54 constituents of *Carthamus oxyacantha* docked into both AKR1B1 and
AKR1B10, the number of the four divergent binding-site positions a compound
contacts predicts its predicted selectivity for AKR1B1. The relationship
survives the three controls applied against it: it is stronger than a null
model built on total contact count, it is unchanged when the residue set is
widened to include the fifth and more distant divergent residue, and it tracks
the difference between the two enzymes rather than binding strength in either
one, being absent altogether against AKR1B10 affinity. A region of the site
that is conserved between the enzymes shows no relationship with selectivity,
as a region incapable of discriminating between them should not.

The most selective compounds are flavonoid aglycones, and within matched
glycoside/aglycone pairs the effect of removing the sugar reverses by compound
class — increasing selectivity throughout the flavonoid, iridoid and lignan
series and decreasing it throughout the spiro-sesquiterpene series. Pooled
across all pairs these cancel, which is a reminder that the aggregate figure
would have concealed the effect rather than revealed it.

What this study establishes is a quantified, controlled structural hypothesis;
what it does not establish is causation. No enzyme assay and no mutagenesis
were performed, docking scores are not measurements, and the scoring function
used is known to favour the chemical class that dominates the top of the
ranking. The decisive experiment is specific and modest in scope:
substituting Cys303 and Thr113 in AKR1B1 for their AKR1B10 counterparts should
abolish the predicted selectivity of the top-ranked compounds if these
residues are its basis. All structures, poses, contact fingerprints, scripts
and statistics are deposited so that the prediction can be checked before it
is tested.
