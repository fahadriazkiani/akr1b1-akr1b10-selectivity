# Results — draft v1

**Fahad Riaz · ORCID 0009-0003-6214-8094 · 25 November 2026**

Same arrangement as the Methods draft: rewrite this in your own voice, check
every number against the files, and clear the **[BRACKETED]** items.

Every figure quoted here came from `pocket_stats.txt`, `selectivity.csv`,
`admet_master.csv` or the ChimeraX log. Nothing is from memory.

---

## 3. Results

### 3.1 The docking protocol reproduces crystallographic poses

Redocking the co-crystallised ligand into its own receptor reproduced the
experimental pose in both structures: symmetry-corrected RMSD was 0.578 Å for
IDD594 in AKR1B1 and 0.232 Å for tolrestat in AKR1B10, against the 2.0 Å
threshold normally taken to indicate success.

Across three seeds the scoring converged tightly. The median standard
deviation of the top-ranked affinity was 0.014 kcal mol⁻¹ in AKR1B1 and
0.011 kcal mol⁻¹ in AKR1B10. Of 54 compounds, 51 agreed closely across all
three runs, two showed moderate spread, and one — J09 — exceeded
0.5 kcal mol⁻¹ and is flagged throughout as unreliable.

The reference drugs behaved as their pharmacology predicts. Epalrestat, the
only one of the three in clinical use as an aldose reductase inhibitor, was
the most AKR1B1-selective control at +1.90 kcal mol⁻¹. Tolrestat was the only
control predicted to prefer AKR1B10 (−0.27 kcal mol⁻¹), which is consistent
with its being the co-crystallised ligand of the AKR1B10 structure used here.
Sorbinil fell between them at +0.78 kcal mol⁻¹.

Superimposing the two prepared structures gave a backbone RMSD of 0.728 Å over
303 aligned atom pairs (1.029 Å across all 313). The two enzymes are therefore
near-identical in fold, which is the reason selectivity between them is
difficult and the reason a four-residue difference is worth examining.

### 3.2 Predicted affinity and selectivity across the library

Predicted AKR1B1 affinities ranged from −10.57 to −5.52 kcal mol⁻¹ (Table 1).
The three tightest binders were morin (−10.57), β-sitosterol (−10.30) and
apigenin (−10.17).

Selectivity ranged from +2.35 to −0.86 kcal mol⁻¹. Thirty-eight of the 54
compounds were predicted to favour AKR1B1 and sixteen to favour AKR1B10.
Four compounds exceeded epalrestat's selectivity: cyanidin (+2.35),
isorhamnetin (+2.20), morin (+2.11) and luteolin (+2.00).

**These four should not be read as superior candidates, and we do not present
them that way.** All four are polyphenols, and AutoDock Vina's scoring
function is known to over-reward this chemotype **[CITE — find a reference
for Vina over-scoring polyphenols; do not cite from memory]**. Flavonoid
inhibition of aldose reductase is also already reported **[CITE Yasir 2024 and
any others you found during the novelty search]**. The contribution of this
work is not the identification of these compounds but the relationship
described in Section 3.3.

Cyanidin requires a specific caveat. It was submitted as the flavylium cation,
the form described in the source literature, but that species predominates
only below approximately pH 3 and is not the form present at the pH 7.4 at
which the receptors were prepared. It is reported in Table 1 for completeness
and excluded from the ADMET analysis in Section 3.6, where three independent
tools were unable to characterise it.

### 3.3 Contact with the specificity pocket predicts selectivity

AKR1B1 and AKR1B10 differ at four positions lining the binding site
(Thr113→Gln, Ala299→Asn, Leu300→Val, Cys303→Ser). Whether a compound reaches
these positions was tested against its predicted selectivity across all 54
compounds. The residue set was fixed from the sequence alignment before any
result was examined.

The number of differing positions contacted in AKR1B1 correlated with
predicted selectivity: **Spearman ρ = +0.627, p = 3.93 × 10⁻⁷, n = 54**
(Figure 1a). Compounds contacting at least one of the four averaged
+0.70 kcal mol⁻¹ selectivity (n = 41) against −0.07 for those contacting none
(n = 13); Mann–Whitney U = 410, p = 0.0038.

Two controls were applied to test whether this reflects contact *location* or
something more trivial.

**It is not simply contact count.** Correlating selectivity against the total
number of residues contacted gave ρ = +0.360 (p = 0.0075), a margin of +0.267
below the four-position result (Figure 1b). Both panels use the same compounds
and the same axis.

**It does not depend on the residue cutoff.** A fifth site residue differs
between the enzymes, Cys80→Pro, lying further from the ligand (4.80 Å) than
the four of the primary set (≤ 3.93 Å). Including it changed the correlation
negligibly, from ρ = +0.627 to ρ = +0.630, because only one of the 54
compounds contacted that position at all; Cys80 alone showed no significant
relationship with selectivity (ρ = +0.150, p = 0.28). The margin over the null
model is likewise unchanged (+0.270 against +0.267).

**It is not simply tight binding.** Pocket contact correlated with selectivity
far more strongly than with raw affinity in either enzyme: ρ = −0.319
(p = 0.019) against AKR1B1 affinity, and ρ = +0.058 (p = 0.68, not
significant) against AKR1B10 affinity. Compounds reaching these positions bind
AKR1B1 somewhat more tightly and AKR1B10 no better at all — the behaviour
expected of a specificity determinant rather than of a generally better
binder.

The binary grouping is weaker than the correlation because Leu300 is contacted
by 41 of 54 compounds, so "contacts at least one of four" is nearly universal
and separates little. The graded count retains the signal; we report both
rather than only the stronger one.

**Exploratory, and identified as such.** Subdividing the four positions after
inspecting the data, the signal is carried by Cys303 (ρ = +0.720,
p = 8.6 × 10⁻¹⁰) and Thr113 (ρ = +0.529, p = 3.9 × 10⁻⁵), together reaching
ρ = +0.737 (p = 2.1 × 10⁻¹⁰). Ala299 alone was not significant (ρ = +0.178,
p = 0.20) and Leu300, despite being the most frequently contacted, was the
weakest discriminator (ρ = +0.399). That the one conservative substitution of
the four (Leu→Val, hydrophobic to hydrophobic, no change in hydrogen-bonding
capacity) is also the least informative is internally consistent, but this
subdivision was not pre-specified and is offered as a hypothesis for
follow-up, not as a result.

For comparison, contact with the conserved anion-binding site (Trp20, Tyr48,
Val47) showed no relationship with selectivity (ρ = −0.187, p = 0.18),
as expected of residues identical in both enzymes.

Of 887 candidate contacts in AKR1B1 and 861 in AKR1B10, 15% and 10%
respectively appeared in only one of three docking runs and were discarded,
leaving 758 and 777 reproducible contacts (Figure 3).

### 3.4 Deglycosylation moves the two chemotypes in opposite directions

Fifteen glycoside–product pairs allowed the effect of the sugar to be assessed
within matched structures (Figure 2). The direction of the effect depended on
the aglycone chemotype.

For the nine flavonoid and phenolic glycosides, removing the sugar increased
predicted AKR1B1 selectivity by +0.81 kcal mol⁻¹ on average (range −1.19 to
+2.46). For the six spiro sesquiterpene fucosides it *decreased* selectivity
by −0.65 kcal mol⁻¹ (range −1.49 to −0.13) — every one of the six moved in
that direction.

Across the fifteen pairs, the number of differing positions gained on
deglycosylation correlated with the change in selectivity (ρ = +0.552,
p = 0.033). The four pairs with the largest gains — isorhamnetin (+2.46),
quercetin from each of its two glycosides (+2.06 and +1.77) and
6-hydroxykaempferol (+1.25) — all gained contact with both Thr113 and Cys303,
and none of the remaining eleven pairs did.

A second, independent effect runs the same way. Removing the sugar moved gut
absorption from Low to High in **[CHECK: 8 of 15 pairs per merge_admet.py;
confirm whether you report this over all 15 pairs or only the 7 flavonoid/
phenolic ones, and say which]**, and reduced Lipinski violations from one to
three down to zero for every flavonoid and phenolic glycoside. The six
sesquiterpene fucosides already satisfied both criteria and did not change.

These two effects are not restatements of each other. Selectivity showed no
relationship with molecular weight (ρ = −0.162, p = 0.24), topological polar
surface area (ρ = +0.101, p = 0.47), rotatable bonds (ρ = −0.232, p = 0.086)
or hydrogen-bond donors (ρ = +0.055, p = 0.69), so the selectivity shift is
not a size effect, while the drug-likeness shift largely is.

### 3.5 Predicted binding modes

Figure 4 shows isorhamnetin, the top-ranked aglycone, in both enzymes from a
single camera after superimposition. In AKR1B1 the flavonoid ring system lies
against Thr113, Ala299, Leu300 and Cys303; in AKR1B10 the pose is rotated and
the corresponding positions Gln114 and Ser304 are no longer engaged.

We note explicitly that the apparent magnitude of this reorientation depends
on the viewing direction, and that the quantitative basis for the difference
is the contact analysis of Section 3.3 rather than the figure. Figure 4
illustrates the result; it does not establish it.

### 3.6 Predicted ADMET and toxicity

Predictions for the twelve most AKR1B1-selective compounds and the three
reference drugs are given in Table 2. The reference drugs are included
throughout so that predictions can be read against known clinical outcomes,
and three of those comparisons are informative.

**ProTox-3.0 identified hepatotoxicity for tolrestat and for no other control.**
Tolrestat is the only compound in the set withdrawn from clinical use for
liver injury **[CITE the withdrawal]**; epalrestat and sorbinil were predicted
non-hepatotoxic. No compound in the plant library was predicted hepatotoxic.

**Epalrestat, a marketed drug, carries a PAINS alert.** Ten of 54 compounds
were flagged, six of them catechol-bearing polyphenols, for which PAINS
filters are known to fire frequently **[CITE]**. Alerts are reported here and
were not used to rank or exclude any compound.

**Sorbinil was predicted AMES-positive** by pkCSM, as were isorhamnetin, morin
and coumarin. Sorbinil reached clinical trials.

Taken together, these three cases set the interpretive limit: an alert in this
compound class distinguishes molecules far less reliably than it appears to,
and we draw no ranking from them.

Of the plant compounds, **piperine was the only one flagged by several tools
at once** — predicted hERG-active by Pred-hERG with all five sub-models inside
the applicability domain, hepatotoxic by pkCSM, neurotoxic by ProTox and
acutely orally toxic by StopTox. It is the one compound in the set for which
the predictions converge on a concern.

The flavonoid aglycones were otherwise unremarkable: zero Lipinski violations,
high predicted gut absorption and bioavailability scores of 0.55, comparable
to the reference drugs.

**An important limitation of the hERG predictions.** Pred-hERG reports whether
each sub-model's prediction falls inside its applicability domain. For the
reference drugs, four or five of five did. For most flavonoids, none or one
did — quercetin, morin, 6-hydroxykaempferol and 4-hydroxybenzoic acid returned
0 of 5. The "inactive" calls for these compounds are therefore weakly
supported, and we report them as such rather than as evidence of cardiac
safety. The model appears to handle drug-like molecules well and simply has
not seen this chemotype.

Cyanidin could not be characterised: pkCSM rejected it, SwissADME returned no
absorption prediction, and Pred-hERG placed it entirely outside the
applicability domain. All three are consequences of the permanently charged
flavylium form, and reinforce the protonation caveat of Section 3.2.

---

## Notes for you, not for the paper

**Placeholders to clear:** a citation for Vina over-scoring polyphenols; the
prior flavonoid/aldose-reductase literature from your novelty search; the
tolrestat withdrawal; a reference for PAINS firing on catechols; and the one
numerical check in Section 3.4 about how many pairs you report the
absorption shift over.

**What makes this Results section unusual, and worth not flattening when you
rewrite.** It reports a pre-specified test, then immediately tries to break it
two ways and says so. It labels its own exploratory analysis as exploratory.
It states where the binary test is weaker than the correlation instead of
quoting only the better number. And it uses the controls to limit its own
conclusions rather than to flatter them. Most docking papers do none of this.
Reviewers notice.

**One thing I would cut if a journal demands fewer words:** Section 3.5 could
compress to three sentences, because Figure 4 carries it. Do not cut the two
control paragraphs in 3.3 — they are the reason the main claim stands up.

**A question you should answer before the Discussion.** Why Cys303 and Thr113
rather than Ala299? You have a chemical story available — both are
substitutions that change hydrogen-bonding capacity, whereas Leu→Val does not
— but Ala→Asn also adds hydrogen-bonding capacity and it did *not* correlate.
Either you find a structural reason for that asymmetry, or you say plainly
that you do not have one. Both are acceptable. Inventing one is not.
