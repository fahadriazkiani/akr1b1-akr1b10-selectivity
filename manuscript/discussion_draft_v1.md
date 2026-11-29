# Discussion — draft v1

> Draft for internal review. Bracketed `[CITE: …]` markers are places where a
> reference is required; none have been inserted, and none should be invented.
> Numbers in this draft are taken from `results/pocket_stats.txt`,
> `results/selectivity.csv` and `tables/table2_admet.csv`. If any analysis is
> re-run, re-check them before submission.

---

## 9.1 Molecular basis of AKR1B1 versus AKR1B10 selectivity

The question fixed before any result was examined was whether reaching the four
binding-site positions that differ between AKR1B1 and AKR1B10 — 113, 299, 300
and 303 — predicts selectivity for AKR1B1. Across 54 compounds it does, at
Spearman ρ = +0.627 (p = 3.93 × 10⁻⁷). Compounds contacting at least one of the
four positions (n = 41) had a mean predicted selectivity of +0.70 kcal mol⁻¹,
against −0.07 for those contacting none (n = 13; Mann–Whitney U = 410,
p = 0.0038).

A correlation of that size invites two immediate objections, and both were
tested rather than argued away.

The first is that the result may be an artefact of contact count: a compound
making more contacts of any kind might simply look better everywhere. Total
AKR1B1 contact count does correlate with selectivity, but substantially more
weakly (ρ = +0.360, p = 0.0075). The gap of +0.267 between the specific and the
non-specific measure is what carries the claim. Location matters beyond number.

The second is circularity. Selectivity here is a difference between two docking
scores, so a descriptor that tracked affinity in general would track the
difference as well. It does not behave that way. Pocket contact correlates
modestly with AKR1B1 affinity (ρ = −0.319, p = 0.019; negative because
affinities are negative numbers, so this indicates tighter binding) and not at
all with AKR1B10 affinity (ρ = +0.058, p = 0.68). Compounds that reach these
positions bind AKR1B1 somewhat more tightly and AKR1B10 no better than anything
else. That asymmetry is the signature expected of a specificity determinant,
and is not what a general affinity proxy would produce.

A third observation supports the same reading from the opposite direction. The
conserved anion-binding site that anchors carboxylate inhibitors in both
enzymes — Tyr48, Trp20, Val47 — shows no relationship with selectivity at all
(ρ = −0.187, p = 0.18, n = 46). This is the expected negative result: a site
that is identical in both proteins cannot discriminate between them, however
important it is for binding. That the analysis recovers this, rather than
finding significance everywhere, is a check on the method itself.

Within the four positions, the contributions are uneven, and the following is
**exploratory**: the subdivision was chosen after inspecting the data and is
reported as a hypothesis, not a result. Cys303 alone accounts for most of the
signal (ρ = +0.720, n = 24), followed by Thr113 (ρ = +0.529, n = 18); together
they reach ρ = +0.737. Ala299 shows no significant relationship (ρ = +0.178,
p = 0.20). The two positions that carry the signal are also the two
non-conservative substitutions — Cys→Ser exchanges a polarisable thiol for a
smaller, harder hydroxyl, and Thr→Gln replaces a short β-branched side chain
with a longer amide that projects further into the cavity. Whether that
chemical reasoning is the explanation or merely consistent with it cannot be
settled by docking, and the ordering should be treated as a target for
mutagenesis rather than as a finding.

One compound argues against reading the relationship too strictly. Epalrestat,
the only aldose reductase inhibitor in clinical use, is predicted to be
strongly AKR1B1-selective (+1.90 kcal mol⁻¹) while contacting only two of the
four positions. Pocket contact is therefore not the sole route to selectivity,
and the correlation — though strong across the set — is not deterministic for
any individual compound.

## 9.2 Structure–activity relationships

The three reference drugs behave in a way that is at least consistent with what
is known of them. Epalrestat, which is marketed, is the most AKR1B1-selective
of the three (+1.90). Sorbinil, which reached clinical trials, is modestly
selective (+0.78). Tolrestat, which was withdrawn, is the only one of the three
predicted to prefer AKR1B10 (−0.27). Tolrestat was withdrawn for hepatotoxicity
rather than for a selectivity failure [CITE: tolrestat withdrawal], so this
should not be presented as the model recovering the clinical outcome; it is a
coincidence of direction worth noting and no more.

Among the plant constituents, the most selective compounds are flavonoid
aglycones: cyanidin (+2.35), isorhamnetin (+2.20), morin (+2.11), luteolin
(+2.00) and quercetin (+1.84). All except isorhamnetin contact all four
differing positions.

The matched glycoside/aglycone pairs were generated deliberately so the
contribution of the sugar could be tested within otherwise identical
structures. Pooled across all eleven pairs, removing the sugar changes
selectivity by a mean of only +0.17 kcal mol⁻¹ — effectively nothing. That
pooled figure is misleading, and the reason is a clean separation by compound
class that was **not predicted in advance**:

| Series | Pairs | Mean change | Direction |
|---|---|---|---|
| Flavonoid and iridoid glycosides (C-series) | 4 | +1.16 | 4 of 4 increase |
| Lignan glycoside (J07 → trachelogenin) | 1 | +1.12 | increase |
| Spiro-sesquiterpene glycosides (S-series) | 6 | −0.65 | 0 of 6 increase |

The separation is complete: every flavonoid, iridoid and lignan aglycone is
more AKR1B1-selective than its parent glycoside, and every spiro-sesquiterpene
aglycone is less so. The largest single shift is isorhamnetin 3-O-glucoside →
isorhamnetin, from −0.26 to +2.20. Quercetin is the aglycone of both C06 and
C12 and so has no single parent; against either it also shows a large increase.

A plausible reading, offered as a hypothesis, is that the two classes use the
sugar differently. In the flavonoid series the glycoside may be too large to
let the aromatic core settle deep enough to reach positions 113 and 303, so
removing it unmasks contacts that were sterically blocked. In the
spiro-sesquiterpene series the sugar may itself be making the discriminating
contacts, so removing it removes the basis for discrimination. With six and
five pairs respectively this is a direction for further work, not a conclusion,
and it would be straightforward to test computationally by comparing the
contact fingerprints of each pair directly.

The practical implication, if it holds, is that the relevant species in a plant
extract may not be the one that was isolated and characterised. Flavonoid
glycosides are extensively hydrolysed by gut microbiota and intestinal
β-glucosidases before absorption [CITE: flavonoid glycoside hydrolysis], so for
the C-series the aglycone is arguably the more physiologically relevant
molecule to be modelling in the first place.

## 9.3 Candidate compounds and the experiments needed to test them

No compound here should be described as a lead. Nothing was measured; every
number in this study is a prediction, and the ADMET results were used
descriptively and never to rank, select or exclude a compound.

With that stated, the compounds that would be tested first are the flavonoid
aglycones at the top of Table 1 — cyanidin, isorhamnetin, morin, luteolin and
quercetin — because they combine the largest predicted selectivity with contact
at all or most of the four differing positions, which is the mechanism this
study is about.

Two caveats attach to that shortlist. First, empirical docking scores
correlate only weakly with measured affinity and tend to favour larger,
hydrogen-bond-rich ligands [CITE: docking scoring function limitations] — a
description that fits every compound in this shortlist, all of which are
polyphenols. Their absolute affinities should not be trusted. Selectivity is
more defensible than affinity here, because it is a difference between two
scores produced by the same scoring function on two closely related proteins,
so a systematic bias affecting both largely cancels — but this reasoning
protects the ranking, not the magnitudes. Second, cyanidin
was submitted as the flavylium cation, which predominates only below about
pH 3 and is not the species present at pH 7.4; three of the five ADMET tools
could not characterise it. Its position at the top of the table should be
treated with particular caution.

Among the ADMET predictions, only piperine draws converging warnings: it is the
single compound in the shortlist predicted hERG-active, and it is the only one
for which that call rests on all five sub-models being within the applicability
domain. It is also predicted acutely toxic by the oral route. The reference
drugs provide the calibration that makes these alerts interpretable rather than
alarming — epalrestat, an approved drug, carries a PAINS alert and is the only
shortlist compound predicted acutely toxic by inhalation; sorbinil is predicted
mutagenic. In silico alerts attach readily to approved drugs, which is why they
are reported here and not used to filter.

Three experiments would test the central claim, in increasing order of effort:

1. **Enzyme inhibition assays** against recombinant AKR1B1 and AKR1B10,
   reporting the IC50 ratio rather than either value alone. This is the direct
   test of the predicted selectivity ordering and requires no structural work.
2. **Site-directed mutagenesis** of AKR1B1, substituting the two positions that
   carry most of the exploratory signal — C303S and T113Q, singly and in
   combination — to produce an AKR1B1 that is locally AKR1B10-like. If these
   residues are the determinant, selectivity for the top compounds should fall
   towards unity. This is the experiment that would confirm or refute the
   mechanism rather than the ranking.
3. **Molecular dynamics with MM-GBSA rescoring** of the top complexes, to test
   whether the predicted poses are stable and whether the contacts at positions
   113 and 303 persist rather than appearing only in a static docked pose.

The second is the one that matters. The first establishes whether the
predictions are right; only the second establishes whether the stated reason is
right.

## 9.4 Limitations

The limitations are stated plainly because they bound what can be claimed.

**No experimental validation.** No enzyme assay and no mutagenesis were
performed. Docking produces a hypothesis about mechanism, never a measurement
of one.

**No molecular dynamics.** Poses were not refined or tested for stability. The
partial cancellation of systematic scoring error in a difference measure
mitigates this but does not replace it.

**Scoring function bias.** Empirical scoring functions correlate weakly with
measured affinity and tend to reward larger, hydrogen-bond-rich ligands, and
the most selective compounds here are polyphenols, which fit that description.
Hydroxyl hydrogens are not rotationally optimised during docking, so some
hydrogen bonds are likely missed — a limitation that falls hardest on exactly
these compounds. Absolute affinities should therefore carry less weight than
the selectivity differences, which are less exposed to a bias affecting both
enzymes equally.

**The cofactor is excluded from the contact analysis**, although NADP⁺ was
present in both receptors during docking and forms one wall of the inhibitor
site. Contacts reported here are protein–ligand only.

**Protonation.** Cyanidin was modelled as the flavylium cation, which is not
the species present at the pH at which the receptors were prepared.

**The residue-level subdivision in Section 9.1 is exploratory**, as is the
class-dependence of deglycosylation in Section 9.2. Both were observed after
inspecting the data. The pre-specified analysis is the four-residue set taken
together, and that is the result the paper rests on.

**One ADMET pair is not independent.** ProTox-3.0 returned identical
predictions across all 39 endpoints for luteolin and 6-hydroxykaempferol,
including the same predicted LD50, despite computing distinct descriptors for
each; both submissions were verified from the SMILES recorded in the reports.
The two compounds evidently reach the same nearest neighbours in the model's
training data. No conclusion depends on it.

Finally, the compound library is drawn from three phytochemistry reports of
*Carthamus oxyacantha* [CITE: Baban 2024; Johansen 2011; Dilshad 2015] and is
not an exhaustive account of the species' constituents. Compounds not reported
in those studies, and any present below the detection limits of the methods
used, are absent from this analysis by construction.
