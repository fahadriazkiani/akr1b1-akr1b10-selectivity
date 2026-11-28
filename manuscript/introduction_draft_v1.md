# Introduction — draft v1

> Draft for internal review. `[CITE: …]` marks a place where a reference is
> required. None have been inserted and none should be invented.
> `[VERIFY: …]` marks a factual claim that must be checked against a source
> before submission — these are claims I could not confirm, not claims I am
> asserting.

---

Chronic hyperglycaemia drives a set of complications — retinopathy,
neuropathy and nephropathy — that account for much of the long-term morbidity
of diabetes mellitus [CITE: diabetic complications epidemiology]. One of the
mechanisms linking high glucose to tissue damage is the polyol pathway. When
glucose concentrations exceed what hexokinase can handle, flux is diverted
through aldose reductase (AKR1B1; EC 1.1.1.21), which reduces glucose to
sorbitol at the expense of NADPH. Sorbitol accumulates intracellularly and
crosses membranes poorly, producing osmotic stress, while the consumption of
NADPH limits regeneration of reduced glutathione and leaves the cell less able
to handle oxidative insult [CITE: polyol pathway mechanism]. Tissues that take
up glucose independently of insulin — the lens, retina, peripheral nerve and
glomerulus — are precisely those where the pathway runs hardest and where the
clinical damage appears.

This makes AKR1B1 an attractive drug target, and it has been pursued for more
than four decades. The outcome has been poor. Of the aldose reductase
inhibitors that reached clinical development, most were withdrawn or abandoned:
tolrestat was withdrawn after reports of liver injury [CITE: tolrestat
withdrawal], sorbinil was associated with hypersensitivity reactions [CITE:
sorbinil hypersensitivity], and others failed to show convincing efficacy at
tolerated doses. Epalrestat remains the only aldose reductase inhibitor in
clinical use, and its approval is limited to a small number of countries
[CITE: epalrestat approval status]. For a target with a mechanism this well
understood, that is a conspicuous record of failure.

Part of the explanation lies in selectivity. AKR1B1 has a close paralogue,
AKR1B10, which is expressed in the adrenal gland, small intestine and colon,
and which reduces retinals and a range of cytotoxic carbonyl compounds
[CITE: AKR1B10 function and tissue distribution]. Inhibiting it is not a
neutral event: AKR1B10 contributes to retinoid homeostasis and to the
detoxification of reactive aldehydes, and it is markedly upregulated in several
carcinomas [CITE: AKR1B10 in cancer]. An inhibitor intended for chronic
administration in diabetes that also blocks AKR1B10 is therefore carrying an
avoidable liability, and the degree to which the older inhibitors
discriminated between the two enzymes was in several cases not established
until long after they entered development [VERIFY: timeline of AKR1B10
characterisation relative to ARI development].

Achieving that discrimination is structurally difficult. The two enzymes share
the (β/α)₈ TIM-barrel fold characteristic of the aldo-keto reductase
superfamily, bind the same NADP⁺ cofactor, and possess active sites that are
similar in shape and largely identical in composition [CITE: AKR superfamily
structure; VERIFY: AKR1B1/AKR1B10 sequence identity figure]. In the present
work, superposing the two crystal structures used here gives an RMSD of
0.728 Å over 303 aligned Cα pairs — the proteins are, for practical purposes,
the same shape. Within the inhibitor-binding site, four positions differ:
Thr113, Ala299, Leu300 and Cys303 in AKR1B1 correspond to Gln, Asn, Val and Ser
in AKR1B10. Any selectivity that an inhibitor achieves must ultimately derive
from those four positions, since there is little else to distinguish the two
cavities. The specificity pocket formed in part by residues 113 and 300 has
been described as the principal determinant of inhibitor selectivity in this
family [CITE: specificity pocket AKR1B1], but the proposition is more often
asserted than tested across a compound set.

Plant secondary metabolites, and polyphenols in particular, have been a
recurring source of aldose reductase inhibitors, and several flavonoids are
established inhibitors in vitro [CITE: flavonoid aldose reductase inhibition].
*Carthamus oxyacantha* M. Bieb. (Asteraceae) is a wild thistle distributed
across South and Central Asia, used in traditional medicine in the region
[CITE: C. oxyacantha ethnobotany], and its constituents have been characterised
in several phytochemical studies [CITE: Baban 2024; Johansen 2011; Dilshad
2015]. Its reported constituents include flavonoid aglycones and glycosides,
phenolic acids, iridoid glycosides, lignans and a series of spiro-sesquiterpene
glycosides — a chemically diverse set, which makes it useful for a comparative
question even independently of any interest in the species itself.
[VERIFY: whether C. oxyacantha constituents have previously been evaluated
against AKR1B1 or AKR1B10 — a literature search is required before any novelty
claim is made.]

Computational screening of plant constituents against disease targets is now
routine, and the typical study follows a fixed shape: dock a library against a
single protein, rank by predicted affinity, run the top compounds through an
ADMET filter, and nominate the survivors as leads. Such studies are
straightforward to produce and difficult to evaluate, because the central
quantity — a docking score — is known to be weakly correlated with measured
affinity, and because a ranking cannot be wrong in any way the study itself can
detect. Conspicuously, the paralogue that defeated the clinical programme is
usually absent: compounds are scored against AKR1B1 alone, and selectivity,
which is the actual unsolved problem, is not assessed at all.

The present study is framed differently. Rather than asking which constituents
of *C. oxyacantha* bind AKR1B1 most tightly, it asks a structural question with
a predetermined answer condition: **does reaching the four positions that
differ between AKR1B1 and AKR1B10 predict selectivity for AKR1B1?** The four
residues were identified from the sequence alignment before any docking result
was examined, so the hypothesis is pre-specified rather than extracted from the
data. Fifty-four compounds — constituents reported from the species, aglycones
generated for each glycoside so that the contribution of the sugar could be
assessed within matched pairs, and three reference drugs of known clinical
outcome — were docked into both enzymes across three independent random seeds,
and their binding-site contacts were determined by interaction fingerprinting.

Because a positive correlation is easy to obtain and hard to interpret, the
analysis was built around attempts to break it. A null model tests whether the
relationship reflects the specific positions contacted or merely the total
number of contacts. A circularity control tests whether the descriptor tracks
selectivity or simply tracks tight binding in either enzyme. A conserved region
of the site, identical in both proteins, is analysed alongside the differing
positions as an internal negative control, since a site common to both enzymes
should not be able to discriminate between them. The three reference drugs are
carried through every stage so that the predictions can be read against known
clinical outcomes rather than in isolation.

No compound examined here was tested experimentally, and nothing in what
follows is a measurement. What is offered is a mechanistic hypothesis,
quantified across a compound set, together with the controls needed to judge
how much weight it will bear and a specific proposal for the experiments that
would confirm or refute it.
