# Title page and back matter — draft v1

> Draft for internal review. `[FILL: …]` marks something only you can supply.
> The CRediT statement below is **provisional** and must be checked against
> what was actually done before submission — see the note under it.

---

## Title page

**Title**

Does reaching the specificity pocket predict AKR1B1/AKR1B10 selectivity?
A comparative docking study of *Carthamus oxyacantha* constituents

**Authors**

Fahad Riaz <sup>1,\*</sup>, Fakhra Iqbal <sup>1</sup>

**Affiliation**

<sup>1</sup> Independent Researcher, [FILL: city], Pakistan

> If either of you holds any current affiliation — an alumni association with
> your degree-awarding institution does not count, but an unpaid research
> attachment, a visiting position or a current enrolment does — give that
> instead. Claiming an institution you are not currently attached to is a
> misrepresentation that is trivially checked, and "Independent Researcher"
> is an accepted and unremarkable affiliation.

**Correspondence**

Fahad Riaz — fahadriazkiani@gmail.com

**ORCID**

Fahad Riaz — 0009-0003-6214-8094
Fakhra Iqbal — 0009-0007-4357-6797

---

## Author Contributions (CRediT)

> **PROVISIONAL.** This describes the division of work as planned. Before
> submission, check each term against what each author actually did and delete
> anything that did not happen. Most journals now ask each author to confirm
> their own entry, and several require it in writing. A contribution statement
> is a declaration, not a formality.

**F.R.:** Conceptualization; Methodology; Software; Formal analysis;
Investigation; Data curation; Visualization; Writing – original draft; Project
administration.

**F.I.:** Validation; Data curation; Writing – review & editing.

> **Validation and Data curation are now earned, not planned.** F.I.
> independently re-transcribed all 15 Pred-hERG predictions from the source
> images without reference to the existing records; the two transcriptions
> agreed on every compound across pKi, pIC50, applicability-domain assignment
> and the final random-forest call (see Methods). Her reading also recorded
> the applicability-domain status of each of the five sub-models separately,
> which is now part of `admet/predherg_results.csv`.
>
> **Writing – review & editing remains provisional** until F.I. has reviewed
> the full manuscript. If she drafts a section rather than revising one, add
> Writing – original draft and name the section.

---

## Data Availability Statement

All data, analysis code and intermediate results supporting this study are
openly available.

The complete analysis archive — the compound library with SMILES verification
status and provenance, 3D ligand conformers and docking inputs, prepared
receptors and the protein preparation record, all 324 docking poses
(54 compounds × 2 targets × 3 random seeds), seed-consensus interaction
fingerprints, the statistical analysis and its output, the raw records
returned by all five ADMET prediction tools, the figures and tables, and the
scripts and conda environment needed to regenerate everything downstream of
docking — is deposited at Zenodo:
**https://doi.org/10.5281/zenodo.24625935**

The development repository is at
https://github.com/fahadriazkiani/akr1b1-akr1b10-selectivity

Crystal structures were obtained from the RCSB Protein Data Bank under
accession codes **1US0** (AKR1B1) and **1ZUA** (AKR1B10). Compound structures
were taken from the primary phytochemistry literature cited in Section 2.1.
ADMET predictions were generated using the public SwissADME, pkCSM, ProTox-3.0,
StopTox and Pred-hERG web servers; the raw output of each is included in the
archive, and the servers themselves should be cited by anyone reusing those
predictions.

No restrictions apply to any of the deposited material.

---

## Funding

This research received no external funding.

> Worth stating plainly rather than omitting. It is required by most journals,
> and in this case it is also informative: the study was run on a four-core
> laptop using only free and open-source software and public web servers.

---

## Conflicts of Interest

The authors declare no conflict of interest.

---

## Acknowledgments

The authors thank the developers and maintainers of AutoDock Vina, RDKit,
Open Babel, UCSF ChimeraX, ProLIF and MDAnalysis, and the operators of the
SwissADME, pkCSM, ProTox-3.0, StopTox and Pred-hERG servers, whose freely
available tools made this study possible without institutional resources.

> Keep this only if it is true of the final paper and add anyone who actually
> helped. An acknowledgments section naming no individuals is perfectly
> normal; an empty or omitted one is also acceptable at most journals.

---

## Declaration of generative AI use

> **NOT DRAFTED — deliberately left for you.**
>
> Most journals now require a statement of whether and how generative AI was
> used in preparing the manuscript, usually placed just before the references.
> The wording has to describe what actually happened, which only you can
> confirm, and it should be written after you have read the complete paper
> yourself.
>
> What such a statement must cover, typically: which tool was used, for what
> (drafting, editing, analysis, figure generation), and an affirmation that
> the authors reviewed the output and take full responsibility for the
> content. AI tools are not listed as authors.
>
> Check the target journal's exact required wording before submission — some
> prescribe a specific form of words and will reject a paraphrase.
